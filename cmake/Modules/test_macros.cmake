# ELMER_HOME and ELMER_LIB are what point the binaries at the build tree being
# tested rather than at whatever happens to be installed.  RUN_ELMER_TEST and
# EXECUTE_ELMER_SOLVER set them, but they only do so when they are called, and
# a test that drives ElmerGrid, ViewFactors or Radiators directly through
# EXECUTE_PROCESS spawns those before any macro has run.  Such a child then
# inherits an empty environment and falls back to the compiled in
# ELMER_SOLVER_HOME, i.e. to the install tree; on Windows getsolverhome()
# ignores that define and looks next to the running exe instead, which in a
# build tree holds no elements.def at all and the run dies before it writes
# anything.  Set them here, at include time, so every child of a runtest.cmake
# sees the same environment the solver gets.  Same values RUN_ELMER_TEST uses.
#
# BINARY_DIR is only defined when this is included from a runtest.cmake driven
# by ctest; at configure time, where the test CMakeLists.txt include it, there
# is nothing to point at and nothing to spawn.
#
# PATH matters just as much, and for a reason that only bites on Windows:
# there is no RPATH there, so a freshly linked ViewFactors.exe finds
# libelmersolver, fhutiter, matc, arpack and the compiler's own runtime DLLs
# through PATH alone.  A child spawned before any macro ran therefore does not
# start at all -- the loader kills it with STATUS_DLL_NOT_FOUND before main(),
# so it writes nothing, not even to the error log the test redirected.  The
# older radiation tests hid this: their ViewFactors call quietly did nothing
# and ElmerSolver, which does run with PATH set, recomputed the missing
# factors itself.  A test that reads ViewFactors.dat before the solver runs
# has nothing to fall back on and just reports a file that does not exist.
IF(DEFINED BINARY_DIR)
  IF(NOT DEFINED ENV{ELMER_HOME} OR "$ENV{ELMER_HOME}" STREQUAL "")
    SET(ENV{ELMER_HOME} "${BINARY_DIR}/fem/src")
  ENDIF()
  IF(NOT DEFINED ENV{ELMER_LIB} OR "$ENV{ELMER_LIB}" STREQUAL "")
    SET(ENV{ELMER_LIB} "${BINARY_DIR}/fem/src/modules")
  ENDIF()
  IF(NOT(WIN32))
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/:${BINARY_DIR}/fem/src:$ENV{PATH}")
  ELSE()
    GET_FILENAME_COMPONENT(COMPILER_DIRECTORY ${CMAKE_Fortran_COMPILER} PATH)
    SET(ENV{PATH} "$ENV{ELMER_HOME};$ENV{ELMER_LIB};${BINARY_DIR}/meshgen2d/src/;${BINARY_DIR}/fhutiter/src;${BINARY_DIR}/matc/src;${BINARY_DIR}/mathlibs/src/arpack;${BINARY_DIR}/mathlibs/src/parpack;${COMPILER_DIRECTORY};$ENV{PATH}")
  ENDIF()
ENDIF()


MACRO(ADD_ELMER_LABEL test_name label_string)
  SET_PROPERTY(TEST ${test_name} APPEND PROPERTY LABELS ${label_string})
ENDMACRO()


MACRO(ADD_ELMER_TEST TestName)
  # Parse optional named arguments, NPROCS and LABELS, which can be lists
  CMAKE_PARSE_ARGUMENTS(_parsedArgs "" "" "NPROCS;LABELS" "${ARGN}")

  IF(_parsedArgs_NPROCS)
    # List of task counts was given so this is a parallel test case
    FOREACH(n ${_parsedArgs_NPROCS})
      IF(WITH_MPI AND ${n} GREATER 1)
        # Check the task bounds and add only compatible tests
        IF(${n} GREATER ${MPI_TEST_MAXPROC} OR ${n} LESS ${MPI_TEST_MINPROC})
          MESSAGE(STATUS "Skipping test ${TestName} with ${n} procs")
        ELSE()
          LIST(APPEND tests_list "${TestName}_np${n}")
          LIST(APPEND label_list "parallel")
          LIST(APPEND tasks_list "${n}")
        ENDIF()
      ELSE()
        # If there is a single task version in the task list, add
        # it as a test case also for non-MPI builds
        IF(${n} EQUAL 1)
          SET(tests_list "${TestName}")
          SET(label_list "serial")
          SET(tasks_list 1)
        ENDIF()
      ENDIF()
    ENDFOREACH()
  ELSE()
    # No NPROCS argument, serial test
    SET(tests_list "${TestName}")
    SET(label_list "serial")
    SET(tasks_list 1)
  ENDIF()

  # Loop over the two lists, which is cumbersome in CMake
  LIST(LENGTH tests_list nt)
  MATH(EXPR ntests "${nt} - 1")
  FOREACH(n RANGE ${ntests})
    LIST(GET tests_list ${n} _this_test_name)
    LIST(GET tasks_list ${n} _this_test_tasks)
    LIST(GET label_list ${n} _this_test_label)
    IF(_this_test_name)
      ADD_TEST(NAME ${_this_test_name}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        COMMAND ${CMAKE_COMMAND}
        -DCMAKE_MODULE_PATH=${CMAKE_MODULE_PATH}
        -DELMERGRID_BIN=${ELMERGRID_BIN}
        -DVIEWFACTORS_BIN=${VIEWFACTORS_BIN}
        -DRADIATORS_BIN=${RADIATORS_BIN}
        -DELMERSOLVER_BIN=${ELMERSOLVER_BIN}
        -DMESH2D_BIN=${MESH2D_BIN}
        -DTEST_SOURCE=${CMAKE_CURRENT_SOURCE_DIR}
        -DPROJECT_SOURCE_DIR=${PROJECT_SOURCE_DIR}
        -DSHLEXT=${SHL_EXTENSION}
        -DBINARY_DIR=${CMAKE_BINARY_DIR}
        -DCMAKE_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}
        -DMPIEXEC=${MPIEXEC}
        -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}
        -DMPIEXEC_POSTFLAGS=${MPIEXEC_POSTFLAGS}
        -DWITH_MPI=${WITH_MPI}
        -DMPIEXEC_NTASKS=${_this_test_tasks}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/runtest.cmake)
      SET_PROPERTY(TEST ${_this_test_name} APPEND PROPERTY LABELS ${_this_test_label})
      # If LABELS argument was given iterate through the given labels and add them
      # to this test
      IF(_parsedArgs_LABELS)
        FOREACH(lbl ${_parsedArgs_LABELS})
          SET_PROPERTY(TEST ${_this_test_name} APPEND PROPERTY LABELS ${lbl})
        ENDFOREACH()
      ENDIF()
      IF(WITH_MPI)
        # Tell ctest how many processors this test requires. Note that > n < is
        # the index into the test list, as the DEPENDS below uses it; the task
        # count of this particular test is > _this_test_tasks <.
        SET_TESTS_PROPERTIES(${_this_test_name} PROPERTIES
          PROCESSORS ${_this_test_tasks})
      ENDIF()
      IF(${n} GREATER 0)
        # Avoid running tests using the same directory concurrently.
        # To achieve that, set test dependencies such that they are run in
        # the order as they appear in the NPROCS argument.
        MATH(EXPR n_prev "${n} - 1")
        LIST(GET tests_list ${n_prev} _prev_test_name)
        SET_TESTS_PROPERTIES(${_this_test_name} PROPERTIES
          DEPENDS ${_prev_test_name})
      ENDIF()
    ENDIF(_this_test_name)
  ENDFOREACH()
ENDMACRO(ADD_ELMER_TEST)


MACRO(ADD_ELMERTEST_MODULE test_name module_name file_name)
  IF(APPLE)
    SET(CMAKE_SHARED_MODULE_SUFFIX ".dylib")
  ENDIF(APPLE)
  SET(ELMERTEST_CMAKE_NAME "${test_name}_${module_name}")
  ADD_LIBRARY(${ELMERTEST_CMAKE_NAME} MODULE ${file_name})
  SET_TARGET_PROPERTIES(${ELMERTEST_CMAKE_NAME}
    PROPERTIES PREFIX "")
  TARGET_LINK_LIBRARIES(${ELMERTEST_CMAKE_NAME}
    elmersolver)
  SET_TARGET_PROPERTIES(${ELMERTEST_CMAKE_NAME}
    PROPERTIES OUTPUT_NAME ${module_name} LINKER_LANGUAGE Fortran)
  TARGET_LINK_LIBRARIES(${ELMERTEST_CMAKE_NAME} elmersolver)
  ADD_DEPENDENCIES(${ELMERTEST_CMAKE_NAME} 
    elmersolver Solver_TGT ElmerGrid)
  UNSET(ELMERTEST_CMAKE_NAME)
ENDMACRO()


MACRO(RUN_ELMER_TEST)
  CMAKE_PARSE_ARGUMENTS(_parsedArgs "" "" "ELMER_LIB" "${ARGN}")
  MESSAGE(STATUS "BINARY_DIR = ${BINARY_DIR}")
  SET(ENV{ELMER_HOME} "${BINARY_DIR}/fem/src")
  SET(ENV{ELMER_LIB} "${BINARY_DIR}/fem/src/modules")
  IF(NOT _parsedArgs_ELMER_LIB STREQUAL "")
    MESSAGE(STATUS "Extra library directories ${_parsedArgs_ELMER_LIB}")
    FOREACH(_extra_lib ${_parsedArgs_ELMER_LIB})
      IF(NOT(WIN32))
        SET(ENV{ELMER_LIB} "$ENV{ELMER_LIB}:${BINARY_DIR}/fem/src/modules/${_extra_lib}")
      ELSE()
        SET(ENV{ELMER_LIB} "$ENV{ELMER_LIB};${BINARY_DIR}/fem/src/modules/${_extra_lib}")
      ENDIF()
    ENDFOREACH()
  ENDIF()

  IF(NOT(WIN32))
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/:${BINARY_DIR}/fem/src:$ENV{PATH}")
  ENDIF(NOT(WIN32))

  # Clean up old result files
  IF(${MPIEXEC_NTASKS} GREATER 1)
    FILE(REMOVE TEST.PASSED_${MPIEXEC_NTASKS})
  ELSE()
    FILE(REMOVE TEST.PASSED)
  ENDIF()

  IF(WIN32)
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/;${BINARY_DIR}/fem/src;$ENV{PATH}")
    GET_FILENAME_COMPONENT(COMPILER_DIRECTORY ${CMAKE_Fortran_COMPILER} PATH)
    SET(ENV{PATH} "$ENV{ELMER_HOME};$ENV{ELMER_LIB};${BINARY_DIR}/fhutiter/src;${BINARY_DIR}/matc/src;${BINARY_DIR}/mathlibs/src/arpack;${BINARY_DIR}/mathlibs/src/parpack;${COMPILER_DIRECTORY};$ENV{PATH}")
  ENDIF(WIN32)

  # Query number of physical CPU cores of the host
  cmake_host_system_information(RESULT PHYS_CPU QUERY NUMBER_OF_PHYSICAL_CORES)

  # Set OpenMP thread stack size to match the Linux default (~8 MB from ulimit -s)
  # if not already specified. GOMP on Windows defaults to a much smaller per-thread
  # stack, which can cause silent stack overflows or SEGFAULTs in assembly routines.
  IF(NOT DEFINED ENV{OMP_STACKSIZE})
    SET(ENV{OMP_STACKSIZE} "8M")
  ENDIF()

  IF(WITH_MPI)
    # Under MPI+OpenMP oversubscription (MPI tasks * OpenMP threads > cores,
    # common on CI runners), GCC's default active/spin-wait policy makes idle
    # OpenMP threads busy-loop at barriers instead of yielding, starving the
    # MPI progress needed for the frequent Allreduce calls in the parallel
    # solvers. This turns oversubscription into a multi-minute stall instead
    # of a graceful slowdown. PASSIVE makes idle threads yield immediately.
    #
    # This applies to the single-task tests too. It was briefly narrowed to
    # MPIEXEC_NTASKS > 1 on the reasoning that one task cannot oversubscribe,
    # since OMP_NUM_THREADS is set to PHYS_CPU/MPIEXEC_NTASKS just below. That
    # reasoning ignores ctest -j: N serial tests running concurrently, each
    # with OMP_NUM_THREADS = PHYS_CPU, oversubscribe by a factor of N. The
    # serial tests got markedly slower with the narrowing in place, so it is
    # reverted.
    IF(NOT DEFINED ENV{OMP_WAIT_POLICY})
      SET(ENV{OMP_WAIT_POLICY} "PASSIVE")
    ENDIF()

    IF(NOT DEFINED ENV{OMP_NUM_THREADS})
      # Limit number of OpenMP threads to a sensible value
      # Divide by ${MPIEXEC_NTASKS} and truncate to the nearest lower integer
      MATH(EXPR n_openmp_threads "${PHYS_CPU} / ${MPIEXEC_NTASKS}")
      IF(${n_openmp_threads} LESS 1)
        # minimum of 1
        SET(ENV{OMP_NUM_THREADS} 1)
      ELSE()
        # set limit
        SET(ENV{OMP_NUM_THREADS} ${n_openmp_threads})
      ENDIF()
    ENDIF()

    # MS-MPI's mpiexec drives the job through a private smpd over RPC, and
    # that channel intermittently fails on the Windows CI runners ("Failed to
    # post close command error 1726" / "unable to tear down the job tree"),
    # killing a solver run that had nothing wrong with it. A single task needs
    # no launcher: MS-MPI programs start as a singleton without mpiexec, which
    # takes smpd out of the picture for the bulk of the test suite.
    IF(WIN32 AND MPIEXEC_NTASKS EQUAL 1)
      SET(_elmer_cmd ${ELMERSOLVER_BIN})
    ELSE()
      SET(_elmer_cmd "${MPIEXEC}" ${MPIEXEC_NUMPROC_FLAG} ${MPIEXEC_NTASKS} ${MPIEXEC_PREFLAGS} ${ELMERSOLVER_BIN} ${MPIEXEC_POSTFLAGS})
    ENDIF()

    # The multi-task tests still go through mpiexec, so a launcher failure of
    # that exact kind is retried once. Nothing else is: a solver that crashes
    # or misses its tolerance fails on the first attempt as before.
    #
    # Open MPI's PMIx client on the Ubuntu CI runners also intermittently
    # segfaults in its own progress thread while handling a launcher message
    # (backtrace through pmix_ptl_base_process_msg, no Elmer frame on it).
    # That is retried once as well; it is matched on the PMIx frame in the
    # backtrace, so a segfault in the solver itself still fails at once.
    FOREACH(_attempt 1 2)
      EXECUTE_PROCESS(COMMAND ${_elmer_cmd}
        RESULT_VARIABLE TEST_RESULT_VARIABLE
        OUTPUT_VARIABLE TEST_STDOUT_VARIABLE
        ERROR_VARIABLE TEST_STDERR_VARIABLE)
      IF(_attempt EQUAL 1 AND TEST_STDERR_VARIABLE MATCHES
          "Failed to post close command|unable to tear down the job tree|in pmix_ptl_base_")
        MESSAGE(STATUS "mpiexec launcher failure (exit ${TEST_RESULT_VARIABLE}), "
          "retrying once:\n${TEST_STDERR_VARIABLE}")
        IF(${MPIEXEC_NTASKS} GREATER 1)
          FILE(REMOVE TEST.PASSED_${MPIEXEC_NTASKS})
        ELSE()
          FILE(REMOVE TEST.PASSED)
        ENDIF()
      ELSE()
        BREAK()
      ENDIF()
    ENDFOREACH()
      FILE(WRITE "test-stdout_${MPIEXEC_NTASKS}.log" "${TEST_STDOUT_VARIABLE}")
      FILE(WRITE "test-stderr_${MPIEXEC_NTASKS}.log" "${TEST_STDERR_VARIABLE}")
  ELSE()
    # Limit number of OpenMP threads to a sensible value
    IF(NOT DEFINED ENV{OMP_NUM_THREADS})
      # set limit
      SET(ENV{OMP_NUM_THREADS} ${PHYS_CPU})
    ENDIF()

    EXECUTE_PROCESS(COMMAND ${ELMERSOLVER_BIN}
      OUTPUT_VARIABLE TEST_STDOUT_VARIABLE
      ERROR_VARIABLE TEST_STDERR_VARIABLE)
      FILE(WRITE "test-stdout.log" "${TEST_STDOUT_VARIABLE}")
      FILE(WRITE "test-stderr.log" "${TEST_STDERR_VARIABLE}")
  ENDIF()
  IF ($ENV{CTEST_OUTPUT_ON_FAILURE}) 
    MESSAGE(STATUS "stdout:")
    MESSAGE("${TEST_STDOUT_VARIABLE}")
    MESSAGE(STATUS "stderr:")
    MESSAGE("${TEST_STDERR_VARIABLE}")
  ENDIF()

  # Check the result file (with suffix is more than single task)
  IF(${MPIEXEC_NTASKS} GREATER 1)
    SET(_passed_file "TEST.PASSED_${MPIEXEC_NTASKS}")
    SET(_stdout_file "test-stdout_${MPIEXEC_NTASKS}.log")
    SET(_stderr_file "test-stderr_${MPIEXEC_NTASKS}.log")
  ELSE()
    SET(_passed_file "TEST.PASSED")
    SET(_stdout_file "test-stdout.log")
    SET(_stderr_file "test-stderr.log")
  ENDIF()

  # No result file means the solver never reached its own verdict: it did not
  # start, or it died before writing one. FILE(READ) on a missing path raises a
  # raw CMake error whose text says only that the path does not exist, which
  # reads as a harness bug rather than as a solver that produced nothing.
  IF(NOT EXISTS "${_passed_file}")
    MESSAGE(FATAL_ERROR
      "the solver produced no ${_passed_file} at all -- it did not run to "
      "completion.\n  See ${_stdout_file} and ${_stderr_file} in "
      "${CMAKE_CURRENT_BINARY_DIR}.")
  ENDIF()

  FILE(READ "${_passed_file}" RES)
  IF(NOT RES EQUAL "1")
    # The comparison the solver actually made, lifted back out of its own
    # output. "Test failed" on its own does not say which solver missed, by how
    # much, or against what reference -- and on a CI runner the full log is
    # routinely truncated long before these lines, so the one place the numbers
    # existed is the one place nobody can read.
    SET(_cmp "")
    STRING(REGEX MATCHALL "[^\r\n]*CompareToReferenceSolution[^\r\n]*"
      _cmp_lines "${TEST_STDOUT_VARIABLE}")
    IF(_cmp_lines)
      STRING(REPLACE ";" "\n  " _cmp "${_cmp_lines}")
      SET(_cmp "\n  ${_cmp}")
    ENDIF()
    MESSAGE(FATAL_ERROR
      "the solver ran but its result did not match the reference${_cmp}\n"
      "  See ${_stdout_file} and ${_stderr_file} in "
      "${CMAKE_CURRENT_BINARY_DIR}.")
  ELSE()
    STRING(REGEX MATCH
      "SOLVER TOTAL TIME\\(CPU,REAL\\):[ \t]*([0-9]+\\.[0-9]+)[ \t]+([0-9]+\\.[0-9]+)" 
      SOLVERTIMELINE_MATCH "${TEST_STDOUT_VARIABLE}")
    STRING(REGEX REPLACE 
      "SOLVER TOTAL TIME\\(CPU,REAL\\):[ \t]*([0-9]+\\.[0-9]+)[ \t]+([0-9]+\\.[0-9]+)" 
      "\\1" TIME_CPU "${SOLVERTIMELINE_MATCH}")
    STRING(REGEX REPLACE 
      "SOLVER TOTAL TIME\\(CPU,REAL\\):[ \t]*([0-9]+\\.[0-9]+)[ \t]+([0-9]+\\.[0-9]+)" 
      "\\2" TIME_REAL "${SOLVERTIMELINE_MATCH}")
    message("<DartMeasurement name=\"CPU_Time\" type=\"numeric/double\"> ${TIME_CPU} </DartMeasurement>")
    message("<DartMeasurement name=\"REAL_Time\" type=\"numeric/double\"> ${TIME_REAL} </DartMeasurement>")
  ENDIF()
ENDMACRO()


# Run ViewFactors for the case named in ELMERSOLVER_STARTINFO, before the solver,
# with the same number of MPI tasks and OpenMP threads the solver gets.  The
# factors do not depend on either.
#
# A failure is fatal: the solver would notice the missing file and quietly run a
# serial ViewFactors itself, so the test would pass without testing this.
MACRO(EXECUTE_VIEWFACTORS)
  SET(_vf_cmd ${VIEWFACTORS_BIN})
  IF(WITH_MPI AND ${MPIEXEC_NTASKS} GREATER 1)
    SET(_vf_cmd "${MPIEXEC}" ${MPIEXEC_NUMPROC_FLAG} ${MPIEXEC_NTASKS} ${MPIEXEC_PREFLAGS} ${VIEWFACTORS_BIN} ${MPIEXEC_POSTFLAGS})
  ENDIF()

  # As in RUN_ELMER_TEST
  IF(WITH_MPI AND NOT DEFINED ENV{OMP_WAIT_POLICY})
    SET(ENV{OMP_WAIT_POLICY} "PASSIVE")
  ENDIF()
  IF(NOT DEFINED ENV{OMP_NUM_THREADS})
    cmake_host_system_information(RESULT _vf_cpus QUERY NUMBER_OF_PHYSICAL_CORES)
    MATH(EXPR _vf_threads "${_vf_cpus} / ${MPIEXEC_NTASKS}")
    IF(_vf_threads LESS 1)
      SET(_vf_threads 1)
    ENDIF()
    SET(ENV{OMP_NUM_THREADS} ${_vf_threads})
  ENDIF()

  # Launcher failures are retried once, see RUN_ELMER_TEST
  FOREACH(_vf_attempt 1 2)
    EXECUTE_PROCESS(COMMAND ${_vf_cmd}
      RESULT_VARIABLE _vf_result
      OUTPUT_VARIABLE _vf_stdout
      ERROR_VARIABLE _vf_stderr)
    IF(NOT (_vf_attempt EQUAL 1 AND _vf_stderr MATCHES
        "Failed to post close command|unable to tear down the job tree|in pmix_ptl_base_"))
      BREAK()
    ENDIF()
  ENDFOREACH()
  FILE(WRITE "viewfactors-stdout_${MPIEXEC_NTASKS}.log" "${_vf_stdout}")
  FILE(WRITE "viewfactors-stderr_${MPIEXEC_NTASKS}.log" "${_vf_stderr}")
  IF(NOT _vf_result EQUAL 0)
    MESSAGE(FATAL_ERROR "ViewFactors with ${MPIEXEC_NTASKS} tasks failed with "
      "'${_vf_result}'\n${_vf_stdout}\n${_vf_stderr}")
  ENDIF()
ENDMACRO()


MACRO(EXECUTE_ELMER_SOLVER SIFNAME)
  SET(ENV{ELMER_HOME} "${BINARY_DIR}/fem/src")
  SET(ENV{ELMER_LIB} "${BINARY_DIR}/fem/src/modules")

  IF(NOT(WIN32))
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/:${BINARY_DIR}/fem/src:$ENV{PATH}")
  ENDIF(NOT(WIN32))

  IF(WIN32)
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/;${BINARY_DIR}/fem/src;$ENV{PATH}")
    GET_FILENAME_COMPONENT(COMPILER_DIRECTORY ${CMAKE_Fortran_COMPILER} PATH)
    SET(ENV{PATH} "$ENV{ELMER_HOME};$ENV{ELMER_LIB};${BINARY_DIR}/fhutiter/src;${BINARY_DIR}/matc/src;${BINARY_DIR}/mathlibs/src/arpack;${BINARY_DIR}/mathlibs/src/parpack;${COMPILER_DIRECTORY};$ENV{PATH}")
  ENDIF(WIN32)

  EXECUTE_PROCESS(COMMAND ${ELMERSOLVER_BIN} ${SIFNAME}
    OUTPUT_FILE "${SIFNAME}-stdout.log"
    ERROR_FILE "${SIFNAME}-stderr.log")
ENDMACRO()


MACRO(EXECUTE_ELMER_SOLVER_MPI SIFNAME)
  SET(ENV{ELMER_HOME} "${BINARY_DIR}/fem/src")
  SET(ENV{ELMER_LIB} "${BINARY_DIR}/fem/src/modules")

  IF(NOT(WIN32))
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/:${BINARY_DIR}/fem/src:$ENV{PATH}")
  ENDIF(NOT(WIN32))

  IF(WIN32)
    SET(ENV{PATH} "${BINARY_DIR}/meshgen2d/src/;${BINARY_DIR}/fem/src;$ENV{PATH}")
    GET_FILENAME_COMPONENT(COMPILER_DIRECTORY ${CMAKE_Fortran_COMPILER} PATH)
    SET(ENV{PATH} "$ENV{ELMER_HOME};$ENV{ELMER_LIB};${BINARY_DIR}/fhutiter/src;${BINARY_DIR}/matc/src;${BINARY_DIR}/mathlibs/src/arpack;${BINARY_DIR}/mathlibs/src/parpack;$ENV{PATH};${COMPILER_DIRECTORY};$ENV{PATH}")
  ENDIF(WIN32)

  IF(WITH_MPI)
    EXECUTE_PROCESS(COMMAND "${MPIEXEC}" ${MPIEXEC_NUMPROC_FLAG} ${MPIEXEC_NTASKS} ${MPIEXEC_PREFLAGS} ${ELMERSOLVER_BIN} ${SIFNAME}
      OUTPUT_FILE "${SIFNAME}-stdout_${MPIEXEC_NTASKS}.log"
      ERROR_FILE "${SIFNAME}-stderr_${MPIEXEC_NTASKS}.log")
  ELSE()
    EXECUTE_PROCESS(COMMAND ${ELMERSOLVER_BIN} ${SIFNAME}
      OUTPUT_FILE "${SIFNAME}-stdout.log"
      ERROR_FILE "${SIFNAME}-stderr.log")
  ENDIF(WITH_MPI)
ENDMACRO()

