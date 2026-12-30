#
# CMake configuration script for Elmer
#
# Authors:
#  Sami Ilvonen, CSC - IT Center for Science, Ltd.
#  Phil Weir, NUMA Engineering Services, Ltd.
#  Mikko Byckling, CSC - IT Center for Science Ltd.
#  Juhani Kataja, CSC - IT Center for Science Ltd.
#  Thomas Zwinger, CSC - IT Center for Science Ltd.
#
# First public beta release 11th of October, 2013
#

IF(NOT CMAKE_BUILD_TYPE)
  SET(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type (Release, Debug, RelWithDebugInfo, MinSizeRel)")
ENDIF()

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)

if(POLICY CMP0074)
    cmake_policy(SET CMP0074 NEW)
endif()

PROJECT(Elmer Fortran C CXX)

IF(APPLE)
  SET(CMAKE_MACOSX_RPATH 1)
ENDIF()

# Allow users to ignore package managers on macOS
option(USE_MACOS_PACKAGE_MANAGER "Search for packages that are installed with Homebrew or MacPorts on macOS" ON)

#shamelessly borrowed from FreeCAD project: https://github.com/FreeCAD/FreeCAD/blob/master/cMake/FreeCAD_Helpers/SetupPython.cmake
# For building on OS X
if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin" AND USE_MACOS_PACKAGE_MANAGER)

  # If the user doesn't tell us which package manager they're using
  if(NOT DEFINED MACPORTS_PREFIX AND NOT DEFINED HOMEBREW_PREFIX)

    # Try to find MacPorts path
    find_program(MACPORTS_EXECUTABLE port)
    if(EXISTS ${MACPORTS_EXECUTABLE})
      string(REPLACE "/bin/port" ""
      MACPORTS_PREFIX ${MACPORTS_EXECUTABLE})
      message(STATUS "Detected MacPorts install at ${MACPORTS_PREFIX}")
    endif(EXISTS ${MACPORTS_EXECUTABLE})

    # Try to find Homebrew path
    find_program(HOMEBREW_EXECUTABLE brew)
    if(EXISTS ${HOMEBREW_EXECUTABLE})
      string(REPLACE "/bin/brew" ""
      HOMEBREW_PREFIX ${HOMEBREW_EXECUTABLE})
      message(STATUS "Detected Homebrew install at ${HOMEBREW_PREFIX}")
    endif()

  endif(NOT DEFINED MACPORTS_PREFIX AND NOT DEFINED HOMEBREW_PREFIX)

  # In case someone tries to shoot themselves in the foot
  if(DEFINED MACPORTS_PREFIX AND DEFINED HOMEBREW_PREFIX)
    message(SEND_ERROR "Multiple package management systems detected - ")
    message(SEND_ERROR "define either MACPORTS_PREFIX or HOMEBREW_PREFIX")

  # No package manager
  elseif(NOT DEFINED MACPORTS_PREFIX AND NOT DEFINED HOMEBREW_PREFIX)
    message(SEND_ERROR "No package manager detected - install MacPorts or Homebrew")
  endif()
endif(${CMAKE_SYSTEM_NAME} MATCHES "Darwin" AND USE_MACOS_PACKAGE_MANAGER)
# endif(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")


# SET(CMAKE_MODULE_PATH "${CMAKE_ROOT}/Modules;${PROJECT_SOURCE_DIR}/cmake/Modules")
SET(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake/Modules;${CMAKE_ROOT}/Modules")

SET(CMAKE_Fortran_MODULE_DIRECTORY
  ${PROJECT_BINARY_DIR}/fmodules CACHE PATH "Directory for Fortran modules")

# Require minimum standard version
SET(CMAKE_C_STANDARD 99)
SET(CMAKE_C_STANDARD_REQUIRED ON)
SET(CMAKE_CXX_STANDARD 11)
SET(CMAKE_CXX_STANDARD_REQUIRED ON)

# Defaults to cache variables
SET(WITH_MPI TRUE CACHE BOOL "Use MPI parallelization")
SET(MPI_TEST_MAXPROC 8 CACHE STRING "Maximum number of tasks used in parallel tests")
SET(MPI_TEST_MINPROC 1 CACHE STRING "Minimum number of tasks used in parallel tests")
SET(WITH_OpenMP FALSE CACHE BOOL "Use OpenMP thread and SIMD (if available) parallelization")
SET(WITH_MKL FALSE CACHE BOOL "Use Intel Math Kernel library")
OPTION(HAVE_QP "Fortran compiler and runtime support quadruple-precision floating-point numbers" ON)
SET(WITH_Mumps FALSE CACHE BOOL "Use Mumps sparse direct solver")
SET(WITH_Hypre FALSE CACHE BOOL "Use Hypre linear algebra library")
SET(WITH_CHOLMOD FALSE CACHE BOOL "Use CHOLMOD linear algebra library")
SET(WITH_CUDSS FALSE CACHE BOOL "Use NVIDIA cuDSS GPU sparse direct solver")
SET(WITH_UMFPACK TRUE CACHE BOOL "Use UMFPACK for LU factorization")
SET(WITH_ELMERGUI FALSE CACHE BOOL "Include ElmerGUI")
SET(WITH_ElmerIce FALSE CACHE BOOL "Include ElmerIce")
SET(WITH_XIOS FALSE CACHE BOOL "Include XIOS")
SET(WITH_YAC FALSE CACHE BOOL "Include YAC")
SET(WITH_NETCDF FALSE CACHE BOOL "Include NetCDF")
SET(WITH_ELMERGUITESTER FALSE CACHE BOOL "Include ElmerGUI tester")
SET(WITH_ELMERGUILOGGER FALSE CACHE BOOL "Include ElmerGUI logger")
SET(ELMER_INSTALL_LIB_DIR "lib/elmersolver" CACHE PATH "Location of elmer shared libraries relative to prefix.")
SET(WITH_Trilinos FALSE CACHE BOOL "Use Trilinos")
SET(WITH_FETI4I FALSE CACHE BOOL "Use FETI4I")
SET(WITH_PERMON FALSE CACHE BOOL "Use PERMON")
SET(WITH_CONTRIB FALSE CACHE BOOL "Include contributed solvers")

SET(WITH_LUA FALSE CACHE BOOL "Include LUA extensions.")
SET(WITH_MMG FALSE CACHE BOOL "Compile with MMG library.")
SET(WITH_PARMMG FALSE CACHE BOOL "Compile with PARMMG library.")
SET(WITH_ROCALUTION FALSE CACHE BOOL "Compile with Rocalution library.")

SET(WITH_Zoltan FALSE CACHE BOOL "Link in Zoltan mesh repartitioning library.")
SET(USE_SYSTEM_ZOLTAN FALSE CACHE BOOL "Use system Zoltan library")

SET(INCLUDE_ELMER_MODULES "" CACHE STRING "Semicolon separated list of solver modules to be compiled. If empty compile all.")

# Let user select if the contiguous attribute is used or not
SET(USE_CONTIGUOUS FALSE CACHE BOOL "Use contiguous attribute")

OPTION(EXTERNAL_METIS "Link to external Metis library" OFF)

# Optionally, relocate the installation prefix based on binary location
OPTION(RELOCATE_PREFIX "Relocate installation prefix on runtime" OFF)

# if("${CMAKE_VERSION}" VERSION_GREATER 2.8.12)
#   CMAKE_POLICY(SET CMP0022 OLD)
# ENDIF()

OPTION (USE_NEW_POLICY_CMP0057 "Option to enable new policy CMP0057" ON)
IF (USE_NEW_POLICY_CMP0057)
  CMAKE_POLICY(SET CMP0057 NEW)
ENDIF()

MARK_AS_ADVANCED(ELMER_INSTALL_LIB_DIR)

INCLUDE(CTest)

SET(ELMER_FEM_MAJOR_VERSION 26)
SET(ELMER_FEM_MINOR_VERSION 2)

SET(ELMER_FEM_VERSION
  ${ELMER_FEM_MAJOR_VERSION}.${ELMER_FEM_MINOR_VERSION})

IF(NOT(ELMER_FEM_REVISION))
  SET(RESET_ELMER_REVISION TRUE CACHE BOOL "")
  MARK_AS_ADVANCED(RESET_ELMER_REVISION)
ENDIF()

IF(RESET_ELMER_REVISION)
  execute_process(
    COMMAND "git" "--no-pager" "log" "-1" "--pretty=format:%h"
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE ELMER_FEM_REVISION_
    RESULT_VARIABLE RUN_RETURN_VALUE)
  IF(RUN_RETURN_VALUE EQUAL 0)
    SET(ELMER_FEM_REVISION ${ELMER_FEM_REVISION_} CACHE STRING "" FORCE)
    MARK_AS_ADVANCED(ELMER_FEM_REVISION)
  ENDIF()
ENDIF()

IF(NOT(ELMER_FEM_BRANCH))
  SET(RESET_ELMER_BRANCH TRUE CACHE BOOL "")
  MARK_AS_ADVANCED(RESET_ELMER_BRANCH)
ENDIF()


IF(RESET_ELMER_BRANCH)
  execute_process(
    COMMAND "git" "branch" "--show-current"
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_STRIP_TRAILING_WHITESPACE
    OUTPUT_VARIABLE ELMER_FEM_BRANCH_
    RESULT_VARIABLE RUN_RETURN_VALUE)
  IF(RUN_RETURN_VALUE EQUAL 0)
    SET(ELMER_FEM_BRANCH ${ELMER_FEM_BRANCH_} CACHE STRING "" FORCE)
    MARK_AS_ADVANCED(ELMER_FEM_BRANCH)
  ENDIF()
ENDIF()

SET(CMAKE_POSITION_INDEPENDENT_CODE TRUE)
STRING(TIMESTAMP ELMER_FEM_COMPILATIONDATE "%Y-%m-%d")
SET(COMPILATIONDATE ${ELMER_FEM_COMPILATIONDATE})

# Check that the gfortran version is >= 7
IF(${CMAKE_Fortran_COMPILER_ID} MATCHES "GNU")
  INCLUDE(testGFortranVersion)
  IF(NOT CMAKE_Fortran_COMPILER_GNU_VERSION_OK)
    MESSAGE(FATAL_ERROR "GNU Fortran major version is too old, should be at least 7")
  ENDIF()
ENDIF()

IF(WITH_LUA)
  IF(NOT(${USE_SYSTEM_LUA}))
    ADD_SUBDIRECTORY(${CMAKE_CURRENT_SOURCE_DIR}/contrib/lua-5.1.5/)
    set(LUA_LIBRARIES luaelmer CACHE STRING "")
    set(LUA_INCLUDE_DIR ${PROJECT_SOURCE_DIR}/contrib/lua-5.1.5/src CACHE STRING "")
  ELSE()
    FIND_PACKAGE(Lua51 REQUIRED)
  ENDIF()
  SET(HAVE_LUA TRUE)
  MARK_AS_ADVANCED(HAVE_LUA)
ENDIF()

IF(WITH_EXTOPTIM)
  SET(HAVE_EXTOPTIM TRUE)
ENDIF()

IF(WITH_OpenMP)
  FIND_PACKAGE(OpenMP REQUIRED)

  # FIXME: Should link to the CMake targets instead
  SET(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
  SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${OpenMP_Fortran_FLAGS}")
  SET(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
  IF(OpenMP_Fortran_INCLUDE_DIR)
    INCLUDE_DIRECTORIES("${OpenMP_Fortran_INCLUDE_DIR}")
  ENDIF()
ENDIF()

# Get rid of the annoying rank mismatch warning
IF("${CMAKE_Fortran_COMPILER_ID}" MATCHES "GNU")
  IF(CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER 9.9)
    SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fallow-argument-mismatch")
#    SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -std=legacy")
  ENDIF()
ENDIF()

# nvfortran treats backslash in strings as an escape unless told otherwise
IF("${CMAKE_Fortran_COMPILER_ID}" MATCHES "NVHPC|PGI")
  SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -Mbackslash")
  SET(HAVE_QP OFF)
ENDIF()


# Import targets with information for using MPI or the MPI stub
ADD_LIBRARY(Elmer::MPI_Fortran INTERFACE IMPORTED)
ADD_LIBRARY(Elmer::MPI_C INTERFACE IMPORTED)
ADD_LIBRARY(Elmer::MPI_CXX INTERFACE IMPORTED)
IF(WITH_MPI)
  # Advanced properties
  MARK_AS_ADVANCED(
    MPI_EXTRA_LIBRARY
    MPI_LIBRARY
    )

  FIND_PACKAGE(MPI REQUIRED)

  # The test suite runs cases with up to eight tasks, more than the cores of a
  # typical runner or workstation. OpenMPI counts slots and refuses to place more
  # ranks than it has, so those cases fail to launch at all rather than merely
  # running slowly. Ask for oversubscription so that they run. The flag is
  # OpenMPI's own and other launchers reject arguments they do not know, so
  # settle the vendor by asking mpiexec rather than by guessing from its path.
  # RUN_ELMER_TEST already divides OMP_NUM_THREADS by the task count and pins
  # OMP_WAIT_POLICY to PASSIVE, which is what keeps the resulting
  # oversubscription a graceful slowdown instead of a stall.
  IF(MPIEXEC AND NOT MPIEXEC_PREFLAGS)
    EXECUTE_PROCESS(COMMAND "${MPIEXEC}" --version
      RESULT_VARIABLE MPIEXEC_VERSION_RESULT
      OUTPUT_VARIABLE MPIEXEC_VERSION_OUTPUT
      ERROR_VARIABLE MPIEXEC_VERSION_OUTPUT
      TIMEOUT 60)
    IF(MPIEXEC_VERSION_RESULT EQUAL 0 AND MPIEXEC_VERSION_OUTPUT MATCHES "Open MPI")
      SET(MPIEXEC_PREFLAGS "--oversubscribe")
      MESSAGE(STATUS "  MPI test launcher: OpenMPI, adding --oversubscribe")
    ENDIF()
  ENDIF()

  # Check features of found MPI
  INCLUDE(testMPIcapabilities)
  IF(ELMER_BROKEN_MPI_IN_PLACE)
    ADD_DEFINITIONS(-DELMER_BROKEN_MPI_IN_PLACE)
  ENDIF()

  TARGET_LINK_LIBRARIES(Elmer::MPI_Fortran INTERFACE MPI::MPI_Fortran)
  TARGET_LINK_LIBRARIES(Elmer::MPI_C INTERFACE MPI::MPI_C)
  TARGET_LINK_LIBRARIES(Elmer::MPI_CXX INTERFACE MPI::MPI_CXX)
ENDIF(WITH_MPI)


IF (WITH_ROCALUTION)

  IF(NOT WITH_MPI)
    MESSAGE(FATAL_ERROR "Building with rocALUTION requires MPI")
  ENDIF()

  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "Looking for rocALUTION installation")

  FIND_PACKAGE(rocalution REQUIRED)

  MESSAGE(STATUS "  rocALUTION:     " "${rocalution_FOUND}")
  MESSAGE(STATUS "  rocALUTION_INC: " "${ROCALUTION_INCLUDE_DIR}")
  MESSAGE(STATUS "  rocALUTION_LIB: " "${ROCALUTION_LIBRARY}")

  SET(HAVE_ROCALUTION TRUE CACHE BOOL "")
  MARK_AS_ADVANCED(HAVE_ROCALUTION)
ENDIF()


IF(WITH_AMGX)
  FIND_PACKAGE(AMGX)
ENDIF()

IF(WITH_CHOLMOD)
  FIND_PACKAGE(CHOLMOD)
  FIND_PACKAGE(SPQR)
ENDIF()

# cuDSS: NVIDIA's GPU sparse direct solver.
IF(WITH_CUDSS)
  FIND_PACKAGE(CUDAToolkit REQUIRED)

  # Find cuDSS from CUDSS_ROOT.
  FIND_PACKAGE(CUDSS REQUIRED)
  SET(COMPILE_CUDSS_COMMLAYER TRUE CACHE BOOL "Compile cuDSS communication layer library. Not required if the cuDSS supplied one works.")

  IF(COMPILE_CUDSS_COMMLAYER)
    SET(CUDSS_COMMLAYER_SRC_MPI "${CUDSS_INCLUDE_DIR}/../src/cudss_commlayer_openmpi.cu" CACHE FILEPATH "Source file for the cuDSS MPI communication layer.")
    include(CheckLanguage)
    check_language(CUDA)
    if(CMAKE_CUDA_COMPILER)
      enable_language(CUDA)
    else()
      message(FATAL_ERROR "cuDSS communication layer requires a CUDA compiler.")
    endif()

    add_library(elmer_cudss_commlayer SHARED ${CUDSS_COMMLAYER_SRC_MPI})
    target_include_directories(elmer_cudss_commlayer PRIVATE ${CUDA_INCLUDE_DIR} ${CUDSS_INCLUDE_DIR})
    target_link_libraries(elmer_cudss_commlayer PRIVATE MPI::MPI_C CUDA::cudart)
    install(TARGETS elmer_cudss_commlayer LIBRARY DESTINATION ${ELMER_INSTALL_LIB_DIR})
    SET(ELMER_CUDSS_COMMLAYER_NAME "\"libelmer_cudss_commlayer${CMAKE_SHARED_LIBRARY_SUFFIX}\"" CACHE INTERNAL "")
    set_property(TARGET elmer_cudss_commlayer PROPERTY CUDA_ARCHITECTURES native)
  ELSE()
    SET(ELMER_CUDSS_COMMLAYER_NAME NULL INTERNAL)
  ENDIF(COMPILE_CUDSS_COMMLAYER)

ENDIF()

# if(APPLE)
#   # message(STATUS "Trying to find Accelerate library")
#   # find_library(BLAS_LIBRARIES Accelerate HINTS /System/Library/Frameworks/Accelerate.framework)
#   # MARK_AS_ADVANCED(BLAS_LIBRARIES)
#   # set(BLAS_LINKER_FLAGS "${CMAKE_LINKER_FLAGS} -framework accelerate")
#   # find_path(LAPACK_INCLUDE_DIRS
#   #   NAMES clapack.h
#   #   PATHS ${BLAS_INCLUDE_DIRS}
#   #   NO_DEFAULT_PATH
#   # )
#   # set(LAPACK_HEADER ${LAPACK_INCLUDE_DIRS}/clapack.h)
#   # set(LAPACK_SUFFIX "_")
#   # set(LAPACK_PREFIX)

#   # message(STATUS "Using Accelerate framework on macOS")
#   message("using the local blas library")
#   # option(BLAS_VERBOSE "Print some additional information during BLAS libraries detection" ON)
#   set(BLAS_DIR "./mathlibs/src/blas/")
# set(BLA_VENDOR "Generic")

  # set(ACCELERATE_LIBS "-framework Accelerate")
  # BLAS_Accelerate_LIBRARY:FILEPATH=/System/Library/Frameworks/Accelerate.framework


# else()
  IF(WITH_MKL)
    # Find MKL
    FIND_PACKAGE(MKL REQUIRED)
    SET(HAVE_MKL TRUE)
    MARK_AS_ADVANCED(HAVE_MKL)
    # Set BLAS and LAPACK to point to MKL
    SET(BLAS_LIBRARIES ${MKL_BLAS_LIBRARIES} CACHE FILEPATH "")
    SET(LAPACK_LIBRARIES ${MKL_LAPACK_LIBRARIES} CACHE FILEPATH "")
    IF(MKL_SCALAPACK_LIBRARIES_FOUND)
      SET(SCALAPACK_LIBRARIES ${MKL_SCALAPACK_LIBRARIES})
      # Versions >11.1 of MKL include Cluster PARDISO direct solver
      IF(MKL_CPARDISO_FOUND)
        SET(HAVE_CPARDISO TRUE)
        MARK_AS_ADVANCED(HAVE_CPARDISO)
      ENDIF()
    ENDIF()
    INCLUDE_DIRECTORIES(${MKL_INCLUDE_DIR})
    SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${MKL_Fortran_FLAGS}")
  ELSE()
    IF (NOT BLAS_LIBRARIES OR NOT LAPACK_LIBRARIES)
      # If BLAS/LAPACK not explicitly set, attempt to find MKL BLAS/LAPACK
      FIND_PACKAGE(MKL QUIET)
      IF (MKL_BLAS_LIBRARIES_FOUND AND MKL_LAPACK_LIBRARIES_FOUND)
        # Set BLAS and LAPACK to point to MKL, in order to work around
        # CMake FindBLAS finding wrong core library for GNU Fortran
        SET(BLAS_LIBRARIES ${MKL_BLAS_LIBRARIES} CACHE FILEPATH "")
        SET(LAPACK_LIBRARIES ${MKL_LAPACK_LIBRARIES} CACHE FILEPATH "")
        INCLUDE_DIRECTORIES(${MKL_INCLUDE_DIR})
        SET(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${MKL_Fortran_FLAGS}")
      ENDIF()
    ENDIF()
  ENDIF()
# endif(APPLE)

# MARK_AS_ADVANCED(WITH_Trilinos)
IF(WITH_Trilinos)
  IF(NOT WITH_MPI)
    MESSAGE(FATAL_ERROR "Building with Trilinos requires MPI.")
  ENDIF()
  FIND_PACKAGE(ML REQUIRED PATHS ${TRILINOS_PATH}/lib/cmake/ML ${TRILINOS_PATH})
  FIND_PACKAGE(Trilinos REQUIRED PATHS ${TRILINOS_PATH}/lib/cmake/Trilinos ${TRILINOS_PATH})
  FIND_PACKAGE(Belos REQUIRED PATHS ${TRILINOS_PATH}/lib/cmake/Belos ${TRILINOS_PATH})
  IF(ML_DIR)
    ADD_DEFINITIONS(-DHAVE_TRILINOS)
  ENDIF()
ENDIF()

IF(WITH_Zoltan)
  # ZOLTAN Remeshing
  MESSAGE(STATUS "------------------------------------------------")
  IF(NOT USE_SYSTEM_ZOLTAN)
    MESSAGE(STATUS "Building Zoltan mesh repartitioner")
    ADD_SUBDIRECTORY(contrib/Zoltan_v3.83)
    SET(HAVE_ZOLTAN TRUE CACHE BOOL "Has Zoltan tools for mesh (re)partitioning" )
    MARK_AS_ADVANCED(HAVE_ZOLTAN)
    MESSAGE(STATUS "  Zoltan library:      " "${ZOLTAN_LIBRARY}")
    MESSAGE(STATUS "------------------------------------------------")
  ELSE()
    FIND_PACKAGE(Zoltan)
    IF(Zoltan_FOUND)
      SET(HAVE_ZOLTAN TRUE CACHE BOOL "Has Zoltan tools for mesh (re)partitioning" )
      INCLUDE_DIRECTORIES(${ZOLTAN_INCLUDE_DIR})
      MESSAGE(STATUS "------------------------------------------------")
    ELSE()
      MESSAGE(STATUS "  Zoltan library not found. ")
      MESSAGE(STATUS "  Missing: <ZOLTAN_INCLUDE_DIR> or <ZOLTAN_LIBRARY>")
    ENDIF(Zoltan_FOUND)
    MESSAGE(STATUS "------------------------------------------------")
  ENDIF()
ENDIF(WITH_Zoltan)


IF(WITH_NETCDF)
  # ---------------------- #
  # -- NETCDF libraries -- #
  #----------------------- #
  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "Elmer/Ice package: Looking for [NETCDF] & [NETCDF Fortran] libraries")


  FIND_PACKAGE(NETCDF)

  IF(NETCDF_FOUND)

    SET(HAVE_NETCDF TRUE CACHE BOOL "Has NETCDF for Elmer/Ice Output" )
    GET_FILENAME_COMPONENT(NETCDF_LIBDIR ${NETCDF_LIBRARY} DIRECTORY)
    GET_FILENAME_COMPONENT(NETCDFF_LIBDIR ${NETCDFF_LIBRARY} DIRECTORY)

    MARK_AS_ADVANCED(HAVE_NETCDF)
    INCLUDE_DIRECTORIES(${NETCDF_INCLUDE_DIR})
    ADD_DEFINITIONS(-DHAVE_NETCDF)

    MESSAGE(STATUS "  NETCDF:           " "${NETCDF_FOUND}")
    MESSAGE(STATUS "  NETCDF_INC:       " "${NETCDF_INCLUDE_DIR}")
    MESSAGE(STATUS "  NETCDF_LIBS:     " "${NETCDF_LIBRARIES}")
  ELSE()
    MESSAGE(STATUS "Library not found: >NETCDF_FOUND< ")
    MESSAGE(WARNING "  \n Missing: >NETCDF_INCLUDE_DIR< , >NETCDF_LIBRARY<,  >NETCDFF_LIBRARY< \n some functionalities will be disabled")
  ENDIF(NETCDF_FOUND)

  IF(NETCDF_FOUND)
    # ---------------------- #
    # -- HDF5 libraries -- #
    #----------------------- #
    MESSAGE(STATUS "------------------------------------------------")
    MESSAGE(STATUS "Elmer/Ice package: Looking for [HDF5] & [HDF5 Fortran] libraries")

    FIND_PACKAGE(PHDF5)

    IF(PHDF5_FOUND)

      SET(HAVE_HDF5 TRUE CACHE BOOL "Has HDF5 for Elmer/Ice Output" )
      GET_FILENAME_COMPONENT(PHDF5_LIBDIR ${PHDF5_LIBRARY} DIRECTORY)
      GET_FILENAME_COMPONENT(PHDF5HL_LIBDIR ${PHDF5HL_LIBRARY} DIRECTORY)

      MARK_AS_ADVANCED(HAVE_HDF5)
      INCLUDE_DIRECTORIES(${PHDF5_INCLUDE_DIR})
      ADD_DEFINITIONS(-DHAVE_HDF5)

      MESSAGE(STATUS "  HDF5:           " "${PHDF5_FOUND}")
      MESSAGE(STATUS "  HDF5_INC:       " "${PHDF5_INCLUDE_DIR}")
      MESSAGE(STATUS "  HDF5_LIBS:     " "${PHDF5_LIBRARIES}")
    ELSE()
      MESSAGE(STATUS "Library not found: >HDF5_FOUND< ")
      MESSAGE(WARNING "  \n Missing: >HDF5_INCLUDE_DIR< , >HDF5_LIBRARY<,  >HDF5F_LIBRARY< \n some functionalities will be disabled")
    ENDIF(PHDF5_FOUND)
  ENDIF(NETCDF_FOUND)

ENDIF(WITH_NETCDF)

# MMG Remeshing
IF(WITH_MMG)
  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "Mesh adaptation 2D/3D looking for [Mmg] tools ")
  FIND_PACKAGE(MMG)
  # INCLUDE("cmake/Modules/FindMMG.cmake")
  # INCLUDE_DIRECTORIES(${MMG_INCLUDE_DIR})
  # TARGET_LINK_LIBRARIES( ${YOUR_TARGET} ${MMG_LIBRARY})
  IF(MMG_FOUND)

    SET(HAVE_MMG TRUE CACHE BOOL "Has Mmg tools for Elmer/Ice Mesh adaptation" )
    GET_FILENAME_COMPONENT(MMG_LIBDIR ${MMG_LIBRARY} DIRECTORY)

    MARK_AS_ADVANCED(HAVE_MMG)
    MESSAGE(STATUS "  Mmg:           " "${MMG_FOUND}")
    MESSAGE(STATUS "  Mmg_INC:       " "${MMG_INCLUDE_DIR}")
    MESSAGE(STATUS "  Mmg_LIB:      " "${MMG_LIBRARY}")
    MESSAGE(STATUS "  Mmg_LIBDIR:      " "${MMG_LIBDIR}")
    MESSAGE(STATUS "Compile MMG2DSolver/MMG3DSolver")
    ADD_DEFINITIONS(-DHAVE_MMG)

    INCLUDE_DIRECTORIES(${MMG_INCLUDE_DIR})
    MESSAGE(STATUS "------------------------------------------------")

  ELSE()
    SET(HAVE_MMG FALSE)
    MESSAGE(STATUS "  Library not found: >MMG_FOUND< ")
    MESSAGE(STATUS "    Missing: >MMG_INCLUDE_DIR< , >MMG_LIBRARY<, to compile MMG3DSolver")
  ENDIF(MMG_FOUND)

  MESSAGE(STATUS "------------------------------------------------")

  IF (WITH_PARMMG)
    FIND_PACKAGE(PARMMG)
    IF(PARMMG_FOUND)

      SET(HAVE_PARMMG TRUE CACHE BOOL "Has ParMmg tools for Elmer/Ice Mesh adaptation" )
      GET_FILENAME_COMPONENT(PARMMG_LIBDIR ${PARMMG_LIBRARY} DIRECTORY)

      MARK_AS_ADVANCED(HAVE_PARMMG)
      MESSAGE(STATUS "  ParMmg:           " "${PARMMG_FOUND}")
      MESSAGE(STATUS "  ParMmg_INC:       " "${PARMMG_INCLUDE_DIR}")
      MESSAGE(STATUS "  ParMmg_LIB:      " "${PARMMG_LIBRARY}")
      MESSAGE(STATUS "  ParMmg_LIBDIR:      " "${PARMMG_LIBDIR}")
      #MESSAGE(STATUS "Compile MMG2DSolver/MMG3DSolver")
      ADD_DEFINITIONS(-DHAVE_PARMMG)

      INCLUDE_DIRECTORIES(${PARMMG_INCLUDE_DIR})
      MESSAGE(STATUS "------------------------------------------------")
    ELSE()
      SET(HAVE_PARMMG FALSE)
      MESSAGE(STATUS "  Library not found: >PARMMG_FOUND< ")
      MESSAGE(STATUS "    Missing: >PARMMG_INCLUDE_DIR< , >PARMMG_LIBRARY<, to compile PARMMGSolver")
    ENDIF(PARMMG_FOUND)
  ELSE()
    SET(PARMMG_FOUND FALSE)
    SET(HAVE_PARMMG FALSE)
    MESSAGE(STATUS "  Skipping ParMMG")
  # INCLUDE("cmake/Modules/FindParMMG.cmake")
  # INCLUDE_DIRECTORIES(${PARMMG_INCLUDE_DIR})
  # TARGET_LINK_LIBRARIES( ${YOUR_TARGET} ${PARMMG_LIBRARY})
  #  SET(HAVE_PARMMG FALSE)
  ENDIF(WITH_PARMMG)
ELSE()
  SET(HAVE_MMG FALSE)
  SET(HAVE_PARMMG FALSE)
ENDIF()

# XIOS
IF (WITH_XIOS)
  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "  Checking for XIOS-related dependencies")
  MESSAGE(STATUS "  NETCDF:                 " "${NETCDF_FOUND}")

  IF (NOT NETCDF_FOUND)
    MESSAGE(FATAL_ERROR "Building with XIOS requires NetCDF. Please configure "
                        "with -DWITH_NETCDF=ON and make sure NetCDF is found.")
  ENDIF()

  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "  Looking for XIOS ")

  FIND_PACKAGE(XIOS)

  MESSAGE(STATUS "  XIOS_FOUND:             " "${XIOS_FOUND}")
  MESSAGE(STATUS "  XIOS_INC:               " "${XIOS_INCLUDE_DIR}")
  MESSAGE(STATUS "  XIOS_LIB :              " "${XIOS_LIBRARIES}")
  IF(XIOS_FOUND)
    SET(HAVE_XIOS TRUE)
    MARK_AS_ADVANCED(HAVE_XIOS)
    INCLUDE_DIRECTORIES(${XIOS_INCLUDE_DIR})
    LINK_DIRECTORIES(${XIOS_LIBRARIES})
    ADD_DEFINITIONS(-DHAVE_XIOS)

    INCLUDE(testMPIHandshake)

    MESSAGE(STATUS "  XIOS_HAS_MPI_HANDSHAKE: " "${XIOS_HAS_MPI_HANDSHAKE}")

    IF(XIOS_HAS_MPI_HANDSHAKE)
      ADD_DEFINITIONS(-DXIOS_HAS_MPI_HANDSHAKE)
    ENDIF(XIOS_HAS_MPI_HANDSHAKE)

  ELSE(XIOS_FOUND)
    MESSAGE(STATUS "  ${XIOS_FAILMSG}")
  ENDIF(XIOS_FOUND)

  MESSAGE(STATUS "------------------------------------------------")
ENDIF()

# Set environment variable ADIOS2_ROOT to point installation directory of adios (e.g. "/opt/adios/2.11")
IF(WITH_ADIOS2)
  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "  Looking for ADIOS2")
  FIND_PACKAGE(ADIOS2 REQUIRED Fortran)
  IF(ADIOS2_FOUND)
    GET_TARGET_PROPERTY(ADIOS2_MOD_DIR adios2::fortran INTERFACE_INCLUDE_DIRECTORIES)
    INCLUDE_DIRECTORIES(${ADIOS2_MOD_DIR})
    SET(HAVE_ADIOS2 TRUE)
    MESSAGE(STATUS "------------------------------------------------")
    MESSAGE(STATUS "  ADIOS2_FOUND: ${ADIOS2_FOUND}")
    MESSAGE(STATUS "  ADIOS2_INCLUDE_DIR: ${ADIOS2_MOD_DIR}")
    MESSAGE(STATUS "  ADIOS2_LIBRARIES: ${ADIOS2_LIBRARIES}")
    MESSAGE(STATUS "------------------------------------------------")
  ENDIF(ADIOS2_FOUND)

ENDIF(WITH_ADIOS2)

# YAC
IF (WITH_YAC)
  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "  Checking for YAC-related dependencies")

  MESSAGE(STATUS "  MPI_FOUND:              " "${MPI_FOUND}")

  IF(NOT MPI_FOUND)
  MESSAGE(FATAL_ERROR "Building with YAC requires MPI. Please configure with "
                      "-DWITH_MPI=ON and make sure MPI is found.")
  ENDIF()

  MESSAGE(STATUS "  NETCDF_FOUND:           " "${NETCDF_FOUND}")

  IF(NOT NETCDF_FOUND)
  MESSAGE(FATAL_ERROR "Building with YAC requires NetCDF. Please configure "
                      "with -DWITH_NETCDF=ON and make sure NetCDF is found.")
  ENDIF()

  MESSAGE(STATUS "  XIOS_HAS_MPI_HANDSHAKE: " "${XIOS_HAS_MPI_HANDSHAKE}")

  IF(WITH_XIOS)
    IF(NOT XIOS_HAS_MPI_HANDSHAKE)
      MESSAGE(FATAL_ERROR "Building WITH_YAC and WITH_XIOS requires "
                          "XIOS_HAS_MPI_HANDSHAKE. Please rebuild XIOS with "
                          "MPI handshake support.")
    ENDIF()
  ENDIF()

  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "  Looking for YAC ")

  # YAC >= 3.21.0 with CMake config and Fortran component support is required.
  # No compatibility range: bump this minimum freely as newer YAC releases
  # become the recommended baseline.
  FIND_PACKAGE(YAC 3.21 CONFIG QUIET COMPONENTS Fortran)
  IF(NOT YAC_FOUND)
    IF(YAC_NOT_FOUND_MESSAGE)
      # YAC's own config sets this when the base package/version matched
      # but the requested Fortran component did not.
      MESSAGE(FATAL_ERROR
        "YAC ${YAC_VERSION} was found, but is missing the Fortran component. "
        "Please rebuild YAC with Fortran enabled (for example -DYAC_ENABLE_FORTRAN=ON).")
    ELSE()
      MESSAGE(FATAL_ERROR
        "YAC >= 3.21.0, built with CMake and the Fortran component enabled, is required. "
        "Hint: install/build YAC so YACConfig.cmake is available.")
    ENDIF()
  ENDIF()

  GET_TARGET_PROPERTY(YAC_INCLUDE_DIR YAC::yac_mci INTERFACE_INCLUDE_DIRECTORIES)
  SET(YAC_LIBRARIES YAC::yac_mci)

  MESSAGE(STATUS "  YAC:           " "${YAC_FOUND}")
  MESSAGE(STATUS "  YAC_VER:       " "${YAC_VERSION}")
  MESSAGE(STATUS "  YAC_INC:       " "${YAC_INCLUDE_DIR}")
  MESSAGE(STATUS "  YAC_LIB :      " "${YAC_LIBRARIES}")

  IF(YAC_FOUND)
    SET(HAVE_YAC TRUE)
    MARK_AS_ADVANCED(HAVE_YAC)
    INCLUDE_DIRECTORIES(${YAC_INCLUDE_DIR})
    ADD_DEFINITIONS(-DHAVE_YAC)
  ENDIF()

  MESSAGE(STATUS "------------------------------------------------")
ENDIF(WITH_YAC)


MESSAGE(STATUS "------------------------------------------------")

# MPI and LAPACK
FIND_PACKAGE(BLAS REQUIRED)
FIND_PACKAGE(LAPACK REQUIRED)
# BLAS and LAPACK libraries may be needed for testing
SET(CMAKE_REQUIRED_LIBRARIES
  ${CMAKE_REQUIRED_LIBRARIES} ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES})

# Mumps: supports both parallel (MPI+ScaLAPACK) and sequential builds
IF(WITH_Mumps)
    FIND_PACKAGE(Mumps REQUIRED)
ENDIF()

IF(MPI_FOUND)
  # Hypre
  IF(WITH_Hypre)
    FIND_PACKAGE(Hypre REQUIRED OPTIONAL_COMPONENTS Euclid parcsr_ls ParaSails IJ_mv FEI core QUIET)
  ENDIF()

  # Permon
  IF(WITH_FETI4I)
    FIND_PACKAGE(FETI4I REQUIRED)
  ENDIF()

  IF(WITH_PERMON)
    IF(NOT PERMON_DIR)
      MESSAGE(FATAL_ERROR "WITH_PERMON=ON but PERMON_DIR is not set")
    ENDIF()

    SET(PERMON_INCLUDE_DIR "${PERMON_DIR}/include")
    SET(PERMON_LIB_DIR     "${PERMON_DIR}/${PETSC_ARCH}/lib")
    MESSAGE(STATUS "DEBUG PERMON_DIR=${PERMON_DIR} PETSC_ARCH=${PETSC_ARCH}")

    IF(EXISTS "${PERMON_LIB_DIR}/libpermon.so")
      SET(PERMON_LIBRARIES "${PERMON_LIB_DIR}/libpermon.so")
    ELSEIF(EXISTS "${PERMON_LIB_DIR}/libpermon.a")
      SET(PERMON_LIBRARIES "${PERMON_LIB_DIR}/libpermon.a")
    ELSE()
      MESSAGE(FATAL_ERROR "Could not find libpermon.so or libpermon.a at ${PERMON_LIB_DIR}")
    ENDIF()

    INCLUDE_DIRECTORIES(${PERMON_INCLUDE_DIR})
    SET(HAVE_PERMON TRUE CACHE BOOL "PERMON support enabled")
    ADD_DEFINITIONS(-DHAVE_PERMON)
  ENDIF()
ENDIF()

IF(Mumps_FOUND)
  SET(HAVE_MUMPS TRUE)
  MARK_AS_ADVANCED(HAVE_MUMPS)
  # LINK_DIRECTORIES(${MUMPS_LIBRARIES})

  # The distributed right-hand side -- ICNTL(20)=10 with RHS_loc, IRHS_loc,
  # Nloc_RHS and LRHS_loc -- appeared in MUMPS 5.3. Probe for the field itself
  # rather than compare version strings: the field is what the code needs, and
  # it has to be present in both the real and the complex struct.
  SET(_mumps_dist_rhs TRUE)
  FOREACH(_h dmumps_struc.h zmumps_struc.h)
    SET(_mumps_hit "")
    FOREACH(_d ${Mumps_INCLUDE_DIR})
      IF(EXISTS "${_d}/${_h}")
        FILE(STRINGS "${_d}/${_h}" _mumps_hit REGEX "IRHS_loc")
      ENDIF()
      IF(_mumps_hit)
        BREAK()
      ENDIF()
    ENDFOREACH()
    IF(NOT _mumps_hit)
      SET(_mumps_dist_rhs FALSE)
    ENDIF()
  ENDFOREACH()

  # MUMPS's own reductions cannot work on MinGW if MUMPS is built without
  # -DAVOID_MPI_IN_PLACE. The reason is that MPI_IN_PLACE of MS-MPI is unusable
  # with Fortran 77 and GFortran: mpif.h keeps the sentinel in COMMON /MPIPRIV1/
  # and imports the block with a !DEC$ directive, Intel syntax that GFortran
  # treats as a comment. GFortran does not support dllimport attributes on
  # COMMON blocks at all. So with GFortran, each application uses its own
  # zero-filled copy, the address matches nothing the C layer compares against,
  # and MPI reads that memory as a real send buffer.
  # MUMPS provides -DAVOID_MPI_IN_PLACE for exactly this case. MSYS2 uses it
  # since August 2026. For versions of MUMPS compiled without that definition on
  # MinGW, all 27 of its in-place reductions won't work correctly. ICNTL(20)=10
  # walks into them every time: analysis and factorization are unaffected
  # (INFO(1)=0), the solve then corrupts the heap or returns zeros. Established
  # in a Windows VM with a standalone MUMPS program containing no Elmer at all,
  # on MUMPS 5.9.0 and on the 5.7.3, and confirmed by rebuilding MUMPS from
  # source: without the macro the distributed right-hand side gives sum(x)=0 in
  # five runs out of five - with it, the answer is correct. Other platforms are
  # not affected because they share variables across shared library borders
  # differently.
  # Elmer's own reductions are not affected because they use the Fortran 90
  # module of MPI (which has a work-around to "DLLIMPORT" MPI_IN_PLACE in
  # MSYS2), or they take a copy path via ELMER_BROKEN_MPI_IN_PLACE if necessary.
  # There are four additional sites (in ?sol_distrhs.F) in MUPMPS where the
  # guard is missing altogether. (Those turn out to be latent: the value misread
  # there is zero, which that code reads as "no allocation failure". What runs
  # instead is the gathered assembly under the #else in DirectSolve.F90, the
  # route every MUMPS older than 5.3 takes.)
  # With versions of MUMPS 5.3 or later on MinGW that are built without
  # -DAVOID_MPI_IN_PLACE, set -DELMER_MUMPS_DIST_RHS=OFF when configuring Elmer
  # to avoid the problematic code paths.
  OPTION(ELMER_MUMPS_DIST_RHS
    "Hand MUMPS a distributed right-hand side (requires MUMPS 5.3 or newer)"
    ON)
  MARK_AS_ADVANCED(ELMER_MUMPS_DIST_RHS)

  IF(_mumps_dist_rhs AND ELMER_MUMPS_DIST_RHS)
    SET(HAVE_MUMPS_DIST_RHS TRUE)
    MARK_AS_ADVANCED(HAVE_MUMPS_DIST_RHS)
    MESSAGE(STATUS "Mumps has the distributed right-hand side")
  ELSEIF(_mumps_dist_rhs)
    MESSAGE(STATUS "Mumps has the distributed right-hand side but "
                   "ELMER_MUMPS_DIST_RHS is off; the right-hand side will be "
                   "gathered instead")
  ELSE()
    MESSAGE(STATUS "Mumps has no distributed right-hand side (needs 5.3 or "
                   "newer); the right-hand side will be gathered instead")
  ENDIF()
ENDIF()

IF(Hypre_FOUND)
  SET(HAVE_HYPRE TRUE)
  MARK_AS_ADVANCED(HAVE_HYPRE)
  INCLUDE_DIRECTORIES(${Hypre_INCLUDE_DIR})
  # LINK_DIRECTORIES(${Hypre_LIBRARIES})

  # Check if Hypre was built with --with-cuda flag
  SET(_hypre_using_cuda FALSE)
  FOREACH(_d ${Hypre_INCLUDE_DIR})
    IF(EXISTS "${_d}/HYPRE_config.h")
      FILE(STRINGS "${_d}/HYPRE_config.h" _hypre_cuda_hit REGEX "define HYPRE_USING_CUDA")
      IF(_hypre_cuda_hit)
        SET(_hypre_using_cuda TRUE)
      ENDIF()
    ENDIF()
  ENDFOREACH()

  IF(_hypre_using_cuda)
    FIND_PACKAGE(CUDAToolkit)
    IF(CUDAToolkit_FOUND)
      SET(HAVE_HYPRE_CUDA TRUE)
      MARK_AS_ADVANCED(HAVE_HYPRE_CUDA)
      # Hypre's own CUDA-enabled build needs these linked in directly
      SET(HYPRE_CUDA_LIBRARIES CUDA::cudart CUDA::cublas CUDA::cusparse CUDA::cusolver CUDA::curand)
      MARK_AS_ADVANCED(HYPRE_CUDA_LIBRARIES)
      MESSAGE(STATUS "Hypre was configured --with-cuda (HYPRE_USING_CUDA) and CMake found CUDA")
    ELSE()
      MESSAGE(WARNING "Hypre reports HYPRE_USING_CUDA but CMake could not "
                      "find CUDA. Some GPU features of Hypre may not work.")
    ENDIF()
  ENDIF()
ENDIF()

IF(FETI4I_FOUND)
  SET(HAVE_FETI4I TRUE)
  MARK_AS_ADVANCED(HAVE_FETI4I)
  ADD_DEFINITIONS(-DHAVE_FETI4I)
ENDIF()

IF (AMGX_FOUND)
  SET(HAVE_AMGX TRUE)
  MARK_AS_ADVANCED(HAVE_AMGX)
  INCLUDE_DIRECTORIES(${AMGX_INCLUDE_DIR})
  LINK_DIRECTORIES(${CUDA_LIBDIR})
ENDIF()

IF (CHOLMOD_FOUND AND SPQR_FOUND)
  SET(HAVE_CHOLMOD TRUE)
  MARK_AS_ADVANCED(HAVE_CHOLMOD)
ENDIF()

IF (CUDSS_FOUND)
  SET(HAVE_CUDSS TRUE)
  MARK_AS_ADVANCED(HAVE_CUDSS)
ENDIF()

# Check if Fortran compiler supports procedure pointer
INCLUDE(testProcedurePointer)
IF(NOT CMAKE_Fortran_COMPILER_SUPPORTS_PROCEDUREPOINTER)
  MESSAGE(FATAL_ERROR "Fortran compiler does not seem to support the PROCEDURE statement.")
ENDIF()

# Check if Fortran compiler supports contiguous keyword
INCLUDE(testContiguous)
IF(USE_CONTIGUOUS AND CMAKE_Fortran_COMPILER_SUPPORTS_CONTIGUOUS)
  ADD_DEFINITIONS(-DCONTIG=,CONTIGUOUS)
ELSE()
  ADD_DEFINITIONS(-DCONTIG=)
ENDIF()

# Check if this is mingw toolchain.
IF(MINGW)
  ADD_DEFINITIONS(-DMINGW32)
ENDIF()

IF(WIN32)
  ADD_DEFINITIONS(-DWIN32)
ENDIF()

# Check if Fortran compiler supports execute_command_line
INCLUDE(testExecutecommand)
IF(CMAKE_Fortran_COMPILER_SUPPORTS_EXECUTECOMMANDLINE)
  ADD_DEFINITIONS(-DHAVE_EXECUTECOMMANDLINE)
ENDIF()

ADD_DEFINITIONS(-DUSE_ISO_C_BINDINGS)
SET(FC_STDCALLBULL " ")
SET(ELMER_LINKTYP 1)
#SET(FC_FUNC FC_GLOBAL)
#SET(FC_FUNC_ FC_GLOBAL_)

# Add support for arpack
ADD_DEFINITIONS(-DUSE_ARPACK)

#INCLUDE(FortranCInterface)
#FortranCInterface_HEADER(FCMangle.h MACRO_NAMESPACE "FC_")
#FortranCInterface_VERIFY(CXX)

# Set up rpaths to point ELMER_INSTALL_LIB_DIR
IF(${CMAKE_SYSTEM_NAME} MATCHES "Linux")
  SET(ELMERSOLVER_RPATH_STRING "\$ORIGIN/../${ELMER_INSTALL_LIB_DIR}")
  SET(ELMERLIB_RPATH_STRING "\$ORIGIN/")
ELSEIF(APPLE)
  SET(ELMERSOLVER_RPATH_STRING "@loader_path/../${ELMER_INSTALL_LIB_DIR}")
  SET(ELMERLIB_RPATH_STRING "@loader_path/")
ENDIF()

# Uncomment these to use rpath with linked libraries
# SET(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
# SET(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
# Remove system directories (from the CMake guide)
# LIST(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES "${CMAKE_INSTALL_PREFIX}/lib" isSystemDir)
# IF("${isSystemDir}" STREQUAL "-1")
#    SET(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
# ENDIF("${isSystemDir}" STREQUAL "-1")

IF (RELOCATE_PREFIX)
  # Helper functions for relocating the installation prefix on runtime
  IF(WIN32)
    MESSAGE(STATUS "Using runtime relocation")
    ADD_SUBDIRECTORY(contrib/pathtools)
  ELSE()
    MESSAGE(STATUS "Support for runtime relocation is currently Windows-only.")
  ENDIF()
ENDIF()

ADD_SUBDIRECTORY(matc)


IF (WITH_UMFPACK)
  IF (EXTERNAL_UMFPACK)
    MESSAGE(STATUS "Using external UMFPACK instead of built-in")
    FIND_PACKAGE(UMFPACK REQUIRED)

    # Check for size of "SuiteSparse_long"
    INCLUDE(CheckTypeSize)
    SET(old_CMAKE_REQUIRED_INCLUDES ${CMAKE_REQUIRED_INCLUDES})
    SET(old_CMAKE_EXTRA_INCLUDE_FILES ${CMAKE_EXTRA_INCLUDE_FILES})
    LIST(APPEND CMAKE_REQUIRED_INCLUDES "${UMFPACK_INCLUDE_DIR}")
    LIST(APPEND CMAKE_EXTRA_INCLUDE_FILES "umfpack.h")
    CHECK_TYPE_SIZE("SuiteSparse_long" SIZEOF_SUITESPARSE_LONG LANGUAGE C)
    SET(CMAKE_REQUIRED_INCLUDES ${old_CMAKE_REQUIRED_INCLUDES})
    SET(CMAKE_EXTRA_INCLUDE_FILES ${old_CMAKE_EXTRA_INCLUDE_FILES})
    IF (HAVE_SIZEOF_SUITESPARSE_LONG)
      IF (SIZEOF_SUITESPARSE_LONG EQUAL 4)
        SET(UMFPACK_LONG_FORTRAN_TYPE "C_INT32_T")
      ELSE()
        SET(UMFPACK_LONG_FORTRAN_TYPE "C_INT64_T")
      ENDIF()
    ENDIF()
  ELSE()
    MESSAGE(STATUS "Using built-in UMFPACK")
    ADD_SUBDIRECTORY(umfpack)
  ENDIF()
  SET(HAVE_UMFPACK TRUE)
  MARK_AS_ADVANCED(HAVE_UMFPACK)
ELSE()
  MESSAGE(STATUS "Building without UMFPACK")
ENDIF()
IF(NOT DEFINED UMFPACK_LONG_FORTRAN_TYPE)
  # Old versions of UMFPACK before "SuiteSparse_long" was defined used "long"
  SET(UMFPACK_LONG_FORTRAN_TYPE "C_LONG")
ENDIF()


# Find external arpack and parpack
IF(EXTERNAL_ARPACK)
  MESSAGE(STATUS "Using external arpack library instead of built-in")
  FIND_PACKAGE(ARPACK REQUIRED)
  SET(CMAKE_REQUIRED_LIBRARIES
    ${CMAKE_REQUIRED_LIBRARIES} ${ARPACK_LIBRARIES})
ENDIF()

IF(MPI_FOUND AND EXTERNAL_PARPACK)
  MESSAGE(STATUS "Using external parpack library instead of built-in")
  FIND_PACKAGE(PARPACK REQUIRED)
  SET(CMAKE_REQUIRED_LIBRARIES
    ${CMAKE_REQUIRED_LIBRARIES} ${PARPACK_LIBRARIES})
ENDIF()

ADD_SUBDIRECTORY(fhutiter)
ADD_SUBDIRECTORY(meshgen2d)
ADD_SUBDIRECTORY(fem)
ADD_SUBDIRECTORY(mathlibs)
ADD_SUBDIRECTORY(elmergrid)
ADD_SUBDIRECTORY(license_texts)

IF(WITH_ElmerIce)
  IF(NOT WITH_MPI)
    MESSAGE(FATAL_ERROR "Building ElmerIce requires MPI.")
  ENDIF()
  MESSAGE(STATUS "Adding optional package ElmerIce")
  ADD_SUBDIRECTORY(elmerice)
ENDIF(WITH_ElmerIce)


IF(WITH_ELMERGUI)
    MESSAGE(STATUS "  Building ElmerGUI")
    MESSAGE(STATUS "------------------------------------------------")
    ADD_SUBDIRECTORY(ElmerGUI)
ENDIF(WITH_ELMERGUI)

IF(WITH_ELMERGUITESTER)
  ADD_SUBDIRECTORY(ElmerGUItester)
ENDIF(WITH_ELMERGUITESTER)

IF(WITH_ELMERGUILOGGER)
  ADD_SUBDIRECTORY(ElmerGUIlogger)
ENDIF(WITH_ELMERGUILOGGER)

#INCLUDE(FeatureSummary)
#FEATURE_SUMMARY(WHAT ENABLED_FEATURES
#  INCLUDE_QUIET_PACKAGES
#  DESCRIPTION "Enabled Features:"
#  VAR enabledFeaturesText)
#MESSAGE(STATUS "${enabledFeaturesText}")

#
IF(CMAKE_BUILD_TYPE)
  STRING(TOUPPER ${CMAKE_BUILD_TYPE} CMAKE_BUILD_TYPE_UPCASE)
  MARK_AS_ADVANCED(CMAKE_BUILD_TYPE_UPCASE)
ENDIF(CMAKE_BUILD_TYPE)

MESSAGE(STATUS "------------------------------------------------")
MESSAGE(STATUS "  BLAS library:   " "${BLAS_LIBRARIES}")
MESSAGE(STATUS "  LAPACK library: " "${LAPACK_LIBRARIES}")
MESSAGE(STATUS "------------------------------------------------")
IF(WITH_UMFPACK)
  IF(UMFPACK_FOUND)
    MESSAGE(STATUS " UMFPACK library: " "${UMFPACK_LIBRARIES}")
    MESSAGE(STATUS " UMFPACK headers: " "${UMFPACK_INCLUDE_DIR}")
    MESSAGE(STATUS "------------------------------------------------")
  ELSE()
    MESSAGE(STATUS " UMFPACK library: Using internal Elmer library")
  ENDIF()
ELSE()
  MESSAGE(STATUS " UMFPACK library: Building without UMFPACK")
ENDIF()
IF(CHOLMOD_FOUND AND SPQR_FOUND)
  MESSAGE(STATUS " CHOLMOD library: " "${CHOLMOD_LIBRARIES}")
  MESSAGE(STATUS " CHOLMOD headers: " "${CHOLMOD_INCLUDE_DIR}")
  MESSAGE(STATUS " SPQR library:    " "${SPQR_LIBRARIES}")
  MESSAGE(STATUS " SPQR headers:    " "${SPQR_INCLUDE_DIR}")
  MESSAGE(STATUS "------------------------------------------------")
  MARK_AS_ADVANCED(HAVE_CHOLMOD)
ENDIF()
IF(CUDSS_FOUND)
  MESSAGE(STATUS " cuDSS library:   " "${CUDSS_LIBRARIES}")
  MESSAGE(STATUS " cuDSS headers:   " "${CUDSS_INCLUDE_DIR}")
  MESSAGE(STATUS "------------------------------------------------")
  MARK_AS_ADVANCED(HAVE_CUDSS)
ENDIF()
IF(ARPACK_FOUND)
  MESSAGE(STATUS " ARPACK library:  " "${ARPACK_LIBRARIES}")
  MESSAGE(STATUS " ARPACK headers:  " "${ARPACK_INCLUDE_DIR}")
ELSE()
  MESSAGE(STATUS " ARPACK library: Using internal Elmer library")
ENDIF()
IF(PARPACK_FOUND)
  MESSAGE(STATUS " PARPACK library: " "${PARPACK_LIBRARIES}")
  MESSAGE(STATUS " PARPACK headers: " "${PARPACK_INCLUDE_DIR}")
  MESSAGE(STATUS "------------------------------------------------")
ELSE()
  MESSAGE(STATUS " PARPACK library: Using internal Elmer library")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF()
IF(WITH_Zoltan AND NOT USE_SYSTEM_ZOLTAN)
  MESSAGE(STATUS " Zoltan: building bundled code")
  MESSAGE(STATUS "------------------------------------------------")
ELSEIF(WITH_Zoltan AND HAVE_ZOLTAN)
  MESSAGE(STATUS " Zoltan library: " "${ZOLTAN_LIBRARY}")
  MESSAGE(STATUS " Zoltan headers: " "${ZOLTAN_INCLUDE_DIR}")
  MESSAGE(STATUS "------------------------------------------------")
ELSEIF(WITH_Zoltan AND NOT Zoltan_FOUND)
  MESSAGE(STATUS " Zoltan system library not found")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF()
MESSAGE(STATUS "  Fortran compiler:        " "${CMAKE_Fortran_COMPILER}")
MESSAGE(STATUS "  Fortran flags:           " "${CMAKE_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE_UPCASE}}")
MESSAGE(STATUS "------------------------------------------------")
MESSAGE(STATUS "  C compiler:              " "${CMAKE_C_COMPILER}")
MESSAGE(STATUS "  C flags:                 " "${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_${CMAKE_BUILD_TYPE_UPCASE}}")
MESSAGE(STATUS "------------------------------------------------")
MESSAGE(STATUS "  CXX compiler:            " "${CMAKE_CXX_COMPILER}")
MESSAGE(STATUS "  CXX flags:               " "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${CMAKE_BUILD_TYPE_UPCASE}}")
MESSAGE(STATUS "------------------------------------------------")
IF(WITH_MPI)
  MESSAGE(STATUS "  MPI Fortran:             " "${MPI_Fortran_FOUND}")
  MESSAGE(STATUS "  MPI Fortran compiler:    " "${MPI_Fortran_COMPILER}")
  MESSAGE(STATUS "  MPI Fortran flags:       " "${MPI_Fortran_COMPILE_FLAGS}")
  MESSAGE(STATUS "  MPI Fortran include dir: " "${MPI_Fortran_INCLUDE_PATH}")
  MESSAGE(STATUS "  MPI Fortran libraries:   " "${MPI_Fortran_LIBRARIES}")
  MESSAGE(STATUS "  MPI Fortran link flags:  " "${MPI_Fortran_LINK_FLAGS}")
  MESSAGE(STATUS "------------------------------------------------")
  MESSAGE(STATUS "  MPI C:             " "${MPI_C_FOUND}")
  MESSAGE(STATUS "  MPI C compiler:    " "${MPI_C_COMPILER}")
  MESSAGE(STATUS "  MPI C flags:       " "${MPI_C_COMPILE_FLAGS}")
  MESSAGE(STATUS "  MPI C include dir: " "${MPI_C_INCLUDE_PATH}")
  MESSAGE(STATUS "  MPI C libraries:   " "${MPI_C_LIBRARIES}")
  MESSAGE(STATUS "  MPI C flags:       " "${MPI_C_LINK_FLAGS}")
  MESSAGE(STATUS "------------------------------------------------")
  IF(WITH_Hypre)
    MESSAGE(STATUS "  Hypre:             " "${Hypre_FOUND}")
    MESSAGE(STATUS "  Hypre include:     " "${Hypre_INCLUDE_DIR}")
    MESSAGE(STATUS "  Hypre libraries:   " "${Hypre_LIBRARIES}")
    MESSAGE(STATUS "------------------------------------------------")
  ENDIF(WITH_Hypre)
ENDIF(WITH_MPI)

IF(WITH_Mumps)
  MESSAGE(STATUS "  Mumps:             " "${Mumps_FOUND}")
  MESSAGE(STATUS "  Mumps include:     " "${Mumps_INCLUDE_DIR}")
  MESSAGE(STATUS "  Mumps libraries:   " "${Mumps_LIBRARIES}")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(WITH_Mumps)

IF(WITH_Trilinos)
  MESSAGE(STATUS "  Trilinos:           " "${Trilinos_FOUND}")
  MESSAGE(STATUS "  Trilinos_DIR:       " "${Trilinos_DIR}")
  MESSAGE(STATUS "  Trilinos_LIBRARIES: " "${Trilinos_LIBRARIES}")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(WITH_Trilinos)

IF(WITH_CONTRIB)
  MESSAGE(STATUS "  Building contributed solvers")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(WITH_CONTRIB)

IF(WITH_ELMERGUITESTER)
  MESSAGE(STATUS "  Building ElmerGUI tester")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(WITH_ELMERGUITESTER)

IF(WITH_ELMERGUILOGGER)
  MESSAGE(STATUS "  Building ElmerGUI logger")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(WITH_ELMERGUILOGGER)

IF(HAVE_LUA)
  MESSAGE(STATUS "  Building Lua")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(HAVE_LUA)

IF(HAVE_EXTOPTIM)
  MESSAGE(STATUS "  Building with external optimization routines")
  MESSAGE(STATUS "------------------------------------------------")
ENDIF(HAVE_EXTOPTIM)

IF(NOT HAVE_UMFPACK AND NOT HAVE_MUMPS)
  MESSAGE(WARNING "Elmer is configured without backend for direct solvers (UMFPACK or MUMPS).\n"
                  "Are you sure this is intended?")
ENDIF()


# Packaging
if(NOT BYPASS_CPACK)
  INCLUDE(${CMAKE_CURRENT_SOURCE_DIR}/cpack/ElmerCPack.cmake)
endif(NOT BYPASS_CPACK)
