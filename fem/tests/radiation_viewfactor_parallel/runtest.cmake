include(test_macros)

# The view factors must not depend on the number of MPI ranks computing them:
# each element pair is integrated once, by one rank, always in the same order
# and with the rays seeded by the pair.  So require bit identical files from a
# one rank run and an MPIEXEC_NTASKS rank run.
#
# No solver runs, so there is no reference norm; the check is made here.

MACRO(RUN_VF NTASKS)
  FILE(REMOVE box_in_box/ViewFactors.dat)
  execute_process(COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${NTASKS} ${MPIEXEC_PREFLAGS}
      ${VIEWFACTORS_BIN} ${MPIEXEC_POSTFLAGS} case.sif
    OUTPUT_FILE vf_${NTASKS}.log ERROR_FILE vf-err_${NTASKS}.log
    RESULT_VARIABLE _rc)
  IF(NOT _rc EQUAL 0)
    FILE(READ vf_${NTASKS}.log _out)
    FILE(READ vf-err_${NTASKS}.log _err)
    MESSAGE(FATAL_ERROR "ViewFactors with ${NTASKS} ranks failed with '${_rc}'\n${_out}\n${_err}")
  ENDIF()
  configure_file(box_in_box/ViewFactors.dat vf_${NTASKS}.dat COPYONLY)
ENDMACRO()

SET(ENV{OMP_NUM_THREADS} 1)

execute_process(COMMAND ${ELMERGRID_BIN} 1 2 box_in_box.grd OUTPUT_QUIET)

RUN_VF(1)
RUN_VF(${MPIEXEC_NTASKS})

# Make sure that the work really was shared between the ranks
FILE(READ vf_${MPIEXEC_NTASKS}.log _log)
IF(NOT _log MATCHES "MPI: ${MPIEXEC_NTASKS} ranks")
  MESSAGE(FATAL_ERROR "the parallel run did not use ${MPIEXEC_NTASKS} ranks")
ENDIF()

execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files vf_1.dat vf_${MPIEXEC_NTASKS}.dat
  RESULT_VARIABLE _differs)
IF(NOT _differs EQUAL 0)
  MESSAGE(FATAL_ERROR "the view factors depend on the number of MPI ranks")
ENDIF()
