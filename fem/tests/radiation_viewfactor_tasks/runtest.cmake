include(test_macros)

FILE(REMOVE_RECURSE cavity)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 cavity.grd)
IF(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 cavity -partition 2 2 1 0)
ENDIF()
RUN_ELMER_TEST()

# The result does not tell whether the numbers requested were used
IF(${MPIEXEC_NTASKS} GREATER 1)
  FILE(READ test-stdout_${MPIEXEC_NTASKS}.log LOG)
  IF(NOT LOG MATCHES "Computing view factors with 2 tasks and 2 threads" OR NOT LOG MATCHES "MPI: 2 ranks")
    MESSAGE(FATAL_ERROR "View factors were not computed with the requested number of tasks")
  ENDIF()
ENDIF()
