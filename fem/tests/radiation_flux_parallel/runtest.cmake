include(test_macros)

FILE(REMOVE_RECURSE two_cavities)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 two_cavities.grd)
IF(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 two_cavities -metis ${MPIEXEC_NTASKS} 3)
ENDIF()
RUN_ELMER_TEST()
