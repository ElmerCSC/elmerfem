include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square.grd)

IF(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 square -metis ${MPIEXEC_NTASKS} -removeunused)
ENDIF()

RUN_ELMER_TEST()
