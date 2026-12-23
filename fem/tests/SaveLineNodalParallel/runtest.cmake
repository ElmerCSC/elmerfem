include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 sq.grd)
if(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 1 2 sq.grd -partition ${MPIEXEC_NTASKS} 1 1)
endif()

RUN_ELMER_TEST()
