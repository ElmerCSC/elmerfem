include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 rect.grd)
if(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 1 2 rect.grd -partdual -metiskway ${MPIEXEC_NTASKS})
endif()

RUN_ELMER_TEST()
