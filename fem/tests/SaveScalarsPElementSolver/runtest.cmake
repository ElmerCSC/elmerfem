include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 14 2 tet.msh -autoclean)
if(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 14 2 tet.msh -autoclean -partdual -metiskway ${MPIEXEC_NTASKS})
endif()

RUN_ELMER_TEST()
