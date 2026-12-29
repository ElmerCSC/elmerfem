include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 14 2 wedge.msh -autoclean -partdual -metiskway ${MPIEXEC_NTASKS})

RUN_ELMER_TEST()
