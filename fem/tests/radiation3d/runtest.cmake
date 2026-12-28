include(test_macros)
EXECUTE_VIEWFACTORS()
execute_process(COMMAND ${ELMERGRID_BIN} 2 2 radiation -metis ${MPIEXEC_NTASKS} 3 -partdual)
RUN_ELMER_TEST()
