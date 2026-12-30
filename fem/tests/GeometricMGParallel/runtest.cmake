include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 angle)
execute_process(COMMAND ${ELMERGRID_BIN} 2 2 angle -partdual -metiskway ${MPIEXEC_NTASKS} -nooverwrite)
RUN_ELMER_TEST()
