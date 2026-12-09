include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 Step_ke -partdual -metiskway ${MPIEXEC_NTASKS} -haloedge -nooverwrite)
RUN_ELMER_TEST()
