include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 14 2 cube.msh -partdual -metiskway ${MPIEXEC_NTASKS} -haloedge -nooverwrite)
RUN_ELMER_TEST()
