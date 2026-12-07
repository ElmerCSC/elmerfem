include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 cube.grd -metiskway ${MPIEXEC_NTASKS} -halo -nooverwrite)

RUN_ELMER_TEST()
