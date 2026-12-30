include(test_macros)
# The partitions are divided by planes, so that they cut the magnets
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 magnets.grd -partition ${MPIEXEC_NTASKS} 1 1 -nooverwrite)
RUN_ELMER_TEST()
