include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square-quad.grd)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square-quad.grd -partition 2 2 1)
RUN_ELMER_TEST()
