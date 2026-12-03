include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square -autoclean)
RUN_ELMER_TEST()
