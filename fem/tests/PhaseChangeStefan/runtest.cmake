include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 stefan)
IF(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 stefan -partition ${MPIEXEC_NTASKS} 1 1
    -partorder 0 1 0 -partnobcoptim -halo)
ENDIF()

RUN_ELMER_TEST()
