include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 PhaseChange)
IF(MPIEXEC_NTASKS GREATER 1)
  # The partitions are divided along the interface
  math(EXPR NX "${MPIEXEC_NTASKS}/2")
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 PhaseChange -partition 2 ${NX} 1
    -partorder 0 1 0 -partnobcoptim -halo)
ENDIF()

RUN_ELMER_TEST()
