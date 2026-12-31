include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 square)
IF(MPIEXEC_NTASKS GREATER 1)
  # The partitions are divided along the edge of the body that has the field
  math(EXPR NX "${MPIEXEC_NTASKS}/2")
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 square -partition 2 ${NX} 1
    -partorder 0 1 0 -partnobcoptim)
ENDIF()

RUN_ELMER_TEST()
