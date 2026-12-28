include(test_macros)
# The boundaries with conforming BCs must be in the same partition
if(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 quarter -metiskway ${MPIEXEC_NTASKS} -connect 3 4 -partdual)
endif()
RUN_ELMER_TEST()
