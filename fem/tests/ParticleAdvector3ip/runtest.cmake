include(test_macros)

if(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 mesh -partdual -metis ${MPIEXEC_NTASKS} 3)
endif()
RUN_ELMER_TEST()
