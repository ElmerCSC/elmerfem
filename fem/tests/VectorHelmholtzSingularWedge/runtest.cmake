include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 14 2 wedge.msh -nooverwrite)
if(MPIEXEC_NTASKS GREATER 1)
  # Split the three tetrahedra across the reentrant edge.
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 wedge -partition 1 2 1)
endif()
RUN_ELMER_TEST()
