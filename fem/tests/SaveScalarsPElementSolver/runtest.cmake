include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 14 2 tet.msh -autoclean)
# Cut the mesh across the line of SaveLine, so that it always crosses the partition interface
if(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 14 2 tet.msh -autoclean -partition 1 1 ${MPIEXEC_NTASKS})
endif()

RUN_ELMER_TEST()
