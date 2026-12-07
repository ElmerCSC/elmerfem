include(test_macros)

# Partition the serial mesh in place, a no-op for a single task.
IF(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 mesh_tet -partdual -metis ${MPIEXEC_NTASKS} 3 -nooverwrite)
ENDIF()

RUN_ELMER_TEST()
