include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 14 2 hex.msh -autoclean -partdual -metiskway ${MPIEXEC_NTASKS})

# Reverse the order of the nodes in each partition. The local node order is then
# no longer that of the global numbers, as it is by default in ElmerGrid.
IF(MPIEXEC_NTASKS GREATER 1)
  FILE(GLOB nodefiles "hex/partitioning.${MPIEXEC_NTASKS}/part.*.nodes")
  FOREACH(f ${nodefiles})
    FILE(STRINGS ${f} lines)
    LIST(REVERSE lines)
    STRING(REPLACE ";" "\n" lines "${lines}")
    FILE(WRITE ${f} "${lines}\n")
  ENDFOREACH()
ENDIF()

RUN_ELMER_TEST()
