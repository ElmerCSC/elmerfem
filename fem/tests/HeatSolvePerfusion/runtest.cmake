INCLUDE(test_macros)

EXECUTE_PROCESS(COMMAND "${ELMERGRID_BIN}" 1 2 bar
                RESULT_VARIABLE mesh_result)
IF(NOT mesh_result EQUAL 0)
  MESSAGE(FATAL_ERROR "ElmerGrid failed: ${mesh_result}")
ENDIF()

FOREACH(assembly scalar vector)
  FILE(WRITE ELMERSOLVER_STARTINFO "${assembly}.sif\n1\n")
  RUN_ELMER_TEST()
ENDFOREACH()
