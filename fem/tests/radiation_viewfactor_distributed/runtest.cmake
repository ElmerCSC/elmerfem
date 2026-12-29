include(test_macros)

# No view factors are computed beforehand: ElmerSolver must do it, with all its
# tasks that have radiation surfaces. With 4 tasks the first and last have none.
FILE(REMOVE_RECURSE cavity)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 cavity.grd)
IF(${MPIEXEC_NTASKS} GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 cavity -partition ${MPIEXEC_NTASKS} 1 1 0)
ENDIF()
RUN_ELMER_TEST()

FILE(GLOB FACTORS cavity/*Factors*)
IF(FACTORS)
  MESSAGE(FATAL_ERROR "View factors were saved even if not requested: ${FACTORS}")
ENDIF()
