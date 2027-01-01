INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)

# The mesh and the circuit are those of circuits2D_transient_bdf2
SET(SRC "${CMAKE_CURRENT_SOURCE_DIR}/../circuits2D_transient_bdf2")
file(COPY ELMERSOLVER_STARTINFO "${SRC}/sif/bdf2-circuit.definitions" "${SRC}/1381" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(circuits2D_transient_adaptive_reject LABELS 2D circuits transient mgdyn)
