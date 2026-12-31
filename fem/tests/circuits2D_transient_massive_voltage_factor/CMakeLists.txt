INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)

# The mesh and the circuit are those of circuits2D_transient_massive_electrodynamics
SET(SRC "${CMAKE_CURRENT_SOURCE_DIR}/../circuits2D_transient_massive_electrodynamics")
file(COPY ELMERSOLVER_STARTINFO "${SRC}/circuit.definitions" "${SRC}/slab" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(circuits2D_transient_massive_voltage_factor LABELS quick 2D circuits transient mgdyn)
