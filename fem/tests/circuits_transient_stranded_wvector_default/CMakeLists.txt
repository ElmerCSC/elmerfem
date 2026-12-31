INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)

# The mesh and the circuit are those of circuits_transient_stranded_wvector
SET(SRC "${CMAKE_CURRENT_SOURCE_DIR}/../circuits_transient_stranded_wvector")
file(COPY ELMERSOLVER_STARTINFO "${SRC}/sif/6480-circuits.definitions" "${SRC}/sif/S1Harmonic.dat" "${SRC}/6480" DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(circuits_transient_stranded_wvector_default LABELS 3D transient circuits mgdyn whitney)
