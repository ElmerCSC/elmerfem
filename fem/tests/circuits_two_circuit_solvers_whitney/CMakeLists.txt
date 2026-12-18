INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(sif/case.sif sif/case.sif COPYONLY)

file(COPY ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")
file(COPY sif/circuits-a.definitions sif/circuits-b.definitions DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/sif")
file(COPY bars/mesh.boundary bars/mesh.header bars/mesh.nodes bars/mesh.elements DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/bars")

ADD_ELMER_TEST(circuits_two_circuit_solvers_whitney LABELS quick circuits harmonic 3D mgdyn whitney)
