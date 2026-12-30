INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( case.sif case.sif COPYONLY)
CONFIGURE_FILE( singular_features.txt singular_features.txt COPYONLY)

file(COPY ELMERSOLVER_STARTINFO tinycube.msh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(VectorHelmholtzSingularMixedVertexEdge LABELS complex_eigen eigen singular)
