INCLUDE(test_macros)
FILE(COPY ELMERSOLVER_STARTINFO case.sif wedge.msh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}")
ADD_ELMER_TEST(VectorHelmholtzSingularWedge NPROCS 1 2 LABELS complex_eigen eigen singular)
