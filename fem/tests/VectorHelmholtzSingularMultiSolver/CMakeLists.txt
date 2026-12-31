INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( case.sif case.sif COPYONLY)
CONFIGURE_FILE( features1.txt features1.txt COPYONLY)
CONFIGURE_FILE( features2.txt features2.txt COPYONLY)

file(COPY ELMERSOLVER_STARTINFO tinycube.msh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(VectorHelmholtzSingularMultiSolver LABELS complex_emwave emwave singular)
