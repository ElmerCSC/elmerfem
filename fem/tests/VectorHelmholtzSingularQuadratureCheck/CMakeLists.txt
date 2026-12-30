INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( case.sif case.sif COPYONLY)
ADD_ELMERTEST_MODULE(VectorHelmholtzSingularQuadratureCheck SingularQuadratureCheck SingularQuadratureCheck.F90)

file(COPY ELMERSOLVER_STARTINFO tinycube.msh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(VectorHelmholtzSingularQuadratureCheck LABELS quick singular)
