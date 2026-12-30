INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( case.sif case.sif COPYONLY)
CONFIGURE_FILE( singular_features.txt singular_features.txt COPYONLY)

file(COPY ELMERSOLVER_STARTINFO tinycube.msh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(VectorHelmholtzSingularOrder2Parallel NPROCS 1 2 LABELS complex_eigen eigen singular)
SET_TESTS_PROPERTIES(VectorHelmholtzSingularOrder2Parallel PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
IF(WITH_MPI)
  SET_TESTS_PROPERTIES(VectorHelmholtzSingularOrder2Parallel_np2 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
ENDIF()
