INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( norm.sif norm.sif COPYONLY)

ADD_ELMERTEST_MODULE(ConsistentNormNoMatrix MatrixFreeField MatrixFreeField.F90)

file(COPY square.grd MatrixFreeField.F90 ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(ConsistentNormNoMatrix NPROCS 1 2 4 LABELS quick parallel)
