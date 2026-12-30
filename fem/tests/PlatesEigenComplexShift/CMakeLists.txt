INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)
ADD_ELMERTEST_MODULE(PlatesEigenComplexShift EigenResidual EigenResidual.F90)

file(COPY plates.grd ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(PlatesEigenComplexShift NPROCS 1 2 LABELS quick plate complex_eigen eigen eigen_parallel)
