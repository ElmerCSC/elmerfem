INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( case.sif case.sif COPYONLY)
ADD_ELMERTEST_MODULE(KeywordCompare2OwnerOnly KeywordCompareRealOwnerOnly KeywordCompareRealOwnerOnly.F90)
ADD_ELMERTEST_MODULE(KeywordCompare2OwnerOnly RealFunctionTests RealFunctionTests.F90)

file(COPY ELMERSOLVER_STARTINFO KeywordCompareRealOwnerOnly.F90 RealFunctionTests.F90 square.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(KeywordCompare2OwnerOnly LABELS matc)
