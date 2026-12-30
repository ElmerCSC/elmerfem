INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)
ADD_ELMERTEST_MODULE(MortarProjectorSplit MortarProjectorCheck ../MortarProjector3D/MortarProjectorCheck.F90)

file(COPY ELMERSOLVER_STARTINFO mesh DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(MortarProjectorSplit NPROCS 1 2 LABELS quick mortar)
