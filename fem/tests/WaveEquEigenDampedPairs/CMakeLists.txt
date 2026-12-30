IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE(case.sif case.sif COPYONLY)
  ADD_ELMERTEST_MODULE(WaveEquEigenDampedPairs EigenResidual EigenResidual.F90)

  file(COPY square.grd ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(WaveEquEigenDampedPairs NPROCS 1 2 LABELS quick eigen eigen_parallel)
ENDIF()
