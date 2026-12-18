# Parallel-only test: the checker solver uses MPI directly.
IF(WITH_MPI)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE( facecheck.sif facecheck.sif COPYONLY)
  ADD_ELMERTEST_MODULE(ParallelFaceNumbering FaceNumberingCheck FaceNumberingCheck.F90)

  file(COPY ELMERSOLVER_STARTINFO cube DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(ParallelFaceNumbering NPROCS 3 4 8 LABELS quick)
ENDIF()
