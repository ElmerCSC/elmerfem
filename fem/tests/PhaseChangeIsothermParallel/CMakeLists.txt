IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE( PhaseChangeIsothermParallel.sif PhaseChangeIsothermParallel.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO  PhaseChange.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(PhaseChangeIsothermParallel NPROCS 1 2 4 LABELS quick 3D parallel)
ENDIF()
