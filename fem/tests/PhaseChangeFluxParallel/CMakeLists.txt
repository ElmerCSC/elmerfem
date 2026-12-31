IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE( PhaseChangeFluxParallel.sif PhaseChangeFluxParallel.sif COPYONLY)

  file(COPY ELMERSOLVER_STARTINFO  PhaseChange.grd DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(PhaseChangeFluxParallel NPROCS 1 2 4 LABELS quick transient parallel)
ENDIF()
