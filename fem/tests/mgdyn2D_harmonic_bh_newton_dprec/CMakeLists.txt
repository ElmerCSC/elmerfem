IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE( case.sif case.sif COPYONLY)
  file(COPY ELMERSOLVER_STARTINFO strip HB DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  # also on two partitions: the factorization is distributed, and the GCR iterations are as in serial
  ADD_ELMER_TEST(mgdyn2D_harmonic_bh_newton_dprec NPROCS 1 2 LABELS mgdyn harmonic quick)
ENDIF()
