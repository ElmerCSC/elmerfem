IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE( case.sif case.sif COPYONLY)
  file(COPY ELMERSOLVER_STARTINFO strip HB DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  # block Jacobi needs more GCR iterations in parallel, but ends at the same solution
  ADD_ELMER_TEST(mgdyn2D_harmonic_bh_newton_bjacobi NPROCS 2 LABELS mgdyn harmonic quick)
ENDIF()
