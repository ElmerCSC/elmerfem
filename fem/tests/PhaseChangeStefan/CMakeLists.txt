IF(HAVE_MUMPS)
  INCLUDE(test_macros)
  INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

  CONFIGURE_FILE( stefan.sif stefan.sif COPYONLY)

  ADD_ELMERTEST_MODULE(PhaseChangeStefan StefanNeumann StefanNeumann.F90)

  file(COPY ELMERSOLVER_STARTINFO stefan.grd StefanNeumann.F90 DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

  ADD_ELMER_TEST(PhaseChangeStefan NPROCS 1 3 LABELS quick transient parallel)
ENDIF()
