INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( radiation.sif radiation.sif COPYONLY)

file(COPY radiation.grd ELMERSOLVER_STARTINFO  DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(radiation_full_matrix_radiosity NPROCS 1 2 LABELS quick radiation)
