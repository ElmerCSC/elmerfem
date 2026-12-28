INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(magnets.sif magnets.sif COPYONLY)

file(COPY magnets.grd ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(mgdyn_nodalforce_parallel NPROCS 1 3 4 LABELS quick whitney lumping)
