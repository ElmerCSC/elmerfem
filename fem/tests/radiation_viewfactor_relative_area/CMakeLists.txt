INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(rel_m.sif  rel_m.sif  COPYONLY)
CONFIGURE_FILE(rel_mm.sif rel_mm.sif COPYONLY)
CONFIGURE_FILE(abs_m.sif  abs_m.sif  COPYONLY)

file(COPY slot DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(radiation_viewfactor_relative_area LABELS quick radiation)
