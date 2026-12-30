INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE(case.sif case.sif COPYONLY)

# The mesh is the same as in the test mgdyn_conforming_anti_axis
file(COPY ../mgdyn_conforming_anti_axis/quarter ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

ADD_ELMER_TEST(HeatEqAntiAxisStrong LABELS quick heateq mortar conforming)
