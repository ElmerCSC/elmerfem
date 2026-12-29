INCLUDE(test_macros)

CONFIGURE_FILE(case.sif.in case.sif.in COPYONLY)
file(COPY quads triangles lines DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

# The routines are internal to the solver library, so take the object files.
ADD_EXECUTABLE(viewfactor_raytest raytest.c $<TARGET_OBJECTS:view3d>)
TARGET_INCLUDE_DIRECTORIES(viewfactor_raytest PRIVATE
  "${CMAKE_SOURCE_DIR}/fem/src/view3d" "${CMAKE_BINARY_DIR}/fem/src/view3d")
IF(NOT WIN32)
  TARGET_LINK_LIBRARIES(viewfactor_raytest m)
ENDIF()

ADD_ELMER_TEST(radiation_viewfactor_blocking LABELS quick radiation)
