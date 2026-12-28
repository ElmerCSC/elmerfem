SET(viewaxis_SOURCES viewfact.cpp)

INCLUDE_DIRECTORIES("${CMAKE_SOURCE_DIR}/fem/src/viewaxis")
INCLUDE_DIRECTORIES("${CMAKE_CURRENT_BINARY_DIR}")
# Linked to elmersolver. The global names are used within the library only.
ADD_LIBRARY(viewaxis OBJECT ${viewaxis_SOURCES})
SET_TARGET_PROPERTIES(viewaxis PROPERTIES CXX_VISIBILITY_PRESET hidden)
