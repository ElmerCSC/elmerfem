SET(view3d_SOURCES ViewFactors.c
    LineUtil.c TriangleUtil.c BiLinearUtil.c
    BiQuadraticUtil.c BiCubicUtil.c RayTrace.c
    VectorUtil.c LUDecomp.c 2d_4node.c 16node_quad.c second.c
    ContourInteg.c ShaftCull.c ClipShadow.c)

INCLUDE_DIRECTORIES("${CMAKE_SOURCE_DIR}/fem/src/view3d")
INCLUDE_DIRECTORIES("${CMAKE_CURRENT_BINARY_DIR}")
# Linked to elmersolver. The global names are used within the library only.
ADD_LIBRARY(view3d OBJECT ${view3d_SOURCES})
SET_TARGET_PROPERTIES(view3d PROPERTIES C_VISIBILITY_PRESET hidden)
