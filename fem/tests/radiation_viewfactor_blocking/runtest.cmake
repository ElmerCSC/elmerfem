include(test_macros)

# Do the elements between two patches block the view, whatever the size of the
# model and the direction of the ray?
#
# 1. raytest calls the intersection routines directly, see raytest.c.
#
# 2. View factors of two closed cubes side by side.  Both walls between them
#    hide the cubes from each other completely, so there is no partial shadow
#    to be approximated, and every raw row sum should be 1.  Any ray that gets
#    through a wall makes some of them larger.  "Radiation Boundary Open"
#    keeps ViewFactors from normalizing the factors, so the logged row sums
#    are the raw ones.  Run for quadrilaterals and triangles, by ray casting
#    and by clipping, with the 1 mm cubes in millimetres and, through
#    "Coordinate Scaling", in metres.
#
# The errors this has been made for gave maximum row sums of 1.27 (quads) and
# 1.29 (triangles) in metres, and 1.011 for quads in millimetres.  The correct
# ones are within 0.0007 of 1.
#
# 3. The same in 2D: two closed squares, of size 1 and of size 1e-5.  An
#    absolute tolerance for the product of the ray and element lengths gave
#    1.38 for the small ones.  There is no clipping in 2D.
#
# No solver runs, so there is no reference norm; the checks are made here.

SET(_raytest "${CMAKE_CURRENT_BINARY_DIR}/viewfactor_raytest")
IF(EXISTS "${_raytest}.exe")
  SET(_raytest "${_raytest}.exe")
ENDIF()
execute_process(COMMAND "${_raytest}"
  OUTPUT_VARIABLE _out ERROR_VARIABLE _out RESULT_VARIABLE _rc)
MESSAGE(STATUS "raytest: ${_out}")
IF(NOT _rc EQUAL 0)
  MESSAGE(FATAL_ERROR "raytest failed with '${_rc}'")
ENDIF()

MACRO(RUN_VF NAME)
  configure_file(case.sif.in ${NAME}.sif @ONLY)
  execute_process(COMMAND ${VIEWFACTORS_BIN} ${NAME}.sif
    OUTPUT_FILE ${NAME}-vf.log ERROR_FILE ${NAME}-vf-err.log
    RESULT_VARIABLE _rc)
  FILE(READ ${NAME}-vf.log _log)
  IF(NOT _rc EQUAL 0)
    MESSAGE(FATAL_ERROR "ViewFactors ${NAME}.sif failed with '${_rc}'\n${_log}")
  ENDIF()

  # the row sums before normalization: the first two after the header
  STRING(REGEX MATCH "before manipulation:[^\n]*\n[^\n]*Minimum row sum: *([-+.0-9Ee]+)[^\n]*\n[^\n]*Maximum row sum: *([-+.0-9Ee]+)" _m "${_log}")
  IF(NOT _m)
    MESSAGE(FATAL_ERROR "${NAME}: no row sums found in the ViewFactors log")
  ENDIF()
  SET(_min ${CMAKE_MATCH_1})
  SET(_max ${CMAKE_MATCH_2})
  MESSAGE(STATUS "${NAME}: raw row sums ${_min} .. ${_max}")
  IF(NOT _min GREATER 0.999 OR NOT _max LESS 1.001)
    MESSAGE(FATAL_ERROR "${NAME}: raw row sums ${_min} .. ${_max} not within 0.1 % of 1")
  ENDIF()
ENDMACRO()

# configure_file sees variables, not the arguments of a macro
SET(COORD "Cartesian")
FOREACH(MESH quads triangles)
  FOREACH(_method rays clip)
    SET(SHADOWING "ray casting")
    IF(_method STREQUAL "clip")
      SET(SHADOWING "clipping")
    ENDIF()
    FOREACH(_unit mm m)
      SET(SCALING "1.0")
      IF(_unit STREQUAL "m")
        SET(SCALING "1.0e-3")
      ENDIF()
      RUN_VF(${MESH}_${_method}_${_unit})
    ENDFOREACH()
  ENDFOREACH()
ENDFOREACH()

SET(COORD "Cartesian 2D")
SET(MESH lines)
SET(SHADOWING "ray casting")
SET(SCALING "1.0")
RUN_VF(lines_rays_unit)
SET(SCALING "1.0e-5")
RUN_VF(lines_rays_small)
