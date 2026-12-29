include(test_macros)

# "Viewfactor Relative Area Tolerance": a scale free replacement of the
# absolute "Viewfactor Area Tolerance", for large facets close to each other.
#
# The geometry is a closed thin slot, 50 x 50 x 0.88 mm, with 12.5 mm facets,
# i.e. facets 14 times larger than the gap.  The slot is closed, so every raw
# row sum should be 1; "Radiation Boundary Open" keeps ViewFactors from
# normalizing the factors, so the logged row sums are the raw ones.
#
# Checked:
#  - with the relative tolerance the raw row sums are within 2 % of 1 (the
#    absolute tolerance in metres gives a minimum of about 0.42 here);
#  - the result does not depend on the length unit: the same mesh run in
#    millimetres and, through "Coordinate Scaling", in metres;
#  - the keyword really is in effect: the default run differs.
#
# No solver runs, so there is no reference norm; the checks are made here.

MACRO(RUN_VF SIF)
  execute_process(COMMAND ${VIEWFACTORS_BIN} ${SIF}.sif
    OUTPUT_FILE ${SIF}-vf.log ERROR_FILE ${SIF}-vf-err.log
    RESULT_VARIABLE _rc)
  IF(NOT _rc EQUAL 0)
    FILE(READ ${SIF}-vf.log _out)
    MESSAGE(FATAL_ERROR "ViewFactors ${SIF}.sif failed with '${_rc}'\n${_out}")
  ENDIF()
  # Without the lines telling the tolerances, the files differ only if the factors do
  FILE(READ slot/ViewFactors.dat _text)
  STRING(REGEX REPLACE "#[^\n]*\n" "" _text "${_text}")
  FILE(WRITE vf_${SIF}.dat "${_text}")

  # the row sums before normalization: the first two after the header
  FILE(READ ${SIF}-vf.log _log)
  STRING(REGEX MATCH "before manipulation:[^\n]*\n[^\n]*Minimum row sum: *([-+.0-9Ee]+)[^\n]*\n[^\n]*Maximum row sum: *([-+.0-9Ee]+)" _m "${_log}")
  IF(NOT _m)
    MESSAGE(FATAL_ERROR "${SIF}: no row sums found in the ViewFactors log")
  ENDIF()
  SET(${SIF}_MIN ${CMAKE_MATCH_1})
  SET(${SIF}_MAX ${CMAKE_MATCH_2})
  MESSAGE(STATUS "${SIF}: raw row sums ${${SIF}_MIN} .. ${${SIF}_MAX}")
ENDMACRO()

RUN_VF(rel_m)
RUN_VF(rel_mm)
RUN_VF(abs_m)

FOREACH(_s rel_m rel_mm)
  IF(${_s}_MIN LESS 0.98 OR ${_s}_MAX GREATER 1.02)
    MESSAGE(FATAL_ERROR "${_s}: raw row sums ${${_s}_MIN} .. ${${_s}_MAX} not within 2 % of 1")
  ENDIF()
ENDFOREACH()

# mm vs m: only rounding may differ.  CMake has no floating point
# arithmetic, so the logged d.ddddddE+xx values are turned into integers
# in units of 1e-6 first.
MACRO(TO_MICRO STR OUT)
  IF(NOT "${STR}" MATCHES "^([0-9])\\.([0-9][0-9][0-9][0-9][0-9][0-9])E([-+][0-9]+)$")
    MESSAGE(FATAL_ERROR "cannot parse row sum '${STR}'")
  ENDIF()
  SET(_d "${CMAKE_MATCH_1}${CMAKE_MATCH_2}")
  MATH(EXPR _e "${CMAKE_MATCH_3}")
  IF(_e EQUAL 0)
    MATH(EXPR ${OUT} "${_d}")
  ELSEIF(_e EQUAL -1)
    MATH(EXPR ${OUT} "${_d} / 10")
  ELSE()
    MESSAGE(FATAL_ERROR "row sum '${STR}' is far from 1")
  ENDIF()
ENDMACRO()

FOREACH(_w MIN MAX)
  TO_MICRO(${rel_m_${_w}} _a)
  TO_MICRO(${rel_mm_${_w}} _b)
  MATH(EXPR _diff "${_a} - ${_b}")
  IF(_diff GREATER 100 OR _diff LESS -100)
    MESSAGE(FATAL_ERROR "${_w} row sum depends on the length unit: "
      "${rel_m_${_w}} in metres, ${rel_mm_${_w}} in millimetres")
  ENDIF()
ENDFOREACH()

execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files vf_rel_m.dat vf_abs_m.dat
  RESULT_VARIABLE _differs)
IF(_differs EQUAL 0)
  MESSAGE(FATAL_ERROR "the relative area tolerance had no effect")
ENDIF()
