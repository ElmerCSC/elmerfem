include(test_macros)

# The view factors of several radiation bodies are computed one after the other
# from the same mesh. Computing one of them must not affect the next one, so
# require files that are bit identical to those of the bodies computed alone.
#
# No solver runs, so there is no reference norm; the check is made here.

MACRO(RUN_VF NAME)
  FILE(REMOVE two_cavities/ViewFactors.dat two_cavities/ViewFactors.dat2)
  configure_file(case.sif.in ${NAME}.sif @ONLY)
  execute_process(COMMAND ${VIEWFACTORS_BIN} ${NAME}.sif
    OUTPUT_FILE vf_${NAME}.log ERROR_FILE vf-err_${NAME}.log RESULT_VARIABLE _rc)
  IF(NOT _rc EQUAL 0)
    FILE(READ vf_${NAME}.log _out)
    FILE(READ vf-err_${NAME}.log _err)
    MESSAGE(FATAL_ERROR "ViewFactors ${NAME}.sif failed with '${_rc}'\n${_out}\n${_err}")
  ENDIF()
ENDMACRO()

MACRO(REQUIRE_SAME FILE1 FILE2)
  execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files ${FILE1} ${FILE2} RESULT_VARIABLE _differs)
  IF(NOT _differs EQUAL 0)
    MESSAGE(FATAL_ERROR "${FILE1} and ${FILE2} differ, or one of them is missing")
  ENDIF()
ENDMACRO()

SET(ENV{OMP_NUM_THREADS} 1)
SET(DIM 2)

execute_process(COMMAND ${ELMERGRID_BIN} 1 2 two_cavities.grd OUTPUT_QUIET)

FILE(REMOVE first.dat second.dat both1.dat both2.dat)

SET(BODY2 1)
SET(RADIATION1 "diffuse gray")
SET(RADIATION2 "none")
RUN_VF(first)
FILE(RENAME two_cavities/ViewFactors.dat first.dat)

SET(RADIATION1 "none")
SET(RADIATION2 "diffuse gray")
RUN_VF(second)
FILE(RENAME two_cavities/ViewFactors.dat second.dat)

SET(BODY2 2)
SET(RADIATION1 "diffuse gray")
RUN_VF(both)

REQUIRE_SAME(two_cavities/ViewFactors.dat  first.dat)
REQUIRE_SAME(two_cavities/ViewFactors.dat2 second.dat)
