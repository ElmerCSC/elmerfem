include(test_macros)

# The view factor file tells how the factors were computed. They must be computed again
# when that has changed, and only then. The first file is always made in serial, so with
# 4 tasks this checks also that the partitioned mesh is recognized to be the same one.

SET(FACTORS cavity/ViewFactors.dat)

# Run the solver, and require the given text (or none of the "computing again") in the log.
MACRO(RUN_CASE NAME WHAT)
  configure_file(case.sif.in ${NAME}.sif @ONLY)
  FILE(REMOVE TEST.PASSED TEST.PASSED_${MPIEXEC_NTASKS})
  IF(${MPIEXEC_NTASKS} GREATER 1)
    EXECUTE_ELMER_SOLVER_MPI(${NAME}.sif)
    FILE(READ ${NAME}.sif-stdout_${MPIEXEC_NTASKS}.log _log)
  ELSE()
    EXECUTE_ELMER_SOLVER(${NAME}.sif)
    FILE(READ ${NAME}.sif-stdout.log _log)
  ENDIF()
  STRING(FIND "${_log}" "${WHAT}" _pos)
  IF(_pos LESS 0)
    MESSAGE(FATAL_ERROR "${NAME}: '${WHAT}' not found in the output")
  ENDIF()
  STRING(FIND "${_log}" "Computing the view factors again" _again)
  STRING(FIND "${_log}" "ALL DONE" _done)
  IF(_done LESS 0)
    MESSAGE(FATAL_ERROR "${NAME}: the solver did not finish")
  ENDIF()
ENDMACRO()

MACRO(REQUIRE_AGAIN NAME WHAT)
  RUN_CASE(${NAME} "${WHAT}")
  IF(_again LESS 0)
    MESSAGE(FATAL_ERROR "${NAME}: the view factors were not computed again")
  ENDIF()
ENDMACRO()

MACRO(REQUIRE_OLD NAME WHAT)
  FILE(MD5 ${FACTORS} _before)
  RUN_CASE(${NAME} "${WHAT}")
  FILE(MD5 ${FACTORS} _after)
  IF(NOT _again LESS 0 OR NOT _before STREQUAL _after)
    MESSAGE(FATAL_ERROR "${NAME}: the view factors were computed again")
  ENDIF()
ENDMACRO()

FILE(REMOVE_RECURSE cavity)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 cavity.grd OUTPUT_QUIET)
IF(${MPIEXEC_NTASKS} GREATER 1)
  # The first task writes the messages, so it must have radiation surfaces
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 cavity -partition 2 2 1 0 OUTPUT_QUIET)
ENDIF()

SET(ANGLE 0.0)
SET(RAYS 4)
SET(CHECK True)
SET(BINARY False)
SET(UPTODATE "The factors in the files are up to date")

configure_file(case.sif.in first.sif @ONLY)
EXECUTE_ELMER_SOLVER(first.sif)
IF(NOT EXISTS ${FACTORS})
  MESSAGE(FATAL_ERROR "The view factors were not computed")
ENDIF()
REQUIRE_OLD(same "${UPTODATE}")

# A keyword
SET(RAYS 5)
REQUIRE_AGAIN(rays "Viewfactor Number of Rays: 4 in the file, now 5")
REQUIRE_OLD(rays2 "${UPTODATE}")

# Not checked by request
SET(RAYS 4)
SET(CHECK False)
REQUIRE_OLD(nocheck "Not checking")
SET(CHECK True)

# Another format, and the information in a binary file
SET(BINARY True)
REQUIRE_AGAIN(binary "incomplete or in another format")
REQUIRE_OLD(binary2 "${UPTODATE}")

# The inner square is rotated a little
SET(ANGLE 0.01)
REQUIRE_AGAIN(moved "the coordinates or the order of the radiation surfaces have changed")
SET(BINARY False)
REQUIRE_AGAIN(ascii "in another format")

# A file without the information, as from the older versions
FILE(READ ${FACTORS} _text)
STRING(REGEX REPLACE "# [^\n]* = [^\n]*\n" "" _text "${_text}")
FILE(WRITE ${FACTORS} "${_text}")
REQUIRE_OLD(old "does not tell how the factors were computed")

# The norm with factors that had to be computed again
SET(RAYS 5)
configure_file(case.sif.in case.sif @ONLY)
FILE(REMOVE ${FACTORS})
RUN_ELMER_TEST()
