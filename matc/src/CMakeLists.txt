
SET(matc_SRCS c3d.c clip.c dri_ps.c eig.c error.c eval.c files.c
  funcs.c gra.c gra_com.c jacobi.c lists.c lu.c matc.c matrix.c oper.c
  optim.c parser.c str.c urand.c variable.c)

if (CMAKE_C_COMPILER_ID STREQUAL "GNU" AND
    CMAKE_C_COMPILER_VERSION VERSION_GREATER_EQUAL 16)
set_source_files_properties(str.c PROPERTIES COMPILE_OPTIONS "-O0")
endif()


ADD_LIBRARY(matc SHARED ${matc_SRCS})

TARGET_LINK_LIBRARIES(matc m)

# MATC keeps its interpreter state thread-local (OpenMP threadprivate).  In
# a shared library each access is a __tls_get_addr call with the default TLS
# dialect; TLS descriptors (gnu2) make it a few instructions when the library
# is loaded at startup, and stay correct under dlopen.  ~7% fewer
# instructions per MATC evaluation.
IF(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND
   CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
  INCLUDE(CheckCCompilerFlag)
  CHECK_C_COMPILER_FLAG("-mtls-dialect=gnu2" MATC_HAVE_TLS_GNU2)
  IF(MATC_HAVE_TLS_GNU2)
    TARGET_COMPILE_OPTIONS(matc PRIVATE "-mtls-dialect=gnu2")
  ENDIF()
ENDIF()

IF(WITH_OpenMP)
  target_compile_definitions(matc PUBLIC MATC_OPENMP)
ENDIF()

ADD_EXECUTABLE(Matc_bin main.c)
TARGET_LINK_LIBRARIES(Matc_bin matc)

SET_TARGET_PROPERTIES(Matc_bin PROPERTIES OUTPUT_NAME matc)
IF(WIN32)
  SET_TARGET_PROPERTIES(Matc_bin PROPERTIES ENABLE_EXPORTS OFF)
ELSE()
  SET_TARGET_PROPERTIES(Matc_bin PROPERTIES INSTALL_RPATH "${ELMERSOLVER_RPATH_STRING}")
ENDIF()

INSTALL(TARGETS matc Matc_bin
  RUNTIME DESTINATION "bin"
  LIBRARY DESTINATION ${ELMER_INSTALL_LIB_DIR}
  ARCHIVE DESTINATION ${ELMER_INSTALL_LIB_DIR})

MESSAGE(STATUS "------------------------------------------------")
MESSAGE(STATUS "  [MATC] Compiling MATC executable")
