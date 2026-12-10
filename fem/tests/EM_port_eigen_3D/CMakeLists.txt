INCLUDE(test_macros)
INCLUDE_DIRECTORIES(${CMAKE_BINARY_DIR}/fem/src)

CONFIGURE_FILE( case.sif case.sif COPYONLY)

file(COPY port.grd extrude.eg ELMERSOLVER_STARTINFO DESTINATION "${CMAKE_CURRENT_BINARY_DIR}/")

# The port eigenproblem is solved with a direct method, which is switched to MUMPS
# in parallel. Without MUMPS only the serial case is run; case.sif also contains an
# iterative setup which can be turned on to run in parallel without MUMPS.
# The partitionings of the parallel cases are explained in runtest.cmake.
SET(_nprocs 1)
IF(HAVE_MUMPS)
  LIST(APPEND _nprocs 2 3 4)
ENDIF()

ADD_ELMER_TEST(EM_port_eigen_3D NPROCS ${_nprocs} LABELS eigen complex_eigen emwave)

FOREACH(_np 2 3 4)
  IF(TEST EM_port_eigen_3D_np${_np})
    SET_PROPERTY(TEST EM_port_eigen_3D_np${_np} APPEND PROPERTY LABELS mumps eigen_parallel)
  ENDIF()
ENDFOREACH()
