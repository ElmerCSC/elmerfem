include(test_macros)
execute_process(COMMAND ${ELMERGRID_BIN} 1 2 port.grd)
execute_process(COMMAND ${ELMERGRID_BIN} extrude.eg)
# The guide runs along z with a port at each end. Each parallel case tests a
# different situation:
#   np2: partition across the guide, so that the port surfaces are split
#        between the partitions
#   np3: partition along the guide, so that the middle partition has no
#        elements of the port model (EMPort is not called there)
#   np4: both of the above
IF(MPIEXEC_NTASKS EQUAL 2)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 waveguide3D -partition 2 1 1)
ELSEIF(MPIEXEC_NTASKS EQUAL 3)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 waveguide3D -partition 1 1 3)
ELSEIF(MPIEXEC_NTASKS EQUAL 4)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 waveguide3D -partition 2 1 2)
ELSEIF(MPIEXEC_NTASKS GREATER 1)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 waveguide3D -partition ${MPIEXEC_NTASKS} 1 1)
ENDIF()
RUN_ELMER_TEST()
