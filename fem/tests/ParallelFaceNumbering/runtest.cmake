include(test_macros)
# Linear (504) mesh and its quadratic (510) version; both partitioned.
execute_process(COMMAND ${ELMERGRID_BIN} 2 2 cube -increase -out cube_quad)
foreach(m cube cube_quad)
  execute_process(COMMAND ${ELMERGRID_BIN} 2 2 ${m} -metiskway ${MPIEXEC_NTASKS} -partdual)
endforeach()

RUN_ELMER_TEST()
