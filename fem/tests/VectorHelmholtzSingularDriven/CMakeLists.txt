include(test_macros)
include_directories(${CMAKE_BINARY_DIR}/fem/src)
add_elmertest_module(VectorHelmholtzSingularDriven CheckField CheckField.F90)

foreach(input tinycube.msh vacuum.inc lossy.inc robin.inc iterative.inc direct.inc
              edge-vertex.dat two-vertices.dat mixed.dat cutoff.dat vertex.dat edge.dat MultiSolverParallel.sif)
  configure_file(${input} ${input} COPYONLY)
endforeach()

function(register_case name)
  set(test VectorHelmholtzSingular${name})
  add_elmer_test(${test} LABELS complex_emwave emwave singular ${ARGN})
  # The cases share the mesh and ELMERSOLVER_STARTINFO.
  foreach(variant ${test} ${test}_np2)
    if(TEST ${variant})
      set_tests_properties(${variant} PROPERTIES RESOURCE_LOCK singular_driven
                           ENVIRONMENT "DRIVEN_CASE=${name}.sif")
    endif()
  endforeach()
endfunction()

function(driven_case name features medium omega method check reference norm tolerance)
  if(name STREQUAL "FaceCutoffExact")
    # At nu = 0.4 the default rule misses the field tolerance near the cutoff.
    set(quadrature "  Singular Quadrature Points = Integer 20\n")
  endif()
  configure_file(case.sif.in ${name}.sif @ONLY)
  register_case(${name} ${ARGN})
endfunction()

driven_case(NaturalBC     edge-vertex  vacuum 1.0 direct    CheckLinearField 1 1.58230940E-01 1.0E-5)
driven_case(MultiFeature  two-vertices vacuum 1.0 direct    CheckLinearField 1 1.55379719E-01 1.0E-5)
driven_case(MixedExponent mixed        vacuum 1.0 direct    CheckLinearField 1 1.55378461E-01 1.0E-5)
driven_case(Lossy         edge-vertex  lossy  1.7 direct    CheckLinearField 2 3.5875250E+00  1.0E-4 quick)
driven_case(Parallel      edge-vertex  vacuum 1.0 iterative CheckLinearField 2 3.5875250E+00  1.0E-4 NPROCS 1 2)
# At nu = 0.4 the squared edge trace requires a cutoff.
driven_case(FaceCutoff    cutoff       vacuum 1.0 iterative CheckFieldNorm   2 3.5908475E+00  1.0E-4 NPROCS 1 2)
driven_case(FaceCutoffExact cutoff     vacuum 1.0 iterative CheckLinearField 2 3.5875250E+00  1.0E-4 NPROCS 1 2)
register_case(MultiSolverParallel NPROCS 1 2)
