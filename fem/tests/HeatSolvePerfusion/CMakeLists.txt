INCLUDE(test_macros)

SET(VECTOR_ASSEMBLY False)
CONFIGURE_FILE(case.sif.in scalar.sif @ONLY)
SET(VECTOR_ASSEMBLY True)
CONFIGURE_FILE(case.sif.in vector.sif @ONLY)
CONFIGURE_FILE(bar.grd bar.grd COPYONLY)

ADD_ELMER_TEST(HeatSolvePerfusion LABELS quick)
