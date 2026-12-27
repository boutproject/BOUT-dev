bout_add_integrated_test(
  test-coupledxy
  SOURCES test-coupledxy.cxx
  REQUIRES BOUT_HAS_PETSC
  USE_RUNTEST USE_DATA_BOUT_INP
  PROCESSORS 2
)
