bout_add_integrated_test(
  test-shiftedcell
  SOURCES test_shiftedcell.cxx
  USE_RUNTEST USE_DATA_BOUT_INP
  REQUIRES BOUT_USE_METRIC_3D
  PROCESSORS 3
)
