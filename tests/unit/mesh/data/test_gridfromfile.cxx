// Test reading from grid files

#include "bout/build_defines.hxx"

#if BOUT_HAS_NETCDF && !BOUT_HAS_LEGACY_NETCDF

#include "gtest/gtest.h"

#include "test_extras.hxx"
#include "test_tmpfiles.hxx"
#include "bout/griddata.hxx"
#include "bout/output.hxx"

#include <netcdf>
#include <string>

TEST(GridFileTest, StringFromFileAttribute) {
  const WithQuietOutput quiet{output_info};
  const bout::testing::TempFile filename;
  {
    // hypnotoad writes the parallel transform that the grid is for, and
    // the grid's provenance, as attributes of the file
    const netCDF::NcFile file(filename, netCDF::NcFile::replace);
    file.putAtt("parallel_transform", "shiftedmetric");
  }

  GridFile grid(filename);
  std::string value;
  EXPECT_TRUE(grid.get(nullptr, value, "parallel_transform", "none"));
  EXPECT_EQ(value, "shiftedmetric");
  EXPECT_FALSE(grid.get(nullptr, value, "grid_id", "none"));
  EXPECT_EQ(value, "none");
}

#endif // BOUT_HAS_NETCDF
