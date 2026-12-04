#include "bout/build_defines.hxx"

#include "gtest/gtest.h"
#include <type_traits>

#include "../../src/mesh/parallel/shiftedmetricinterp.hxx"
#include "test_extras.hxx"
#include "bout/fft.hxx"
#include "bout/options_io.hxx"
#include "bout/output.hxx"
#include "bout/paralleltransform.hxx"

#if BOUT_HAS_FFTW
#include "fake_mesh.hxx"

// The unit tests use the global mesh
using namespace bout::globals;

template <class Transform>
class ShiftedMetricTest : public ::testing::Test {
public:
  ShiftedMetricTest() {
    WithQuietOutput quiet_info{output_info};
    WithQuietOutput quiet_warn{output_warn};

    delete mesh;
    mesh = new FakeMesh(nx, ny, nz);
    static_cast<FakeMesh*>(mesh)->setCoordinates(nullptr);

    // Use two y-guards to test multiple parallel slices
    mesh->ystart = 2;
    mesh->yend = mesh->LocalNy - 3;

    mesh->createDefaultRegions();

    zShift = Field2D{mesh};

    fillField(zShift, {{1., 2., 3., 4., 5., 6., 7.},
                       {2., 4., 6., 8., 10., 12., 14.},
                       {3., 6., 9., 12., 15., 18., 21.}});

    static_cast<FakeMesh*>(mesh)->setCoordinates(std::make_shared<Coordinates>(
        mesh, Field2D{1.0}, Field2D{1.0}, BoutReal{1.0}, Field2D{1.0}, Field2D{0.0},
        Field2D{1.0}, Field2D{1.0}, Field2D{1.0}, Field2D{0.0}, Field2D{0.0},
        Field2D{0.0}, Field2D{1.0}, Field2D{1.0}, Field2D{1.0}, Field2D{0.0},
        Field2D{0.0}, Field2D{0.0}, Field2D{0.0}, Field2D{0.0}));

    auto coords = mesh->getCoordinates();
    coords->setParallelTransform(bout::utils::make_unique<Transform>(
        *mesh, CELL_CENTRE, zShift, coords->zlength()(0, 0)));

    Field3D input_temp{mesh};

    // input values have been slightly shuffled to ensure that input is not
    // constant in y, as this can hide bugs. Shuffling also means the rows are
    // different by something that is not a shift in the z-direction to ensure
    // that this also cannot hide bugs.
    fillField(input_temp, {{{1., 2., 3., 4., 5.},
                            {2., 1., 3., 4., 5.},
                            {1., 3., 2., 4., 5.},
                            {1., 2., 4., 3., 5.},
                            {1., 2., 3., 5., 4.},
                            {1., 2., 3., 4., 5.},
                            {2., 1., 3., 4., 5.}},

                           {{2., 1., 3., 4., 5.},
                            {1., 3., 2., 4., 5.},
                            {1., 2., 4., 3., 5.},
                            {1., 2., 3., 5., 4.},
                            {1., 2., 3., 4., 5.},
                            {2., 1., 3., 4., 5.},
                            {1., 3., 2., 4., 5.}},

                           {{1., 3., 2., 4., 5.},
                            {1., 2., 4., 3., 5.},
                            {1., 2., 3., 5., 4.},
                            {1., 2., 3., 4., 5.},
                            {2., 1., 3., 4., 5.},
                            {1., 3., 2., 4., 5.},
                            {1., 2., 4., 3., 5.}}});

    input = std::move(input_temp);
  }

  virtual ~ShiftedMetricTest() {
    delete mesh;
    mesh = nullptr;
  }

  static constexpr int nx = 3;
  static constexpr int ny = 7;
  static constexpr int nz = 5;

  Field2D zShift;
  Field3D input;
};

using ShiftedMetricTypes = ::testing::Types<ShiftedMetric, ShiftedMetricInterp>;
TYPED_TEST_SUITE(ShiftedMetricTest, ShiftedMetricTypes);

TYPED_TEST(ShiftedMetricTest, ToFieldAligned) {
  Field3D expected{mesh};
  expected.setDirectionY(YDirectionType::Aligned);

  fillField(expected, {{{2., 3., 4., 5., 1.},
                        {3., 4., 5., 2., 1.},
                        {4., 5., 1., 3., 2.},
                        {5., 1., 2., 4., 3.},
                        {1., 2., 3., 5., 4.},
                        {2., 3., 4., 5., 1.},
                        {3., 4., 5., 2., 1.}},

                       {{3., 4., 5., 2., 1.},
                        {5., 1., 3., 2., 4.},
                        {2., 4., 3., 5., 1.},
                        {5., 4., 1., 2., 3.},
                        {1., 2., 3., 4., 5.},
                        {3., 4., 5., 2., 1.},
                        {5., 1., 3., 2., 4.}},

                       {{4., 5., 1., 3., 2.},
                        {2., 4., 3., 5., 1.},
                        {4., 1., 2., 3., 5.},
                        {3., 4., 5., 1., 2.},
                        {2., 1., 3., 4., 5.},
                        {4., 5., 1., 3., 2.},
                        {2., 4., 3., 5., 1.}}});

  Field3D result = toFieldAligned(this->input);

  EXPECT_TRUE(IsFieldEqual(result, expected, "RGN_ALL", FFTTolerance));
  EXPECT_TRUE(IsFieldEqual(fromFieldAligned(result), this->input));
  EXPECT_TRUE(areFieldsCompatible(result, expected));
  EXPECT_FALSE(areFieldsCompatible(result, this->input));
}

TYPED_TEST(ShiftedMetricTest, FromFieldAligned) {
  // reset input.yDirectionType so that fromFieldAligned is not a null
  // operation
  this->input.setDirectionY(YDirectionType::Aligned);

  Field3D expected{mesh, CELL_CENTRE};
  expected.setDirectionY(YDirectionType::Standard);

  fillField(expected, {{{5., 1., 2., 3., 4.},
                        {4., 5., 2., 1., 3.},
                        {2., 4., 5., 1., 3.},
                        {2., 4., 3., 5., 1.},
                        {1., 2., 3., 5., 4.},
                        {5., 1., 2., 3., 4.},
                        {4., 5., 2., 1., 3.}},

                       {{4., 5., 2., 1., 3.},
                        {3., 2., 4., 5., 1.},
                        {5., 1., 2., 4., 3.},
                        {3., 5., 4., 1., 2.},
                        {1., 2., 3., 4., 5.},
                        {4., 5., 2., 1., 3.},
                        {3., 2., 4., 5., 1.}},

                       {{2., 4., 5., 1., 3.},
                        {5., 1., 2., 4., 3.},
                        {2., 3., 5., 4., 1.},
                        {4., 5., 1., 2., 3.},
                        {2., 1., 3., 4., 5.},
                        {2., 4., 5., 1., 3.},
                        {5., 1., 2., 4., 3.}}});

  Field3D result = fromFieldAligned(this->input);

  // Loosen tolerance a bit due to FFTs
  EXPECT_TRUE(IsFieldEqual(result, expected, "RGN_ALL", FFTTolerance));
  EXPECT_TRUE(IsFieldEqual(toFieldAligned(result), this->input, "RGN_ALL", FFTTolerance));
  EXPECT_TRUE(areFieldsCompatible(result, expected));
  EXPECT_FALSE(areFieldsCompatible(result, this->input));
}

TYPED_TEST(ShiftedMetricTest, FromToFieldAligned) {
  EXPECT_TRUE(IsFieldEqual(fromFieldAligned(toFieldAligned(this->input)), this->input,
                           "RGN_ALL", FFTTolerance));
}

TYPED_TEST(ShiftedMetricTest, ToFromFieldAligned) {
  this->input.setDirectionY(YDirectionType::Aligned);

  EXPECT_TRUE(IsFieldEqual(toFieldAligned(fromFieldAligned(this->input)), this->input,
                           "RGN_ALL", FFTTolerance));
}

TYPED_TEST(ShiftedMetricTest, ToFieldAlignedFieldPerp) {
  if constexpr (std::is_same_v<TypeParam, ShiftedMetricInterp>) {
    GTEST_SKIP_("Not implemented yet");
  }

  Field3D expected{mesh};
  expected.setDirectionY(YDirectionType::Aligned);

  fillField(expected, {{{2., 3., 4., 5., 1.},
                        {3., 4., 5., 2., 1.},
                        {4., 5., 1., 3., 2.},
                        {5., 1., 2., 4., 3.},
                        {1., 2., 3., 5., 4.},
                        {2., 3., 4., 5., 1.},
                        {3., 4., 5., 2., 1.}},

                       {{3., 4., 5., 2., 1.},
                        {5., 1., 3., 2., 4.},
                        {2., 4., 3., 5., 1.},
                        {5., 4., 1., 2., 3.},
                        {1., 2., 3., 4., 5.},
                        {3., 4., 5., 2., 1.},
                        {5., 1., 3., 2., 4.}},

                       {{4., 5., 1., 3., 2.},
                        {2., 4., 3., 5., 1.},
                        {4., 1., 2., 3., 5.},
                        {3., 4., 5., 1., 2.},
                        {2., 1., 3., 4., 5.},
                        {4., 5., 1., 3., 2.},
                        {2., 4., 3., 5., 1.}}});

  FieldPerp result = toFieldAligned(sliceXZ(this->input, 3), "RGN_NOX");

  // Note that the region argument does not do anything for FieldPerp, as
  // FieldPerp does not have a getRegion2D() method. Values are never set in
  // the x-guard or x-boundary cells
  EXPECT_TRUE(IsFieldEqual(result, sliceXZ(expected, 3), "RGN_NOBNDRY", FFTTolerance));
  EXPECT_TRUE(IsFieldEqual(fromFieldAligned(result, "RGN_NOX"), sliceXZ(this->input, 3),
                           "RGN_NOBNDRY", FFTTolerance));
  EXPECT_TRUE(areFieldsCompatible(result, sliceXZ(expected, 3)));
  EXPECT_FALSE(areFieldsCompatible(result, sliceXZ(this->input, 3)));
}

TYPED_TEST(ShiftedMetricTest, FromFieldAlignedFieldPerp) {
  if constexpr (std::is_same_v<TypeParam, ShiftedMetricInterp>) {
    GTEST_SKIP_("Not implemented yet");
  }

  // reset this->input.yDirectionType so that fromFieldAligned is not a null
  // operation
  this->input.setDirectionY(YDirectionType::Aligned);

  Field3D expected{mesh, CELL_CENTRE};
  expected.setDirectionY(YDirectionType::Standard);

  fillField(expected, {{{5., 1., 2., 3., 4.},
                        {4., 5., 2., 1., 3.},
                        {2., 4., 5., 1., 3.},
                        {2., 4., 3., 5., 1.},
                        {1., 2., 3., 5., 4.},
                        {5., 1., 2., 3., 4.},
                        {4., 5., 2., 1., 3.}},

                       {{4., 5., 2., 1., 3.},
                        {3., 2., 4., 5., 1.},
                        {5., 1., 2., 4., 3.},
                        {3., 5., 4., 1., 2.},
                        {1., 2., 3., 4., 5.},
                        {4., 5., 2., 1., 3.},
                        {3., 2., 4., 5., 1.}},

                       {{2., 4., 5., 1., 3.},
                        {5., 1., 2., 4., 3.},
                        {2., 3., 5., 4., 1.},
                        {4., 5., 1., 2., 3.},
                        {2., 1., 3., 4., 5.},
                        {2., 4., 5., 1., 3.},
                        {5., 1., 2., 4., 3.}}});

  FieldPerp result = fromFieldAligned(sliceXZ(this->input, 4), "RGN_NOX");

  // Note that the region argument does not do anything for FieldPerp, as
  // FieldPerp does not have a getRegion2D() method. Values are never set in
  // the x-guard or x-boundary cells
  EXPECT_TRUE(IsFieldEqual(result, sliceXZ(expected, 4), "RGN_NOBNDRY", FFTTolerance));
  EXPECT_TRUE(IsFieldEqual(toFieldAligned(result, "RGN_NOX"), sliceXZ(this->input, 4),
                           "RGN_NOBNDRY", FFTTolerance));
  EXPECT_TRUE(areFieldsCompatible(result, sliceXZ(expected, 4)));
  EXPECT_FALSE(areFieldsCompatible(result, sliceXZ(this->input, 4)));
}

TYPED_TEST(ShiftedMetricTest, FromToFieldAlignedFieldPerp) {
  if constexpr (std::is_same_v<TypeParam, ShiftedMetricInterp>) {
    GTEST_SKIP_("Not implemented yet");
  }

  // Note that the region argument does not do anything for FieldPerp, as
  // FieldPerp does not have a getRegion2D() method. Values are never set in
  // the x-guard or x-boundary cells
  EXPECT_TRUE(IsFieldEqual(
      fromFieldAligned(toFieldAligned(sliceXZ(this->input, 2), "RGN_NOX"), "RGN_NOX"),
      sliceXZ(this->input, 2), "RGN_NOBNDRY", FFTTolerance));
}

TYPED_TEST(ShiftedMetricTest, ToFromFieldAlignedFieldPerp) {
  if constexpr (std::is_same_v<TypeParam, ShiftedMetricInterp>) {
    GTEST_SKIP_("Not implemented yet");
  }

  // Note that the region argument does not do anything for FieldPerp, as
  // FieldPerp does not have a getRegion2D() method. Values are never set in
  // the x-guard or x-boundary cells
  this->input.setDirectionY(YDirectionType::Aligned);

  EXPECT_TRUE(IsFieldEqual(
      toFieldAligned(fromFieldAligned(sliceXZ(this->input, 6), "RGN_NOX"), "RGN_NOX"),
      sliceXZ(this->input, 6), "RGN_NOBNDRY", FFTTolerance));
}

TYPED_TEST(ShiftedMetricTest, CalcParallelSlices) {
  WithQuietOutput quiet_info{output_info};

  // We don't shift in the guard cells, and the parallel slices are
  // stored offset in y, therefore we need to make new regions that we
  // can compare the expected and actual outputs over

  constexpr bool is_shifted_interp = std::is_same_v<TypeParam, ShiftedMetricInterp>;

  // ShiftedMetricInterp doesn't seem to store interpolated values in _any_ of the
  // guards, so we can only check the interior X point
  const int xstart = is_shifted_interp ? mesh->xstart : 0;
  const int xend = is_shifted_interp ? mesh->xend : mesh->LocalNx - 1;

  // It also means we can't check in the _y_ guards either.
  // TODO(peter): Is this a bug?
  const int yup_1_end = is_shifted_interp ? mesh->yend : mesh->yend + 1;
  const int yup_2_end = is_shifted_interp ? mesh->yend : mesh->yend + 2;

  const int ydown_1_start = is_shifted_interp ? mesh->ystart : mesh->ystart - 1;
  const int ydown_2_start = is_shifted_interp ? mesh->ystart : mesh->ystart - 2;

  mesh->addRegion3D("RGN_YUP",
                    Region<Ind3D>(xstart, xend, mesh->ystart + 1, yup_1_end, 0,
                                  mesh->LocalNz - 1, mesh->LocalNy, mesh->LocalNz));
  mesh->addRegion3D("RGN_YUP2",
                    Region<Ind3D>(xstart, xend, mesh->ystart + 2, yup_2_end, 0,
                                  mesh->LocalNz - 1, mesh->LocalNy, mesh->LocalNz));

  mesh->addRegion3D("RGN_YDOWN",
                    Region<Ind3D>(xstart, xend, ydown_1_start, mesh->yend - 1, 0,
                                  mesh->LocalNz - 1, mesh->LocalNy, mesh->LocalNz));
  mesh->addRegion3D("RGN_YDOWN2",
                    Region<Ind3D>(xstart, xend, ydown_2_start, mesh->yend - 2, 0,
                                  mesh->LocalNz - 1, mesh->LocalNy, mesh->LocalNz));
  output_info.enable();

  // Actual interesting bit here!
  this->input.getCoordinates()->getParallelTransform().calcParallelSlices(this->input);
  // Expected output values

  Field3D expected_up_1{mesh};

  // Note: here zeroes are for values we don't expect to read
  fillField(expected_up_1, {{{0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {2., 4., 3., 5., 1.},
                             {2., 3., 5., 4., 1.},
                             {2., 3., 4., 5., 1.},
                             {0., 0., 0., 0., 0.}},

                            {{0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {3., 5., 4., 1., 2.},
                             {3., 4., 5., 1., 2.},
                             {3., 4., 5., 2., 1.},
                             {0., 0., 0., 0., 0.}},

                            {{0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {4., 5., 1., 2., 3.},
                             {4., 5., 2., 1., 3.},
                             {4., 5., 1., 3., 2.},
                             {0., 0., 0., 0., 0.}}});

  Field3D expected_up_2{mesh};

  fillField(expected_up_2, {{{0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {3., 5., 4., 1., 2.},
                             {3., 4., 5., 1., 2.},
                             {3., 4., 5., 2., 1.}},

                            {{0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {5., 1., 2., 3., 4.},
                             {5., 2., 1., 3., 4.},
                             {5., 1., 3., 2., 4.}},

                            {{0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {0., 0., 0., 0., 0.},
                             {1., 3., 4., 5., 2.},
                             {3., 2., 4., 5., 1.},
                             {2., 4., 3., 5., 1.}}});

  Field3D expected_down_1{mesh};

  fillField(expected_down_1, {{{0., 0., 0., 0., 0.},
                               {5., 2., 1., 3., 4.},
                               {5., 1., 3., 2., 4.},
                               {5., 1., 2., 4., 3.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.}},

                              {{0., 0., 0., 0., 0.},
                               {4., 5., 1., 3., 2.},
                               {3., 5., 1., 2., 4.},
                               {5., 4., 1., 2., 3.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.}},

                              {{0., 0., 0., 0., 0.},
                               {4., 3., 5., 1., 2.},
                               {3., 5., 4., 1., 2.},
                               {3., 4., 5., 1., 2.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.}}});

  Field3D expected_down_2{mesh};

  fillField(expected_down_2, {{{4., 5., 1., 2., 3.},
                               {4., 5., 2., 1., 3.},
                               {4., 5., 1., 3., 2.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.}},

                              {{1., 3., 4., 5., 2.},
                               {3., 2., 4., 5., 1.},
                               {2., 4., 3., 5., 1.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.}},

                              {{5., 1., 3., 2., 4.},
                               {5., 1., 2., 4., 3.},
                               {4., 1., 2., 3., 5.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.},
                               {0., 0., 0., 0., 0.}}});

  EXPECT_TRUE(IsFieldEqual(this->input.ynext(1), expected_up_1, "RGN_YUP", FFTTolerance));
  EXPECT_TRUE(
      IsFieldEqual(this->input.ynext(2), expected_up_2, "RGN_YUP2", FFTTolerance));
  EXPECT_TRUE(
      IsFieldEqual(this->input.ynext(-1), expected_down_1, "RGN_YDOWN", FFTTolerance));
  EXPECT_TRUE(
      IsFieldEqual(this->input.ynext(-2), expected_down_2, "RGN_YDOWN2", FFTTolerance));
}

#include "fake_mesh_fixture.hxx"

namespace {
template <int NZ>
struct NeighbourGrid {
  static constexpr int nz = NZ;
};

template <typename Grid>
class NeighbourFramesTest : public FakeMeshFixture_tmpl<5, 12, Grid::nz, false, 2> {
public:
  Field2D shifts(BoutReal increment, BoutReal offset = 0.0) {
    Field2D result{0.0};
    const BoutReal dz = bout::globals::mesh->getCoordinates()->zlength()(0, 0) / Grid::nz;
    BOUT_FOR_SERIAL(i, result.getRegion("RGN_ALL")) {
      result[i] = (increment * i.y() * (i.x() + 1) + offset * (i.x() + 1)) * dz;
    }
    return result;
  }

  Field3D field() {
    Field3D f{0.0};
    BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
      f[i] = std::sin(0.7 * i.z() + 0.3 * i.y()) + 0.2 * i.x() + 0.1 * i.y()
             + (i.z() % 2 ? -0.4 : 0.4);
    }
    return f;
  }

  ShiftedMetric transform(const Field2D& zs) {
    auto* mesh = bout::globals::mesh;
    return ShiftedMetric(*mesh, CELL_CENTRE, zs, mesh->getCoordinates()->zlength()(0, 0));
  }
};

using NeighbourGrids = ::testing::Types<NeighbourGrid<8>, NeighbourGrid<9>>;
TYPED_TEST_SUITE(NeighbourFramesTest, NeighbourGrids);

TYPED_TEST(NeighbourFramesTest, MatchesParallelSlices) {
  auto* mesh = bout::globals::mesh;
  auto transform = this->transform(this->shifts(0.3));
  auto f = this->field();
  const auto neighbours = transform.shiftRowsToNeighbourFrames(f, {1, -1});
  transform.calcParallelSlices(f);
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        EXPECT_NEAR(neighbours[0](x, y, z), f.yup()(x, y + 1, z), 2e-13);
        EXPECT_NEAR(neighbours[1](x, y, z), f.ydown()(x, y - 1, z), 2e-13);
      }
    }
  }
}

TYPED_TEST(NeighbourFramesTest, IdentityAndIntegerShiftsIncludeGuards) {
  auto* mesh = bout::globals::mesh;
  const auto f = this->field();
  for (BoutReal increment : {0.0, 1.0}) {
    auto transform = this->transform(this->shifts(increment, 0.5));
    const auto neighbours = transform.shiftRowsToNeighbourFrames(f, {1, -1});
    for (int side = 0; side < 2; ++side) {
      const int offset = side == 0 ? 1 : -1;
      for (int x = mesh->xstart; x <= mesh->xend; ++x) {
        for (int y = 0; y < mesh->LocalNy; ++y) {
          for (int z = 0; z < mesh->LocalNz; ++z) {
            const int src = y + offset;
            const int kz =
                (z + int(increment) * offset * (x + 1) + mesh->LocalNz) % mesh->LocalNz;
            EXPECT_NEAR(neighbours[side](x, y, z),
                        src < 0 || src >= mesh->LocalNy ? 0.0 : f(x, src, kz), 2e-13);
          }
        }
      }
    }
  }
}

TYPED_TEST(NeighbourFramesTest, OffsetInvarianceAndRowSums) {
  auto* mesh = bout::globals::mesh;
  const auto f = this->field();
  auto original = this->transform(this->shifts(0.3));
  auto shifted = this->transform(this->shifts(0.3, 0.5));
  const auto a = original.shiftRowsToNeighbourFrames(f, {1, -1});
  const auto b = shifted.shiftRowsToNeighbourFrames(f, {1, -1});
  for (int side = 0; side < 2; ++side) {
    const int offset = side == 0 ? 1 : -1;
    for (int x = mesh->xstart; x <= mesh->xend; ++x) {
      for (int y = std::max(0, -offset); y < mesh->LocalNy - std::max(0, offset); ++y) {
        BoutReal src_sum = 0.0, dst_sum = 0.0;
        for (int z = 0; z < mesh->LocalNz; ++z) {
          EXPECT_NEAR(a[side](x, y, z), b[side](x, y, z), 2e-13);
          src_sum += f(x, y + offset, z);
          dst_sum += a[side](x, y, z);
        }
        EXPECT_NEAR(src_sum, dst_sum, 2e-13 * mesh->LocalNz);
      }
    }
  }
  EXPECT_THROW(original.shiftRowsToNeighbourFrames(f, {0}), BoutException);
  EXPECT_TRUE(original.shiftRowsToNeighbourFrames(f, {}).empty());
}
} // namespace

#endif
