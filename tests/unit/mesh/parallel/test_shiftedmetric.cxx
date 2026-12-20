#include "bout/build_defines.hxx"

#include "gtest/gtest.h"
#include <array>
#include <cmath>
#include <complex>
#include <type_traits>

#include "../../src/mesh/parallel/shiftedmetricinterp.hxx"
#if BOUT_HAS_CUDA
#include "fake_mesh_fixture.hxx"
#endif
#include "test_extras.hxx"
#include "bout/constants.hxx"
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

#endif // BOUT_HAS_FFTW

#if BOUT_HAS_CUDA
using bout::globals::mesh;

// Keep three X rows in every CUDA fixture so the FFT tests can run independently
// of mesh changes. With 16 interior Y points this case fills three blocks.
using ShiftedMetricCudaTest = FakeMeshFixture_tmpl<3, 18, 16>;

TEST_F(ShiftedMetricCudaTest, ZeroShiftPreservesThirdMode) {
  ShiftedMetric transform{*mesh, CELL_CENTRE, Field2D{0.0}, nz};
  Field3D input{mesh};
  input.allocate();
  for (const auto& i : mesh->getRegion3D("RGN_ALL")) {
    // Mode 3 has a conjugate at 13, which must swap with 11 during bit reversal.
    input[i] = std::cos(3 * TWOPI * i.z() / nz);
  }

  transform.calcParallelSlices(input);

  for (const auto& i : mesh->getRegion3D("RGN_NOY")) {
    const auto expected = std::cos(3 * TWOPI * i.z() / nz);
    EXPECT_NEAR(input.yup()(i.x(), i.y() + 1, i.z()), expected, FFTTolerance);
    EXPECT_NEAR(input.ydown()(i.x(), i.y() - 1, i.z()), expected, FFTTolerance);
  }
}

// Each 64-point FFT spans two warps. Nine rows leave one active FFT in the
// last block of four, so both neighbor directions exercise a partial block.
using ShiftedMetricCudaPartialBlockTest = FakeMeshFixture_tmpl<3, 5, 64>;

TEST_F(ShiftedMetricCudaPartialBlockTest, FractionalShiftsSampleNeighborPlanes) {
  // With zlength = nz, offsets are in cells. The quadratic makes the two
  // neighbor shifts differ in magnitude as well as sign.
  Field2D zshift{mesh};
  zshift.allocate();
  for (const auto& i : mesh->getRegion2D("RGN_ALL")) {
    zshift[i] = (i.x() + 1) * i.y() * i.y() / 16.0;
  }
  ShiftedMetric transform{*mesh, CELL_CENTRE, zshift, nz};

  const auto wave = [](int y, BoutReal z) {
    const auto angle = 3 * TWOPI * z / nz;
    return (1 + y) * std::cos(angle) + (1 - 0.25 * y) * std::sin(angle);
  };
  Field3D input{mesh};
  input.allocate();
  for (const auto& i : mesh->getRegion3D("RGN_ALL")) {
    input[i] = wave(i.y(), i.z());
  }

  transform.calcParallelSlices(input);

  for (const auto& i : mesh->getRegion3D("RGN_NOY")) {
    const int x = i.x();
    const int y = i.y();
    // Evaluate the wave directly at the two displaced coordinates.
    const auto up = i.z() + (x + 1) * (2 * y + 1) / 16.0;
    const auto down = i.z() - (x + 1) * (2 * y - 1) / 16.0;
    EXPECT_NEAR(input.yup()(x, y + 1, i.z()), wave(y + 1, up), FFTTolerance);
    EXPECT_NEAR(input.ydown()(x, y - 1, i.z()), wave(y - 1, down), FFTTolerance);
  }
}

// Exercise every cooperative FFT size with two guard layers in both directions.
template <int N>
using SliceMesh = FakeMeshFixture_tmpl<3, 7, N, false, 2>;
using CudaFftMeshes = ::testing::Types<SliceMesh<16>, SliceMesh<32>, SliceMesh<64>,
                                       SliceMesh<128>, SliceMesh<256>, SliceMesh<512>>;
template <typename Fixture>
class ShiftedMetricCudaSpectrumTest : public Fixture {};
TYPED_TEST_SUITE(ShiftedMetricCudaSpectrumTest, CudaFftMeshes);

TYPED_TEST(ShiftedMetricCudaSpectrumTest, MixedModesMatchShiftedWave) {
  constexpr int nz = TypeParam::nz;
  Field2D zshift{mesh};
  zshift.allocate();
  for (const auto& i : mesh->getRegion2D("RGN_ALL")) {
    zshift[i] = (i.x() + 1) * i.y() * i.y() / 16.0;
  }
  // Include the Nyquist cosine. A real inverse FFT retains its real projection.
  const auto wave = [](int x, int y, BoutReal z) {
    const auto angle = TWOPI * z / nz;
    return 1.0 + (y + 1) * std::cos(3 * angle) + (x + 1) * std::sin(5 * angle)
           + 0.25 * std::cos(PI * z);
  };
  Field3D input{mesh};
  input.allocate();
  for (const auto& i : mesh->getRegion3D("RGN_ALL")) {
    input[i] = wave(i.x(), i.y(), i.z());
  }

  ShiftedMetric transform{*mesh, CELL_CENTRE, zshift, nz};
  transform.calcParallelSlices(input);

  for (const auto& i : mesh->getRegion2D("RGN_NOY")) {
    for (int offset : {-2, -1, 1, 2}) {
      const auto neighbor = i.yp(offset);
      const auto shift = zshift[neighbor] - zshift[i];
      SCOPED_TRACE(::testing::Message()
                   << "x=" << i.x() << " y=" << i.y() << " offset=" << offset);
#if BOUT_HAS_FFTW
      // Cross-check the entire row with the host transforms used by shiftZ.
      std::array<dcomplex, nz / 2 + 1> spectrum;
      std::array<BoutReal, nz> expected;
      bout::fft::rfft(&input(neighbor, 0), nz, spectrum.data());
      for (int k = 1; k <= nz / 2; ++k) {
        spectrum[k] *= std::polar(1.0, k * TWOPI * shift / nz);
      }
      bout::fft::irfft(spectrum.data(), nz, expected.data());
#endif
      const auto& slice = input.ynext(offset);
      for (int z = 0; z < nz; ++z) {
        const auto actual = slice(neighbor, z);
        ASSERT_NEAR(actual, wave(neighbor.x(), neighbor.y(), z + shift), FFTTolerance)
            << "z=" << z;
#if BOUT_HAS_FFTW
        ASSERT_NEAR(actual, expected[z], FFTTolerance) << "z=" << z;
#endif
      }
    }
  }
}
#endif // BOUT_HAS_CUDA
