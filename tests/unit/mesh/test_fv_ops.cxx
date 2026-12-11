#include "bout/bout_types.hxx"
#include "bout/boutexception.hxx"
#include "bout/build_defines.hxx"
#include "bout/constants.hxx"
#include "bout/coordinates.hxx"
#include "bout/field.hxx"
#include "bout/field3d.hxx"
#include "bout/fv_ops.hxx"
#include "bout/fv_ops_impl.hxx"
#include "bout/globals.hxx"
#include "bout/mesh.hxx"
#include "bout/region.hxx"
#include "bout/utils.hxx"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>

#include "fake_mesh.hxx"
#include "fake_mesh_fixture.hxx"
#include "test_extras.hxx"

using bout::globals::mesh;

using FVOpsTest = FakeMeshFixture;

TEST_F(FVOpsTest, Div_a_Grad_perp_FCI_no_coeffs) {
  EXPECT_THROW(FV::Div_a_Grad_perp_FCI::create(mesh, 1), BoutException);
}

TEST_F(FVOpsTest, Div_a_Grad_perp_FCI_coeffs) {
  static_cast<FakeMesh*>(bout::globals::mesh)
      ->setGridDataSource(new FakeGridDataSource({{"dagp_fv_XX", 1.0},
                                                  {"dagp_fv_XZ", 1.0},
                                                  {"dagp_fv_ZX", 1.0},
                                                  {"dagp_fv_ZZ", 1.0},
                                                  {"dagp_fv_volume", 1.0}}));

  auto op = FV::Div_a_Grad_perp_FCI::create(mesh, 1);
  const Field3D a{1.0}, f{1.0};
  (*op)(a, f, true);
  (*op)(a, f, false);
}

namespace {

// 5 interior cells in X, NZ in Z, one Y cell, with the coefficients of the
// Laplacian on a uniform grid sheared by 45 degrees (R = x + z, Z = z):
//   Lap f = 2 f_xx - 2 f_xz + f_zz
// The cross differences are averages over two cells, so XZ = ZX = -1/2.
+ template <int NZ>
    + class DivAGradPerpFCIFixture:public FakeMeshFixture_tmpl<7, 3, NZ> {

public:
  using Cross = FV::Div_a_Grad_perp_FCI::Cross;
  static constexpr BoutReal XX = 2.0, XZ = -0.5, ZX = -0.5, ZZ = 1.0;
  void SetUp() override {
    static_cast<FakeMesh*>(mesh)->setGridDataSource(
        new FakeGridDataSource({{"dagp_fv_XX", XX},
                                {"dagp_fv_XZ", XZ},
                                {"dagp_fv_ZX", ZX},
                                {"dagp_fv_ZZ", ZZ},
                                {"dagp_fv_volume", 1.0}}));
    op = FV::Div_a_Grad_perp_FCI::create(mesh, 1);
  }

  // A local minimum `centre` at (3, 1, 2), with its face neighbours at 1 and the
  // two corners that the centred cross term weights negatively at 10
  static Field3D minimum(BoutReal centre) {
    Field3D f{1.0};
    f.allocate();
    f(3, 1, 2) = centre;
    f(4, 1, 3) = 10.0;
    f(2, 1, 1) = 10.0;
    return f;
  }
  std::shared_ptr<FV::Div_a_Grad_perp_FCI> op;
  const Field3D a{1.0};
};

using DivAGradPerpFCITest = DivAGradPerpFCIFixture<5>;

TEST_F(DivAGradPerpFCITest, CentredIsDefault) {
  const auto f = minimum(0.5);
  for (const bool upwinding : {false, true}) {
    SCOPED_TRACE(::testing::Message() << "upwinding=" << upwinding);
    Field3D flow_x_default, flow_z_default, flow_x_centred, flow_z_centred;
    const auto result_default = (*op)(a, f, upwinding);
    const auto result_centred = (*op)(a, f, upwinding, Cross::centred());
    const auto result_default_flows =
        (*op)(a, f, flow_x_default, flow_z_default, upwinding);
    const auto result_centred_flows =
        (*op)(a, f, flow_x_centred, flow_z_centred, upwinding, Cross::centred());
    BOUT_FOR_SERIAL(i, f.getRegion("RGN_NOBNDRY")) {
      EXPECT_EQ(result_default[i], result_centred[i]);
      EXPECT_EQ(result_default_flows[i], result_centred_flows[i]);
      EXPECT_EQ(flow_x_default[i], flow_x_centred[i]);
      EXPECT_EQ(flow_z_default[i], flow_z_centred[i]);
    }
  }
}

TEST_F(DivAGradPerpFCITest, CentredCrossTermFourierMode) {
  // With constant coefficients cos(kx x + kz z) is an eigenfunction of the centred
  // operator, and the cross term contributes 2 (XZ + ZX) sin(kx) sin(kz)
  for (const BoutReal kx : {0.3, -0.7}) {
    for (const int mode : {1, 2}) {
      const BoutReal kz = TWOPI * mode / mesh->LocalNz;
      SCOPED_TRACE(::testing::Message() << "kx=" << kx << " kz=" << kz);
      Field3D f{0.0};
      BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
        f[i] = cos((kx * i.x()) + (kz * i.z()));
      }
      const BoutReal eigenvalue =
          -((4.0 * XX * SQ(sin(0.5 * kx))) + (4.0 * ZZ * SQ(sin(0.5 * kz)))
            + (2.0 * (XZ + ZX) * sin(kx) * sin(kz)));
      for (const bool upwinding : {false, true}) {
        const auto result = (*op)(a, f, upwinding);
        BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
          EXPECT_NEAR(result[i], eigenvalue * f[i], 1e-13);
        }
      }
    }
  }
}

TEST_F(DivAGradPerpFCITest, CentredDrainsMinimumLimitedDoesNot) {
  const auto f = minimum(1e-3);
  // Normal part 2*2*(1 - c) + 2*(1 - c), cross part -0.5*(10 + 10 - 1 - 1)
  EXPECT_NEAR((*op)(a, f, false, Cross::centred())(3, 1, 2), -3.006, 1e-12);
  for (const BoutReal rel_eps : {0.01, 0.1, 1.0}) {
    SCOPED_TRACE(::testing::Message() << "rel_eps=" << rel_eps);
    for (const bool upwinding : {false, true}) {
      EXPECT_GT((*op)(a, f, upwinding, Cross::limited(rel_eps))(3, 1, 2), 0.0);
    }
  }
}

TEST_F(DivAGradPerpFCITest, LimitedHasNoCrossFluxIntoEmptyCell) {
  const auto f = minimum(0.0);
  // Only the normal part remains: 2*2*1 + 2*1
  EXPECT_DOUBLE_EQ((*op)(a, f, false, Cross::limited())(3, 1, 2), 6.0);
}

TEST_F(DivAGradPerpFCITest, LimitedIsConservative) {
  // Constant near the X boundaries, so that no flux leaves the domain
  auto f = minimum(1e-3);
  f(3, 1, 0) = 0.3;
  f(3, 1, 4) = 4.0;
  for (const bool upwinding : {false, true}) {
    SCOPED_TRACE(::testing::Message() << "upwinding=" << upwinding);
    Field3D flow_x, flow_z;
    const auto result = (*op)(a, f, flow_x, flow_z, upwinding, Cross::limited());
    BoutReal integral = 0.0, magnitude = 0.0;
    BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
      integral += result[i];
      magnitude += std::abs(result[i]);
      // With unit volume the result is the difference of the returned flows.
      // These are only set inside RGN_NOBNDRY, so skip the last X cell.
      if (i.x() < mesh->xend) {
        EXPECT_NEAR(result[i], flow_x[i] - flow_x[i.xp()] + flow_z[i] - flow_z[i.zp()],
                    1e-12);
      }
    }
    EXPECT_GT(magnitude, 1.0);
    EXPECT_NEAR(integral, 0.0, 1e-12 * magnitude);
  }
}

TEST_F(DivAGradPerpFCITest, LimitedMatchesCentredForSmoothPositiveField) {
  Field3D f{0.0};
  BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
    f[i] = 10.0 + (0.01 * sin(TWOPI * (i.z() + (0.5 * i.x())) / 5.0));
  }
  const auto centred = (*op)(a, f, false, Cross::centred());
  const auto limited = (*op)(a, f, false, Cross::limited());
  BoutReal maximum = 0.0;
  BOUT_FOR_SERIAL(i, centred.getRegion("RGN_NOBNDRY")) {
    maximum = std::max(maximum, std::abs(centred[i]));
  }
  EXPECT_GT(maximum, 0.005);
  BOUT_FOR_SERIAL(i, centred.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(limited[i], centred[i], 1e-3 * maximum);
  }
}

TEST_F(DivAGradPerpFCITest, LimitedNeedsPositiveTolerance) {
  EXPECT_THROW(Cross::limited(0.0), BoutException);
  EXPECT_THROW(Cross::limited(-0.1), BoutException);
  EXPECT_NO_THROW(Cross::limited(0.3));
}

using DivAGradPerpFCIResolvedTest = DivAGradPerpFCIFixture<128>;

TEST_F(DivAGradPerpFCIResolvedTest, LimitedConverges) {
  // f = 2 + cos(k (x + z)) is bounded away from zero and has extrema in both
  // directions. Halving k on the fixed grid is equivalent to refining the grid.
  // The error is relative to the continuum operator, -(XX + ZZ + 2 (XZ + ZX)) k^2 (f - 2)
  const auto relativeError = [&](BoutReal k, Cross cross) {
    Field3D f{0.0};
    BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) { f[i] = 2.0 + cos(k * (i.x() + i.z())); }
    const auto result = (*op)(a, f, false, cross);
    const BoutReal eigenvalue = -(XX + ZZ + (2.0 * (XZ + ZX))) * SQ(k);
    BoutReal error = 0.0, maximum = 0.0;
    BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
      error = std::max(error, std::abs(result[i] - (eigenvalue * (f[i] - 2.0))));
      maximum = std::max(maximum, std::abs(eigenvalue * (f[i] - 2.0)));
    }
    return error / maximum;
  };

  // 32, 64 and 128 cells per wavelength
  std::array<BoutReal, 3> centred{}, limited{};
  for (int n = 0; n < 3; ++n) {
    const BoutReal k = TWOPI * (4 >> n) / mesh->LocalNz;
    centred[n] = relativeError(k, Cross::centred());
    limited[n] = relativeError(k, Cross::limited());
  }
  for (int n = 0; n < 2; ++n) {
    SCOPED_TRACE(::testing::Message() << "refinement " << n);
    EXPECT_NEAR(log2(centred[n] / centred[n + 1]), 2.0, 0.1);
    EXPECT_GT(log2(limited[n] / limited[n + 1]), 1.9);
  }
  // Once resolved, the limiter barely acts
  EXPECT_LT(limited[2], 3.0 * centred[2]);
}

template <int NY, int MYG>
struct PerpGrid {
  static constexpr int ny = NY;
  static constexpr int myg = MYG;
};

// Exercise a singleton Y with and without guards, and a resolved Y mesh.
template <typename Grid>
class PerpDiffusionTest : public FakeMeshFixture_tmpl<5, Grid::ny, 16, false, Grid::myg> {
public:
  void SetUp() override {
    auto* coord = mesh->getCoordinates();
    // Nonzero g23 ensures the tests also exercise the mixed Y-Z terms.
    const BoutReal cross = 0.3;
    const BoutReal determinant = 1.0 - (cross * cross);
    coord->setMetricTensorJB(
        ContravariantMetricTensor(1.0, 1.0, 1.0, 0.0, 0.0, cross),
        CovariantMetricTensor(1.0, 1.0 / determinant, 1.0 / determinant, 0.0, 0.0,
                              -cross / determinant),
        Coordinates::FieldMetric{1.0 / sqrt(determinant)}, Coordinates::FieldMetric{1.0});
    coord->setDy(Coordinates::FieldMetric{0.8}, false);
    coord->setDz(Coordinates::FieldMetric{0.7}, false);
  }

  Field3D zMode(bool vary_y_guards = false) {
    Field3D f{0.0};
    BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
      const BoutReal amplitude =
          vary_y_guards ? 1.0 + (0.25 * SQ(i.y() - mesh->ystart)) : 1.0;
      f[i] = amplitude * cos(TWOPI * i.z() / mesh->LocalNz);
    }
    return f;
  }
};

using PerpGrids = ::testing::Types<PerpGrid<1, 0>, PerpGrid<3, 1>, PerpGrid<6, 1>>;
TYPED_TEST_SUITE(PerpDiffusionTest, PerpGrids);

TYPED_TEST(PerpDiffusionTest, ZFourierMode) {
  const auto f = this->zMode(mesh->GlobalNy == 1);
  const BoutReal diffusivity = 2.5;
  const auto result = FV::Div_a_Grad_perp(Field3D{diffusivity}, f);
  const auto* coord = mesh->getCoordinates();
  BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
    // The centered periodic Z Laplacian has this exact discrete eigenvalue.
    const BoutReal eigenvalue = -4.0 * diffusivity * coord->g33()[i]
                                * SQ(sin(PI / mesh->GlobalNzNoBoundaries))
                                / SQ(coord->dz()[i]);
    EXPECT_NEAR(result[i], eigenvalue * f[i], 1e-13);
  }
}

TYPED_TEST(PerpDiffusionTest, VariableCoefficientConservesAndDissipates) {
  const auto f = this->zMode();
  Field3D a{0.0};
  Coordinates::FieldMetric jacobian{1.0};
  BOUT_FOR_SERIAL(i, a.getRegion("RGN_ALL")) {
    a[i] = 2.0 + (0.2 * i.x()) + (0.4 * cos(TWOPI * i.z() / mesh->LocalNz));
    jacobian(i.x(), i.y(), i.z()) = 1.0 + (0.1 * i.x());
  }
  auto* coord = mesh->getCoordinates();
  coord->setJ(jacobian, false);
  const auto result = FV::Div_a_Grad_perp(a, f);

  BoutReal integral = 0.0, dissipation = 0.0, expected_dissipation = 0.0;
  BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
    const BoutReal volume = coord->cell_volume()[i];
    integral += result[i] * volume;
    dissipation += f[i] * result[i] * volume;
    const BoutReal gradient = (f[i.zp()] - f[i]) / coord->dz()[i];
    expected_dissipation -=
        0.5 * (a[i] + a[i.zp()]) * coord->g33()[i] * SQ(gradient) * volume;
  }
  EXPECT_NEAR(integral, 0.0, 1e-12);
  EXPECT_LT(dissipation, -1.0);
  EXPECT_NEAR(dissipation, expected_dissipation, 1e-12);
}

using PerpResolvedYTest = PerpDiffusionTest<PerpGrid<6, 1>>;

TEST_F(PerpResolvedYTest, YFourierMode) {
  Field3D f{0.0};
  BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
    f[i] = cos(TWOPI * (i.y() - mesh->ystart) / mesh->GlobalNyNoBoundaries);
  }
  const auto result = FV::Div_a_Grad_perp(Field3D{1.0}, f);
  const auto* coord = mesh->getCoordinates();
  BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
    // The perpendicular Y coefficient in this nonorthogonal metric is nonzero.
    const BoutReal perp_yy =
        -coord->g23()[i] * coord->g_23()[i] / SQ(coord->J()[i] * coord->Bxy()[i]);
    const BoutReal eigenvalue =
        -4.0 * perp_yy * SQ(sin(PI / mesh->GlobalNyNoBoundaries)) / SQ(coord->dy()[i]);
    EXPECT_NEAR(result[i], eigenvalue * f[i], 1e-13);
  }
}

TEST_F(PerpResolvedYTest, MixedYZFourierMode) {
  const BoutReal ky = TWOPI / mesh->GlobalNyNoBoundaries;
  const BoutReal diffusivity = 2.5;
  const auto* coord = mesh->getCoordinates();
  // Reversing kz reverses the mixed contribution, leaving the pure terms unchanged.
  for (const BoutReal sign : {1.0, -1.0}) {
    SCOPED_TRACE(::testing::Message() << "Z mode sign=" << sign);
    const BoutReal kz = sign * TWOPI / mesh->GlobalNzNoBoundaries;
    Field3D f{0.0};
    BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
      // Include periodic Y guards as well as the physical cells.
      f[i] = cos(ky * (i.y() - mesh->ystart) + (kz * i.z()));
    }
    const auto result = FV::Div_a_Grad_perp(Field3D{diffusivity}, f);
    BOUT_FOR_SERIAL(i, result.getRegion("RGN_NOBNDRY")) {
      const BoutReal inverse_JB_squared = 1.0 / SQ(coord->J()[i] * coord->Bxy()[i]);
      const BoutReal perp_yy = -coord->g23()[i] * coord->g_23()[i] * inverse_JB_squared;
      const BoutReal perp_yz =
          0.5
          * (coord->g23()[i] - coord->g33()[i] * coord->g_23()[i] * inverse_JB_squared);
      // The pure terms use three-point second derivatives; the mixed term
      // uses centered first derivatives in both Y and Z.
      const BoutReal eigenvalue =
          -diffusivity
          * (4.0 * perp_yy * SQ(sin(0.5 * ky)) / SQ(coord->dy()[i])
             + 4.0 * coord->g33()[i] * SQ(sin(0.5 * kz)) / SQ(coord->dz()[i])
             + 2.0 * perp_yz * sin(ky) * sin(kz) / (coord->dy()[i] * coord->dz()[i]));
      EXPECT_NEAR(result[i], eigenvalue * f[i], 1e-13);
    }
  }
}

// Two Y guards let the parallel fluxes reconstruct their neighboring guard cell.
// Keep the existing one-guard fixture as the default for other unit tests.
template <typename Limiter>
class FVVHeatingTest : public FakeMeshFixture_tmpl<5, 20, 3, false, 2> {
public:
  struct Fields {
    Field3D density{1.0}, velocity{0.0}, wave{1.0};
  };

  Fields fields(BoutReal flow_sign, bool uniform_velocity = false) {
    Fields result;
    const int ny_physical = mesh->yend - mesh->ystart + 1;
    Coordinates::FieldMetric jacobian{1.0}, dy{1.0};
    for (int x = 0; x < mesh->LocalNx; ++x) {
      for (int y = 0; y < mesh->LocalNy; ++y) {
        const BoutReal theta = TWOPI * (y - mesh->ystart) / ny_physical;
        for (int z = 0; z < mesh->LocalNz; ++z) {
          const BoutReal phase = theta + (0.2 * x) + (0.3 * z);
          result.density(x, y, z) = 1.0 + (0.3 * cos(phase));
          result.velocity(x, y, z) =
              uniform_velocity ? 0.6 : flow_sign * (0.4 + 0.6 * sin(2.0 * phase));
          result.wave(x, y, z) = 0.8 + (0.1 * cos(phase + 0.2));
          jacobian(x, y, z) = 1.0 + (0.2 * cos(theta));
          dy(x, y, z) = 0.7 + (0.1 * sin(theta));
        }
      }
    }
    mesh->getCoordinates()->setJ(jacobian, false);
    mesh->getCoordinates()->setDy(dy, false);
    return result;
  }

  void checkEnergyBalance(bool periodic, bool fix_momentum_flux, BoutReal flow_sign) {
    static_cast<FakeMesh*>(mesh)->ix_separatrix = periodic ? mesh->LocalNx : 0;
    const auto f = fields(flow_sign);
    const auto* coord = mesh->getCoordinates();
    Field3D particle_flow, kinetic_flow;
    // The density operator fixes its physical boundary flux to midpoint n*v.
    const auto div_particle =
        FV::Div_par_mod<Limiter>(f.density, f.velocity, f.wave, particle_flow, true);
    const auto div_momentum =
        FV::Div_par_fvv<Limiter>(f.density, f.velocity, f.wave, fix_momentum_flux);
    const auto heating = FV::Div_par_fvv_heating<Limiter>(
        f.density, f.velocity, f.wave, kinetic_flow, fix_momentum_flux);

    BoutReal integrated_change = 0.0, outward = 0.0, heating_magnitude = 0.0;
    for (int x = mesh->xstart; x <= mesh->xend; ++x) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        outward += kinetic_flow(x, mesh->yend + 1, z) - kinetic_flow(x, mesh->ystart, z);
        if (!periodic) {
          // Both momentum boundary modes should give the prescribed midpoint
          // kinetic energy flux, with heating compensating their different work.
          for (int face : {mesh->ystart, mesh->yend + 1}) {
            const BoutReal n_mid =
                0.5 * (f.density(x, face - 1, z) + f.density(x, face, z));
            const BoutReal v_mid =
                0.5 * (f.velocity(x, face - 1, z) + f.velocity(x, face, z));
            const BoutReal area = face == mesh->ystart
                                      ? coord->cell_area_ylow()(x, face, z)
                                      : coord->cell_area_yhigh()(x, face - 1, z);
            EXPECT_NEAR(kinetic_flow(x, face, z),
                        0.5 * n_mid * v_mid * v_mid * v_mid * area, 1e-13);
          }
        }
        for (int y = mesh->ystart; y <= mesh->yend; ++y) {
          SCOPED_TRACE(::testing::Message()
                       << "x=" << x << " y=" << y << " z=" << z << " sign=" << flow_sign);
          const BoutReal v = f.velocity(x, y, z);
          // d(n*v^2/2)/dt = v*d(n*v)/dt - v^2*dn/dt/2, for unit mass.
          const BoutReal kinetic_rhs =
              -v * div_momentum(x, y, z) + 0.5 * v * v * div_particle(x, y, z);
          const BoutReal volume = coord->cell_volume()(x, y, z);
          // kinetic_flow is already area integrated, and is indexed at y-low.
          const BoutReal divergence =
              (kinetic_flow(x, y + 1, z) - kinetic_flow(x, y, z)) / volume;
          EXPECT_NEAR(kinetic_rhs + heating(x, y, z) + divergence, 0.0, 1e-13);
          integrated_change += (kinetic_rhs + heating(x, y, z)) * volume;
          heating_magnitude += std::abs(heating(x, y, z)) * volume;
        }
      }
    }
    EXPECT_GT(heating_magnitude, 1e-4);
    EXPECT_NEAR(integrated_change + outward, 0.0, 2e-12);
    if (periodic) {
      EXPECT_NEAR(outward, 0.0, 1e-13);
    }
  }
};

using HeatingLimiters = ::testing::Types<FV::MC, FV::MinMod, FV::Upwind>;
TYPED_TEST_SUITE(FVVHeatingTest, HeatingLimiters);

TYPED_TEST(FVVHeatingTest, PeriodicKineticAndThermalEnergyBalance) {
  this->checkEnergyBalance(true, false, 1.0);
}

TYPED_TEST(FVVHeatingTest, OpenMidpointMomentumEnergyBalance) {
  for (BoutReal sign : {1.0, -1.0}) {
    this->checkEnergyBalance(false, true, sign);
  }
}

TYPED_TEST(FVVHeatingTest, OpenReconstructedMomentumEnergyBalance) {
  for (BoutReal sign : {1.0, -1.0}) {
    this->checkEnergyBalance(false, false, sign);
  }
}

TYPED_TEST(FVVHeatingTest, UniformVelocityHasNoPeriodicHeating) {
  const auto f = this->fields(1.0, true);
  Field3D flow;
  const auto heating =
      FV::Div_par_fvv_heating<TypeParam>(f.density, f.velocity, f.wave, flow);
  BOUT_FOR_SERIAL(i, heating.getRegion("RGN_NOBNDRY")) {
    EXPECT_DOUBLE_EQ(heating[i], 0.0);
  }
}

} // namespace
