#include "gtest/gtest.h"
#include <cmath>
#include <random>
#include <type_traits>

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

#if BOUT_HAS_FFTW && !BOUT_USE_METRIC_3D
namespace {
enum class ShiftSet { Integer, Half, Fraction, Mixed, Zero, WholePeriod };
enum class FieldSet { Smooth, Positive, Signed };

template <typename Limiter, int NZ>
struct ShiftedParams {
  using limiter = Limiter;
  static constexpr int nz = NZ;
};

template <typename Params>
class ShiftedFVTest : public FakeMeshFixture_tmpl<5, 12, Params::nz, false, 2> {
public:
  using Limiter = typename Params::limiter;
  struct Fields {
    Field3D f{0.0}, v{0.0}, ws{1.0};
  };

  ShiftedFVTest() {
    auto* c = mesh->getCoordinates();
    c->setDz(Field2D{1.0 / Params::nz}, false);
    Field2D j{1.0}, dy{1.0};
    BOUT_FOR_SERIAL(i, j.getRegion("RGN_ALL")) {
      const BoutReal y = TWOPI * (i.y() - mesh->ystart) / (mesh->yend - mesh->ystart + 1);
      j[i] = 1.0 + 0.2 * cos(y);
      dy[i] = 0.7 + 0.1 * sin(y);
    }
    c->setJ(j, false);
    c->setDy(dy, false);
  }

  void shift(ShiftSet set, BoutReal offset = 0.0) {
    Field2D zs{0.0};
    const int np = mesh->yend - mesh->ystart + 1;
    const BoutReal dz = mesh->getCoordinates()->zlength()(0, 0) / Params::nz;
    const BoutReal integers[] = {1., 2., 0., 3.};
    const BoutReal fractions[] = {.3, .7, .45, .2, .55, .4, .35, .65};
    for (int x = 0; x < mesh->LocalNx; ++x) {
      BoutReal sum = offset * (x + 1);
      for (int y = 0; y < mesh->LocalNy; ++y) {
        const int k = y % np;
        BoutReal step = 0.0;
        switch (set) {
        case ShiftSet::Integer:
          step = integers[k % 4];
          break;
        case ShiftSet::Half:
          step = k % 3 == 1 ? 1.5 : 0.5;
          break;
        case ShiftSet::Fraction:
          step = 0.3;
          break;
        case ShiftSet::Mixed:
          step = fractions[k % 8] + 0.02 * x * (k % 3 - 1);
          break;
        case ShiftSet::Zero:
          break;
        case ShiftSet::WholePeriod:
          step = BoutReal(Params::nz) / np;
          break;
        }
        sum += step;
        zs(x, y) = sum * dz;
      }
    }
    mesh->getCoordinates()->setParallelTransform(std::make_unique<ShiftedMetric>(
        *mesh, CELL_CENTRE, zs, mesh->getCoordinates()->zlength()(0, 0)));
  }

  void boundaries(int separatrix) {
    static_cast<FakeMesh*>(mesh)->ix_separatrix = separatrix;
  }

  Fields fields(FieldSet set, BoutReal sign = 1.0, unsigned seed = 0) {
    Fields a;
    const int np = mesh->yend - mesh->ystart + 1;
    std::mt19937 rng(seed);
    std::uniform_real_distribution<BoutReal> random(0.0, 1.0);
    for (int x = 0; x < mesh->LocalNx; ++x) {
      for (int y = mesh->ystart; y <= mesh->yend; ++y) {
        const BoutReal yy = TWOPI * (y - mesh->ystart) / np;
        for (int z = 0; z < mesh->LocalNz; ++z) {
          const BoutReal zz = TWOPI * z / mesh->LocalNz;
          if (set == FieldSet::Smooth) {
            a.f(x, y, z) = 2.0 + 0.3 * cos(yy) + 0.025 * sin(2 * zz + yy)
                           + 0.015 * cos(3 * zz - 2 * yy);
            a.v(x, y, z) = sign * (0.6 * sin(yy + 0.2 * x) + 0.025 * sin(2 * zz + 0.3));
            a.ws(x, y, z) = 1.5 + 0.05 * cos(zz + yy);
          } else {
            const BoutReal r = random(rng);
            a.f(x, y, z) = r > 0.6 ? 1.0 : 0.0;
            if (set == FieldSet::Signed && r < 0.2) {
              a.f(x, y, z) = -1.0;
            }
            a.v(x, y, z) = sign * (2.0 * random(rng) - 1.0);
            a.ws(x, y, z) = std::abs(a.v(x, y, z)) + 0.5;
          }
        }
      }
    }
    for (auto* f : {&a.f, &a.v, &a.ws}) {
      for (int x = 0; x < mesh->LocalNx; ++x) {
        for (int y = 0; y < mesh->LocalNy; ++y) {
          if (y >= mesh->ystart && y <= mesh->yend) {
            continue;
          }
          const int sy = y < mesh->ystart ? y + np : y - np;
          for (int z = 0; z < mesh->LocalNz; ++z) {
            (*f)(x, y, z) = (*f)(x, sy, z);
          }
        }
      }
    }
    return a;
  }

  void compare(const Field3D& a, const Field3D& b, bool faces = false) {
    for (int x = mesh->xstart; x <= mesh->xend; ++x) {
      for (int y = mesh->ystart; y <= mesh->yend + (faces ? 1 : 0); ++y) {
        for (int z = 0; z < mesh->LocalNz; ++z) {
          EXPECT_NEAR(a(x, y, z), b(x, y, z), 2e-12 * (1.0 + std::abs(b(x, y, z))));
        }
      }
    }
  }
};

using ShiftedCases =
    ::testing::Types<ShiftedParams<FV::MC, 8>, ShiftedParams<FV::MC, 9>,
                     ShiftedParams<FV::MinMod, 8>, ShiftedParams<FV::MinMod, 9>,
                     ShiftedParams<FV::Upwind, 8>, ShiftedParams<FV::Upwind, 9>>;
TYPED_TEST_SUITE(ShiftedFVTest, ShiftedCases);

TYPED_TEST(ShiftedFVTest, IntegerShiftsMatchAlignedScheme) {
  using L = typename TestFixture::Limiter;
  this->shift(ShiftSet::Integer);
  for (int sep : {0, 3, 5}) {
    this->boundaries(sep);
    for (auto kind : {FieldSet::Smooth, FieldSet::Positive, FieldSet::Signed}) {
      const auto a = this->fields(kind);
      for (bool fix : {true, false}) {
        Field3D fp, rp, fk, rk;
        this->compare(FV::Div_par_mod<L>(a.f, a.v, a.ws, fp, fix),
                      FV::detail::Div_par_mod_via_aligned<L>(a.f, a.v, a.ws, rp, fix));
        this->compare(fp, rp, true);
        this->compare(FV::Div_par_fvv<L>(a.f, a.v, a.ws, fix),
                      FV::detail::Div_par_fvv_via_aligned<L>(a.f, a.v, a.ws, fix));
        this->compare(
            FV::Div_par_fvv_heating<L>(a.f, a.v, a.ws, fk, fix),
            FV::detail::Div_par_fvv_heating_via_aligned<L>(a.f, a.v, a.ws, rk, fix));
        this->compare(fk, rk, true);
      }
    }
  }
}

TYPED_TEST(ShiftedFVTest, RowAndGlobalParticleMomentumEnergyBalance) {
  using L = typename TestFixture::Limiter;
  for (auto shift : {ShiftSet::Fraction, ShiftSet::Mixed}) {
    this->shift(shift);
    for (int sep : {0, 3, 5}) {
      this->boundaries(sep);
      for (auto kind : {FieldSet::Smooth, FieldSet::Positive, FieldSet::Signed}) {
        const auto a = this->fields(kind);
        for (bool fix : {true, false}) {
          Field3D fp, fk;
          const auto dn = FV::Div_par_mod<L>(a.f, a.v, a.ws, fp, true);
          const auto dm = FV::Div_par_fvv<L>(a.f, a.v, a.ws, fix);
          const auto h = FV::Div_par_fvv_heating<L>(a.f, a.v, a.ws, fk, fix);
          const auto* c = mesh->getCoordinates();
          for (int x = mesh->xstart; x <= mesh->xend; ++x) {
            BoutReal global_n = 0.0, global_m = 0.0, global_e = 0.0, scale = 1.0;
            for (int y = mesh->ystart; y <= mesh->yend; ++y) {
              BoutReal mass = 0.0, energy = 0.0, row_scale = 1.0;
              for (int z = 0; z < mesh->LocalNz; ++z) {
                const BoutReal vol = c->cell_volume()(x, y), v = a.v(x, y, z);
                const BoutReal n = dn(x, y, z) * vol, m = dm(x, y, z) * vol;
                const BoutReal e = -v * m + 0.5 * v * v * n + h(x, y, z) * vol;
                mass += n - (fp(x, y + 1, z) - fp(x, y, z));
                energy += e + fk(x, y + 1, z) - fk(x, y, z);
                global_n += n;
                global_m += m;
                global_e += e;
                row_scale += std::abs(n) + std::abs(m) + std::abs(e)
                             + std::abs(fp(x, y, z)) + std::abs(fk(x, y, z));
              }
              EXPECT_NEAR(mass, 0.0, 1e-12 * row_scale);
              EXPECT_NEAR(energy, 0.0, 1e-12 * row_scale);
              scale += row_scale;
            }
            if (mesh->periodicY(x)) {
              EXPECT_NEAR(global_n, 0.0, 1e-12 * scale);
              EXPECT_NEAR(global_m, 0.0, 1e-12 * scale);
              EXPECT_NEAR(global_e, 0.0, 1e-12 * scale);
            } else {
              const auto n = FV::detail::shiftedNeighbours(a.f, a.v, a.ws);
              for (int face : {mesh->ystart, mesh->yend + 1}) {
                const int y = face == mesh->ystart ? face : face - 1;
                const auto& nf = face == mesh->ystart ? n.f_dn : n.f_up;
                const auto& nv = face == mesh->ystart ? n.v_dn : n.v_up;
                const int sy = face == mesh->ystart ? y - 1 : y + 1;
                const BoutReal area = face == mesh->ystart ? c->cell_area_ylow()(x, y)
                                                           : c->cell_area_yhigh()(x, y);
                BoutReal actual = 0.0, expected = 0.0;
                for (int z = 0; z < mesh->LocalNz; ++z) {
                  const BoutReal mid =
                      0.5
                      * (a.f(x, y, z)
                         + std::clamp(nf(x, y, z), n.f_min(x, sy), n.f_max(x, sy)));
                  const BoutReal vel = 0.5 * (a.v(x, y, z) + nv(x, y, z));
                  expected += 0.5 * mid * vel * vel * vel * area;
                  actual += fk(x, face, z);
                }
                EXPECT_NEAR(actual, expected, 1e-12 * scale);
              }
            }
          }
          // The particle operator also conserves with its reconstructed boundary flux.
          const auto unfixed = FV::Div_par_mod<L>(a.f, a.v, a.ws, fp, false);
          for (int x = mesh->xstart; x <= mesh->xend; ++x) {
            for (int y = mesh->ystart; y <= mesh->yend; ++y) {
              BoutReal residual = 0.0;
              for (int z = 0; z < mesh->LocalNz; ++z) {
                residual += unfixed(x, y, z) * c->cell_volume()(x, y) - fp(x, y + 1, z)
                            + fp(x, y, z);
              }
              EXPECT_NEAR(residual, 0.0, 2e-11);
            }
          }
        }
      }
    }
  }
}

TYPED_TEST(ShiftedFVTest, ZeroCellsHaveNoOutflow) {
  using L = typename TestFixture::Limiter;
  BoutReal old_violation = 0.0;
  for (auto shift : {ShiftSet::Half, ShiftSet::Mixed}) {
    this->shift(shift);
    for (int sep : {0, 5}) {
      this->boundaries(sep);
      for (BoutReal sign : {-1.0, 1.0}) {
        for (bool fix : {true, false}) {
          auto a = this->fields(FieldSet::Positive, sign, 2);
          if (fix && sep == 0) {
            for (int x = 0; x < mesh->LocalNx; ++x) {
              for (int y : {0, 1, mesh->yend + 1, mesh->yend + 2}) {
                for (int z = 0; z < mesh->LocalNz; ++z) {
                  a.f(x, y, z) = 0.0;
                }
              }
            }
          }
          Field3D flow, old_flow;
          const auto dn = FV::Div_par_mod<L>(a.f, a.v, a.ws, flow, fix);
          const auto old =
              FV::detail::Div_par_mod_via_aligned<L>(a.f, a.v, a.ws, old_flow, fix);
          BOUT_FOR_SERIAL(i, dn.getRegion("RGN_NOBNDRY")) {
            if (a.f[i] == 0.0) {
              EXPECT_LE(dn[i], 1e-12);
              old_violation = std::max(old_violation, old[i]);
            }
          }
        }
      }
    }
  }
  EXPECT_GT(old_violation, 0.05);
}

TYPED_TEST(ShiftedFVTest, MomentumArrivesOnlyWithParticles) {
  using L = typename TestFixture::Limiter;
  this->boundaries(5);
  BoutReal reference_violation = 0.0;
  for (auto shift : {ShiftSet::Half, ShiftSet::Fraction, ShiftSet::Mixed}) {
    this->shift(shift);
    for (unsigned seed : {0u, 1u, 2u, 3u}) {
      const auto a = this->fields(FieldSet::Positive, 1.0, seed);
      Field3D flow;
      const auto dn = FV::Div_par_mod<L>(a.f, a.v, a.ws, flow);
      const auto dm = FV::Div_par_fvv<L>(a.f, a.v, a.ws);
      const auto old_n =
          FV::detail::Div_par_mod_via_aligned<L>(a.f, a.v, a.ws, flow, true);
      const auto old_m = FV::detail::Div_par_fvv_via_aligned<L>(a.f, a.v, a.ws, true);
      BoutReal vmax = 0.0, mmax = 0.0;
      BOUT_FOR_SERIAL(i, a.v.getRegion("RGN_ALL")) {
        vmax = std::max(vmax, std::abs(a.v[i]));
      }
      BOUT_FOR_SERIAL(i, dm.getRegion("RGN_NOBNDRY")) {
        mmax = std::max(mmax, std::abs(dm[i]));
      }
      BOUT_FOR_SERIAL(i, dn.getRegion("RGN_NOBNDRY")) {
        if (a.f[i] == 0.0) {
          EXPECT_LE(std::abs(dm[i]), 1.5 * vmax * std::max(-dn[i], 0.0) + 1e-12 * mmax);
          reference_violation =
              std::max(reference_violation,
                       std::abs(old_m[i]) - 1.5 * vmax * std::max(-old_n[i], 0.0));
        }
      }
    }
  }
  EXPECT_GT(reference_violation, 0.05);
}

TYPED_TEST(ShiftedFVTest, TransferConservesMomentumWithTinyParticleInflow) {
  this->shift(ShiftSet::Fraction);
  Field3D target{0.0}, src_mom{0.0};
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      target(x, 4, z) = 1.0 - cos(TWOPI * z / mesh->LocalNz) + 1e-14;
    }
  }
  const auto src = FV::detail::transferFromRows(target, {1})[0];
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    src_mom(x, 3, 1) = src(x, 3, 1);
  }
  auto p = FV::detail::transferFromRows(src, {-1})[0];
  auto m = FV::detail::transferFromRows(src_mom, {-1})[0];
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    FV::detail::clipRescaleRow(p, src, x, 4, 3, &m, &src_mom);
    BoutReal ps = 0.0, ms = 0.0, pi = 0.0, mi = 0.0;
    for (int z = 0; z < mesh->LocalNz; ++z) {
      EXPECT_GE(p(x, 4, z), 0.0);
      EXPECT_LE(std::abs(m(x, 4, z)), 1.5 * p(x, 4, z) + 1e-13);
      if (p(x, 4, z) == 0.0) {
        EXPECT_EQ(m(x, 4, z), 0.0);
      }
      ps += src(x, 3, z);
      ms += src_mom(x, 3, z);
      pi += p(x, 4, z);
      mi += m(x, 4, z);
    }
    EXPECT_NEAR(ps, pi, 1e-12);
    EXPECT_NEAR(ms, mi, 1e-12);
    EXPECT_LE(std::abs(m(x, 4, 0)), 1.5 * p(x, 4, 0) + 1e-13);
  }
}

TYPED_TEST(ShiftedFVTest, TransferIsPlainShiftWhenUnconstrained) {
  this->shift(ShiftSet::Mixed);
  const auto a = this->fields(FieldSet::Smooth);
  const Field3D source_momentum = a.f * 0.7;
  auto p = FV::detail::transferFromRows(a.f, {1})[0];
  auto m = FV::detail::transferFromRows(source_momentum, {1})[0];
  const auto pp = copy(p), mm = copy(m);
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      FV::detail::clipRescaleRow(p, a.f, x, y, y + 1, &m, &source_momentum);
    }
  }
  this->compare(p, pp);
  this->compare(m, mm);
}

TYPED_TEST(ShiftedFVTest, ConstantOffsetInvariance) {
  using L = typename TestFixture::Limiter;
  for (auto set : {ShiftSet::Mixed, ShiftSet::Integer}) {
    for (int sep : {0, 3, 5}) {
      this->boundaries(sep);
      const auto a = this->fields(FieldSet::Positive);
      this->shift(set);
      Field3D fp, fk, gp, gk;
      const auto dn = FV::Div_par_mod<L>(a.f, a.v, a.ws, fp);
      const auto dm = FV::Div_par_fvv<L>(a.f, a.v, a.ws);
      const auto h = FV::Div_par_fvv_heating<L>(a.f, a.v, a.ws, fk);
      this->shift(set, 0.5);
      this->compare(dn, FV::Div_par_mod<L>(a.f, a.v, a.ws, gp));
      this->compare(dm, FV::Div_par_fvv<L>(a.f, a.v, a.ws));
      this->compare(h, FV::Div_par_fvv_heating<L>(a.f, a.v, a.ws, gk));
      this->compare(fp, gp, true);
      this->compare(fk, gk, true);
    }
  }
}

TYPED_TEST(ShiftedFVTest, UniformVelocityAndEmptyRowsHaveNoPeriodicHeating) {
  using L = typename TestFixture::Limiter;
  this->boundaries(5);
  for (auto set :
       {ShiftSet::Half, ShiftSet::Fraction, ShiftSet::Mixed, ShiftSet::WholePeriod}) {
    this->shift(set);
    for (auto kind : {FieldSet::Smooth, FieldSet::Positive}) {
      auto a = this->fields(kind);
      a.v = 0.7;
      // Keep smooth data smooth, and explicitly exercise an empty rough row.
      if (kind == FieldSet::Positive) {
        for (int x = 0; x < mesh->LocalNx; ++x) {
          for (int z = 0; z < mesh->LocalNz; ++z) {
            a.f(x, 4, z) = 0.0;
          }
        }
      }
      Field3D flow;
      const auto heat = FV::Div_par_fvv_heating<L>(a.f, a.v, a.ws, flow);
      BOUT_FOR_SERIAL(i, heat.getRegion("RGN_NOBNDRY")) {
        EXPECT_NEAR(heat[i], 0.0, 2e-13);
      }
    }
  }
  Field3D zero{0.0}, v{0.7}, ws{1.5}, flow;
  const auto h = FV::Div_par_fvv_heating<L>(zero, v, ws, flow);
  BOUT_FOR_SERIAL(i, h.getRegion("RGN_NOBNDRY")) { EXPECT_EQ(h[i], 0.0); }
}

TYPED_TEST(ShiftedFVTest, AlignedReferenceEnergyBalanceDetectsAliasing) {
  using L = typename TestFixture::Limiter;
  this->boundaries(5);
  BoutReal violation = 0.0;
  for (auto set : {ShiftSet::Fraction, ShiftSet::Mixed}) {
    this->shift(set);
    const auto a = this->fields(FieldSet::Positive, 1.0, 3);
    Field3D flow;
    const auto n = FV::detail::Div_par_mod_via_aligned<L>(a.f, a.v, a.ws, flow, true);
    const auto m = FV::detail::Div_par_fvv_via_aligned<L>(a.f, a.v, a.ws, true);
    const auto h =
        FV::detail::Div_par_fvv_heating_via_aligned<L>(a.f, a.v, a.ws, flow, true);
    BoutReal residual = 0.0;
    BOUT_FOR_SERIAL(i, n.getRegion("RGN_NOBNDRY")) {
      residual += (-a.v[i] * m[i] + 0.5 * a.v[i] * a.v[i] * n[i] + h[i])
                  * mesh->getCoordinates()->cell_volume()[i];
    }
    violation = std::max(violation, std::abs(residual));
  }
  EXPECT_GT(violation, 0.05);
}

TYPED_TEST(ShiftedFVTest, ConstantHalfCellOffsetHasNoYUniformDivergence) {
  using L = typename TestFixture::Limiter;
  this->boundaries(5);
  mesh->getCoordinates()->setJ(Field2D{1.0}, false);
  mesh->getCoordinates()->setDy(Field2D{1.0}, false);
  this->shift(ShiftSet::Zero, 0.5);
  Field3D f{1.0}, v{0.7}, ws{1.5}, fp, fk;
  BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) { f[i] += i.z() % 2 ? -0.5 : 0.5; }
  const auto dn = FV::Div_par_mod<L>(f, v, ws, fp);
  const auto dm = FV::Div_par_fvv<L>(f, v, ws);
  const auto h = FV::Div_par_fvv_heating<L>(f, v, ws, fk);
  BOUT_FOR_SERIAL(i, dn.getRegion("RGN_NOBNDRY")) {
    EXPECT_NEAR(dn[i], 0.0, 2e-13);
    EXPECT_NEAR(dm[i], 0.0, 2e-13);
    EXPECT_NEAR(h[i], 0.0, 2e-13);
  }
}

TYPED_TEST(ShiftedFVTest, SmoothFieldsAgreeWithAlignedScheme) {
  using L = typename TestFixture::Limiter;
  this->boundaries(5);
  this->shift(ShiftSet::Mixed);
  const auto a = this->fields(FieldSet::Smooth);
  Field3D flow;
  const auto dn = FV::Div_par_mod<L>(a.f, a.v, a.ws, flow);
  const auto rn = FV::detail::Div_par_mod_via_aligned<L>(a.f, a.v, a.ws, flow, true);
  const auto dm = FV::Div_par_fvv<L>(a.f, a.v, a.ws);
  const auto rm = FV::detail::Div_par_fvv_via_aligned<L>(a.f, a.v, a.ws, true);
  BoutReal en = 0.0, em = 0.0, nn = 0.0, nm = 0.0;
  BOUT_FOR_SERIAL(i, dn.getRegion("RGN_NOBNDRY")) {
    en = std::max(en, std::abs(dn[i] - rn[i]));
    em = std::max(em, std::abs(dm[i] - rm[i]));
    nn = std::max(nn, std::abs(rn[i]));
    nm = std::max(nm, std::abs(rm[i]));
  }
  EXPECT_LT(en, 0.1 * nn);
  EXPECT_LT(em, 0.1 * nm);
}

using OpenShiftedFVTest = ShiftedFVTest<ShiftedParams<FV::Upwind, 8>>;
TEST_F(OpenShiftedFVTest, BoundaryContractsForEmptyDensityAndUniformVelocity) {
  this->boundaries(0);
  this->shift(ShiftSet::Fraction);
  mesh->getCoordinates()->setJ(Field2D{1.0}, false);
  mesh->getCoordinates()->setDy(Field2D{1.0}, false);
  Field3D f{0.0}, v{1.0}, ws{2.0}, flow;
  for (int x = 0; x < mesh->LocalNx; ++x) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      f(x, mesh->yend + 1, z) = 1.0;
    }
  }
  const auto fixed = FV::Div_par_mod<FV::Upwind>(f, v, ws, flow, true);
  const auto unfixed = FV::Div_par_mod<FV::Upwind>(f, v, ws, flow, false);
  const auto fixed_heat = FV::Div_par_fvv_heating<FV::Upwind>(f, v, ws, flow, true);
  const auto unfixed_heat = FV::Div_par_fvv_heating<FV::Upwind>(f, v, ws, flow, false);
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      EXPECT_NEAR(fixed(x, mesh->yend, z), 0.5, 1e-13);
      EXPECT_LE(unfixed(x, mesh->yend, z), 0.0);
      EXPECT_NEAR(fixed_heat(x, mesh->yend, z), 0.0, 1e-13);
      EXPECT_NEAR(unfixed_heat(x, mesh->yend, z), -0.5, 1e-13);
    }
  }
}

struct DivergenceErrors {
  BoutReal n_l1, n_max, m_l1, m_max, ref_n_l1, ref_m_l1;
};
struct RestoreGlobalMesh {
  Mesh* saved_mesh = bout::globals::mesh;
  MpiWrapper* saved_mpi = bout::globals::mpi;
  ~RestoreGlobalMesh() {
    bout::globals::mesh = saved_mesh;
    bout::globals::mpi = saved_mpi;
  }
};
template <int NY, int NZ>
class ResolutionFixture : public FakeMeshFixture_tmpl<5, NY + 4, NZ, false, 2> {
  void TestBody() override {}
};

template <typename L, int N>
DivergenceErrors divergenceErrors() {
  RestoreGlobalMesh restore;
  constexpr int nz = 2 * N + 1;
  ResolutionFixture<N, nz> fixture;
  auto* c = mesh->getCoordinates();
  c->setDy(Field2D{1.0 / N}, false);
  c->setDz(Field2D{1.0 / nz}, false);
  Field2D zs{0.0};
  BOUT_FOR_SERIAL(i, zs.getRegion("RGN_ALL")) {
    zs[i] = (i.y() - mesh->ystart + 0.5) / N;
  }
  c->setParallelTransform(
      std::make_unique<ShiftedMetric>(*mesh, CELL_CENTRE, zs, c->zlength()(0, 0)));
  Field3D f{1.0}, v{0.0}, ws{1.5}, exact_n{0.0}, exact_m{0.0};
  BOUT_FOR_SERIAL(i, f.getRegion("RGN_ALL")) {
    const BoutReal y = (i.y() - mesh->ystart + 0.5) / N;
    const BoutReal alpha = BoutReal(i.z()) / nz - y;
    f[i] = 2.0 + sin(TWOPI * alpha) * cos(TWOPI * y);
    v[i] = 0.5 * cos(TWOPI * (alpha + y));
    const BoutReal fy = -TWOPI * sin(TWOPI * alpha) * sin(TWOPI * y);
    const BoutReal vy = -PI * sin(TWOPI * (alpha + y));
    exact_n[i] = fy * v[i] + f[i] * vy;
    exact_m[i] = fy * v[i] * v[i] + 2 * f[i] * v[i] * vy;
  }
  Field3D flow;
  const auto n = FV::Div_par_mod<L>(f, v, ws, flow);
  const auto m = FV::Div_par_fvv<L>(f, v, ws);
  const auto rn = FV::detail::Div_par_mod_via_aligned<L>(f, v, ws, flow, true);
  const auto rm = FV::detail::Div_par_fvv_via_aligned<L>(f, v, ws, true);
  DivergenceErrors e{};
  BoutReal volume = 0.0;
  BOUT_FOR_SERIAL(i, n.getRegion("RGN_NOBNDRY")) {
    const BoutReal vol = c->cell_volume()[i];
    const BoutReal en = std::abs(n[i] - exact_n[i]), em = std::abs(m[i] - exact_m[i]);
    e.n_l1 += en * vol;
    e.m_l1 += em * vol;
    e.n_max = std::max(e.n_max, en);
    e.m_max = std::max(e.m_max, em);
    e.ref_n_l1 += std::abs(rn[i] - exact_n[i]) * vol;
    e.ref_m_l1 += std::abs(rm[i] - exact_m[i]) * vol;
    volume += vol;
  }
  e.n_l1 /= volume;
  e.m_l1 /= volume;
  e.ref_n_l1 /= volume;
  e.ref_m_l1 /= volume;
  return e;
}

TYPED_TEST(ShiftedFVTest, ConvergesToExactDivergenceAtLimiterOrder) {
  using L = typename TestFixture::Limiter;
  const DivergenceErrors errors[] = {divergenceErrors<L, 32>(), divergenceErrors<L, 64>(),
                                     divergenceErrors<L, 128>()};
  const BoutReal ratio = std::is_same<L, FV::Upwind>::value ? 1.8 : 3.3;
  for (int k = 0; k < 3; ++k) {
    EXPECT_LE(errors[k].n_l1, 1.1 * errors[k].ref_n_l1);
    EXPECT_LE(errors[k].m_l1, 1.1 * errors[k].ref_m_l1);
    if (k > 0) {
      EXPECT_GE(errors[k - 1].n_l1 / errors[k].n_l1, ratio);
      EXPECT_GE(errors[k - 1].m_l1 / errors[k].m_l1, ratio);
      EXPECT_GE(errors[k - 1].n_max / errors[k].n_max, 1.8);
      EXPECT_GE(errors[k - 1].m_max / errors[k].m_max, 1.8);
    }
  }
}
} // namespace
#endif
