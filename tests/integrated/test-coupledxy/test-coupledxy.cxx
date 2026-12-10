// SPDX-License-Identifier: LGPL-3.0-or-later
#include <bout/boundary_region.hxx>
#include <bout/bout.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/field.hxx>
#include <bout/field2d.hxx>
#include <bout/field_factory.hxx>
#include <bout/globals.hxx>
#include <bout/invert/coupledxy.hxx>
#include <bout/options.hxx>
#include <bout/region.hxx>

#include <exception>
#include <iostream>
#include <vector>

namespace {
bool solutionMatches(const Field2D& solution, const auto& expected) {
  return max(abs(solution - expected), true, "RGN_NOBNDRY") < 1e-10;
}

void check(CoupledXY& solver, int fields, BoutReal diagonal) {
  auto& mesh = *bout::globals::mesh;
  const auto& interior = mesh.getRegion2D("RGN_NOBNDRY");
  solver.setCoefs(fields, [&](CoupledXY::Matrix& matrix) {
    BOUT_FOR_SERIAL(i, interior) {
      for (int f = 0; f < fields; ++f) {
        matrix.add(i, f, f, diagonal);
        matrix.add(i, f, f, 1.0); // Contributions to the same entry accumulate
        matrix.add(i, f, (f + 1) % fields,
                   {0.5, solver.isUnknown(i.xm()) ? -0.2 : 0.0, 0.0, 0.0,
                    solver.isUnknown(i.yp()) ? 0.3 : 0.0});
      }
    }
  });
  for (const BoutReal amplitude : {0.0, 1.5, -0.7}) {
    std::vector<Field2D> exact;
    std::vector<Field2D> rhs;
    for (int f = 0; f < fields; ++f) {
      exact.emplace_back(0.0);
      rhs.emplace_back(0.0);
      BOUT_FOR_SERIAL(i, interior) {
        exact[f][i] = amplitude
                      * (1 + f + mesh.getGlobalXIndex(i.x())
                         - ((f + 1) * mesh.getGlobalYIndex(i.y())));
      }
      mesh.communicate(exact[f]);
    }
    for (int f = 0; f < fields; ++f) {
      const auto& other = exact[(f + 1) % fields];
      BOUT_FOR_SERIAL(i, interior) {
        rhs[f][i] = ((diagonal + 1.0) * exact[f][i]) + (0.5 * other[i]);
        if (solver.isUnknown(i.xm())) {
          rhs[f][i] -= 0.2 * other[i.xm()];
        }
        if (solver.isUnknown(i.yp())) {
          rhs[f][i] += 0.3 * other[i.yp()];
        }
      }
    }
    const auto solution = solver.solve(rhs);
    for (int f = 0; f < fields; ++f) {
      if (!solutionMatches(solution[f], exact[f])) {
        throw BoutException("Incorrect CoupledXY solution for field {}", f);
      }
    }
    if (!(solver.relativeResidual() < 1e-11)) {
      throw BoutException("Incorrect CoupledXY residual");
    }
  }
}

/// Per-cell block [[2, 1], [1, d]] with d = 0: nonsingular, but A[1, 1] is a
/// structural zero. ILU and LU need the diagonal entry in the sparsity pattern.
void checkZeroDiagonal(CoupledXY& solver) {
  auto& mesh = *bout::globals::mesh;
  const auto& interior = mesh.getRegion2D("RGN_NOBNDRY");
  solver.setCoefs(2, [&](CoupledXY::Matrix& matrix) {
    BOUT_FOR_SERIAL(i, interior) {
      matrix.add(i, 0, 0, 2.0);
      matrix.add(i, 0, 1, 1.0);
      matrix.add(i, 1, 0, 1.0);
    }
  });
  // u = 2, v = -3 gives r_u = 1, r_v = 2
  const auto solution = solver.solve({Field2D{1.0}, Field2D{2.0}});
  const bool u_correct = solutionMatches(solution[0], 2.0);
  const bool v_correct = solutionMatches(solution[1], -3.0);
  if (!u_correct || !v_correct) {
    throw BoutException("Incorrect CoupledXY solution with a zero diagonal block");
  }
}

/// With accept_iteration_limit the last iterate is returned; otherwise the solve
/// throws. ksp_max_it = 1 without a preconditioner cannot converge here.
void checkIterationLimit() {
  auto& mesh = *bout::globals::mesh;
  auto assemble = [&](CoupledXY& solver) {
    solver.setCoefs(1, [&](CoupledXY::Matrix& matrix) {
      BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOBNDRY")) {
        CoupledXY::Stencil w{4.0};
        const auto neighbours = CoupledXY::points(i);
        for (const auto side :
             {CoupledXY::xm, CoupledXY::xp, CoupledXY::ym, CoupledXY::yp}) {
          w.at(side) = solver.isUnknown(neighbours.at(side)) ? -1.0 : 0.0;
        }
        matrix.add(i, 0, 0, w);
      }
    });
  };
  const Field2D rhs =
      FieldFactory::get()->create2D("1 + x*sin(y)", Options::getRoot(), &mesh);

  auto accepting = CoupledXY::create(nullptr, &Options::root()["coupledxy_limit"]);
  assemble(*accepting);
  accepting->solve({rhs});
  if (!(accepting->relativeResidual() > 1e-6)) {
    throw BoutException("Iteration-limit test converged; it cannot detect anything");
  }

  auto throwing = CoupledXY::create(nullptr, &Options::root()["coupledxy_limit_throw"]);
  assemble(*throwing);
  try {
    throwing->solve({rhs});
  } catch (const BoutException&) {
    return;
  }
  throw BoutException("CoupledXY did not throw at the iteration limit");
}
} // namespace

int main(int argc, char** argv) {
  if (BoutInitialise(argc, argv) != 0) {
    return 1;
  }
  int status = 0;
  try {
    auto solver = CoupledXY::create();
    check(*solver, 2, 4.0);
    check(*solver, 2, 6.0); // Replace the coefficients at fixed block size
    check(*solver, 3, 5.0);
    // PETSc's default preconditioner (block Jacobi with ILU)
    auto saddle = CoupledXY::create(nullptr, &Options::root()["coupledxy_saddle"]);
    checkZeroDiagonal(*saddle);
    checkIterationLimit();
  } catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    status = 1;
  }
  BoutFinalise();
  return status;
}
