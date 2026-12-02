/*
 * LaplaceXZ implementation using PETSc
 *
 * Ben Dudson, October 2015
 *
 * Based on:
 * PETSc example of reusing preconditioner matrix (in Fortran):
 * http://www.mcs.anl.gov/petsc/petsc-current/src/ksp/ksp/examples/tutorials/ex6f.F.html
 */

#include "laplacexz-petsc.hxx"
#include "bout/build_defines.hxx"

#if BOUT_HAS_PETSC // Requires PETSc

#include <bout/assert.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/coordinates.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/globalindexer.hxx>
#include <bout/invert/laplacexz.hxx>
#include <bout/operatorstencil.hxx>
#include <bout/options.hxx>
#include <bout/output.hxx>
#include <bout/petsc_interface.hxx>
#include <bout/petsclib.hxx>
#include <bout/region.hxx>
#include <bout/sys/timer.hxx>

#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {
auto set_stencil(const Mesh& mesh) {
  OperatorStencil<IndPerp> stencil;
  const IndexOffset<IndPerp> zero;
  // Start with a square stencil 1-point wide
  const std::set offsets = {
      // clang-format off
      zero.xm().zp(), zero.zp(), zero.xp().zp(),
      zero.xm(),      zero,      zero.xp(),
      zero.xm().zm(), zero.zm(), zero.xp().zm(),
      // clang-format on
  };

  const std::vector offsetsVec(offsets.begin(), offsets.end());
  stencil.add(
      [&mesh](IndPerp ind) -> bool {
        return (mesh.xstart <= ind.x() && ind.x() <= mesh.xend
                and (mesh.zstart <= ind.z() && ind.z() <= mesh.zend));
      },
      offsetsVec);

  // Add inner X boundary
  if (mesh.firstX()) {
    const auto boundary = mesh.xstart - 1;
    stencil.add([boundary](IndPerp ind) -> bool { return ind.x() == boundary; },
                {zero, zero.xp()});
  }
  // Add outer X boundary
  if (mesh.lastX()) {
    const auto boundary = mesh.xend + 1;
    stencil.add([boundary](IndPerp ind) -> bool { return ind.x() == boundary; },
                {zero, zero.xm()});
  }

  stencil.add([]([[maybe_unused]] IndPerp ind) -> bool { return true; }, {zero});
  return stencil;
}

} // namespace

LaplaceXZpetsc::LaplaceXZpetsc(Mesh* m, Options* opt, const CELL_LOC loc)
    : LaplaceXZ(m, opt, loc), lib(opt == nullptr ? &(Options::root()["laplacexz"]) : opt),
      indexConverter(
          std::make_shared<GlobalIndexer<FieldPerp>>(localmesh, set_stencil(*localmesh))),
      coefs_set(false) {

  /* Constructor: LaplaceXZpetsc
   * Purpose:     - Setting inversion solver options
   *              - Setting the solver method
   *              - Setting the preconditioner
   *              - Allocating memory to the matrix A (not expanded in memory)
   *              - Allocating memory to the vectors x and b in Ax=b
   */
  /* A note about the boundary condition:
   * ====================================
   * NOTE: All boundaries are currently implemented half between grid points
   *
   * We set the inner boundary first in the x-array in Ax=b, and the outer
   * boundary last in the x-array (z is periodic)
   *
   * The problem at the inner boundaries will be set by
   *
   * A_{0,j}x_{0,j} + A_{1,j}x_{1,j} = b_{0,j}
   *
   * Where the indices denote the indicies in the physical grid, and NOT in
   * the matrix. I.e. the first index refers to the x-index in the grid, and
   * the second index refers to the z-index in the grid.
   * The problem at the outer boundaries will be set by
   *
   * A_{xend,j}x_{xend,j} + A_{xend+1,j}x_{xend+1,j} = b_{xend_1,j}
   *
   * Determining the boundary conditions:
   * ====================================
   * Using x_BC at the value at the boundary, and k as the x index
   *
   * 2nd order dirichlet:
   * --------------------
   * 0.5*x_{k,j} + 0.5*x_{k+1,j} = x_BC
   * x_BC will be calculated from the grid points of the input "in" (given to
   * LaplaceXZpetsc::solve) so
   * 0.5*x_{k,j} + 0.5*x_{k+1,j} = 0.5*in_{k,j} + 0.5*in_{k+1,j}
   * which we will write as
   *
   * x_{k,j} + x_{k+1,j} = in_{k,j} + in_{k+1,j}
   *
   * 2nd order neumann:
   * --------------------
   * -(1/dx)*(x_{k,j}) + (1/dx)*x_{k+1,j} = x_BC
   * x_BC will be calculated from the grid points of the input "in" (given to
   * LaplaceXZpetsc::solve) so
   *   -(1/dx)*(x_{k,j}) + (1/dx)*x_{k+1,j}
   * = -(1/dx)*(in_{k,j}) + (1/dx)*in_{k+1,j}
   * which we will write as
   *
   * x_{0,j} - x_{1,j} = in_{0,j} - in_{1,j}
   * - x_{end-1,j} + x_{end,j} = - in_{end-1,j} + in_{end,j}
   *
   * Notice the change of sign for the inner boundary, which ensures that the
   * boundary part of main diagonal in the matrix A remains positive
   *
   * Specification through ghost point:
   * ----------------------------------
   * If options are set to use the ghost points of the input, we simply use
   * x_{k,j} = in_{k,j}
   *
   * Defualt behaviour:
   * =================-
   * If the boundary flags are not:
   * - xin & xout will be set to 2nd order dirichlet as described above
   *
   * Current implementations:
   * ========================
   * INVERT_AC_GRAD - As "2nd order neumann", but with 0 at the RHS
   * INVERT_SET     - As "Specifiaction through ghost points", where "in" is
   *                  given by x0
   * INVERT_RHS     - As "Specifiaction through ghost points", where "in" is
   *                  given by b
   */

  if (opt == nullptr) {
    // If no options supplied, use default
    opt = &(Options::root())["laplacexz"];
  }

  // Getting the boundary flags
  OPTION(opt, inner_boundary_flags, 0);
  OPTION(opt, outer_boundary_flags, 0);
#if CHECK > 0
  // Checking flags are set to something which is not implemented
  // This is done binary (which is possible as each flag is a power of 2)
  if (inner_boundary_flags & ~implemented_boundary_flags) {
    throw BoutException("Attempted to set LaplaceXZ inversion boundary flag that is not "
                        "implemented in petsc_laplace.cxx");
  }
  if (outer_boundary_flags & ~implemented_boundary_flags) {
    throw BoutException("Attempted to set LaplaceXZ inversion boundary flag that is not "
                        "implemented in petsc_laplace.cxx");
  }
  if (localmesh->periodicX) {
    throw BoutException("LaplacePetsc does not work with periodicity in the x direction "
                        "(localmesh->PeriodicX == true). Change boundary conditions or "
                        "use serial-tri or cyclic solver instead");
  }
#endif

  reuse_limit = (*opt)["reuse_limit"]
                    .doc("How many solves can the preconditioner be reused?")
                    .withDefault(100);
  reuse_count = reuse_limit + 1; // So re-calculates first time

  // Convergence Parameters. Solution is considered converged if |r_k| < max( rtol * |b| , atol )
  // where r_k = b - Ax_k. The solution is considered diverged if |r_k| > dtol * |b|.

  const BoutReal rtol = (*opt)["rtol"].doc("Relative tolerance").withDefault(1e-5);
  const BoutReal atol =
      (*opt)["atol"]
          .doc("Absolute tolerance. The solution is considered converged if |Ax-b| "
               "< max( rtol * |b| , atol )")
          .withDefault(1e-10);
  const BoutReal dtol =
      (*opt)["dtol"]
          .doc("The solution is considered diverged if |Ax-b| > dtol * |b|")
          .withDefault(1e3);
  const int maxits = (*opt)["maxits"].doc("Maximum iterations").withDefault(100000);

  // Get KSP Solver Type
  const std::string ksptype =
      (*opt)["ksptype"].doc("KSP solver type").withDefault("gmres");

  // Get PC type
  const std::string pctype =
      (*opt)["pctype"].doc("Preconditioner type").withDefault("none");

  const std::string factor_package =
      (*opt)["factor_package"]
          .doc("Package to use in preconditioner. Passed to PCFactorSetMatSolver")
          .withDefault("petsc");

  // Get MPI communicator
  MPI_Comm comm = localmesh->getXZcomm();

  for (int y = localmesh->ystart; y <= localmesh->yend; y++) {
    //////////////////////////////////////////////////
    // Declare KSP Context
    KSP ksp;
    BOUT_DO_PETSC(KSPCreate(comm, &ksp));

    // Set KSP type
    BOUT_DO_PETSC(KSPSetType(ksp, ksptype.c_str()));
    // Set KSP tolerances
    BOUT_DO_PETSC(KSPSetTolerances(ksp, rtol, atol, dtol, maxits));

    // Set KSP preconditioner
    PC pc;
    BOUT_DO_PETSC(KSPGetPC(ksp, &pc));
    BOUT_DO_PETSC(PCSetType(pc, pctype.c_str()));
#if PETSC_VERSION_GE(3, 9, 0)
    BOUT_DO_PETSC(PCFactorSetMatSolverType(pc, factor_package.c_str()));
#else
    BOUT_DO_PETSC(PCFactorSetMatSolverPackage(pc, factor_package.c_str()));
#endif

    lib.setOptionsFromInputFile(ksp);

    /// Add to slice vector
    slice.emplace_back(y, PetscMatrix<FieldPerp>(indexConverter),
                       PetscMatrix<FieldPerp>(indexConverter), ksp);
  }
}

LaplaceXZpetsc::~LaplaceXZpetsc() {

  PetscBool petsc_is_finalised;
  BOUT_DO_PETSC(PetscFinalized(&petsc_is_finalised));

  for (auto& it : slice) {
    if (!petsc_is_finalised) {
      // PetscFinalize may already have destroyed this object
      BOUT_DO_PETSC(KSPDestroy(&it.ksp));
    }
  }
}

void LaplaceXZpetsc::setCoefs(const Field3D& A, const Field3D& B) {
  /* Function: LaplaceXZpetsc::setCoefs
   * Purpose:  - Set the matrix coefficients in the matrix MatA (member data)
   *             in Ax=b
   *             NOTE: Do not confuse the matrix A with the input coefficient A
   *                   referring to A in div(A grad_perp(B)) + Bf = b
   *
   * Input
   * Ain       - The A coefficient in div(A grad_perp(B)) + Bf = b
   * Bin       - The B coefficient in div(A grad_perp(B)) + Bf = b
   */

  ASSERT1(A.getMesh() == localmesh);
  ASSERT1(B.getMesh() == localmesh);
  ASSERT1(A.getLocation() == location);
  ASSERT1(B.getLocation() == location);

#if CHECK > 0
  // Checking flags are set to something which is not implemented
  // This is done binary (which is possible as each flag is a power of 2)
  if (inner_boundary_flags & ~implemented_boundary_flags) {
    throw BoutException("Attempted to set LaplaceXZ inversion boundary flag that is not "
                        "implemented in petsc_laplace.cxx");
  }
  if (outer_boundary_flags & ~implemented_boundary_flags) {
    throw BoutException("Attempted to set LaplaceXZ inversion boundary flag that is not "
                        "implemented in petsc_laplace.cxx");
  }
#endif
  Timer timer("invert");
  // Set coefficients

  // Each Y slice is handled as a separate set of matrices and KSP context
  for (auto& it : slice) {
    // Get Y index
    const int y = it.yindex;

    ////////////////////////////////////////////////
    // Set matrix elements
    //
    // (1/J) d/dx ( A * J * g11 d/dx ) + (1/J) d/dz ( A * J * g33 d/dz ) + B
    const Coordinates* coords = localmesh->getCoordinates(location);

    for (const auto& index : indexConverter->getRegionNobndry()) {
      const auto i = A.indexAt(index.x(), y, index.z());
      const auto ixm = i.xm();
      const auto ixp = i.xp();
      const auto izm = i.zm();
      const auto izp = i.zp();

      // stencil entries
      PetscScalar c{0.0};
      PetscScalar xm{0.0};
      PetscScalar xp{0.0};
      PetscScalar zm{0.0};
      PetscScalar zp{0.0};
      // Diagonal entries
      PetscScalar xpzp{0.0};
      PetscScalar xpzm{0.0};
      PetscScalar xmzp{0.0};
      PetscScalar xmzm{0.0};

      // XX component
      {
        // Metrics on x+1/2 boundary
        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[ixp]);
        const BoutReal g11 = 0.5 * (coords->g11()[i] + coords->g11()[ixp]);
        const BoutReal dx = 0.5 * (coords->dx()[i] + coords->dx()[ixp]);
        const BoutReal Acoef = 0.5 * (A[i] + A[ixp]);

        const BoutReal val = Acoef * J * g11 / (coords->J()[i] * dx * coords->dx()[i]);
        xp = val;
        c -= val;
      }

      {
        // Metrics on x-1/2 boundary
        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[ixm]);
        const BoutReal g11 = 0.5 * (coords->g11()[i] + coords->g11()[ixm]);
        const BoutReal dx = 0.5 * (coords->dx()[i] + coords->dx()[ixm]);
        const BoutReal Acoef = 0.5 * (A[i] + A[ixm]);

        const BoutReal val = Acoef * J * g11 / (coords->J()[i] * dx * coords->dx()[i]);
        xm = val;
        c -= val;
      }

      // ZZ component
      {
        // Metrics on z+1/2 boundary
        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[izp]);
        const BoutReal g33 = 0.5 * (coords->g33()[i] + coords->g33()[izp]);
        const BoutReal dz = 0.5 * (coords->dz()[i] + coords->dz()[izp]);
        const BoutReal Acoef = 0.5 * (A[i] + A[izp]);

        const BoutReal val = Acoef * J * g33 / (coords->J()[i] * dz * dz);
        zp = val;
        c -= val;
      }
      {
        // Metrics on z-1/2 boundary
        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[izm]);
        const BoutReal g33 = 0.5 * (coords->g33()[i] + coords->g33()[izm]);
        const BoutReal dz = 0.5 * (coords->dz()[i] + coords->dz()[izm]);
        const BoutReal Acoef = 0.5 * (A[i] + A[izm]);

        const BoutReal val = Acoef * J * g33 / (coords->J()[i] * dz * dz);
        zm = val;
        c -= val;
      }

      // XZ components
      // (1/J) d/dx ( A * J * g13 d/dz )
      {
        //
        // x+1/2
        //
        //     --o------x--
        //       |      |        z
        //       |   c  -> flux  ^
        //       |      |        |
        //     --o------x--       -> x
        //
        //   Taking derivative in z (between corners marked x)
        //   so metrics at (x+1/2,z)

        // Metrics
        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[ixp]);
        const BoutReal g13 = 0.5 * (coords->g13()[i] + coords->g13()[ixp]);
        const BoutReal dz = 0.5 * (coords->dz()[i] + coords->dz()[ixp]);
        const BoutReal Acoef = 0.5 * (A[i] + A[ixp]);

        const BoutReal val = Acoef * J * g13 / (coords->J()[i] * dz * coords->dx()[i]);

        // This val coefficient is multiplied by the (x+1/2,z+1/2) corner
        // and (x+1/2,z-1/2) corner

        // (x+1/2,z+1/2)
        //xp += 0.25 * val;  Note cancels
        xpzp += 0.25 * val;
        zp += 0.25 * val;
        //c += 0.25 * val;   Note cancels

        // (x+1/2,z-1/2)
        //xp -= 0.25 * val;  Note cancels
        xpzm -= 0.25 * val;
        zm -= 0.25 * val;
        //c -= 0.25 * val;   Note cancels
      }
      {
        //
        // x-1/2
        //
        //     --x------o--
        //       |      |        z
        //  flux ->  c  |        ^
        //       |      |        |
        //     --x------o--       -> x
        //
        //   Taking derivative in z (between corners marked x)
        //   so metrics at (x-1/2,z)

        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[ixm]);
        const BoutReal g13 = 0.5 * (coords->g13()[i] + coords->g13()[ixm]);
        const BoutReal dz = 0.5 * (coords->dz()[i] + coords->dz()[ixm]);
        const BoutReal Acoef = 0.5 * (A[i] + A[ixm]);

        const BoutReal val = -Acoef * J * g13 / (coords->J()[i] * dz * coords->dx()[i]);

        // (x+1/2,z+1/2)
        xpzp += 0.25 * val;
        zp += 0.25 * val;

        // (x+1/2,z-1/2)
        xpzm -= 0.25 * val;
        zm -= 0.25 * val;
      }

      // ZX components
      // (1/J) d/dz ( A * J * g13 d/dx )
      {
        // z+1/2
        //
        //         flux
        //           ^
        //     --x---|--x--
        //       |      |        z
        //       |   c  |        ^
        //       |      |        |
        //     --o------o--       -> x
        //
        //   Taking derivative in x (between corners marked x)
        //   so metrics at (x,z+1/2)

        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[izp]);
        const BoutReal g13 = 0.5 * (coords->g13()[i] + coords->g13()[izp]);
        const BoutReal dx = 0.5 * (coords->dx()[i] + coords->dx()[izp]);
        const BoutReal Acoef = 0.5 * (A[i] + A[izp]);

        const BoutReal val = Acoef * J * g13 / (coords->J()[i] * dx * coords->dz()[i]);

        // (x+1/2,z+1/2)
        //zp += 0.25 * val;  Note cancels
        xpzp += 0.25 * val;
        xp += 0.25 * val;
        //c += 0.25 * val;   Note cancels

        // (x-1/2,z+1/2)
        //zp -= 0.25 * val;  Note cancels
        //c -= 0.25 * val;   Note cancels
        xm -= 0.25 * val;
        xmzp -= 0.25 * val;
      }
      {
        // z-1/2
        //
        //     --o------o--
        //       |      |        z
        //       |   c  |        ^
        //       |   ^  |        |
        //     --x---|--x--       -> x
        //          flux
        //
        //   Taking derivative in x (between corners marked x)
        //   so metrics at (x,z-1/2)

        const BoutReal J = 0.5 * (coords->J()[i] + coords->J()[izm]);
        const BoutReal g13 = 0.5 * (coords->g13()[i] + coords->g13()[izm]);
        const BoutReal dx = 0.5 * (coords->dx()[i] + coords->dx()[izm]);
        const BoutReal Acoef = 0.5 * (A[i] + A[izm]);

        const BoutReal val = -Acoef * J * g13 / (coords->J()[i] * dx * coords->dz()[i]);

        // (x+1/2,z-1/2)
        xpzm += 0.25 * val;
        xp += 0.25 * val;

        // (x-1/2,z+1/2)
        xm -= 0.25 * val;
        xmzm -= 0.25 * val;
      }

      // B term
      c += B[i];

      /////////////////////////////////////////////////
      // Now have a 9-point stencil for the Laplacian
      //
      // o------o------o------o
      // | xmzp |  zp  | xpzp |
      // o------o------o------o
      // |  xm  |  c   |  xp  |
      // o------o------o------o
      // | xmzm |  zm  | xpzm |
      // o------o------o------o
      //
      {
        const auto ixp = index.xp();
        const auto ixm = index.xm();
        it.MatA(index, index) = c;
        it.MatA(index, ixp) = xp;
        it.MatA(index, ixm) = xm;
        it.MatA(index, index.zp()) = zp;
        it.MatA(index, index.zm()) = zm;
        it.MatA(index, ixp.zp()) = xpzp;
        it.MatA(index, ixp.zm()) = xpzm;
        it.MatA(index, ixm.zp()) = xmzp;
        it.MatA(index, ixm.zm()) = xmzm;
      }
    }

    ////////////////////////////////////////////////
    // Inner X boundary (see note about BC in LaplaceXZ constructor)
    if (localmesh->firstX()) {
      if (inner_boundary_flags & INVERT_AC_GRAD) {
        // Neumann 0
        /* NOTE: Sign of the elements are opposite of what one might expect,
         *       see note about BC in LaplaceXZ constructor for more details
         */
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          it.MatA(index, index) = 1.0;
          it.MatA(index, index.xp()) = -1.0;
        }
      } else if ((inner_boundary_flags & INVERT_SET)
                 || (inner_boundary_flags & INVERT_RHS)) {
        // Setting BC from x0
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          it.MatA(index, index) = 1.0;
          it.MatA(index, index.xp()) = 0.0;
        }
      } else {
        // Default: Dirichlet on inner x boundary
        /* NOTE: Sign of the elements are opposite of what one might expect,
         *       see note about BC in LaplaceXZ constructor for more details
         */
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          it.MatA(index, index) = 0.5;
          it.MatA(index, index.xp()) = 0.5;
        }
      }
    }

    ////////////////////////////////////////////////
    // Outer X boundary (see note about BC in LaplaceXZ constructor)
    if (localmesh->lastX()) {
      if (outer_boundary_flags & INVERT_AC_GRAD) {
        // Neumann 0
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          it.MatA(index, index) = 1.0;
          it.MatA(index, index.xm()) = -1.0;
        }
      } else if ((outer_boundary_flags & INVERT_SET)
                 || (outer_boundary_flags & INVERT_RHS)) {
        // Setting BC from x0
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          it.MatA(index, index) = 1.0;
          it.MatA(index, index.xm()) = 0.0;
        }
      } else {
        //Default: Dirichlet on outer X boundary
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          it.MatA(index, index) = 0.5;
          it.MatA(index, index.xm()) = 0.5;
        }
      }
    }

    it.MatA.assemble();
  }

  // Increase reuse count
  reuse_count++;
  if (reuse_count > reuse_limit) {
    // Reuse limit exceeded. Reset count
    reuse_count = 0;

    // Modifying preconditioner matrix
    for (auto& it : slice) {
      // Copy matrix into preconditioner
      it.MatP = it.MatA;
    }

    // Set operators
    for (auto& it : slice) {
      // Note: This is a hack to force update of the preconditioner matrix
      BOUT_DO_PETSC(KSPSetOperators(it.ksp, *it.MatA.get(), *it.MatP.get()));
    }
  } else {
    for (auto& it : slice) {
      /// Reuse the preconditioner, even if the operator changes
      BOUT_DO_PETSC(KSPSetReusePreconditioner(it.ksp, PETSC_TRUE));
    }
  }

  coefs_set = true;
}

Field3D LaplaceXZpetsc::solve(const Field3D& b, const Field3D& x0) {
  /* Function: LaplaceXZpetsc::solve
   * Purpose:  - Set the values of b in  Ax=b
   *           - Set the initial guess x0, and use this for x in  Ax=b
   *           - Solve Ax=b for x
   *           - Recast x to a Field3D
   *
   * Input
   * bin       - The b to be used in Ax=b
   * x0in      - The initial guess x0 to be used in Ax=b
   *
   * Output
   * result    - The solved x (returned as a Field3D) in the matrix problem Ax=b
   */

  ASSERT1(b.getMesh() == localmesh);
  ASSERT1(x0.getMesh() == localmesh);
  ASSERT1(b.getLocation() == location);
  ASSERT1(x0.getLocation() == location);

  if (!coefs_set) {
    throw BoutException("LaplaceXZpetsc: solve called before setCoefs");
  }

  Timer timer("invert");

  Field3D result{emptyFrom(b)};

  for (auto& it : slice) {
    /// Get y index
    const int y = it.yindex;

    PetscVector<FieldPerp> xs(sliceXZ(x0, y), indexConverter);
    PetscVector<FieldPerp> bs(sliceXZ(b, y), indexConverter);

    /// Specify non-zero starting guess for solution (from input x0)
    BOUT_DO_PETSC(KSPSetInitialGuessNonzero(it.ksp, PETSC_TRUE));

    //////////////////////////
    // Load initial guess x0 into xs and rhs into bs

    // Inner X boundary (see note about BC in LaplaceXZ constructor)
    if (localmesh->firstX()) {
      if (inner_boundary_flags & INVERT_AC_GRAD) {
        // Neumann 0
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = 0.0;
        }
      } else if (inner_boundary_flags & INVERT_SET) {
        // Setting BC from x0
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = x0[i.xp()];
        }
      } else if (inner_boundary_flags & INVERT_RHS) {
        // Setting BC from b
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = b[i.xp()];
        }
      } else {
        // Default: Neumann on inner x boundary
        BOUT_FOR(index, indexConverter->getRegionInnerX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = x0[i] - x0[i.xp()];
        }
      }
    }

    // Outer X boundary (see note about BC in LaplaceXZ constructor)
    if (localmesh->lastX()) {
      if (outer_boundary_flags & INVERT_AC_GRAD) {
        // Neumann 0
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = 0.0;
        }
      } else if (outer_boundary_flags & INVERT_SET) {
        // Setting BC from x0
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = x0[i];
        }
      } else if (outer_boundary_flags & INVERT_RHS) {
        // Setting BC from b
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = b[i];
        }
      } else {
        //Default: Dirichlet on outer X boundary
        BOUT_FOR(index, indexConverter->getRegionOuterX()) {
          const auto i = x0.indexAt(index.x(), y, index.z());
          xs(index) = x0[i];
          bs(index) = 0.5 * (x0[i.xm()] + x0[i]);
        }
      }
    }

    // Assemble RHS and trial solution Vectors
    bs.assemble();
    xs.assemble();

    //////////////////////////
    // Solve the system

    BOUT_DO_PETSC(KSPSolve(it.ksp, *bs.get(), *xs.get()));

    // Check if the solve converged
    KSPConvergedReason reason;
    BOUT_DO_PETSC(KSPGetConvergedReason(it.ksp, &reason));

    if (reason <= 0) {
      throw BoutException("LaplaceXZ failed to converge. Reason {} ({:d})",
                          KSPConvergedReasons[reason], static_cast<int>(reason));
    }

    //////////////////////////
    // Copy data into result
    result = xs.toField().setIndex(y);
  }

  return result;
}

#endif // BOUT_HAS_PETSC
