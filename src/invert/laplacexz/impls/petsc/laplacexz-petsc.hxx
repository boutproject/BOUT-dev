/************************************************************
 * Perpendicular Laplacian inversion using PETSc
 *
 *
 ************************************************************/

class LaplaceXZpetsc;

#ifndef BOUT_LAPLACEXZ_PETSC_H
#define BOUT_LAPLACEXZ_PETSC_H

#include "bout/build_defines.hxx"
#include "bout/invert/laplacexz.hxx"

#if not BOUT_HAS_PETSC

namespace {
RegisterUnavailableLaplaceXZ
    registerlaplacexzpetsc("petsc", "BOUT++ was not configured with PETSc");
}

#else

#include <bout/bout_types.hxx>
#include <bout/field3d.hxx>
#include <bout/fieldperp.hxx>
#include <bout/globalindexer.hxx>
#include <bout/petsc_interface.hxx>
#include <bout/petsclib.hxx>

#include <vector>
namespace {
RegisterLaplaceXZ<LaplaceXZpetsc> registerlaplacexzpetsc{"petsc"};
}

class Field2D;

class LaplaceXZpetsc : public LaplaceXZ {
public:
  LaplaceXZpetsc(Mesh* m = nullptr, Options* options = nullptr,
                 CELL_LOC loc = CELL_CENTRE);
  LaplaceXZpetsc(const LaplaceXZpetsc&) = default;
  LaplaceXZpetsc(LaplaceXZpetsc&&) = delete;
  LaplaceXZpetsc& operator=(const LaplaceXZpetsc&) = default;
  LaplaceXZpetsc& operator=(LaplaceXZpetsc&&) = delete;
  ~LaplaceXZpetsc() override;

  void setCoefs(const Field3D& A, const Field3D& B) override;

  void setCoefs(const Field2D& A, const Field2D& B) override {
    setCoefs(Field3D(A), Field3D(B));
  }

  /*!
   * Solve Laplacian in X-Z
   */
  Field3D solve(const Field3D& b, const Field3D& x0) override;

private:
  PetscLib lib; ///< Requires PETSc library
  IndexerPtr<FieldPerp> indexConverter;

  /*!
   * Data for a single Y slice
   */
  struct YSlice {
    int yindex;                  /// Y index
    PetscMatrix<FieldPerp> MatA; ///< Matrix to be inverted
    PetscMatrix<FieldPerp> MatP; ///< Matrix for preconditioner
    KSP ksp;                     ///< Krylov Subspace solver context
  };
  std::vector<YSlice> slice;

  int reuse_limit; ///< How many times can the preconditioner be reused?
  int reuse_count; ///< How many times has it been reused?

  bool coefs_set; ///< Have coefficients been set?

#if CHECK > 0
  /// Currently implemented flags
  static const int implemented_boundary_flags = INVERT_AC_GRAD + INVERT_SET + INVERT_RHS;
#endif

  int inner_boundary_flags; ///< Flags to set inner boundary condition
  int outer_boundary_flags; ///< Flags to set outer boundary condition

  /// Return true if \p flag is set for the inner boundary condition
  bool isInnerBoundaryFlagSet(int flag) const {
    return (inner_boundary_flags & flag) != 0;
  }
  /// Return true if \p flag is set for the outer boundary condition
  bool isOuterBoundaryFlagSet(int flag) const {
    return (outer_boundary_flags & flag) != 0;
  }
};

#endif // BOUT_HAS_PETSC
#endif // BOUT_LAPLACEXZ_PETSC_H
