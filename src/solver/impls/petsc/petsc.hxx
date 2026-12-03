/// \file
/// Interface to PETSc solver
/// NOTE: This class needs tidying, generalising to use FieldData interface

/**************************************************************************
 * Interface to PETSc solver
 *
 **************************************************************************
 * Copyright 2010 - 2026 BOUT++ contributors
 *
 * Contact: Ben Dudson, dudson2@llnl.gov
 *
 * This file is part of BOUT++.
 *
 * BOUT++ is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * BOUT++ is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with BOUT++.  If not, see <http://www.gnu.org/licenses/>.
 *
 **************************************************************************/

#ifndef BOUT_PETSC_SOLVER_H
#define BOUT_PETSC_SOLVER_H

#include "bout/build_defines.hxx"
#include "bout/solver.hxx"

#if not BOUT_HAS_PETSC

namespace {
RegisterUnavailableSolver
    registerunavailablepetsc("petsc", "BOUT++ was not configured with PETSc");
}

#else

class PetscSolver;

#include <bout/bout_types.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/petsc_preconditioner.hxx>
#include <bout/petsclib.hxx>
#include <bout/vector2d.hxx>
#include <bout/vector3d.hxx>

#include <petsc.h>
#include <petscksp.h>
#include <petscmat.h>
#include <petscsnes.h>
#include <petscts.h>

#include <vector>

namespace {
RegisterSolver<PetscSolver> registersolverpetsc("petsc");
}

class PetscSolver : public Solver {
public:
  PetscSolver(Options* opts = nullptr);
  ~PetscSolver();

  int init() override;
  int run() override;

  // These functions used internally (but need to be public)

  /// Convert solver coordinates into the physical variables used by the model.
  ///
  /// This applies any active solver-space transforms, for example variable
  /// scaling or ``asinh`` variables, before the model RHS is evaluated.
  PetscErrorCode toPhysicalState(Vec x, Vec physical_x);

  /// Evaluate the bare model RHS in physical variables.
  ///
  /// This loads ``x`` into the BOUT++ evolving fields, calls ``run_rhs()``, and
  /// stores the resulting derivatives in ``f`` without applying solver-space
  /// transforms.
  PetscErrorCode raw_rhs(BoutReal t, Vec x, Vec f, bool linear);
  /// Evaluate the RHS in solver coordinates.
  ///
  /// This maps ``x`` into physical variables, calls ``raw_rhs()``, then
  /// transforms the derivatives back into the coordinate system used internally by
  /// SNES.
  PetscErrorCode rhs(BoutReal t, Vec udata, Vec dudata, bool linear);
  /// Residual calculation.
  PetscErrorCode formFunction(Vec U, Vec F);
  /// Calculate the bare model RHS in physical variables
  PetscErrorCode formFunctionRaw(Vec U, Vec DU);
  /// Calculate the RHS in solver coordinates
  PetscErrorCode formFunctionScaled(Vec U, Vec DU);
  /// Wrapper for the preconditioner
  PetscErrorCode pre(Vec x, Vec y);

  // Call back functions that need to access internal state
  friend PetscErrorCode PetscMonitor(TS, PetscInt, PetscReal, Vec, void* ctx);

  friend PetscErrorCode solver_ijacobian(TS, BoutReal, Vec, Vec, PetscReal shift, Mat J,
                                         Mat Jpre, void* ctx);

  // Wrapper around TSComputeIJacobianDefaultColor that saves the shift
  // This is used to compute the Jacobian using coloring with SUNDIALS TS method.
  friend PetscErrorCode solver_ijacobian_color(TS ts, PetscReal t, Vec U, Vec Udot,
                                               PetscReal shift, Mat J, Mat B, void* ctx);

  // Compute a time-step using the PID solver. For use with TSPSEUDO.
  friend PetscErrorCode pid_timestep(TS ts, PetscReal* newdt, void* ctx);

  /// Getter for the 2-norm of the last evaluation of the RHS function
  BoutReal residualNorm() const { return global_residual; }

  /// Save a diagnostic Jacobian if enabled by ``solver:save_jacobian``.
  ///
  /// ``system`` exports the Jacobian used directly by SNES. ``scaled`` and ``rhs``
  /// build throwaway coloring Jacobians for diagnostics only.
  void maybeExportJacobian(Mat system_jacobian, Vec x_solver);

private:
  /// Rescale state (u) so that all quantities are around 1. If
  /// quantities are near zero then RTOL is used.
  PetscErrorCode rescale();
  /// Build and save a diagnostic Jacobian of the requested kind.
  void saveDiagnosticJacobian(bout::JacobianExportKind kind, Vec x_solver);
  /// Write the matrix and shared JSON metadata for one diagnostic Jacobian.
  void exportMatrixAndMetadata(bout::JacobianExportKind kind, Mat jacobian);

  BoutReal shift; ///< Shift (alpha) parameter from TS
  Vec state;
  BoutReal ts_time; ///< Internal PETSc timestepper time

  PetscLib lib; ///< Handles initialising, finalising PETSc

  Vec u{nullptr};     ///< PETSc solution vector
  TS ts{nullptr};     ///< PETSc timestepper object
  SNES snes{nullptr}; ///< PETSc nonlinear solver object
  KSP ksp{nullptr};   ///< PETSc linear solver
  Mat Jmf{nullptr};   ///< Matrix Free Jacobian
  Mat Jfd{nullptr}; ///< Finite Difference Jacobian (brute-force, when not using coloring)
  PetscPreconditioner
      petsc_preconditioner; ///< Coloring-based FD Jacobian + MatFDColoring

  BoutReal next_output; ///< When the monitor should be called next

  bool interpolate; ///< Interpolate to regular times?

  bool diagnose;    ///< If true, print some information about current stage
  bool user_precon; ///< Use user-supplied preconditioning function?

  BoutReal atol; ///< Absolute tolerance
  BoutReal rtol; ///< Relative tolerance
  BoutReal stol; ///< Convergence tolerance

  int nlocal; ///< Number of variables on local processor
  int maxnl;  ///< Maximum nonlinear iterations per SNES solve
  int maxf; ///< Maximum number of function evaluations allowed in the solver (default: 10000)
  int maxl; ///< Maximum linear iterations

  BoutReal timestep_factor_on_failure;

  std::string ts_type;          ///< PETSc TS time solver type
  std::string adapt_type;       ///< TSAdaptType timestep adaptation
  std::string snes_type;        ///< PETSc SNES nonlinear solver type
  std::string ksp_type;         ///< PETSc KSP linear solver type
  std::string pc_type;          ///< Preconditioner type
  std::string pc_hypre_type;    ///< Hypre preconditioner type
  std::string line_search_type; ///< Line search type

  /// Target number of nonlinear iterations for the PID controller.
  /// This can be non-integer to push timestep more aggressively
  BoutReal target_its;
  BoutReal max_timestep;

  BoutReal kP; ///< (0.6 - 0.8) Proportional parameter (main response to current step)
  BoutReal kI; ///< (0.2 - 0.4) Integral parameter (smooths history of changes)
  BoutReal kD; ///< (0.1 - 0.3) Derivative (dampens oscillation - optional)
  bool pid_consider_failures; ///< Reduce timestep increases if recent solves have failed
  BoutReal recent_failure_rate; ///< Rolling average of recent failure rate
  BoutReal last_failure_weight; ///< 1 / number of recent solves

  BoutReal nl_its_prev;
  BoutReal nl_its_prev2;

  BoutReal pid(BoutReal timestep, int nl_its, BoutReal max_dt); ///< Updates the timestep

  bool matrix_free;          ///< Use matrix free Jacobian
  bool matrix_free_operator; ///< Use matrix free Jacobian in the operator?
  int lag_jacobian;          ///< Re-use Jacobian
  bool jacobian_persists; ///< Re-use Jacobian and preconditioner across nonlinear solves
  bool use_coloring;      ///< Use matrix coloring
  void updateColoring();  ///< Updates the coloring using Jfd

  bool kspsetinitialguessnonzero; ///< Set initial guess to non-zero

  BoutReal start_timestep;
  int mxstep;

  Vec f{nullptr};                      ///< Vector to store result of evaluating RHS
  Field3D local_residual{0.0};         ///< Residual of Field3D quantities in each cell
  Field2D local_residual_2d{0.0};      ///< Residual of Field2D quantities in each cell
  BoutReal global_residual{0.0};       ///< Global residual measure
  Field3D local_residual_prev{0.0};    ///< Previous Field3D local residuals
  Field2D local_residual_2d_prev{0.0}; ///< Previous Field2D local residuals
  BoutReal global_residual_prev{0.0};  ///< Previous global residual

  /// Calculate per-cell and global residuals given an input system
  /// state 'x'. Note that this shouldn't actually be necessary when
  /// running TSPSEUDO because the data is already calculated in
  /// PETSc, but it is not accessible. As such we have to do a bunch
  /// of extra RHS-evaluations!
  ///
  /// FIXME: Can I just retrieve the answer from rhs_vec, set in init()
  PetscErrorCode updateResiduals(BoutReal t, Vec x);

  bool scale_vars;    ///< Scale individual variables?
  int rescale_period; ///< How many nonlinear solves before rescaling variables
  BoutReal
      rescale_threshold; //< How much change in the state there should be before rescaling
  int steps_since_rescale = 0;
  BoutReal change_since_rescale = 0.;
  Vec var_scaling_factors; ///< Factors to multiply variables when passing to user
  Vec scaled_u;            ///< The values passed to the user RHS

  bool asinh_vars; ///< Evolve asinh(vars) to compress magnitudes while preserving signs
  const BoutReal asinh_scale = 1e-5; // Scale below which asinh response becomes ~linear

  bool save_jacobian; ///< Save Jacobian diagnostics to ``datadir``?
  bout::JacobianExportKind
      jacobian_export_kind; ///< Export ``system``, ``scaled``, or ``rhs`` Jacobian
};

#endif // BOUT_HAS_PETSC

#endif // BOUT_PETSC_SOLVER_H
