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

#include "bout/build_defines.hxx"
#include "bout/field3d.hxx"
#include "bout/petsclib.hxx"

#if BOUT_HAS_PETSC

#include "petsc.hxx"

#include <bout/assert.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/globals.hxx>
#include <bout/msg_stack.hxx>
#include <bout/output.hxx>
#include <bout/petsc_interface.hxx>
#include <bout/solver.hxx>
#include <bout/unused.hxx>
#include <bout/utils.hxx>

#include <petsc.h>
#include <petscerror.h>
#include <petscistypes.h>
#include <petscmat.h>
#include <petscpc.h>
#include <petscsnes.h>
#include <petscsys.h>
#include <petscsystypes.h>
#include <petscts.h>
#include <petscvec.h>

#ifndef PETSC_UNLIMITED
// Introduced in PETSc 3.22
#define PETSC_UNLIMITED (-3)
#endif

namespace {
// PETSc callback function for matrix-free preconditioner
PetscErrorCode snesPCapply(PC pc, Vec x, Vec y) {
  // Get the context
  void* ctx = nullptr;
  PetscCall(PCShellGetContext(pc, &ctx));
  // Run the preconditioner
  PetscFunctionReturn(static_cast<PetscSolver*>(ctx)->pre(x, y));
}

// PETSc callback function, that evaluates the nonlinear
// function being integrated by TS.
PetscErrorCode solver_rhs(TS UNUSED(ts), BoutReal t, Vec globalin, Vec globalout,
                          void* f_data) {
  PetscFunctionBegin;
  auto* s = static_cast<PetscSolver*>(f_data);
  s->rhs(t, globalin, globalout, false);
  PetscFunctionReturn(0);
}

// Form function for use with SUNDIALS.
// This is needed because SNESTSFormFunction is not available
// PETSc error: No method snesfunction for TS of type sundials
PetscErrorCode solver_form_function(void* UNUSED(dummy), Vec U, Vec F, void* f_data) {
  PetscFunctionBegin;
  auto* s = static_cast<PetscSolver*>(f_data);
  s->formFunction(U, F);
  PetscFunctionReturn(0);
}

PetscErrorCode FormRawFunctionForColoring(void* UNUSED(snes), Vec U, Vec DU, void* ctx) {
  return static_cast<PetscSolver*>(ctx)->formFunctionRaw(U, DU);
}

PetscErrorCode FormScaledFunctionForColoring(void* UNUSED(snes), Vec U, Vec DU,
                                             void* ctx) {
  return static_cast<PetscSolver*>(ctx)->formFunctionScaled(U, DU);
}

} // namespace

// Compute a time-step using the PID solver. For use with TSPSEUDO.
PetscErrorCode pid_timestep(TS ts, PetscReal* newdt, void* ctx) {
  PetscFunctionBegin;
  // Call default implementation to perform necessary updates between timesteps
  TSPseudoTimeStepDefault(ts, newdt, ctx);
  auto* s = static_cast<PetscSolver*>(ctx);
  PetscReal timestep;
  TSGetTimeStep(s->ts, &timestep);
  int nl_its;
  SNESGetIterationNumber(s->snes, &nl_its);
  // Don't update dt if the first step
  if (nl_its == 0) {
    (*newdt) = timestep;
    PetscFunctionReturn(0);
  };
  (*newdt) = s->pid(timestep, nl_its, s->max_timestep);
  PetscFunctionReturn(0);
}

// Compute IJacobian = dF/dU + a dF/dUdot
// This is a dummy matrix that saves the shift.
// The shift is later used in the matrix-free preconditioner
PetscErrorCode solver_ijacobian(TS, BoutReal, Vec, Vec, PetscReal shift, Mat J, Mat Jpre,
                                void* ctx) {
  auto* solver = static_cast<PetscSolver*>(ctx);
  solver->shift = shift;

  PetscCall(MatAssemblyBegin(Jpre, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(Jpre, MAT_FINAL_ASSEMBLY));
  if (J != Jpre) {
    PetscCall(MatAssemblyBegin(J, MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(J, MAT_FINAL_ASSEMBLY));
  }

  PetscFunctionReturn(0);
}

PetscErrorCode solver_ijacobian_color(TS ts, PetscReal t, Vec U, Vec Udot,
                                      PetscReal shift, Mat J, Mat B, void* ctx) {
  auto* solver = static_cast<PetscSolver*>(ctx);
  solver->shift = shift;

  PetscErrorCode err =
      TSComputeIJacobianDefaultColor(ts, t, U, Udot, shift, J, B, nullptr);
  solver->maybeExportJacobian(B, U);
  return err;
}

// This function is called by the TS object every internal timestep
// It is responsible for triggering interpolation and output at
// the output time interval.
PetscErrorCode PetscMonitor(TS ts, PetscInt UNUSED(step), PetscReal t, Vec X, void* ctx) {
  PetscFunctionBegin;

  auto* s = static_cast<PetscSolver*>(ctx);

  // SNES failure counter is only reset when TSSolve is called
  static PetscInt prev_snes_failures = 0;
  PetscInt snes_failures;
  TSGetSNESFailures(s->ts, &snes_failures);
  snes_failures -= prev_snes_failures;
  prev_snes_failures += snes_failures;

  // Rolling average of recent failures
  s->recent_failure_rate *= 1. - s->last_failure_weight;
  for (int i = 0; i < snes_failures; ++i) {
    s->recent_failure_rate += s->last_failure_weight;
    s->recent_failure_rate += 1. - s->last_failure_weight;
  }

  PetscReal timestep;
  if (s->scale_vars or s->diagnose) {
    s->updateResiduals(t, X);
    TSGetTimeStep(s->ts, &timestep);
  }

  if (s->scale_vars) {
    // FIXME: I think this is where the updates SHOULD go, although in SnesSolver they actually go after assessing for rescaling
    s->change_since_rescale += s->global_residual * timestep;
    ++(s->steps_since_rescale);
    if (s->change_since_rescale > s->rescale_threshold
        or s->steps_since_rescale == s->rescale_period) {
      PetscCall(s->rescale());
      s->change_since_rescale = 0.;
      s->steps_since_rescale = 0;
    }
  }

  if (s->diagnose) {
    // Print diagnostic information.
    // Using the same format at the SNES solver

    SNESConvergedReason reason;
    SNESGetConvergedReason(s->snes, &reason);

    // Get number of iterations
    int nl_its;
    SNESGetIterationNumber(s->snes, &nl_its);
    int lin_its;
    SNESGetLinearSolveIterations(s->snes, &lin_its);

    output.print("\r"); // Carriage return for printing to screen
    output.write("Time: {}, timestep: {}, nl iter: {}, lin iter: {}, reason: {}", t,
                 timestep, nl_its, lin_its, static_cast<int>(reason));
    if (snes_failures > 0) {
      output.write(", SNES failures: {}", snes_failures);
    }
    output.write("\n");
    output.write("    Residual: {}\n", s->global_residual);
  }

  if (t < s->next_output) {
    // Not reached output time yet => return
    PetscFunctionReturn(0);
  }

  PetscReal tfinal;
  static int i = 0;

#if PETSC_VERSION_GE(3, 8, 0)
  PetscCall(TSGetMaxTime(ts, &tfinal));
#else
  PetscCall(TSGetDuration(ts, nullptr, &tfinal));
#endif

  // Duplicate the solution vector X into a work vector
  Vec interpolatedX;
  PetscCall(VecDuplicate(X, &interpolatedX));

  // The internal timestepper may have stepped over multiple output times
  while (s->next_output <= t && s->next_output <= tfinal) {
    BoutReal output_time = t;
    if (s->interpolate) {
      // FIXME: Not all TS methods support interpolation (e.g., pseudo doesn't). Should we implement this ourself instad?
      int ierr = TSInterpolate(ts, s->next_output, interpolatedX);
      if (ierr != PETSC_SUCCESS) {

        throw BoutException("This PETSc TS does not support interpolation. Use a "
                            "different method or set solver:interpolate=false");
      }
      output_time = s->next_output;
    }

    // Place the interpolated values into the global variables
    const PetscScalar* x;
    PetscCall(VecGetArrayRead(interpolatedX, &x));
    s->load_vars(const_cast<BoutReal*>(x));
    PetscCall(VecRestoreArrayRead(interpolatedX, &x));

    if (s->call_monitors(output_time, ++i, s->getNumberOutputSteps()) != 0) {
      PetscFunctionReturn(1);
    }

    s->next_output = output_time + s->getOutputTimestep();
  }

  // Done with vector, so destroy it
  PetscCall(VecDestroy(&interpolatedX));

  PetscFunctionReturn(0);
}

PetscSolver::PetscSolver(Options* opts)
    : Solver(opts), interpolate((*options)["interpolate"]
                                    .doc("Interpolate to regular output times?")
                                    .withDefault(true)),
      diagnose(
          (*options)["diagnose"].doc("Enable some diagnostic output").withDefault(false)),
      user_precon((*options)["user_precon"]
                      .doc("Use user-supplied preconditioning function?")
                      .withDefault(false)),
      atol((*options)["atol"].doc("Absolute tolerance").withDefault(1.0e-12)),
      rtol((*options)["rtol"].doc("Relative tolerance").withDefault(1.0e-5)),
      stol((*options)["stol"]
               .doc("Convergence tolerance in terms of the norm of the change in "
                    "the solution between steps")
               .withDefault(1e-8)),
      maxnl((*options)["max_nonlinear_iterations"]
                .doc("Maximum number of nonlinear iterations per SNES solve")
                .withDefault(50)),
      maxf((*options)["maxf"]
               .doc("Maximum number of function evaluations per SNES solve")
               .withDefault(10000)),
      maxl((*options)["maxl"].doc("Maximum number of linear iterations").withDefault(20)),
      timestep_factor_on_failure((*options)["timestep_factor_on_failure"]
                                     .doc("Multiply timestep on convergence failure")
                                     .withDefault(0.5)),
      // FIXME: Should this be restricted to the types for which we actually provide enough information?
      ts_type((*options)["ts_type"].doc("PETSc time integrator type").withDefault("bdf")),
      adapt_type((*options)["adapt_type"]
                     .doc("PETSc TSAdaptType timestep adaptation method")
                     .withDefault("basic")),
      snes_type((*options)["snes_type"]
                    .doc("PETSc nonlinear solver method to use")
                    .withDefault("newtonls")),
      ksp_type((*options)["ksp_type"]
                   .doc("Linear solver type. By default let PETSc decide (gmres)")
                   .withDefault("default")),
      pc_type(
          (*options)["pc_type"]
              .doc("Preconditioner type. By default lets PETSc decide (ilu or bjacobi)")
              .withDefault("default")),
      pc_hypre_type((*options)["pc_hypre_type"]
                        .doc("hypre preconditioner type: euclid, pilut, parasails, "
                             "boomeramg, ams, ads")
                        .withDefault("pilut")),
      line_search_type((*options)["line_search_type"]
                           .doc("Line search type: basic, bt, l2, cp, nleqerr")
                           .withDefault("default")),
      target_its((*options)["target_its"].doc("Target snes iterations").withDefault(7)),
      max_timestep((*options)["max_timestep"].doc("Maximum timestep").withDefault(1e37)),
      kP((*options)["kP"].doc("Proportional PID parameter").withDefault(0.7)),
      kI((*options)["kI"].doc("Integral PID parameter").withDefault(0.3)),
      kD((*options)["kD"].doc("Derivative PID parameter").withDefault(0.2)),
      pid_consider_failures(
          (*options)["pid_consider_failures"]
              .doc("Reduce timestep increases if recent solves have failed")
              .withDefault<bool>(false)),
      last_failure_weight((*options)["last_failure_weight"]
                              .doc("Weighting of last timestep in recent failure rate")
                              .withDefault(0.1)),
      matrix_free((*options)["matrix_free"]
                      .doc("Use matrix free Jacobian?")
                      .withDefault<bool>(false)),
      matrix_free_operator((*options)["matrix_free_operator"]
                               .doc("Use matrix free Jacobian-vector operator?")
                               .withDefault<bool>(false)),
      lag_jacobian((*options)["lag_jacobian"]
                       .doc("Re-use the Jacobian this number of SNES iterations")
                       .withDefault(50)),
      jacobian_persists(
          (*options)["jacobian_persists"]
              .doc("Re-use Jacobian and preconditioner across nonlinear solves")
              .withDefault<bool>(true)),
      use_coloring((*options)["use_coloring"]
                       .doc("Use matrix coloring to calculate Jacobian?")
                       .withDefault<bool>(true)),
      kspsetinitialguessnonzero((*options)["kspsetinitialguessnonzero"]
                                    .doc("Set the initial guess to be non-zero")
                                    .withDefault<bool>(false)),
      start_timestep((*options)["start_timestep"]
                         .doc("Initial internal timestep (defaults to output timestep)")
                         .withDefault(getOutputTimestep())),
      mxstep(
          (*options)["mxstep"].doc("Number of steps between outputs").withDefault(500)),
      scale_vars((*options)["scale_vars"]
                     .doc("Scale variables to be order unity?")
                     .withDefault<bool>(false)),
      rescale_period(
          (*options)["rescale_period"]
              .doc("Number of iterations before recalculating variable scaling")
              .withDefault<int>(30)),
      rescale_threshold((*options)["rescale_threshold"]
                            .doc("How much change their should be in the norm of the "
                                 "state, before rescaling")
                            .withDefault<BoutReal>(100.)),
      asinh_vars((*options)["asinh_vars"]
                     .doc("Apply asinh() to all variables?")
                     .withDefault<bool>(false)),
      save_jacobian((*options)["save_jacobian"]
                        .doc("Save PETSc Jacobian diagnostics to datadir")
                        .withDefault<bool>(false)),
      jacobian_export_kind((*options)["jacobian_export_kind"]
                               .doc("Which Jacobian to save: system, scaled, or rhs")
                               .withDefault(bout::JacobianExportKind::system)) {}

PetscSolver::~PetscSolver() {
  VecDestroy(&u);
  VecDestroy(&f);
  MatDestroy(&Jfd);
  MatDestroy(&Jmf);
  TSDestroy(&ts);
}

void PetscSolver::exportMatrixAndMetadata(bout::JacobianExportKind kind, Mat jacobian) {
  Solver::writeOnceJacobianMetadata("petsc");
  Solver::writeJacobianMatrix(kind, jacobian);
}

void PetscSolver::saveDiagnosticJacobian(bout::JacobianExportKind kind, Vec x_solver) {
  PetscPreconditioner diagnostic_preconditioner;
  Field3D index = globalIndex(0);
  BOUT_DO_PETSC(diagnostic_preconditioner.createJacobianPattern(
      index, *options, nlocal, n2Dvars(), n3Dvars(), BoutComm::get()));

  if (kind == bout::JacobianExportKind::rhs) {
    BOUT_DO_PETSC(
        diagnostic_preconditioner.updateColoring(FormRawFunctionForColoring, this));
  } else {
    BOUT_DO_PETSC(
        diagnostic_preconditioner.updateColoring(FormScaledFunctionForColoring, this));
  }

  Vec x_evaluate = x_solver;
  Vec physical_x{nullptr};
  if (kind == bout::JacobianExportKind::rhs) {
    BOUT_DO_PETSC(VecDuplicate(x_solver, &physical_x));
    BOUT_DO_PETSC(toPhysicalState(x_solver, physical_x));
    x_evaluate = physical_x;
  }

  Mat diagnostic_jacobian = diagnostic_preconditioner.jacobian();
  BOUT_DO_PETSC(MatZeroEntries(diagnostic_jacobian));
  BOUT_DO_PETSC(SNESComputeJacobianDefaultColor(snes, x_evaluate, diagnostic_jacobian,
                                                diagnostic_jacobian,
                                                diagnostic_preconditioner.coloring()));
  exportMatrixAndMetadata(kind, diagnostic_jacobian);

  if (physical_x != nullptr) {
    BOUT_DO_PETSC(VecDestroy(&physical_x));
  }
}

void PetscSolver::maybeExportJacobian(Mat system_jacobian, Vec x_solver) {
  if (!save_jacobian) {
    return;
  }

  if (jacobian_export_kind == bout::JacobianExportKind::system) {
    exportMatrixAndMetadata(jacobian_export_kind, system_jacobian);
    return;
  }

  saveDiagnosticJacobian(jacobian_export_kind, x_solver);
}

/**************************************************************************
 * Initialise
 **************************************************************************/

int PetscSolver::init() {

  Solver::init();
  ASSERT0(!scale_vars);

  nlocal = getLocalN(); // Number of evolving variables on this processor

  // Get total problem size
  int neq;
  if (bout::globals::mpi->MPI_Allreduce(&nlocal, &neq, 1, MPI_INT, MPI_SUM,
                                        BoutComm::get())
      != 0) {
    throw BoutException("MPI_Allreduce failed!");
  }

  output_info.write("\t3d fields = {:d}, 2d fields = {:d} neq={:d}, local_N={:d}\n",
                    n3Dvars(), n2Dvars(), neq, nlocal);

  // Create a vector to contain the state
  PetscCall(VecCreate(BoutComm::get(), &u));
  PetscCall(VecSetSizes(u, nlocal, PETSC_DECIDE));
  PetscCall(VecSetFromOptions(u));

  // Create a vector to contain the RHS
  PetscCall(VecDuplicate(u, &f));

  if (scale_vars) {
    // Storage for var factors, one per evolving variable
    PetscCall(VecDuplicate(u, &var_scaling_factors));
    // Set all factors to 1 to start with
    PetscCall(VecSet(var_scaling_factors, 1.0));
    // Storage for scaled 'x' state vectors
    PetscCall(VecDuplicate(u, &scaled_u));
  } else if (asinh_vars) {
    PetscCall(VecDuplicate(u, &scaled_u));
  }

  // TODO: Use things like TSSetPostStep or related functions to apply column scaling, change Jacobian lagging, etc.

  // Save initial state to PETSc Vec
  BoutReal* udata; // Pointer to data array in vector u.
  PetscCall(VecGetArray(u, &udata));
  save_vars(udata);
  PetscCall(VecRestoreArray(u, &udata));

  // Create timestepper
  PetscCall(TSCreate(BoutComm::get(), &ts));
  PetscCall(TSSetProblemType(ts, TS_NONLINEAR));
  PetscCall(TSSetType(ts, ts_type.c_str()));
  PetscCall(TSSetApplicationContext(ts, this));

  // Set user provided RHSFunction
  // Need to duplicate the solution vector for the residual
  Vec rhs_vec;
  PetscCall(VecDuplicate(u, &rhs_vec));
  PetscCall(TSSetRHSFunction(ts, rhs_vec, solver_rhs, this));

  // TODO: Properly use all of TSSetRHSFunction, TSSetIFunction,
  // TSSetIJacobian, TSSetRHSJacobian? If doing this, I think I'd need
  // to make some sort of decision about how to split up the operator,
  // which we've been avoiding and might not be generalisable.

  TSAdapt adapt;
  PetscCall(TSGetAdapt(ts, &adapt));
  PetscCall(TSAdaptSetScaleSolveFailed(adapt, timestep_factor_on_failure));

  if (ts_type != TSPSEUDO) {
    // Set up adaptive time-stepping
    PetscCall(TSAdaptSetType(adapt, adapt_type.c_str()));

    // Set default absolute/relative tolerances
    // Note: Vector atol and rtol not given
    PetscCall(TSSetTolerances(ts, atol, nullptr, rtol, nullptr));
    if (ts_type == TSSUNDIALS) {
#if PETSC_HAVE_SUNDIALS2
      // The PETSc interface to SUNDIALS' CVODE
      TSSundialsSetType(ts, SUNDIALS_BDF);
      TSSundialsSetTolerance(ts, atol, rtol);
#else
      throw BoutException(
          "PETSc was not built with SUNDIALS. Reconfigure and build PETSc "
          "with --download-sundials");
#endif
    }
  } else {
    //PetscCall(TSPseudoSetTimeStep(ts, TSPseudoTimeStepDefault, nullptr));
    PetscCall(TSPseudoSetTimeStep(ts, pid_timestep, this));
    nl_its_prev = target_its;
    nl_its_prev2 = target_its;
    PetscCall(TSSetTolerances(ts, atol, nullptr, rtol, nullptr));
    // FIXME: Is there a way to set fatol, frtol programmatically? See petsclib.cxx:48
    // FIXME: Call TSPseudoSetTimeStepIncrement
    // FIXME: Call TSPseudoIncrementDtFromInitialDt to choose how to increment time step
    // FIXME: Set a max timestep using TSPseudoSetMaxTimeStep? (There seems to be no way to limit this for non-pseudo)
    // FIXME: What is pseudo_monitor for and do I need it?
  }

  // Initial time of the simulation state
  PetscCall(TSSetTime(ts, simtime));
  next_output = simtime;

  PetscCall(TSSetTimeStep(ts, start_timestep));

  // Total number of steps
  PetscInt total_steps = mxstep * getNumberOutputSteps();
  // Final output time
  PetscReal tfinal = simtime + (getNumberOutputSteps() * getOutputTimestep());
  output.write("\tSet total_steps {:d}, tfinal {:g}, simtime {:g}\n", total_steps, tfinal,
               simtime);

#if PETSC_VERSION_GE(3, 8, 0)
  PetscCall(TSSetMaxSteps(ts, total_steps));
  PetscCall(TSSetMaxTime(ts, tfinal));
#else
  PetscCall(TSSetDuration(ts, total_steps, tfinal));
#endif

  // Allow TS to recover from SNES failures
  PetscCall(TSSetMaxSNESFailures(ts, PETSC_UNLIMITED));

  if (ts_type != TSPSEUDO) {
    // Recover from step rejections
    PetscCall(TSSetMaxStepRejections(ts, PETSC_UNLIMITED));
  } else {
    // In some version of PETSc, TSPseudo doesn't support unlimited failures.
    PetscCall(TSSetMaxStepRejections(ts, 50));
  }

  // Set the current solution
  PetscCall(TSSetSolution(ts, u));
  // Allow TS to step over the final time
  // Note: This does not affect intermediate outputs, that
  //       are always interpolated (in PetscMonitor)
  if (interpolate) {
    PetscCall(TSSetExactFinalTime(ts, TS_EXACTFINALTIME_INTERPOLATE));
  } else {
    PetscCall(TSSetExactFinalTime(ts, TS_EXACTFINALTIME_MATCHSTEP));
  }
  PetscCall(TSMonitorSet(ts, PetscMonitor, this, nullptr));

  if (ts_type != TSSUNDIALS) {
    // Get and configure the SNES nonlinear solver
    // Note: SUNDIALS does not use PETSc SNES or KSP
    // https://petsc.org/release/manual/ts/#using-sundials-from-petsc

    PetscCall(TSGetSNES(ts, &snes));
    PetscCall(SNESSetType(snes, snes_type.c_str()));

    // Line search
    if (line_search_type != "default") {
      SNESLineSearch linesearch;
      SNESGetLineSearch(snes, &linesearch);
      SNESLineSearchSetType(linesearch, line_search_type.c_str());
    }

    // Set tolerances
    // Note: TS should set SNES convergence tolerances
    if (ts_type != TSPSEUDO) {
      SNESSetTolerances(snes,
                        PETSC_DETERMINE, // atol
                        PETSC_DETERMINE, // rtol
                        PETSC_DETERMINE, // stol
                        maxnl, maxf);
    } else {
      SNESSetTolerances(snes,
                        atol, // atol
                        rtol, // rtol
                        stol, // stol
                        maxnl, maxf);
    }

    // Force SNES to take at least one nonlinear iteration.
    // This may prevent the solver from getting stuck in false steady state conditions
#if PETSC_VERSION_GE(3, 8, 0)
    SNESSetForceIteration(snes, PETSC_TRUE);
#endif

    // Re-use Jacobian
    // Note: If the 'Amat' Jacobian is matrix free, SNESComputeJacobian
    //       always updates its reference 'u' vector every nonlinear iteration
    SNESSetLagJacobian(snes, lag_jacobian);
    SNESSetLagJacobianPersists(snes, static_cast<PetscBool>(jacobian_persists));

    SNESSetLagPreconditionerPersists(snes, static_cast<PetscBool>(jacobian_persists));
    SNESSetLagPreconditioner(snes, 1); // Rebuild when Jacobian is rebuilt

    // Get and configure the KSP linear solver
    SNESGetKSP(snes, &ksp);

    if (ksp_type != "default") {
      KSPSetType(ksp, ksp_type.c_str());
    }

    if (kspsetinitialguessnonzero) {
      // Set the initial guess to be non-zero
      KSPSetInitialGuessNonzero(ksp, PETSC_TRUE);
    }

    KSPSetTolerances(ksp,
                     PETSC_DEFAULT, // rtol
                     PETSC_DEFAULT, // abstol
                     PETSC_DEFAULT, // dtol (divergence tolerance)
                     maxl);         // Maximum number of iterations

    // Set up the Jacobian
    // Note: We can have both matrix-free Jacobian-vector operator (Jmf)
    //       and a finite-difference Jacobian matrix (Jfd)
    if (matrix_free or matrix_free_operator) {
      /*
        PETSc SNES matrix free Jacobian, using a different
        operator for differencing.

        See PETSc examples
        http://www.mcs.anl.gov/petsc/petsc-current/src/snes/examples/tests/ex7.c.html
        and this thread:
        http://lists.mcs.anl.gov/pipermail/petsc-users/2014-January/020075.html

      */
      MatCreateSNESMF(snes, &Jmf);

      // Set a function to be called for differencing
      // This can be a linearised form of the SNES function
      // Note: Unsure if setting this will interfere with TS object
      //       because the SNES Jacobian depends on the timestep
      //MatMFFDSetFunction(Jmf, solver_rhs_differencing, this);
    }
  }

  // Configure preconditioner
  PC pc;
  if (ts_type == TSSUNDIALS) {
#if PETSC_HAVE_SUNDIALS2
    TSSundialsGetPC(ts, &pc);
#endif
  } else {
    // Get PC context from KSP
    KSPGetPC(ksp, &pc);
  }
  if (matrix_free) {
    // Matrix-free preconditioner

    if (user_precon) {
      output_info.write("\tUsing user-supplied preconditioner\n");
      if (!hasPreconditioner()) {
        throw BoutException("Model does not define a preconditioner");
      }
      // Set a Shell (matrix-free) preconditioner type
      PCSetType(pc, PCSHELL);

      // Specify the preconditioner function
      PCShellSetApply(pc, snesPCapply);

      // Context used to supply object pointer
      PCShellSetContext(pc, this);

      // Set name of preconditioner
      PetscCall(PCShellSetName(pc, "PhysicsPreconditioner"));
    } else {
      // Can't use preconditioner because no Jacobian matrix available
      PCSetType(pc, PCNONE);
    }

    // Callback to get the shift parameter
    // Use matrix free for both operator and preconditioner
    TSSetIJacobian(ts, Jmf, Jmf, solver_ijacobian, this);

  } else {
    // Set PC type from input
    if (pc_type != "default") {
      PCSetType(pc, pc_type.c_str());

      if (pc_type == "hypre") {
#if PETSC_HAVE_HYPRE
        // Set the type of hypre preconditioner
        PCHYPRESetType(pc, pc_hypre_type.c_str());
#else
        throw BoutException("PETSc was not configured with Hypre.");
#endif
      }
    }

    // Calculate a Jacobian matrix using finite differences. The finite
    // difference Jacobian (Jfd) may be used for both operator and
    // preconditioner or, if matrix_free_operator, in only the
    // preconditioner.

    if (use_coloring) {
      Field3D index = globalIndex(0);
      PetscCall(petsc_preconditioner.createJacobianPattern(
          index, *options, nlocal, n2Dvars(), n3Dvars(), BoutComm::get()));
      output_progress.write("Creating Jacobian coloring\n");
      updateColoring();
    } else {
      // Brute force calculation
      // There is usually no reason to use this, except as a check of
      // the coloring calculation.

      MatCreateAIJ(
          BoutComm::get(), nlocal, nlocal,  // Local sizes
          PETSC_DETERMINE, PETSC_DETERMINE, // Global sizes
          3, // Number of nonzero entries in diagonal portion of local submatrix
          nullptr,
          0, // Number of nonzeros per row in off-diagonal portion of local submatrix
          nullptr, &Jfd);

      // FIXME: Does changing these routines fron SNES ones to TS ones cause any problems? Will this work when no coloring information has been assembled?
      if (matrix_free_operator) {
        TSSetIJacobian(ts, Jmf, Jfd, solver_ijacobian_color, this);
      } else {
        TSSetIJacobian(ts, Jfd, Jfd, solver_ijacobian_color, this);
      }

      MatSetOption(Jfd, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
    }
  }

  // Get runtime options
  lib.setOptionsFromInputFile(ts);

  {
    // Some reporting
    TSType tstype;
    TSGetType(ts, &tstype);
    output_info.write("TS Type : {}\n", tstype);
    TSAdaptType adapttype;
    TSAdaptGetType(adapt, &adapttype);
    output_info.write("TS Adapt Type : {}\n", adapttype);
    if (ts_type != TSSUNDIALS) {
      SNESType snestype;
      SNESGetType(snes, &snestype);
      output_info.write("SNES Type : {}\n", snestype);
      KSPType ksptype;
      KSPGetType(ksp, &ksptype);
      if (ksptype) {
        output_info.write("KSP Type  : {}\n", ksptype);
      }
    }
    PCType pctype;
    PCGetType(pc, &pctype);
    if (pctype) {
      output_info.write("PC Type   : {}\n", pctype);
    }
  }
  return 0;
}

PetscErrorCode PetscSolver::rescale() {
  // Individual variable scaling
  // Note: If variables are rescaled then the Jacobian columns
  //       need to be scaled or recalculated
  int istart = 0;
  int iend = 0;
  VecGetOwnershipRange(u, &istart, &iend);

  // Take ownership of snes_x and var_scaling_factors data
  PetscScalar* u_data = nullptr;
  PetscCall(VecGetArray(u, &u_data));
  PetscScalar* var_scaling_factors_data = nullptr;
  PetscCall(VecGetArray(var_scaling_factors, &var_scaling_factors_data));

  // Normalise each value in the state
  // Limit normalisation so scaling factor is never smaller than rtol
  for (int i = 0; i < iend - istart; ++i) {
    const PetscScalar norm =
        BOUTMAX(std::abs(u_data[i]), rtol / var_scaling_factors_data[i]);
    u_data[i] /= norm;
    var_scaling_factors_data[i] *= norm;
  }

  // Restore vector underlying data
  PetscCall(VecRestoreArray(var_scaling_factors, &var_scaling_factors_data));
  PetscCall(VecRestoreArray(u, &u_data));

  if (diagnose) {
    // Print maximum and minimum scaling factors
    PetscReal max_scale = 0.;
    PetscReal min_scale = 0.;
    VecMax(var_scaling_factors, nullptr, &max_scale);
    VecMin(var_scaling_factors, nullptr, &min_scale);
    output.write("Var scaling: {} -> {}\n", min_scale, max_scale);
  }

  /// TODO: Decide whether we even want the option of letting lagged Jacobians persist.
  // PetscCall(SNESSetLagJacobianPersists(snes, PETSC_FALSE));

  return PETSC_SUCCESS;
}

// Starts the time integrator
PetscErrorCode PetscSolver::run() {
  // Set when the next call to monitor is desired
  next_output = simtime + getOutputTimestep();

  PetscFunctionBegin;

  if (scale_vars) {
    steps_since_rescale = 0;
    change_since_rescale = 0.;
    PetscCall(rescale());
  }

  // Run the PETSc time integrator
  // The PetscMonitor function is responsible for regular outputs
  recent_failure_rate = 0.;
  CHKERRQ(TSSolve(ts, u));

  PetscFunctionReturn(0);
}

PetscErrorCode PetscSolver::toPhysicalState(Vec x, Vec physical_x) {
  if (scale_vars) {
    PetscCall(VecPointwiseMult(physical_x, x, var_scaling_factors));
  } else {
    PetscCall(VecCopy(x, physical_x));
  }

  if (asinh_vars) {
    PetscInt size;
    PetscCall(VecGetLocalSize(physical_x, &size));

    BoutReal* physical_data = nullptr;
    PetscCall(VecGetArray(physical_x, &physical_data));
    for (PetscInt i = 0; i != size; ++i) {
      physical_data[i] = asinh_scale * std::sinh(physical_data[i]);
    }
    PetscCall(VecRestoreArray(physical_x, &physical_data));
  }

  return PETSC_SUCCESS;
}

// Evaluate the user-supplied RHS function, after any scaling (etc.) has been accounted for.
PetscErrorCode PetscSolver::raw_rhs(BoutReal t, Vec udata, Vec dudata, bool linear) {
  TRACE("Running RHS: PetscSolver::rhs({:e})", t);

  simtime = t;

  PetscFunctionBegin;
  // Load state from PETSc
  const BoutReal* udata_array;
  VecGetArrayRead(udata, &udata_array);
  load_vars(const_cast<BoutReal*>(udata_array));
  VecRestoreArrayRead(udata, &udata_array);

  try {
    // Call RHS function
    run_rhs(t, linear);
  } catch (BoutException& e) {
    // Simulation might fail, e.g. negative densities
    // if timestep too large
    output_error.write("BoutException thrown: {}\n", e.what());
    // There is no way to recover and synchronise MPI ranks
    // unless they all threw an exception at the same point.
    BoutComm::abort(1);
  }

  // Save derivatives to PETSc
  BoutReal* dudata_array;
  VecGetArray(dudata, &dudata_array);
  save_derivs(dudata_array);
  VecRestoreArray(dudata, &dudata_array);

  PetscFunctionReturn(0);
}

// This method is called from the static PETSc callback functions
PetscErrorCode PetscSolver::rhs(BoutReal t, Vec udata, Vec dudata, bool linear) {
  if (!scale_vars && !asinh_vars) {
    return raw_rhs(t, udata, dudata, linear);
  }

  PetscCall(toPhysicalState(udata, scaled_u));
  PetscCall(raw_rhs(t, scaled_u, dudata, linear));

  if (asinh_vars) {
    // Modify time-derivatives for asinh(var) using chain rule
    // Evolving u = asinh(var / scale)
    //
    // du/dt = dvar/dt * du/dvar
    //
    // du/var = 1 / sqrt(var^2 + scale^2)
    PetscInt size;
    PetscCall(VecGetLocalSize(dudata, &size));
    const BoutReal* scaled_data = nullptr;
    PetscCall(VecGetArrayRead(scaled_u, &scaled_data));
    BoutReal* dudata_ptr = nullptr;
    PetscCall(VecGetArray(dudata, &dudata_ptr));
    for (PetscInt i = 0; i != size; ++i) {
      dudata_ptr[i] /= std::sqrt(SQ(scaled_data[i]) + SQ(asinh_scale));
    }
    PetscCall(VecRestoreArray(dudata, &dudata_ptr));
    PetscCall(VecRestoreArrayRead(scaled_u, &scaled_data));
  }

  if (scale_vars) {
    PetscCall(VecPointwiseDivide(dudata, dudata, var_scaling_factors));
  }
  return PETSC_SUCCESS;
}

BoutReal PetscSolver::pid(BoutReal timestep, int nl_its, BoutReal max_dt) {

  /* ---------- multiplicative PID factors ---------- */
  const BoutReal facP = std::pow(double(target_its) / double(nl_its), kP);
  const BoutReal facI = std::pow(double(nl_its_prev) / double(nl_its), kI);
  const BoutReal facD = std::pow(double(nl_its_prev) * double(nl_its_prev)
                                     / double(nl_its) / double(nl_its_prev2),
                                 kD);

  // clamp growth factor to avoid huge changes
  BoutReal fac = std::clamp(facP * facI * facD, 0.2, 5.0);

  if (pid_consider_failures && (fac > 1.0)) {
    // Reduce aggressiveness if recent steps have failed often
    fac = pow(fac, std::max(0.3, 1.0 - 2.0 * recent_failure_rate));
  }

  /* ---------- update timestep and history ---------- */
  const BoutReal dt_new = std::min(timestep * fac, max_dt);

  nl_its_prev2 = nl_its_prev;
  nl_its_prev = nl_its;

  return dt_new;
}

PetscErrorCode PetscSolver::formFunction(Vec U, Vec F) {
  PetscFunctionBegin;
  PetscCall(rhs(simtime, U, F, true)); // Can be linearised for coloring

  // shift * U - dU/dt
  PetscCall(VecAXPBY(F, shift, -1.0, U));
  PetscFunctionReturn(0);
}

PetscErrorCode PetscSolver::formFunctionRaw(Vec U, Vec DU) {
  PetscFunctionBegin;
  PetscCall(raw_rhs(simtime, U, DU, true)); // Can be linearised for coloring
  PetscFunctionReturn(0);
}

PetscErrorCode PetscSolver::formFunctionScaled(Vec U, Vec DU) {
  PetscFunctionBegin;
  PetscCall(rhs(simtime, U, DU, true)); // Can be linearised for coloring
  PetscFunctionReturn(0);
}

// Matrix-free preconditioner function
PetscErrorCode PetscSolver::pre(Vec x, Vec y) {

  BoutReal* data;

  // Load state
  VecGetArray(state, &data);
  load_vars(data);
  VecRestoreArray(state, &data);

  // Load vector to be inverted into F_vars
  VecGetArray(x, &data);
  load_derivs(data);
  VecRestoreArray(x, &data);

  // Call the preconditioner
  runPreconditioner(ts_time, 1. / shift, 0.0);

  // Save the solution from time derivatives
  VecGetArray(y, &data);
  save_derivs(data);
  VecRestoreArray(y, &data);

  // Petsc's definition of Jacobian differs by a factor from SUNDIALS'
  // PETSc solves (scale + J)^-1
  // SUNDIALS solves (I + gamma J)^-1
  PetscCall(VecScale(y, shift));

  return 0;
}

void PetscSolver::updateColoring() {
  Mat jac = petsc_preconditioner.jacobian();

  if (ts_type != TSSUNDIALS) {
    // Use the SNES function that is defined by the TS method
    // SNESTSFormFunction is defined in PETSc ts.c
    // The ctx pointer should be the TS object
    BOUT_DO_PETSC(petsc_preconditioner.updateColoring(SNESTSFormFunction, ts));
  } else {
    // SNESTSFormFunction is not available for SUNDIALS.
    // This solver_form_function needs to know the shift
    // (SUNDIALS' gamma) that we capture in solver_ijacobian_color.
    BOUT_DO_PETSC(petsc_preconditioner.updateColoring(solver_form_function, this));
  }

  // This sets the "TSMatFDColoring" property on the Jacobian, that is used in TSComputeIJacobianDefaultColor
  PetscObjectCompose((PetscObject)jac, "TSMatFDColoring",
                     (PetscObject)petsc_preconditioner.coloring());
  // Replace the CTX pointer in SNES Jacobian / TS Jacobian callback
  // Call a wrapper function that stores the shift in the PetscSolver
  if (matrix_free_operator) {
    // FIXME: Does changing this from setting the SNES Jacobian to setting the TS one cause any further problems? Doesn't seem to. Not clear I actually needed to do this for TSPSEUDO though, as the problem was unrelated.
    //
    // Use matrix-free calculation for operator, finite difference for preconditioner
    TSSetIJacobian(ts, Jmf, jac, solver_ijacobian_color, this);
  } else {
    TSSetIJacobian(ts, jac, jac, solver_ijacobian_color, this);
  }
}

PetscErrorCode PetscSolver::updateResiduals(BoutReal t, Vec x) {
  // Push residuals to previous residuals
  // Copying so that data is not shared
  local_residual_prev = copy(local_residual);
  local_residual_2d_prev = copy(local_residual_2d);
  global_residual_prev = global_residual;

  const BoutReal* current_residual = nullptr;
  // Call RHS function to get time derivatives
  PetscCall(rhs(t, x, f, false));
  // Reading the residual vectors
  PetscCall(VecGetArrayRead(f, &current_residual));

  // Note: The ordering of quantities in the PETSc vectors
  // depends on the Solver::loop_vars function
  const Mesh* mesh = bout::globals::mesh;
  int idx = 0; // Index into PETSc Vecs

  // Boundary cells
  for (const auto& i2d : mesh->getRegion2D("RGN_BNDRY")) {
    // Field2D quantities evolved together
    BoutReal residual = 0.0;
    int count = 0;

    for (const auto& f : f2d) {
      if (!f.evolve_bndry) {
        continue; // Not evolving boundary => Skip
      }
      residual += SQ(current_residual[idx++]);
      ++count;
    }
    if (count > 0) {
      local_residual_2d[i2d] = sqrt(residual / count);
    }

    // Field3D quantities evolved together within a cell
    for (int jz = mesh->zstart; jz <= mesh->zend; jz++) {
      count = 0;
      residual = 0.0;
      for (const auto& f : f3d) {
        if (!f.evolve_bndry) {
          continue; // Not evolving boundary => Skip
        }
        residual += SQ(current_residual[idx++]);
        ++count;
      }
      if (count > 0) {
        auto i3d = mesh->ind2Dto3D(i2d, jz);
        local_residual[i3d] = sqrt(residual / count);
      }
    }
  }

  // Bulk of domain.
  // These loops don't check the boundary flags
  for (const auto& i2d : mesh->getRegion2D("RGN_NOBNDRY")) {
    // Field2D quantities evolved together
    if (!f2d.empty()) {
      BoutReal residual = 0.0;
      for (std::size_t i = 0; i != f2d.size(); ++i) {
        residual += SQ(current_residual[idx++]);
      }
      local_residual_2d[i2d] = sqrt(residual / static_cast<BoutReal>(f2d.size()));
    }

    // Field3D quantities evolved together within a cell
    if (!f3d.empty()) {
      for (int jz = mesh->zstart; jz <= mesh->zend; jz++) {
        auto i3d = mesh->ind2Dto3D(i2d, jz);

        BoutReal residual = 0.0;
        for (std::size_t i = 0; i != f3d.size(); ++i) {
          residual += SQ(current_residual[idx++]);
        }
        local_residual[i3d] = sqrt(residual / static_cast<BoutReal>(f3d.size()));
      }
    }
  }

  // Restore Vec data arrays
  PetscCall(VecRestoreArrayRead(f, &current_residual));

  // Global residual metric (RMS)
  global_residual = std::sqrt(mean(SQ(local_residual), true));

  return PETSC_SUCCESS;
}

#endif
