// SPDX-License-Identifier: LGPL-3.0-or-later
#pragma once

#include <bout/field2d.hxx>
#include <bout/generic_factory.hxx>

#include <array>
#include <functional>
#include <memory>
#include <string>
#include <vector>

/// A linear system of cell-centred Field2Ds. Each equation can couple to each
/// field at the same cell and its four X-Y neighbours. All MPI ranks participate.
class CoupledXY {
public:
  enum Direction { centre, xm, xp, ym, yp };
  using Stencil = std::array<BoutReal, 5>;
  static std::array<Ind2D, 5> points(Ind2D i) {
    return {i, i.xm(), i.xp(), i.ym(), i.yp()};
  }

  class Matrix {
  public:
    virtual ~Matrix() = default;
    /// Accumulate a scaled stencil in the block A[equation, variable] at cell i.
    /// The weights follow Direction order. Eliminate physical guard values first:
    /// a nonzero weight on a neighbour that is not an unknown is an error.
    /// Every neighbour that is an unknown enters the sparsity pattern, even with a
    /// zero weight, so the pattern does not depend on the coefficient values.
    virtual void add(Ind2D i, int equation, int variable, const Stencil& weights,
                     BoutReal scale = 1.0) = 0;
    /// Accumulate a point coupling A[equation, variable] at cell i (centre only).
    virtual void add(Ind2D i, int equation, int variable, BoutReal value) = 0;
  };

  /// Select the implementation with options["type"] (default section [coupledxy]).
  /// PETSc settings go in the [petsc] subsection, e.g. [coupledxy:petsc], and
  /// apply to the KSP, PC and matrix (e.g. mat_type = baij). A model may also
  /// supply a stable prefix for native options, e.g. [petsc] wave_ksp_type.
  /// Set accept_iteration_limit = true, e.g. for an inexact solve inside a
  /// preconditioner, to return the last iterate when the Krylov solver reaches its
  /// iteration limit. Other solver failures always throw.
  static std::unique_ptr<CoupledXY> create(Mesh* mesh = nullptr, Options* options = nullptr,
                                           const std::string& prefix = {});
  virtual ~CoupledXY() = default;

  /// True for an interior cell or a halo that maps to another interior cell.
  virtual bool isUnknown(Ind2D i) const = 0;
  /// Replace all coefficients. The callback adds rows for locally owned interior
  /// cells. Equation and variable indices run from zero to fields - 1.
  /// Matrix::add is not thread-safe: call it from a serial loop.
  /// The diagonal entry of every row is always in the sparsity pattern.
  virtual void setCoefs(int fields, const std::function<void(Matrix&)>& assemble) = 0;
  /// Solve with the last coefficients. RHS and result follow the same field order.
  /// Only the interior RHS enters the solve. The returned guard cells are zero.
  /// Throws if the solve fails (see accept_iteration_limit).
  virtual std::vector<Field2D> solve(const std::vector<Field2D>& rhs) = 0;
  /// ||b - A x||_2 / ||b||_2 for the last solve (absolute norm if b is zero).
  virtual BoutReal relativeResidual() const = 0;
};

class CoupledXYFactory
    : public Factory<CoupledXY, CoupledXYFactory, Mesh*, Options*, std::string> {
public:
  static constexpr auto type_name = "CoupledXY";
  static constexpr auto section_name = "coupledxy";
  static constexpr auto option_name = "type";
  static constexpr auto default_type = "petsc";
  ReturnType create(Mesh* mesh, Options* options, const std::string& prefix) const {
    return Factory::create(getType(options), mesh, optionsOrDefaultSection(options),
                           prefix);
  }
  static void ensureRegistered();
};
