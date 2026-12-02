/**************************************************************************
 * Invert a coupled system of equations in X and Y.
 *
 * Equations solved are:
 *
 * a u + b v = r_u
 * c u + d v = r_v
 *
 * Each equation can contain a five-point stencil for each unknown, with
 * spatially varying coefficients a, b, c and d.
 *
 * Intended for use in physics-based preconditioners. For example, a preconditioner
 * for the vorticity equation in 3D drift-reduced Braginskii equations can be constructed
 * by solving a simplified, toroidally-averaged system for the vorticity, parallel electron
 * momentum and potential.
 *
 **************************************************************************
 * Copyright 2010-2026 BOUT++ contributors

 * BOUT++ is free software: you can redistribute it and/or modify it under the terms of the
 * GNU Lesser General Public License as published by the Free Software Foundation, either version
 * 3 of the License, or (at your option) any later version.
 *
 * BOUT++ is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without
 * even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * A copy of the LGPL license is in LICENSE. Since this is based on (and refers to) the GPL, this
 * is included in LICENSE.GPL.
 *
 * BOUT++ links by default with some GPL licensed libraries. Thus if you compile BOUT++ with any
 * of them, BOUT++ will automatically be licensed as GPL. Thus if you want to use BOUT++ with GPL
 * non-compatible code, make sure to compile without GPLed code.
 *
 **************************************************************************/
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
  static std::unique_ptr<CoupledXY> create(Mesh* mesh = nullptr,
                                           Options* options = nullptr,
                                           const std::string& prefix = {});
  virtual ~CoupledXY() = default;

  /// True for an interior cell or a halo that maps to another interior cell.
  virtual bool isUnknown(Ind2D i) const = 0;
  /// Replace all coefficients
  virtual void setCoefs(int fields, const std::function<void(Matrix&)>& assemble) = 0;
  /// Solve with the last coefficients
  virtual std::vector<Field2D> solve(const std::vector<Field2D>& rhs) = 0;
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
