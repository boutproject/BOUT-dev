/**************************************************************************
 * Copyright 2015 - 2026 BOUT++ contributors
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

#include "../parallel/fci_comm.hxx"
#include "interp_utils.hxx"
#include "bout/assert.hxx"
#include "bout/bout.hxx"
#include "bout/bout_types.hxx"
#include "bout/boutexception.hxx"
#include "bout/build_defines.hxx"
#include "bout/field2d.hxx"
#include "bout/field3d.hxx"
#include "bout/globals.hxx"
#include "bout/index_derivs_interface.hxx"
#include "bout/interpolation_xz.hxx"
#include "bout/mask.hxx"
#include "bout/output_bout_types.hxx"
#include "bout/paralleltransform.hxx"
#include "bout/region.hxx"

#include "fmt/format.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

using bout::details::mod;

namespace {
/// Converts BOUT++ local/mesh indices to PETSc matrix index
///
/// Here, local indices means those owned by a given processor. Mesh means the
/// indices in an FCI mesh, which includes X boundaries but not Z guards. In the
/// case of a single processor, the local/mesh X indices are identical, whereas
/// the Z indices will be shifed by MZG: the local index of `zstart` is the mesh
/// index `0`.
///
/// Note that there are *two* kinds of "global" here: the global *mesh* indices
/// which are (x, y, z), and the global *matrix* index, which is a single
/// number.
class IndConverter {
public:
  IndConverter(Mesh* mesh)
      : mesh(mesh), nxpe(mesh->getNXPE()), nype(mesh->getNYPE()), nzpe(mesh->getNZPE()),
        xstart(mesh->xstart), ystart(mesh->ystart), zstart(mesh->zstart),
        lnx(mesh->LocalNx - (2 * xstart)), lny(mesh->LocalNy - (2 * ystart)),
        lnz(mesh->LocalNz - (2 * zstart)),
        local_grid_size(mesh->LocalNx * mesh->LocalNy * mesh->LocalNz),
        global_nz(lnz * nzpe) {}

  /// Converts from the mesh index to the PETSc matrix index
  ///
  /// Note that because FCI never shifts Y, \p iy is a _local_ index, whereas \p
  /// ix, \p iz are _global mesh_ indices
  ///
  /// Also note that in the mesh, Z doesn't have boundary/guard cells, whereas
  /// the local index _does_ have guard cells
  int fromMeshToGlobal(int ix, int iy, int iz) const {
    // We first need to work out which (x, y, z) processor owns the mesh index (ix, iy, iz).
    // Then we convert (ix, iy, iz) to a local index and convert that to the global matrix index.

    // x-proc-id: assumes/requires X non-periodic
    const int pex = std::clamp(divToNeg(ix - xstart, lnx), 0, nxpe - 1);
    // local x index on processor pex
    const int ilocalx = ix - (pex * lnx);

    // y proc-id - y is already local, but due to parallel slices might go into
    // guard cells (indices owned by another processor), so we need to work out
    // which one that is.
    // local y index processor pey
    const int ilocaly = mod(iy - ystart, lny) + ystart;
    // offset from this processor: should be exactly one of -1, 0, +1
    const int pey_offset = (iy - ilocaly) / lny;
    // actual owner of ilocaly
    const int pey = mod(pey_offset + mesh->getYProcIndex(), nype);

    // z-proc-id: iz may be negative, ensure global periodicity
    // NOTE: if Z is not periodic, this needs to be fixed!
    iz = mod(iz, global_nz);
    const int pez = iz / lnz;
    // local z index on processor pez
    const int ilocalz = iz - (pez * lnz);

    return fromLocalToGlobal(ilocalx, ilocaly, ilocalz, pex, pey, pez);
  }

  int fromLocalToGlobal(const int ilocalx, const int ilocaly, const int ilocalz) const {
    return fromLocalToGlobal(ilocalx, ilocaly, ilocalz, mesh->getXProcIndex(),
                             mesh->getYProcIndex(), mesh->getZProcIndex());
  }

  int fromLocalToGlobal(const int ilocalx, const int ilocaly, const int ilocalz,
                        const int pex, const int pey, const int pez) const {
    ASSERT3(ilocalx >= 0);
    ASSERT3(ilocaly >= 0);
    ASSERT3(ilocalz >= 0);

    const int ilocal = (((ilocalx * mesh->LocalNy) + ilocaly) * mesh->LocalNz) + ilocalz;
    const int ret = ilocal + (local_grid_size * ((((pez * nype) + pey) * nxpe) + pex));

    ASSERT3(ret >= 0);
    ASSERT3(ret < nxpe * nype * nzpe * local_grid_size);
    return ret;
  }

private:
  Mesh* mesh;
  int nxpe;
  int nype;
  int nzpe;
  int xstart, ystart, zstart;
  int lnx, lny, lnz;
  int local_grid_size;
  int global_nz;
  static int divToNeg(const int n, const int d) {
    return (n < 0) ? ((n - d + 1) / d) : (n / d);
  }
};

} // namespace

template <bool monotonic, bout::details::implementation_type imp_type>
XZHermiteSplineBase<monotonic, imp_type>::XZHermiteSplineBase(int y_offset, Mesh* meshin,
                                                              Options* options)
    : XZInterpolation(y_offset, meshin), h00_x(localmesh), h01_x(localmesh),
      h10_x(localmesh), h11_x(localmesh), h00_z(localmesh), h01_z(localmesh),
      h10_z(localmesh), h11_z(localmesh),
      petsclib(
          PetscLib(options != nullptr
                       ? options
                       : &Options::root()
                             ["mesh:paralleltransform:xzinterpolation:hermitespline"])) {

  if constexpr (imp_type == bout::details::implementation_type::new_weights) {
    if (localmesh->zstart < 2) {
      throw BoutException("hermitespline using 4-point stencil requires at least 2 "
                          "guards cells in Z (found {})",
                          localmesh->zstart);
    }
  }

  if constexpr (monotonic) {
    if (options == nullptr) {
      options = &Options::root()["mesh:paralleltransform:xzinterpolation"];
    }
    abs_fac_monotonic = (*options)["atol"]
                            .doc("Absolute tolerance for clipping overshoot")
                            .withDefault(abs_fac_monotonic);
    rel_fac_monotonic = (*options)["rtol"]
                            .doc("Relative tolerance for clipping overshoot")
                            .withDefault(rel_fac_monotonic);
  }

  // Index arrays contain guard cells in order to get subscripts right
  i_corner.reallocate(localmesh->LocalNx, localmesh->LocalNy, localmesh->LocalNz);
  k_corner.reallocate(localmesh->LocalNx, localmesh->LocalNy, localmesh->LocalNz);

  // Initialise in order to avoid 'uninitialized value' errors from Valgrind when using
  // guard-cell values
  k_corner = -1;

  // Allocate Field3D members
  h00_x.allocate();
  h01_x.allocate();
  h10_x.allocate();
  h11_x.allocate();
  h00_z.allocate();
  h01_z.allocate();
  h10_z.allocate();
  h11_z.allocate();

  if constexpr (imp_type == bout::details::implementation_type::new_weights
                || imp_type == bout::details::implementation_type::petsc) {
    newWeights.reserve(16);
    for (int w = 0; w < 16; ++w) {
      newWeights.emplace_back(localmesh);
      newWeights[w].allocate();
    }
  }
  if constexpr (imp_type == bout::details::implementation_type::petsc) {
#if BOUT_HAS_PETSC
    petsclib = PetscLib(
        &Options::root()["mesh:paralleltransform:xzinterpolation:hermitespline"]);
    const int m = localmesh->LocalNx * localmesh->LocalNy * localmesh->LocalNz;
    const int M = m * localmesh->getNXPE() * localmesh->getNYPE() * localmesh->getNZPE();
    BOUT_DO_PETSC(MatCreateAIJ(BoutComm::get(), m, m, M, M, 16, nullptr, 16, nullptr,
                               &petscWeights));
#endif
  }
  if constexpr (monotonic) {
    gf3daccess = std::make_unique<GlobalField3DAccess>(localmesh);
    g3dinds.reallocate(localmesh->LocalNx, localmesh->LocalNy, localmesh->LocalNz);
  }
  if constexpr (imp_type == bout::details::implementation_type::new_weights
                || imp_type == bout::details::implementation_type::legacy) {
    if (localmesh->getNXPE() > 1) {
      throw BoutException("Require PETSc for MPI splitting in X");
    }
    if (localmesh->getNZPE() > 1) {
      throw BoutException("Require PETSc for MPI splitting in Z");
    }
  }
}

template <bool monotonic, bout::details::implementation_type imp_type>
void XZHermiteSplineBase<monotonic, imp_type>::calcWeights(
    const Field3D& delta_x, const Field3D& delta_z,
    [[maybe_unused]] const std::string& region) {

  // Global grid size including the boundary guard cells (which are actually
  // periodic, but we still need to count them), because we need to enforce the
  // interpolating indices to be in [zstart, zend]. This means that delta_x/z need to
  // *include* the boundary guard cells in their numbering!
  const int global_nz = localmesh->GlobalNzNoBoundaries;
  const int mzg = localmesh->zstart;
  // The last *interior* X index on the *global* grid, including boundary cells
  const int global_xend = localmesh->GlobalNx - localmesh->xstart - 1;

  [[maybe_unused]] const IndConverter conv{localmesh};

  [[maybe_unused]] const int y_global_offset =
      localmesh->getYProcIndex() * (localmesh->yend - localmesh->ystart + 1);

#if BOUT_HAS_PETSC
  BOUT_FOR_SERIAL(i, getRegion(region)) {
#else
  BOUT_FOR(i, getRegion(region)) {
#endif
    // The integer part of xt_prime, zt_prime are the indices of the cell
    // containing the field line end-point
    int i_corn = static_cast<int>(floor(delta_x[i]));
    k_corner[i] = static_cast<int>(floor(delta_z[i]));

    // t_x, t_z are the normalised coordinates \in [0,1) within the cell
    // calculated by taking the remainder of the floating point index
    BoutReal t_x = delta_x[i] - static_cast<BoutReal>(i_corn);
    BoutReal t_z = delta_z[i] - static_cast<BoutReal>(k_corner[i]);

    // NOTE: A (small) hack to avoid one-sided differences. We need at
    // least 2 interior points due to an awkwardness with the
    // boundaries. The splines need derivatives in x, but we don't
    // know the value in the boundaries, so _any_ interpolation in the
    // last interior cell can't be done. Instead, we fudge the
    // interpolation in the last cell to be at the extreme right-hand
    // edge of the previous cell (that is, exactly on the last
    // interior point). However, this doesn't work with only one
    // interior point, because we have to do something similar to the
    // _first_ cell, and these two fudges cancel out and we end up
    // indexing into the boundary anyway.
    // TODO(peter): Can we remove this if we apply (dirichlet?) BCs to
    // the X derivatives? Note that we need at least _2_
    if (i_corn >= global_xend) {
      i_corn = global_xend - 1;
      t_x = 1.0;
    }
    if (i_corn < localmesh->xstart) {
      i_corn = localmesh->xstart;
      t_x = 0.0;
    }

    k_corner[i] = mod(k_corner[i] - mzg, global_nz) + mzg;

    // Check that t_x and t_z are in range
    if ((t_x < 0.0) || (t_x > 1.0)) {
      throw BoutException("t_x={:e} out of range at ({:c}) (delta_x={:e}, i_corn={:d})",
                          t_x, i, delta_x[i], i_corn);
    }

    if ((t_z < 0.0) || (t_z > 1.0)) {
      throw BoutException("t_z={:e} out of range at ({:c}) (delta_z={:e}, k_corner={:d})",
                          t_z, i, delta_z[i], k_corner[i]);
    }

    const int y = i.y();
    i_corner[i] = delta_x.indexAt(i_corn, y + y_offset, k_corner[i]);

    h00_x[i] = (2. * t_x * t_x * t_x) - (3. * t_x * t_x) + 1.;
    h00_z[i] = (2. * t_z * t_z * t_z) - (3. * t_z * t_z) + 1.;

    h01_x[i] = (-2. * t_x * t_x * t_x) + (3. * t_x * t_x);
    h01_z[i] = (-2. * t_z * t_z * t_z) + (3. * t_z * t_z);

    h10_x[i] = t_x * (1. - t_x) * (1. - t_x);
    h10_z[i] = t_z * (1. - t_z) * (1. - t_z);

    h11_x[i] = (t_x * t_x * t_x) - (t_x * t_x);
    h11_z[i] = (t_z * t_z * t_z) - (t_z * t_z);

    if constexpr (imp_type == bout::details::implementation_type::new_weights
                  || imp_type == bout::details::implementation_type::petsc) {
      for (int w = 0; w < 16; ++w) {
        newWeights[w][i] = 0;
      }
      // The distribution of our weights:
      //  0   4   8    12
      //  1   5   9    13
      //  2   6   10   14
      //  3   7   11   15
      // e.g. 1 == ic.xm(); 4 == ic.zm(); 5 == ic;  7 == ic.zp(2);

      // f[ic] * h00_x[i] + f[icxp] * h01_x[i] + fx[ic] * h10_x[i] + fx[icxp] * h11_x[i];
      newWeights[5][i] += h00_x[i] * h00_z[i];
      newWeights[9][i] += h01_x[i] * h00_z[i];
      newWeights[9][i] += h10_x[i] * h00_z[i] / 2;
      newWeights[1][i] -= h10_x[i] * h00_z[i] / 2;
      newWeights[13][i] += h11_x[i] * h00_z[i] / 2;
      newWeights[5][i] -= h11_x[i] * h00_z[i] / 2;

      // f[iczp] * h00_x[i] + f[icxpzp] * h01_x[i] +
      // fx[iczp] * h10_x[i] + fx[icxpzp] * h11_x[i];
      newWeights[6][i] += h00_x[i] * h01_z[i];
      newWeights[10][i] += h01_x[i] * h01_z[i];
      newWeights[10][i] += h10_x[i] * h01_z[i] / 2;
      newWeights[2][i] -= h10_x[i] * h01_z[i] / 2;
      newWeights[14][i] += h11_x[i] * h01_z[i] / 2;
      newWeights[6][i] -= h11_x[i] * h01_z[i] / 2;

      // fz[ic] * h00_x[i] + fz[icxp] * h01_x[i] +
      // fxz[ic] * h10_x[i]+ fxz[icxp] * h11_x[i];
      newWeights[6][i] += h00_x[i] * h10_z[i] / 2;
      newWeights[4][i] -= h00_x[i] * h10_z[i] / 2;
      newWeights[10][i] += h01_x[i] * h10_z[i] / 2;
      newWeights[8][i] -= h01_x[i] * h10_z[i] / 2;
      newWeights[10][i] += h10_x[i] * h10_z[i] / 4;
      newWeights[8][i] -= h10_x[i] * h10_z[i] / 4;
      newWeights[2][i] -= h10_x[i] * h10_z[i] / 4;
      newWeights[0][i] += h10_x[i] * h10_z[i] / 4;
      newWeights[14][i] += h11_x[i] * h10_z[i] / 4;
      newWeights[12][i] -= h11_x[i] * h10_z[i] / 4;
      newWeights[6][i] -= h11_x[i] * h10_z[i] / 4;
      newWeights[4][i] += h11_x[i] * h10_z[i] / 4;

      // fz[iczp] * h00_x[i] + fz[icxpzp] * h01_x[i] +
      // fxz[iczp] * h10_x[i] + fxz[icxpzp] * h11_x[i];
      newWeights[7][i] += h00_x[i] * h11_z[i] / 2;
      newWeights[5][i] -= h00_x[i] * h11_z[i] / 2;
      newWeights[11][i] += h01_x[i] * h11_z[i] / 2;
      newWeights[9][i] -= h01_x[i] * h11_z[i] / 2;
      newWeights[11][i] += h10_x[i] * h11_z[i] / 4;
      newWeights[9][i] -= h10_x[i] * h11_z[i] / 4;
      newWeights[3][i] -= h10_x[i] * h11_z[i] / 4;
      newWeights[1][i] += h10_x[i] * h11_z[i] / 4;
      newWeights[15][i] += h11_x[i] * h11_z[i] / 4;
      newWeights[13][i] -= h11_x[i] * h11_z[i] / 4;
      newWeights[7][i] -= h11_x[i] * h11_z[i] / 4;
      newWeights[5][i] += h11_x[i] * h11_z[i] / 4;
      if (imp_type == bout::details::implementation_type::petsc) {
#if BOUT_HAS_PETSC
        std::array<PetscInt, 1> idxn = {
            conv.fromLocalToGlobal(i.x(), y + y_offset, i.z())};

        for (int j = 0; j < 4; ++j) {
          std::array<PetscInt, 4> idxm{};
          std::array<PetscScalar, 4> vals{};
          for (int k = 0; k < 4; ++k) {
            idxm[k] =
                conv.fromMeshToGlobal(i_corn - 1 + j, y + y_offset, k_corner[i] - 1 + k);
            vals[k] = newWeights[(j * 4) + k][i];
          }
          BOUT_DO_PETSC(MatSetValues(petscWeights, 1, idxn.data(), 4, idxm.data(),
                                     vals.data(), INSERT_VALUES));
        }
#endif
      }
    }
    if constexpr (monotonic) {
      const auto gind =
          gf3daccess->xyzglobal(i_corn, y + y_offset + y_global_offset, k_corner[i]);
      gf3daccess->request(gind);
      gf3daccess->request(gind.xp(1));
      gf3daccess->request(gind.zp(1));
      gf3daccess->request(gind.xp(1).zp(1));
      g3dinds[i] = {gind.ind, gind.xp(1).ind, gind.zp(1).ind, gind.xp(1).zp(1).ind};
    }
  }
  if constexpr (imp_type == bout::details::implementation_type::petsc) {
#if BOUT_HAS_PETSC
    BOUT_DO_PETSC(MatAssemblyBegin(petscWeights, MAT_FINAL_ASSEMBLY));
    BOUT_DO_PETSC(MatAssemblyEnd(petscWeights, MAT_FINAL_ASSEMBLY));
    if (!isInit) {
      BOUT_DO_PETSC(MatCreateVecs(petscWeights, &rhs, &result));
    }
    isInit = true;
#endif
  }
}

template <bool monotonic, bout::details::implementation_type imp_type>
void XZHermiteSplineBase<monotonic, imp_type>::calcWeights(const Field3D& delta_x,
                                                           const Field3D& delta_z,
                                                           const BoutMask& mask,
                                                           const std::string& region) {
  setMask(mask);
  calcWeights(delta_x, delta_z, region);
}

/*!
 * Return position and weight of points needed to approximate the function value at the
 * point that the field line through (i,j,k) meets the (j+1)-plane. For the case where
 * only the z-direction is not aligned to grid points, the approximation is: f(i,j+1,k*) =
 * h00_z * f(i,j+1,k) + h01_z * f(i,j+1,k+1)
 *                 + h10_z * dfdz(i,j+1,k) + h11_z * dfdz(i,j+1,k+1)
 *               = h00_z * f(i,j+1,k) + h01_z * f(i,j+1,k+1)
 *                 + h10_z * ( f(i,j+1,k+1) - f(i,j+1,k-1) ) / 2
 *                 + h11_z * ( f(i,j+1,k+2) - f(i,j+1,k) ) / 2
 * for k* a point between k and k+1. Therefore, this function returns
 *   position 		weight
 *   (i, j+1, k-1)	- h10_z / 2
 *   (i, j+1, k)	h00_z - h11_z / 2
 *   (i, j+1, k+1)	h01_z + h10_z / 2
 *   (i, j+1, k+2)	h11_z / 2
 */
template <bool monotonic, bout::details::implementation_type imp_type>
std::vector<ParallelTransform::PositionsAndWeights>
XZHermiteSplineBase<monotonic, imp_type>::getWeightsForYApproximation(int i, int j, int k,
                                                                      int yoffset) {
  if (localmesh->getNXPE() > 1 || localmesh->getNZPE() > 1) {
    throw BoutException("It is likely that the function calling this is not handling the "
                        "result correctly.");
  }
  const int nz = localmesh->LocalNz;
  const int k_mod = k_corner(i, j, k);
  const int k_mod_m1 = (k_mod > 0) ? (k_mod - 1) : (nz - 1);
  const int k_mod_p1 = (k_mod == nz) ? 0 : k_mod + 1;
  const int k_mod_p2 = (k_mod_p1 == nz) ? 0 : k_mod_p1 + 1;

  return {{i, j + yoffset, k_mod_m1, -0.5 * h10_z(i, j, k)},
          {i, j + yoffset, k_mod, h00_z(i, j, k) - 0.5 * h11_z(i, j, k)},
          {i, j + yoffset, k_mod_p1, h01_z(i, j, k) + 0.5 * h10_z(i, j, k)},
          {i, j + yoffset, k_mod_p2, 0.5 * h11_z(i, j, k)}};
}

template <bool monotonic, bout::details::implementation_type imp_type>
Field3D XZHermiteSplineBase<monotonic, imp_type>::interpolate(
    const Field3D& f, [[maybe_unused]] const std::string& region) const {

  ASSERT1(f.getMesh() == localmesh);
  Field3D f_interp{emptyFrom(f)};

  const auto region2 = y_offset != 0 ? fmt::format("RGN_YPAR_{:+d}", y_offset) : region;

  std::unique_ptr<GlobalField3DAccessInstance> gf;
  if constexpr (monotonic) {
    gf = gf3daccess->communicate_asPtr(f);
  }

  if constexpr (imp_type == bout::details::implementation_type::petsc) {
#if BOUT_HAS_PETSC
    BoutReal* ptr = nullptr;
    const BoutReal* cptr = nullptr;
    BOUT_DO_PETSC(VecGetArray(rhs, &ptr));
    BOUT_FOR(i, f.getRegion("RGN_NOY")) { ptr[int(i)] = f[i]; }
    BOUT_DO_PETSC(VecRestoreArray(rhs, &ptr));
    BOUT_DO_PETSC(MatMult(petscWeights, rhs, result));
    BOUT_DO_PETSC(VecGetArrayRead(result, &cptr));
    BOUT_FOR(i, f.getRegion(region2)) {
      f_interp[i] = cptr[int(i)];
      if constexpr (monotonic) {
        const auto iyp = i;
        const auto i = iyp.ym(y_offset);
        const auto corners = {(*gf)[IndG3D(g3dinds[i][0])], (*gf)[IndG3D(g3dinds[i][1])],
                              (*gf)[IndG3D(g3dinds[i][2])], (*gf)[IndG3D(g3dinds[i][3])]};
        const auto minmax = std::minmax(corners);
        const auto diff =
            ((minmax.second - minmax.first) * rel_fac_monotonic) + abs_fac_monotonic;
        f_interp[iyp] = std::max(f_interp[iyp], minmax.first - diff);
        f_interp[iyp] = std::min(f_interp[iyp], minmax.second + diff);
      }
      ASSERT2(std::isfinite(cptr[int(i)]));
    }
    BOUT_DO_PETSC(VecRestoreArrayRead(result, &cptr));
#endif
  }

  if constexpr (imp_type == bout::details::implementation_type::new_weights) {
    BOUT_FOR(i, getRegion(region)) {
      auto ic = i_corner[i];
      auto iyp = i.yp(y_offset);

      f_interp[iyp] = 0;
      for (int w = 0; w < 4; ++w) {
        f_interp[iyp] += newWeights[(w * 4) + 0][i] * f[ic.zm().xp(w - 1)];
        f_interp[iyp] += newWeights[(w * 4) + 1][i] * f[ic.xp(w - 1)];
        f_interp[iyp] += newWeights[(w * 4) + 2][i] * f[ic.zp().xp(w - 1)];
        f_interp[iyp] += newWeights[(w * 4) + 3][i] * f[ic.zp(2).xp(w - 1)];
      }
      if constexpr (monotonic) {
        const auto corners = {(*gf)[IndG3D(g3dinds[i][0])], (*gf)[IndG3D(g3dinds[i][1])],
                              (*gf)[IndG3D(g3dinds[i][2])], (*gf)[IndG3D(g3dinds[i][3])]};
        const auto minmax = std::minmax(corners);
        const auto diff =
            ((minmax.second - minmax.first) * rel_fac_monotonic) + abs_fac_monotonic;
        f_interp[iyp] = std::max(f_interp[iyp], minmax.first - diff);
        f_interp[iyp] = std::min(f_interp[iyp], minmax.second + diff);
      }
      ASSERT2(std::isfinite(f_interp[iyp]));
    }
  }
  if constexpr (imp_type == bout::details::implementation_type::legacy) {
    // Legacy interpolation
    // TODO(peter): Should we apply dirichlet BCs to derivatives?
    // Derivatives are used for tension and need to be on dimensionless
    // coordinates

    // f has been communcated, and thus we can assume that the x-boundaries are
    // also valid in the y-boundary.  Thus the differentiated field needs no
    // extra comms.
    // TODO(dave) Add assert that we do not use z-splitting or z-guards.
    Field3D fx = bout::derivatives::index::DDX(f, CELL_DEFAULT, "DEFAULT", region2);
    Field3D fz = bout::derivatives::index::DDZ(f, CELL_DEFAULT, "DEFAULT", region2);
    Field3D fxz = bout::derivatives::index::DDZ(fx, CELL_DEFAULT, "DEFAULT", region2);

    localmesh->communicateZ(fx, fz, fxz);

    BOUT_FOR(i, getRegion(region)) {
      const auto iyp = i.yp(y_offset);

      const auto ic = i_corner[i];
      const auto iczp = ic.zp();
      const auto icxp = ic.xp();
      const auto icxpzp = iczp.xp();

      // Interpolate f in X at Z
      const BoutReal f_z =
          f[ic] * h00_x[i] + f[icxp] * h01_x[i] + fx[ic] * h10_x[i] + fx[icxp] * h11_x[i];

      // Interpolate f in X at Z+1
      const BoutReal f_zp1 = f[iczp] * h00_x[i] + f[icxpzp] * h01_x[i]
                             + fx[iczp] * h10_x[i] + fx[icxpzp] * h11_x[i];

      // Interpolate fz in X at Z
      const BoutReal fz_z = fz[ic] * h00_x[i] + fz[icxp] * h01_x[i] + fxz[ic] * h10_x[i]
                            + fxz[icxp] * h11_x[i];

      // Interpolate fz in X at Z+1
      const BoutReal fz_zp1 = fz[iczp] * h00_x[i] + fz[icxpzp] * h01_x[i]
                              + fxz[iczp] * h10_x[i] + fxz[icxpzp] * h11_x[i];

      // Interpolate in Z
      f_interp[iyp] =
          +f_z * h00_z[i] + f_zp1 * h01_z[i] + fz_z * h10_z[i] + fz_zp1 * h11_z[i];

      if constexpr (monotonic) {
        const auto corners = {(*gf)[IndG3D(g3dinds[i][0])], (*gf)[IndG3D(g3dinds[i][1])],
                              (*gf)[IndG3D(g3dinds[i][2])], (*gf)[IndG3D(g3dinds[i][3])]};
        const auto minmax = std::minmax(corners);
        const auto diff =
            ((minmax.second - minmax.first) * rel_fac_monotonic) + abs_fac_monotonic;
        f_interp[iyp] = std::max(f_interp[iyp], minmax.first - diff);
        f_interp[iyp] = std::min(f_interp[iyp], minmax.second + diff);
      }
      ASSERT2(std::isfinite(f_interp[iyp]) || i.x() < localmesh->xstart
              || i.x() > localmesh->xend);
    }
  }
  f_interp.setRegion(region2);
  ASSERT2(f_interp.getRegionID());
  return f_interp;
}

#if BOUT_HAS_PETSC
PrecomputedInterpolation::PrecomputedInterpolation(int y_offset, Mesh* mesh,
                                                   [[maybe_unused]] Options* options)
    : XZInterpolation(y_offset, mesh), op(mesh) {}
#else
PrecomputedInterpolation::PrecomputedInterpolation([[maybe_unused]] int y_offset,
                                                   [[maybe_unused]] Mesh* mesh,
                                                   [[maybe_unused]] Options* options) {
  throw BoutException("PrecomputedInterpolation requires PETSc");
}
#endif

Field3D
PrecomputedInterpolation::interpolate(const Field3D& fin,
                                      [[maybe_unused]] const std::string& region) const {
#if BOUT_HAS_PETSC
  Field3D f = fin;
  f.splitParallelSlices();
  f.yup().allocate();
  f.ydown().allocate();
  if (y_offset == 1) {
    return op.computeYup(f);
  }
  if (y_offset == -1) {
    return op.computeYdown(f);
  }
#endif
  throw BoutException("Offset {} not supported", y_offset);
}

template <bool monotonic, bout::details::implementation_type imp_type>
Field3D XZHermiteSplineBase<monotonic, imp_type>::interpolate(const Field3D& f,
                                                              const Field3D& delta_x,
                                                              const Field3D& delta_z,
                                                              const std::string& region) {
  calcWeights(delta_x, delta_z, region);
  return interpolate(f, region);
}

template <bool monotonic, bout::details::implementation_type imp_type>
Field3D XZHermiteSplineBase<monotonic, imp_type>::interpolate(const Field3D& f,
                                                              const Field3D& delta_x,
                                                              const Field3D& delta_z,
                                                              const BoutMask& mask,
                                                              const std::string& region) {
  calcWeights(delta_x, delta_z, mask, region);
  return interpolate(f, region);
}

// ensure they are instantiated
template class XZHermiteSplineBase<true, bout::details::implementation_type::new_weights>;
template class XZHermiteSplineBase<false,
                                   bout::details::implementation_type::new_weights>;
template class XZHermiteSplineBase<true, bout::details::implementation_type::legacy>;
template class XZHermiteSplineBase<false, bout::details::implementation_type::legacy>;
#if BOUT_HAS_PETSC
template class XZHermiteSplineBase<true, bout::details::implementation_type::petsc>;
template class XZHermiteSplineBase<false, bout::details::implementation_type::petsc>;
#endif
