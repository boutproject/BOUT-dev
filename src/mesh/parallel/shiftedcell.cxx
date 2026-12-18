/*
 * Shifted metric with the neighbour along the magnetic field from a map
 * (type = shiftedcell), for meshes whose cells are not stored in field-line
 * order along y. See ShiftedCell in paralleltransform.hxx.
 */

#include "fci_comm.hxx"

#include "bout/paralleltransform.hxx"
#include <bout/array.hxx>
#include <bout/assert.hxx>
#include <bout/boundary_region.hxx>
#include <bout/boundary_region_iter.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutexception.hxx>
#include <bout/constants.hxx>
#include <bout/dcomplex.hxx>
#include <bout/fft.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/mesh.hxx>
#include <bout/region.hxx>
#include <bout/utils.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <fmt/format.h>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using bout::boundary::BoundaryRegionFCI;

namespace {
/// The place of a neighbour's column in the data that \p gather fetches
/// (-1 for no neighbour). Found once: GlobalField3DAccessInstance::operator[]
/// searches a map for every value, which took most of the time of a
/// simulation's right-hand side
int columnPosition(const GlobalField3DAccess& gather, int source, int nz) {
  return (source < 0) ? -1 : gather.position(IndG3D(source), nz);
}
} // namespace

ShiftedCell::ShiftedCell(Mesh& m, BoutReal zlength_in, Options* opt)
    : ParallelTransform(m, opt), zlength(zlength_in),
      gather(std::make_unique<GlobalField3DAccess>(&m)) {
  ShiftedCell::checkInputGrid();

  if (mesh.ystart > 1) {
    throw BoutException("paralleltransform type shiftedcell needs MYG = 0 or 1, not {}",
                        mesh.ystart);
  }
  if (mesh.ystart == 0) {
    // No y guard cells: no parallel slices and no targets
    return;
  }

  const int nmodes = (mesh.LocalNz / 2) + 1;
  // Global x indices of the cells that can be neighbours
  const int interior_begin = mesh.xstart;
  const int interior_end = mesh.GlobalNx - mesh.xstart;
  std::vector<std::shared_ptr<BoundaryRegionFCI>> targets;

  const std::array<std::pair<int, std::string>, 2> directions{
      {{+1, "forward"}, {-1, "backward"}}};
  for (const auto& [y_offset, name] : directions) {
    Field2D neighbour_x{&mesh};
    Field2D neighbour_y{&mesh};
    Field2D dzeta{&mesh};
    const std::string prefix = fmt::format("pmap_{}_", name);
    if (mesh.get(neighbour_x, prefix + "x", -1.0, false) != 0
        or mesh.get(neighbour_y, prefix + "y", -1.0, false) != 0
        or mesh.get(dzeta, prefix + "dzeta", 0.0, false) != 0) {
      throw BoutException("paralleltransform type shiftedcell needs {0}x, {0}y and "
                          "{0}dzeta in the grid file",
                          prefix);
    }

    // Where a field line leaves the domain, as on FCI meshes: through the
    // inner side if the neighbour index is below the interior, else the outer
    const bool forward = y_offset > 0;
    auto inner = std::make_shared<BoundaryRegionFCI>(
        "shiftedcell_" + name, forward ? BNDRY_PAR_FWD_XIN : BNDRY_PAR_BKWD_XIN, y_offset,
        &mesh);
    auto outer = std::make_shared<BoundaryRegionFCI>(
        "shiftedcell_" + name, forward ? BNDRY_PAR_FWD_XOUT : BNDRY_PAR_BKWD_XOUT,
        y_offset, &mesh);

    Slice slice{y_offset, Matrix<int>(mesh.LocalNx, mesh.LocalNy),
                Matrix<int>(mesh.LocalNx, mesh.LocalNy),
                Tensor<dcomplex>(mesh.LocalNx, mesh.LocalNy, nmodes)};
    slice.at = -1;
    BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOY")) {
      const int x = i.x();
      const int y = i.y();
      const auto gx = static_cast<int>(std::lround(neighbour_x[i]));
      if (gx < interior_begin or gx >= interior_end) {
        // No neighbour: the slice keeps the cell's own values. In the
        // interior the field line ends on a target half a cell away, where
        // parallel boundary conditions set the slice
        slice.source(x, y) = -1;
        if (x >= mesh.xstart and x <= mesh.xend) {
          auto& target = (gx < interior_begin) ? inner : outer;
          for (int z = 0; z < mesh.LocalNz; ++z) {
            target->add_point(x, y, z, x, y + (0.5 * y_offset), z, 0.5, 1,
                              static_cast<signed char>(y_offset));
          }
        }
        continue;
      }
      // Global y index with guard cells, as GlobalField3DAccess expects
      const auto gy = static_cast<int>(std::lround(neighbour_y[i])) + mesh.ystart;
      for (int z = 0; z < mesh.LocalNz; ++z) {
        gather->request(gather->xyzglobal(gx, gy, z));
      }
      slice.source(x, y) = gather->xyzglobal(gx, gy, 0).ind;

      // The slice is the neighbour's column at z + dzeta: each Fourier mode
      // gets the phase exp(i k dzeta)
      for (int jz = 0; jz < nmodes; ++jz) {
        const BoutReal kwave = jz * 2.0 * PI / zlength; // wave number is 1/[rad]
        slice.phase(x, y, jz) = dcomplex(cos(kwave * dzeta[i]), sin(kwave * dzeta[i]));
      }
    }
    slices.push_back(std::move(slice));
    mesh.addBoundaryPar(inner,
                        forward ? BoundaryParType::xin_fwd : BoundaryParType::xin_bwd);
    mesh.addBoundaryPar(outer,
                        forward ? BoundaryParType::xout_fwd : BoundaryParType::xout_bwd);
    targets.push_back(inner);
    targets.push_back(outer);
  }

  // A cell with targets in both directions has no other point along its
  // field line for higher-order boundary conditions (as in FCITransform)
  for (const auto& region : targets) {
    for (auto& point : *region) {
      const auto ind = point.ind();
      for (const auto& other : targets) {
        if (other->dir() != region->dir()
            and other->contains(ind.x(), ind.y(), ind.z())) {
          point.setValid(0);
        }
      }
    }
  }

  // On meshes like this one BOUT++ takes the area of a y face from the cell
  // on one side (Coordinates::_compute_cell_area_y), so a cell and its
  // neighbours along the field must have the same dx (as on a field-aligned
  // mesh, where dx depends on the flux surface only)
  Field3D dx{&mesh};
  mesh.get(dx, "dx", 1.0, false);
  const auto dx_columns = gather->communicate(dx);
  for (const auto& slice : slices) {
    BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOBNDRY")) {
      const int source = slice.source(i.x(), i.y());
      if (source < 0) {
        continue;
      }
      const BoutReal here = dx(i.x(), i.y(), 0);
      const BoutReal there = dx_columns[IndG3D(source)];
      if (std::abs(there - here) > 1e-12 * std::abs(here)) {
        throw BoutException(
            "shiftedcell: dx is {:e} in cell ({:d}, {:d}) but {:e} in its "
            "neighbour along the field (y offset {:d}); the y faces "
            "need the same dx on both sides",
            here, i.x(), i.y(), there, slice.y_offset);
      }
    }
  }

  // The places of the neighbours' columns in the fetched data
  for (auto& slice : slices) {
    BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOY")) {
      slice.at(i.x(), i.y()) =
          columnPosition(*gather, slice.source(i.x(), i.y()), mesh.LocalNz);
    }
  }
}

ShiftedCell::~ShiftedCell() = default;

void ShiftedCell::checkInputGrid() {
  std::string parallel_transform;
  if (mesh.isDataSourceGridFile()
      and mesh.get(parallel_transform, "parallel_transform") == 0
      and parallel_transform != "shiftedcell") {
    throw BoutException("Incorrect parallel transform type '{}' used to generate the "
                        "grid for ShiftedCell. Should be 'shiftedcell'.",
                        parallel_transform);
  }
}

void ShiftedCell::calcParallelSlices(Field3D& f) {
  ASSERT1(f.getDirectionY() == YDirectionType::Standard);
  f.splitParallelSlices();
  if (slices.empty()) {
    return;
  }

  const auto columns = gather->communicate(f);
  const int nz = mesh.LocalNz;
  const int nmodes = (nz / 2) + 1;
  Array<dcomplex> modes(nmodes);

  for (const auto& slice : slices) {
    Field3D& f_slice = f.ynext(slice.y_offset);
    f_slice.allocate();

    // Values for cell (x, y) are stored at (x, y + y_offset), as in the
    // other transforms
    BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOY")) {
      const int x = i.x();
      const int y = i.y();
      BoutReal* out = &f_slice(x, y + slice.y_offset, 0);
      const int at = slice.at(x, y);
      if (at < 0) {
        // No neighbour: the cell's own column (a target until a parallel
        // boundary condition sets it, or an x guard cell)
        std::copy_n(&f(x, y, 0), nz, out);
        continue;
      }
      rfft(&columns.atPosition(at), nz, &modes[0]);
      for (int jz = 1; jz < nmodes; ++jz) {
        modes[jz] *= slice.phase(x, y, jz);
      }
      irfft(&modes[0], nz, out);
    }
  }
}
