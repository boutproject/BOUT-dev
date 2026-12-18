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
#include <map>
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

  if (mesh.ystart > 2) {
    throw BoutException(
        "paralleltransform type shiftedcell needs MYG = 0, 1 or 2, not {}", mesh.ystart);
  }
  readRadialNeighbours();
  if (mesh.ystart == 0) {
    // No y guard cells: no parallel slices and no targets
    return;
  }

  const int nmodes = (mesh.LocalNz / 2) + 1;
  // Global x indices of the cells that can be neighbours
  const int interior_begin = mesh.xstart;
  const int interior_end = mesh.GlobalNx - mesh.xstart;
  std::vector<std::shared_ptr<BoundaryRegionFCI>> targets;
  // Offset of the target point of each cell whose field line ends, forward
  // and backward (key x * LocalNy + y)
  std::array<std::map<int, int>, 2> ends;

  const std::array<std::pair<int, std::string>, 2> directions{
      {{+1, "forward"}, {-1, "backward"}}};
  for (const auto& [dir, name] : directions) {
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
    const bool forward = dir > 0;
    auto inner = std::make_shared<BoundaryRegionFCI>(
        "shiftedcell_" + name, forward ? BNDRY_PAR_FWD_XIN : BNDRY_PAR_BKWD_XIN, dir,
        &mesh);
    auto outer = std::make_shared<BoundaryRegionFCI>(
        "shiftedcell_" + name, forward ? BNDRY_PAR_FWD_XOUT : BNDRY_PAR_BKWD_XOUT, dir,
        &mesh);

    // The cell that each cell's field line has reached (global x, -1 once
    // the line has ended, and global y with guard cells) and the toroidal
    // angle it has advanced
    Matrix<int> reached_x(mesh.LocalNx, mesh.LocalNy);
    Matrix<int> reached_y(mesh.LocalNx, mesh.LocalNy);
    Matrix<BoutReal> angle(mesh.LocalNx, mesh.LocalNy);
    angle = 0.0;

    for (int step = 1; step <= mesh.ystart; ++step) {
      // The map at the cells reached so far: the cell's own for the first
      // step, fetched from the cell reached (on any processor) after that
      GlobalField3DAccess lookup(&mesh);
      std::unique_ptr<GlobalField3DAccessInstance> at_x;
      std::unique_ptr<GlobalField3DAccessInstance> at_y;
      std::unique_ptr<GlobalField3DAccessInstance> at_dzeta;
      if (step > 1) {
        BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOY")) {
          if (reached_x(i.x(), i.y()) >= 0) {
            lookup.request(
                lookup.xyzglobal(reached_x(i.x(), i.y()), reached_y(i.x(), i.y()), 0));
          }
        }
        at_x = lookup.communicate_asPtr(Field3D{neighbour_x});
        at_y = lookup.communicate_asPtr(Field3D{neighbour_y});
        at_dzeta = lookup.communicate_asPtr(Field3D{dzeta});
      }

      const int y_offset = dir * step;
      Slice slice{y_offset, Matrix<int>(mesh.LocalNx, mesh.LocalNy),
                  Matrix<int>(mesh.LocalNx, mesh.LocalNy),
                  Tensor<dcomplex>(mesh.LocalNx, mesh.LocalNy, nmodes)};
      slice.source = -1;
      slice.at = -1;
      BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOY")) {
        const int x = i.x();
        const int y = i.y();
        if (step > 1 and reached_x(x, y) < 0) {
          // The field line ended before this step
          continue;
        }
        BoutReal next_x = neighbour_x[i];
        BoutReal next_y = neighbour_y[i];
        BoutReal next_dzeta = dzeta[i];
        if (step > 1) {
          const auto from = lookup.xyzglobal(reached_x(x, y), reached_y(x, y), 0);
          next_x = (*at_x)[from];
          next_y = (*at_y)[from];
          next_dzeta = (*at_dzeta)[from];
        }
        const auto gx = static_cast<int>(std::lround(next_x));
        if (gx < interior_begin or gx >= interior_end) {
          // No neighbour: the slices from here on keep the cell's own
          // values. In the interior the field line ends on a target half a
          // cell beyond the last cell it reached, where parallel boundary
          // conditions set these slices. As on FCI meshes, the point belongs
          // to the cell the line started from, and its valid count is the
          // number of cells before the target
          reached_x(x, y) = -1;
          if (x >= mesh.xstart and x <= mesh.xend) {
            auto& target = (gx < interior_begin) ? inner : outer;
            const auto valid = static_cast<signed char>(mesh.ystart - 1 + step);
            for (int z = 0; z < mesh.LocalNz; ++z) {
              target->add_point(x, y, z, x, y + y_offset - (0.5 * dir), z, 0.5, valid,
                                static_cast<signed char>(y_offset));
            }
            ends.at(forward ? 0 : 1)[(x * mesh.LocalNy) + y] = y_offset;
          }
          continue;
        }
        // Global y index with guard cells, as GlobalField3DAccess expects
        const auto gy = static_cast<int>(std::lround(next_y)) + mesh.ystart;
        reached_x(x, y) = gx;
        reached_y(x, y) = gy;
        angle(x, y) += next_dzeta;
        for (int z = 0; z < mesh.LocalNz; ++z) {
          gather->request(gather->xyzglobal(gx, gy, z));
        }
        slice.source(x, y) = gather->xyzglobal(gx, gy, 0).ind;

        // The slice is that cell's column at z + angle: each Fourier mode
        // gets the phase exp(i k angle)
        for (int jz = 0; jz < nmodes; ++jz) {
          const BoutReal kwave = jz * 2.0 * PI / zlength; // wave number is 1/[rad]
          slice.phase(x, y, jz) =
              dcomplex(cos(kwave * angle(x, y)), sin(kwave * angle(x, y)));
        }
      }
      slices.push_back(std::move(slice));
    }
    mesh.addBoundaryPar(inner,
                        forward ? BoundaryParType::xin_fwd : BoundaryParType::xin_bwd);
    mesh.addBoundaryPar(outer,
                        forward ? BoundaryParType::xout_fwd : BoundaryParType::xout_bwd);
    targets.push_back(inner);
    targets.push_back(outer);
  }

  // A cell with targets in both directions: the number of cells between
  // them limits the order of the boundary conditions (as in FCITransform)
  for (const auto& region : targets) {
    const auto& opposite = ends.at(region->dir() > 0 ? 1 : 0);
    for (auto& point : *region) {
      const auto ind = point.ind();
      const auto other = opposite.find((ind.x() * mesh.LocalNy) + ind.y());
      if (other != opposite.end()) {
        point.setValid(
            static_cast<signed char>(std::abs(other->second - point.offset()) - 2));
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

void ShiftedCell::readRadialNeighbours() {
  if (not mesh.sourceHasVar("xmap_inner_x")) {
    return;
  }
  const int interior_begin = mesh.xstart;
  const int interior_end = mesh.GlobalNx - mesh.xstart;

  radial_gather = std::make_unique<GlobalField3DAccess>(&mesh);
  radial_inner.reallocate(mesh.LocalNx, mesh.LocalNy);
  radial_outer.reallocate(mesh.LocalNx, mesh.LocalNy);
  radial_inner = -1;
  radial_outer = -1;
  const std::array<std::pair<std::string, Matrix<int>*>, 2> sides{
      {{"inner", &radial_inner}, {"outer", &radial_outer}}};
  for (const auto& [name, source] : sides) {
    Field2D neighbour_x{&mesh};
    Field2D neighbour_y{&mesh};
    const std::string prefix = fmt::format("xmap_{}_", name);
    if (mesh.get(neighbour_x, prefix + "x", -1.0, false) != 0
        or mesh.get(neighbour_y, prefix + "y", -1.0, false) != 0) {
      throw BoutException("shiftedcell: the grid file has xmap_inner_x but not {0}x "
                          "and {0}y",
                          prefix);
    }
    BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOBNDRY")) {
      const auto gx = static_cast<int>(std::lround(neighbour_x[i]));
      if (gx < interior_begin or gx >= interior_end) {
        continue;
      }
      // Global y index with guard cells, as GlobalField3DAccess expects
      const auto gy = static_cast<int>(std::lround(neighbour_y[i])) + mesh.ystart;
      for (int z = 0; z < mesh.LocalNz; ++z) {
        radial_gather->request(radial_gather->xyzglobal(gx, gy, z));
      }
      (*source)(i.x(), i.y()) = radial_gather->xyzglobal(gx, gy, 0).ind;
    }
  }

  // Sets up the exchange, so that the places of the columns are known
  radial_gather->communicate(Field3D{0.0, &mesh});
  radial_inner_at.reallocate(mesh.LocalNx, mesh.LocalNy);
  radial_outer_at.reallocate(mesh.LocalNx, mesh.LocalNy);
  radial_inner_at = -1;
  radial_outer_at = -1;
  BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOBNDRY")) {
    radial_inner_at(i.x(), i.y()) =
        columnPosition(*radial_gather, radial_inner(i.x(), i.y()), mesh.LocalNz);
    radial_outer_at(i.x(), i.y()) =
        columnPosition(*radial_gather, radial_outer(i.x(), i.y()), mesh.LocalNz);
  }
}

void ShiftedCell::radialNeighbours(const Field3D& f, Field3D& inner,
                                   Field3D& outer) const {
  ASSERT1(hasRadialNeighbours());
  ASSERT1(f.getDirectionY() == YDirectionType::Standard);
  const auto columns = radial_gather->communicate(f);
  inner = copy(f);
  outer = copy(f);
  const std::array<const Matrix<int>*, 2> at{&radial_inner_at, &radial_outer_at};
  const std::array<Field3D*, 2> result{&inner, &outer};
  BOUT_FOR_SERIAL(i, mesh.getRegion2D("RGN_NOBNDRY")) {
    for (std::size_t side = 0; side < 2; ++side) {
      const int place = (*at.at(side))(i.x(), i.y());
      if (place >= 0) {
        std::copy_n(&columns.atPosition(place), mesh.LocalNz,
                    &(*result.at(side))(i.x(), i.y(), 0));
      }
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
