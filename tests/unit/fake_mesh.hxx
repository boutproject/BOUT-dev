#pragma once

#include <bout/boundary_region.hxx>
#include <bout/boundary_region_iter.hxx>
#include <bout/bout_types.hxx>
#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/coordinates.hxx>
#include <bout/field2d.hxx>
#include <bout/field3d.hxx>
#include <bout/field_data.hxx>
#include <bout/fieldgroup.hxx>
#include <bout/globals.hxx>
#include <bout/griddata.hxx>
#include <bout/mesh.hxx>
#include <bout/mpi_wrapper.hxx>
#include <bout/paralleltransform.hxx>
#include <bout/region.hxx>
#include <bout/sys/range.hxx>
#include <bout/unused.hxx>

#include <iterator>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

class Options;

namespace bout::testing {
struct Guards {
  int mxg = 1;
  int myg = 1;
  int mzg = 1;
};
} // namespace bout::testing

/// FakeMesh has just enough information to create fields
///
/// Notes:
///
/// - This is a mesh for a single process, so the global and local
/// indices are the same.
///
/// - There is a single guard cell at each of the start/end x/y/z grids.
///
/// - Only the **grid** information is assumed to be used -- anything
///   else will likely **not** work!
class FakeMesh : public Mesh {
public:
  FakeMesh(int nx, int ny, int nz, MpiWrapper& mpi_in,
           bout::testing::Guards nguards = {}) {
    // Mesh only on one process, so global and local indices are the
    // same
    GlobalNx = nx;
    GlobalNy = ny;
    GlobalNz = nz;
    GlobalNxNoBoundaries = nx - (2 * nguards.mxg);
    GlobalNyNoBoundaries = ny - (2 * nguards.myg);
    GlobalNzNoBoundaries = nz - (2 * nguards.mzg);
    LocalNx = nx;
    LocalNy = ny;
    LocalNz = nz;
    OffsetX = 0;
    OffsetY = 0;
    OffsetZ = 0;

    // These bits only for ADIOS2, also boring due to single process
    MapCountX = nx - (2 * nguards.mxg);
    MapCountY = ny - (2 * nguards.myg);
    MapCountZ = nz - (2 * nguards.mzg);
    MapGlobalX = nx;
    MapGlobalY = ny;
    MapGlobalZ = nz;
    MapLocalX = nx - (2 * nguards.mxg);
    MapLocalY = ny - (2 * nguards.myg);
    MapLocalZ = nz - (2 * nguards.mzg);

    // Small "inner" region
    xstart = nguards.mxg;
    xend = nx - nguards.mxg - 1;
    ystart = nguards.myg;
    yend = ny - nguards.myg - 1;
    zstart = nguards.mzg;
    zend = nz - nguards.mzg - 1;

    StaggerGrids = false;

    // Unused variables
    periodicX = false;
    IncIntShear = false;
    maxregionblocksize = MAXREGIONBLOCKSIZE;

    // Need some options for parallelTransform
    options = Options::getRoot();
    mpi = &mpi_in;
  }
  FakeMesh(int nx, int ny, int nz) : FakeMesh(nx, ny, nz, *bout::globals::mpi) {}
  FakeMesh(int nx, int ny, int nz, int nguards)
      : FakeMesh(nx, ny, nz, *bout::globals::mpi, {nguards, nguards, nguards}) {}

  void setCoordinates(std::shared_ptr<Coordinates> coords,
                      CELL_LOC location = CELL_CENTRE) {
    coords_map[location] = std::move(coords);
  }

  void setGridDataSource(GridDataSource* source_in) { source = source_in; }

  // Use this if the FakeMesh needs x- and y-boundaries
  void createBoundaries() {
    addBoundary(bout::boundary::NewBoundaryRegionXIn("core", ystart, yend, this));
    addBoundary(bout::boundary::NewBoundaryRegionXOut("sol", ystart, yend, this));
    addBoundary(bout::boundary::NewBoundaryRegionYUp("upper_target", xstart, xend, this));
    addBoundary(
        bout::boundary::NewBoundaryRegionYDown("lower_target", xstart, xend, this));
  }

  comm_handle send(FieldGroup& g) override { return sendZ(g); }
  comm_handle sendX(FieldGroup& UNUSED(g), comm_handle UNUSED(handle) = nullptr,
                    bool UNUSED(disable_corners) = false) override {
    return nullptr;
  }
  comm_handle sendY(FieldGroup& UNUSED(g),
                    comm_handle UNUSED(handle) = nullptr) override {
    return nullptr;
  }
  comm_handle sendZ(FieldGroup& g, comm_handle UNUSED(handle) = nullptr) override {
    // We need to copy the Z guards
    for (auto* f : g) {
      if (f->field_type() != FieldData::FieldType::field3d) {
        continue;
      }
      auto& f3D = *dynamic_cast<Field3D*>(f);
      for (int x = 0; x < LocalNx; ++x) {
        for (int y = 0; y < LocalNy; ++y) {
          for (int z = 0; z < zstart; ++z) {
            // zend - MZG + 1 + z
            f3D(x, y, z) = f3D(x, y, (zend - zstart + 1) + z);
          }
          for (int z = zend + 1; z < LocalNz; ++z) {
            f3D(x, y, z) = f3D(x, y, z - zend);
          }
        }
      }
    }

    return nullptr;
  }
  int wait(comm_handle UNUSED(handle)) override { return 0; }
  int getNXPE() const override { return 1; }
  int getNYPE() const override { return 1; }
  int getNZPE() const override { return 1; }
  int getXProcIndex() const override { return 0; }
  int getYProcIndex() const override { return 0; }
  int getZProcIndex() const override { return 0; }
  int getProcIndex([[maybe_unused]] int X, [[maybe_unused]] int Y,
                   [[maybe_unused]] int Z) const override {
    return 0;
  }
  std::set<std::string> getPossibleBoundaries() const override { return {}; }
  bool firstX() const override { return true; }
  bool lastX() const override { return true; }
  int sendXOut(BoutReal* UNUSED(buffer), int UNUSED(size), int UNUSED(tag)) override {
    return 0;
  }
  int sendXIn(BoutReal* UNUSED(buffer), int UNUSED(size), int UNUSED(tag)) override {
    return 0;
  }
  comm_handle irecvXOut(BoutReal* UNUSED(buffer), int UNUSED(size),
                        int UNUSED(tag)) override {
    return nullptr;
  }
  comm_handle irecvXIn(BoutReal* UNUSED(buffer), int UNUSED(size),
                       int UNUSED(tag)) override {
    return nullptr;
  }
  MPI_Comm getXcomm(int UNUSED(jy)) const override { return BoutComm::get(); }
  MPI_Comm getYcomm(int UNUSED(jx)) const override { return BoutComm::get(); }
  MPI_Comm getXZcomm() const override { return BoutComm::get(); }

  // Periodic Y
  int ix_separatrix{1000000}; // separatrix index

  bool periodicY(int jx) const override { return jx < ix_separatrix; }
  bool periodicY(int jx, BoutReal& UNUSED(ts)) const override {
    return jx < ix_separatrix;
  }
  int numberOfYBoundaries() const override { return 1; }
  std::pair<bool, BoutReal> hasBranchCutLower(int UNUSED(jx)) const override {
    return std::make_pair(false, 0.);
  }
  std::pair<bool, BoutReal> hasBranchCutUpper(int UNUSED(jx)) const override {
    return std::make_pair(false, 0.);
  }
  bool firstY() const override { return true; }
  bool lastY() const override { return true; }
  bool firstY(int UNUSED(xpos)) const override { return true; }
  bool lastY(int UNUSED(xpos)) const override { return true; }
  RangeIterator iterateBndryLowerY() const override {
    return RangeIterator(xstart, xend);
  }
  RangeIterator iterateBndryUpperY() const override {
    return RangeIterator(xstart, xend);
  }
  RangeIterator iterateBndryLowerOuterY() const override { return RangeIterator(); }
  RangeIterator iterateBndryLowerInnerY() const override { return RangeIterator(); }
  RangeIterator iterateBndryUpperOuterY() const override { return RangeIterator(); }
  RangeIterator iterateBndryUpperInnerY() const override { return RangeIterator(); }
  bool hasBndryLowerY() const override { return false; }
  bool hasBndryUpperY() const override { return false; }
  void addBoundary(std::shared_ptr<BoundaryRegionBase> region) override {
    boundaries.push_back(region);
  }
  std::vector<std::shared_ptr<BoundaryRegionBase>> getBoundaries() const override {
    return boundaries;
  }
  std::vector<std::shared_ptr<bout::boundary::BoundaryRegionFCI>>
  getBoundariesPar(BoundaryParType UNUSED(type)) const override {
    return std::vector<std::shared_ptr<bout::boundary::BoundaryRegionFCI>>();
  }
  BoutReal GlobalX(int jx) const override {
    return static_cast<BoutReal>(getGlobalXIndexNoBoundaries(jx)) / GlobalNxNoBoundaries;
  }
  BoutReal GlobalY(int jy) const override {
    return static_cast<BoutReal>(getGlobalYIndexNoBoundaries(jy)) / GlobalNyNoBoundaries;
  }
  BoutReal GlobalZ(int jz) const override {
    return static_cast<BoutReal>(getGlobalZIndexNoBoundaries(jz)) / GlobalNzNoBoundaries;
  }
  BoutReal GlobalX(BoutReal jx) const override { return jx; }
  BoutReal GlobalY(BoutReal jy) const override { return jy; }
  BoutReal GlobalZ(BoutReal jz) const override { return jz; }
  int getGlobalXIndex(int x) const override { return x; }
  int getGlobalXIndexNoBoundaries(int x) const override { return x - xstart; }
  int getGlobalYIndex(int y) const override { return y; }
  int getGlobalYIndexNoBoundaries(int y) const override { return y - ystart; }
  int getGlobalZIndex(int z) const override { return z; }
  int getGlobalZIndexNoBoundaries(int z) const override { return z - zstart; }
  int getLocalXIndex(int x) const override { return x; }
  int getLocalXIndexNoBoundaries(int x) const override { return x + xstart; }
  int getLocalYIndex(int y) const override { return y; }
  int getLocalYIndexNoBoundaries(int y) const override { return y + ystart; }
  int getLocalZIndex(int z) const override { return z; }
  int getLocalZIndexNoBoundaries(int z) const override { return z + zstart; }

  void initDerivs(Options* opt) {
    StaggerGrids = true;
    derivs_init(opt);
  }

  void createBoundaryRegions() {
    addRegion2D("RGN_LOWER_Y",
                Region<Ind2D>(0, LocalNx - 1, 0, ystart - 1, 0, 0, LocalNy, 1));
    addRegion3D("RGN_LOWER_Y", Region<Ind3D>(0, LocalNx - 1, 0, ystart - 1, zstart, zend,
                                             LocalNy, LocalNz));
    addRegion2D("RGN_LOWER_Y_THIN", getRegion2D("RGN_LOWER_Y"));
    addRegion3D("RGN_LOWER_Y_THIN", getRegion3D("RGN_LOWER_Y"));

    addRegion2D("RGN_UPPER_Y",
                Region<Ind2D>(0, LocalNx - 1, yend + 1, LocalNy - 1, 0, 0, LocalNy, 1));
    addRegion3D("RGN_UPPER_Y", Region<Ind3D>(0, LocalNx - 1, yend + 1, LocalNy - 1,
                                             zstart, zend, LocalNy, LocalNz));
    addRegion2D("RGN_UPPER_Y_THIN", getRegion2D("RGN_UPPER_Y"));
    addRegion3D("RGN_UPPER_Y_THIN", getRegion3D("RGN_UPPER_Y"));

    addRegion2D("RGN_INNER_X",
                Region<Ind2D>(0, xstart - 1, ystart, yend, 0, 0, LocalNy, 1));
    addRegion3D("RGN_INNER_X", Region<Ind3D>(0, xstart - 1, ystart, yend, zstart, zend,
                                             LocalNy, LocalNz));
    addRegionPerp("RGN_INNER_X",
                  Region<IndPerp>(0, xstart - 1, 0, 0, zstart, zend, 1, LocalNz));
    addRegionPerp("RGN_INNER_X_THIN",
                  Region<IndPerp>(0, xstart - 1, 0, 0, zstart, zend, 1, LocalNz));
    addRegion2D("RGN_INNER_X_THIN", getRegion2D("RGN_INNER_X"));
    addRegion3D("RGN_INNER_X_THIN", getRegion3D("RGN_INNER_X"));

    addRegion2D("RGN_OUTER_X",
                Region<Ind2D>(xend + 1, LocalNx - 1, ystart, yend, 0, 0, LocalNy, 1));
    addRegion3D("RGN_OUTER_X", Region<Ind3D>(xend + 1, LocalNx - 1, ystart, yend, zstart,
                                             zend, LocalNy, LocalNz));
    addRegionPerp("RGN_OUTER_X",
                  Region<IndPerp>(xend + 1, LocalNx - 1, 0, 0, zstart, zend, 1, LocalNz));
    addRegionPerp("RGN_OUTER_X_THIN",
                  Region<IndPerp>(xend + 1, LocalNx - 1, 0, 0, zstart, zend, 1, LocalNz));
    addRegion2D("RGN_OUTER_X_THIN", getRegion2D("RGN_OUTER_X"));
    addRegion3D("RGN_OUTER_X_THIN", getRegion3D("RGN_OUTER_X"));

    const auto boundary_names = {"RGN_LOWER_Y", "RGN_UPPER_Y", "RGN_INNER_X",
                                 "RGN_OUTER_X"};

    // Sum up and get unique points in the boundaries defined above
    addRegion2D("RGN_BNDRY", std::accumulate(begin(boundary_names), end(boundary_names),
                                             Region<Ind2D>{},
                                             [&](Region<Ind2D> a, const std::string& b) {
                                               return std::move(a) + getRegion2D(b);
                                             })
                                 .unique());

    addRegion3D("RGN_BNDRY",
                std::accumulate(begin(boundary_names), end(boundary_names),
                                Region<Ind3D>{},
                                [this](Region<Ind3D> a, const std::string& b) {
                                  return std::move(a) + getRegion3D(b);
                                })
                    .unique());
    addRegionPerp("RGN_BNDRY",
                  getRegionPerp("RGN_INNER_X") + getRegionPerp("RGN_OUTER_X"));
  }

  // Make this public so we can test it
  using Mesh::msg_len;

private:
  std::vector<std::shared_ptr<BoundaryRegionBase>> boundaries;
};

/// FakeGridDataSource provides a non-null GridDataSource* source to use with FakeMesh, to
/// allow testing of methods that use 'source' - in particular allowing
/// source->hasXBoundaryGuards and source->hasXBoundaryGuards to be called.
/// By passing in a set of values, the mesh->get routines can be used.
class FakeGridDataSource : public GridDataSource {
public:
  FakeGridDataSource() {}
  /// Constructor setting values which can be fetched from this source
  FakeGridDataSource(const Options& values) : values(values.copy()) {}

  /// Take an rvalue (e.g. initializer list), convert to lvalue and delegate constructor
  FakeGridDataSource(Options&& values) : FakeGridDataSource(values) {}

  bool hasVar(const std::string& name) const override { return values.isSet(name); }

  bool get([[maybe_unused]] Mesh* m, std::string& sval, const std::string& name,
           const std::string& def = "") override {
    if (values[name].isSet()) {
      sval = values[name].as<std::string>();
      return true;
    }
    sval = def;
    return false;
  }
  bool get([[maybe_unused]] Mesh* m, int& ival, const std::string& name,
           int def = 0) override {
    if (values[name].isSet()) {
      ival = values[name].as<int>();
      return true;
    }
    ival = def;
    return false;
  }
  bool get([[maybe_unused]] Mesh* m, BoutReal& rval, const std::string& name,
           BoutReal def = 0.0) override {
    if (values[name].isSet()) {
      rval = values[name].as<BoutReal>();
      return true;
    }
    rval = def;
    return false;
  }
  bool get(Mesh* mesh, Field2D& fval, const std::string& name, BoutReal def = 0.0,
           CELL_LOC UNUSED(location) = CELL_DEFAULT) override {
    if (values[name].isSet()) {
      fval = values[name].as(Field2D(0.0, mesh));
      return true;
    }
    fval = def;
    return false;
  }
  bool get(Mesh* mesh, Field3D& fval, const std::string& name, BoutReal def = 0.0,
           CELL_LOC UNUSED(location) = CELL_DEFAULT) override {
    if (values[name].isSet()) {
      fval = values[name].as(Field3D(0.0, mesh));
      return true;
    }
    fval = def;
    return false;
  }
  bool get(Mesh* mesh, FieldPerp& fval, const std::string& name, BoutReal def = 0.0,
           CELL_LOC UNUSED(location) = CELL_DEFAULT) override {
    if (values[name].isSet()) {
      fval = values[name].as(FieldPerp(0.0, mesh));
      return true;
    }
    fval = def;
    return false;
  }

  bool get([[maybe_unused]] Mesh* m, [[maybe_unused]] std::vector<int>& var,
           [[maybe_unused]] const std::string& name, [[maybe_unused]] int len,
           [[maybe_unused]] int def = 0, Direction = GridDataSource::X) override {
    throw BoutException("Not Implemented");
    return false;
  }
  bool get([[maybe_unused]] Mesh* m, [[maybe_unused]] std::vector<BoutReal>& var,
           [[maybe_unused]] const std::string& name, [[maybe_unused]] int len,
           [[maybe_unused]] int def = 0,
           Direction UNUSED(dir) = GridDataSource::X) override {
    throw BoutException("Not Implemented");
    return false;
  }

  bool hasXBoundaryGuards(Mesh* UNUSED(m)) override { return true; }

  bool hasYBoundaryGuards() override { return true; }

private:
  Options values; ///< Store values to be returned by get()
};

// A mock ParallelTransform to test transform_from_field_aligned
// property of FieldFactory. For now, the transform just returns the
// negative of the input. Ideally, this will get moved to GoogleMock
// when we start using it.
//
// Can turn off the ability to do the transform. Should still be valid
class MockParallelTransform : public ParallelTransform {
public:
  MockParallelTransform(Mesh& mesh, bool allow_transform_)
      : ParallelTransform(mesh), allow_transform(allow_transform_) {}
  ~MockParallelTransform() = default;

  void calcParallelSlices(Field3D&) override {}

  bool canToFromFieldAligned() const override { return allow_transform; }

  bool requiresTwistShift(bool, YDirectionType) override { return false; }

  void checkInputGrid() override {}

  Field3D fromFieldAligned(const Field3D& f, const std::string&) override {
    if (f.getDirectionY() != YDirectionType::Aligned) {
      throw BoutException("Unaligned field passed to fromFieldAligned");
    }
    return -f;
  }

  FieldPerp fromFieldAligned(const FieldPerp& f, const std::string&) override {
    if (f.getDirectionY() != YDirectionType::Aligned) {
      throw BoutException("Unaligned field passed to fromFieldAligned");
    }
    return -f;
  }

  Field3D toFieldAligned(const Field3D& f, const std::string&) override {
    if (f.getDirectionY() != YDirectionType::Standard) {
      throw BoutException("Aligned field passed to toFieldAligned");
    }
    return -f;
  }
  FieldPerp toFieldAligned(const FieldPerp& f, const std::string&) override {
    if (f.getDirectionY() != YDirectionType::Standard) {
      throw BoutException("Aligned field passed to toFieldAligned");
    }
    return -f;
  }

private:
  const bool allow_transform;
};
