// SPDX-License-Identifier: LGPL-3.0-or-later
#include <bout/build_defines.hxx>
#include <bout/globals.hxx>
#include <bout/invert/coupledxy.hxx>

#include <memory>
#include <string>

#if BOUT_HAS_PETSC
#include <bout/bout_types.hxx>
#include <bout/boutcomm.hxx>
#include <bout/boutexception.hxx>
#include <bout/field.hxx>
#include <bout/field2d.hxx>
#include <bout/globalindexer.hxx>
#include <bout/mesh.hxx>
#include <bout/options.hxx>
#include <bout/petsc_interface.hxx>
#include <bout/petsclib.hxx>
#include <bout/region.hxx>
#include <bout/sys/timer.hxx>

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>
#include <functional>
#include <utility>
#include <vector>

namespace {
/// Propagate a local failure before any rank enters the next collective.
template <typename Function>
void collectively(const Function& function) {
  std::exception_ptr error;
  try {
    function();
  } catch (...) {
    error = std::current_exception();
  }
  int failed = error ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, BoutComm::get());
  if (failed) {
    if (error) {
      std::rethrow_exception(error);
    }
    throw BoutException("CoupledXY assembly failed on another rank");
  }
}

struct ProbeColor {
  std::vector<Ind2D> seeds;                        // Owned cells set to one in this probe
  std::vector<std::pair<Ind2D, PetscInt>> entries; // Local row cell, global column cell
};

/// Colour the cell graph once. Fields at a cell are probed separately so the
/// same colours work for every block size and for both AIJ and BAIJ matrices.
std::vector<ProbeColor> makeProbes(const GlobalIndexer<Field2D>& index) {
  struct Coloring {
    Mat graph{};
    MatColoring algorithm{};
    ISColoring result{};
    Coloring() = default;
    Coloring(const Coloring&) = delete;
    Coloring& operator=(const Coloring&) = delete;
    Coloring(Coloring&&) = delete;
    Coloring& operator=(Coloring&&) = delete;
    ~Coloring() {
      ISColoringDestroy(&result);
      MatColoringDestroy(&algorithm);
      MatDestroy(&graph);
    }
  } coloring;

  const PetscInt size = index.size();
  BOUT_DO_PETSC(MatCreateAIJ(BoutComm::get(), size, size, PETSC_DETERMINE,
                             PETSC_DETERMINE, std::min<PetscInt>(5, size), nullptr, 5,
                             nullptr, &coloring.graph));
  BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
    for (const auto j : CoupledXY::points(i)) {
      if (index.getGlobal(j) >= 0) {
        BOUT_DO_PETSC(MatSetValue(coloring.graph, index.getGlobal(i), index.getGlobal(j),
                                  1.0, INSERT_VALUES));
      }
    }
  }
  BOUT_DO_PETSC(MatAssemblyBegin(coloring.graph, MAT_FINAL_ASSEMBLY));
  BOUT_DO_PETSC(MatAssemblyEnd(coloring.graph, MAT_FINAL_ASSEMBLY));
  BOUT_DO_PETSC(MatColoringCreate(coloring.graph, &coloring.algorithm));
  BOUT_DO_PETSC(MatColoringSetType(coloring.algorithm, MATCOLORINGGREEDY));
  BOUT_DO_PETSC(MatColoringSetDistance(coloring.algorithm, 2));
  BOUT_DO_PETSC(MatColoringApply(coloring.algorithm, &coloring.result));
  const ISColoringValue* owned{nullptr};
  PetscInt count{0};
  BOUT_DO_PETSC(ISColoringGetColors(coloring.result, nullptr, &count, &owned));
  std::vector<ProbeColor> probes(count);
  Field2D colors{-1., index.getMesh()};
  BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
    const auto color = owned[index.getGlobal(i) - index.getGlobalStart()];
    colors[i] = color;
    probes[color].seeds.push_back(i);
  }
  index.getMesh()->communicate(colors);

  collectively([&] {
    BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
      for (const auto j : CoupledXY::points(i)) {
        const auto column = index.getGlobal(j);
        if (column < 0) {
          continue;
        }
        auto& entries = probes.at(static_cast<int>(colors[j])).entries;
        if (!entries.empty() && entries.back().first == i) {
          // Periodic neighbours can name the same unknown twice.
          if (entries.back().second != column) {
            throw BoutException("CoupledXY: overlapping columns in a probe");
          }
        } else {
          entries.emplace_back(i, column);
        }
      }
    }
  });
  return probes;
}

/// PETSc objects for one system size. Unknowns are interleaved by cell:
/// global row = (global cell index) * fields + field. Implements Matrix so the
/// assembly callback writes straight into the PETSc matrix.
struct PetscSystem : CoupledXY::Matrix {
  PetscSystem(const GlobalIndexer<Field2D>& index, int fields)
      : index(index), fields(fields) {}
  PetscSystem(const PetscSystem&) = delete;
  PetscSystem& operator=(const PetscSystem&) = delete;
  PetscSystem(PetscSystem&&) = delete;
  PetscSystem& operator=(PetscSystem&&) = delete;
  ~PetscSystem() override {
    KSPDestroy(&ksp);
    VecDestroy(&rhs);
    VecDestroy(&solution);
    MatDestroy(&matrix);
  }

  void initialise(PetscLib& lib) {
    // One row per (cell, field) for the locally owned interior cells
    const PetscInt cells = index.size();
    BOUT_DO_PETSC(MatCreate(BoutComm::get(), &matrix));
    BOUT_DO_PETSC(MatSetSizes(matrix, cells * fields, cells * fields, PETSC_DETERMINE,
                              PETSC_DETERMINE));
    BOUT_DO_PETSC(MatSetBlockSize(matrix, fields));
    BOUT_DO_PETSC(MatSetType(matrix, MATAIJ));
    // Allow e.g. mat_type = baij, whose point-block ILU suits strongly coupled fields
    lib.setOptionsFromInputFile(matrix);

    // Preallocate one fields x fields block per distinct neighbour that is an
    // unknown, split by whether its rows are owned by this rank.
    const int first = index.getGlobalStart();
    std::vector<PetscInt> local(cells, 0);
    std::vector<PetscInt> remote(cells, 0);
    BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
      // A neighbour may repeat, e.g. both Y neighbours with two periodic Y cells
      std::array<int, 5> columns{};
      auto* end = columns.data();
      const int row = index.getGlobal(i) - first;
      for (const auto& j : CoupledXY::points(i)) {
        const int global = index.getGlobal(j);
        if (global >= 0 && std::find(columns.data(), end, global) == end) {
          *end++ = global;
          auto& counts = (global >= first && global < first + cells) ? local : remote;
          ++counts[row];
        }
      }
    }
    // The upper-triangular counts (SBAIJ only) reuse the full counts as a bound
    BOUT_DO_PETSC(MatXAIJSetPreallocation(matrix, fields, local.data(), remote.data(),
                                          local.data(), remote.data()));
    // Couplings beyond the preallocation are allowed, just slower
    BOUT_DO_PETSC(MatSetOption(matrix, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
    // Vectors share the matrix layout and block size
    BOUT_DO_PETSC(MatCreateVecs(matrix, &solution, &rhs));
    BOUT_DO_PETSC(VecSet(solution, 0.0));
    // Krylov solver and preconditioner, configured from the [petsc] options
    BOUT_DO_PETSC(KSPCreate(BoutComm::get(), &ksp));
    lib.setOptionsFromInputFile(ksp);
  }

  void add(Ind2D i, int equation, int variable, const CoupledXY::Stencil& weights,
           BoutReal scale) override {
    const PetscInt row = checkedRow(i, equation, variable);
    const auto neighbours = CoupledXY::points(i);
    std::array<PetscInt, 5> columns{};
    std::array<PetscScalar, 5> values{};
    PetscInt count = 0;
    // Map each neighbour to its column in the `variable` block. Physical guard
    // cells have no column, so they may only carry a zero weight.
    for (std::size_t side = 0; side < weights.size(); ++side) {
      const auto global = index.getGlobal(neighbours.at(side));
      const auto weight = weights.at(side);
      if (global < 0) {
        if (weight != 0.0) {
          throw BoutException("CoupledXY: nonzero coefficient points outside the domain");
        }
        continue;
      }
      // Insert explicit zeros too: a coefficient that is zero now may be nonzero
      // on the next setCoefs, and a changing pattern forces reallocation and a
      // fresh symbolic factorisation.
      columns.at(count) = (PetscInt{global} * fields) + variable;
      values.at(count) = scale * weight;
      ++count;
    }
    BOUT_DO_PETSC(
        MatSetValues(matrix, 1, &row, count, columns.data(), values.data(), ADD_VALUES));
  }

  void add(Ind2D i, int equation, int variable, BoutReal value) override {
    const PetscInt row = checkedRow(i, equation, variable);
    const PetscInt column = (PetscInt{index.getGlobal(i)} * fields) + variable;
    const PetscScalar scalar = value;
    BOUT_DO_PETSC(MatSetValues(matrix, 1, &row, 1, &column, &scalar, ADD_VALUES));
  }

  /// Put every locally owned row's diagonal in the pattern. ILU, LU, Jacobi and
  /// SOR all reject a matrix with a structurally missing diagonal entry.
  void addDiagonalPattern() {
    BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
      for (int f = 0; f < fields; ++f) {
        add(i, f, f, 0.0);
      }
    }
  }

  /// Global row of `equation` at cell i. Checks the block indices and that i is
  /// a locally owned interior cell.
  PetscInt checkedRow(Ind2D i, int equation, int variable) const {
    const auto* mesh = index.getMesh();
    if (equation < 0 || equation >= fields || variable < 0 || variable >= fields
        || i.x() < mesh->xstart || i.x() > mesh->xend || i.y() < mesh->ystart
        || i.y() > mesh->yend) {
      throw BoutException("CoupledXY: invalid block ({}, {}) or nonlocal row at {}",
                          equation, variable, i.ind);
    }
    return (PetscInt{index.getGlobal(i)} * fields) + equation;
  }

  /// Interleave the fields in the same order for local vectors and global matrix rows.
  PetscInt localOffset(Ind2D i) const {
    return PetscInt{index.getGlobal(i) - index.getGlobalStart()} * fields;
  }

  const GlobalIndexer<Field2D>& index;
  const int fields;
  Mat matrix{nullptr};
  Vec rhs{nullptr};
  Vec solution{nullptr};
  KSP ksp{nullptr};
};

/// CoupledXY backed by PETSc. The GlobalIndexer numbers interior cells across
/// all ranks; inter-processor guards hold their owner's numbers and physical
/// guards hold -1.
class PetscCoupledXY : public CoupledXY {
public:
  PetscCoupledXY(Mesh* mesh, Options* options, std::string prefix)
      : lib(options, std::move(prefix)), index(mesh),
        accept_iteration_limit(
            (*options)["accept_iteration_limit"]
                .doc("Return the last iterate instead of throwing when the Krylov "
                     "solver reaches its iteration limit, e.g. for an inexact solve "
                     "inside a preconditioner. Other failures still throw.")
                .withDefault(false)) {}

  bool isUnknown(Ind2D i) const override { return index.getGlobal(i) >= 0; }

  void setCoefs(int fields, const std::function<void(Matrix&)>& assemble) override {
    assembleMatrix(fields, assemble);
  }

  void setOperator(int fields, const Operator& apply) override {
    assembleMatrix(fields, [&](PetscSystem& next) {
      if (probes.empty()) {
        probes = makeProbes(index);
      }
      std::vector<PetscInt> rows(fields);
      std::vector<PetscScalar> values(fields);
      for (const auto& color : probes) {
        for (int variable = 0; variable < fields; ++variable) {
          collectively([&] {
            Fields input;
            for (int f = 0; f < fields; ++f) {
              input.emplace_back(0., index.getMesh());
            }
            for (const auto i : color.seeds) {
              input[variable][i] = 1.;
            }
            auto output = apply(input);
            if (static_cast<int>(output.size()) != fields) {
              throw BoutException("CoupledXY: expected {} operator outputs", fields);
            }
            for (const auto& f : output) {
              if (!f.isAllocated() || f.getMesh() != index.getMesh()
                  || f.getLocation() != CELL_CENTRE) {
                throw BoutException(
                    "CoupledXY requires cell-centred outputs on its mesh");
              }
            }
            for (const auto& [i, cell] : color.entries) {
              const PetscInt col = (cell * fields) + variable;
              for (int f = 0; f < fields; ++f) {
                rows[f] = (PetscInt{index.getGlobal(i)} * fields) + f;
                values[f] = output[f][i];
              }
              BOUT_DO_PETSC(MatSetValues(next.matrix, fields, rows.data(), 1, &col,
                                         values.data(), ADD_VALUES));
            }
          });
        }
      }
    });
  }

private:
  template <typename Assemble>
  void assembleMatrix(int fields, const Assemble& assemble) {
    const Timer timer("coupledxy_assemble");
    if (fields < 1) {
      throw BoutException("CoupledXY requires at least one field");
    }
    solved = false;
    // Reuse the existing system when the number of fields is unchanged. Zeroing
    // the entries keeps its sparsity pattern, so PETSc can reuse its storage.
    auto next = std::move(system);
    if (!next || next->fields != fields) {
      next = std::make_unique<PetscSystem>(index, fields);
      next->initialise(lib);
    }
    BOUT_DO_PETSC(MatZeroEntries(next->matrix));
    collectively([&] {
      next->addDiagonalPattern();
      assemble(*next);
    });
    // By default the preconditioner is rebuilt from the new values at the next solve
    BOUT_DO_PETSC(MatAssemblyBegin(next->matrix, MAT_FINAL_ASSEMBLY));
    BOUT_DO_PETSC(MatAssemblyEnd(next->matrix, MAT_FINAL_ASSEMBLY));
    BOUT_DO_PETSC(KSPSetOperators(next->ksp, next->matrix, next->matrix));
    system = std::move(next);
  }

public:
  std::vector<Field2D> solve(const std::vector<Field2D>& rhs) override {
    const Timer timer("coupledxy_solve");
    if (!system || static_cast<int>(rhs.size()) != system->fields) {
      throw BoutException("CoupledXY: supply one RHS per field after calling setCoefs");
    }
    solved = false;
    std::vector<Field2D> result;
    result.reserve(rhs.size());
    for (const auto& field : rhs) {
      if (field.getMesh() != index.getMesh() || field.getLocation() != CELL_CENTRE
          || !field.isAllocated()) {
        throw BoutException("CoupledXY requires allocated cell-centred RHS on its mesh");
      }
      result.emplace_back(zeroFrom(field));
    }
    // Copy the interior RHS into the PETSc vector, interleaving the fields
    PetscScalar* b = nullptr;
    BOUT_DO_PETSC(VecGetArray(system->rhs, &b));
    BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
      const auto offset = system->localOffset(i);
      for (int f = 0; f < system->fields; ++f) {
        b[offset + f] = rhs[f][i];
      }
    }
    BOUT_DO_PETSC(VecRestoreArray(system->rhs, &b));
    BOUT_DO_PETSC(KSPSolve(system->ksp, system->rhs, system->solution));
    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    BOUT_DO_PETSC(KSPGetConvergedReason(system->ksp, &reason));
    // The reason is the same on every rank, so all ranks throw together
    if (reason <= 0 && (reason != KSP_DIVERGED_ITS || !accept_iteration_limit)) {
      throw BoutException("CoupledXY solve failed to converge (KSP reason {}: {})",
                          static_cast<int>(reason), KSPConvergedReasons[reason]);
    }
    // Copy the solution back to the interior; guard cells stay zero
    const PetscScalar* x = nullptr;
    BOUT_DO_PETSC(VecGetArrayRead(system->solution, &x));
    BOUT_FOR_SERIAL(i, index.getRegionNobndry()) {
      const auto offset = system->localOffset(i);
      for (int f = 0; f < system->fields; ++f) {
        result[f][i] = PetscRealPart(x[offset + f]);
      }
    }
    BOUT_DO_PETSC(VecRestoreArrayRead(system->solution, &x));
    solved = true;
    return result;
  }

  BoutReal relativeResidual() const override {
    if (!solved) {
      throw BoutException("CoupledXY: no solution for the current coefficients");
    }
    // b - A x for the KSP's last solution
    const bout::petsc::UniqueVec residual{new Vec{nullptr}};
    BOUT_DO_PETSC(KSPBuildResidual(system->ksp, nullptr, nullptr, residual.get()));
    PetscReal rnorm = 0.0;
    PetscReal bnorm = 0.0;
    BOUT_DO_PETSC(VecNorm(*residual, NORM_2, &rnorm));
    BOUT_DO_PETSC(VecNorm(system->rhs, NORM_2, &bnorm));
    return bnorm > 0.0 ? rnorm / bnorm : rnorm;
  }

private:
  PetscLib lib;
  GlobalIndexer<Field2D> index;
  std::vector<ProbeColor> probes;
  const bool accept_iteration_limit;
  std::unique_ptr<PetscSystem> system;
  bool solved{false};
};

// Register the backend; without PETSc it is listed as unavailable instead
const CoupledXYFactory::RegisterInFactory<PetscCoupledXY> register_petsc("petsc");
} // namespace
#else
namespace {
const CoupledXYFactory::RegisterUnavailableInFactory
    register_petsc("petsc", "BOUT++ was not configured with PETSc");
}
#endif

// Defined here so the linker keeps the registration above
void CoupledXYFactory::ensureRegistered() {}

std::unique_ptr<CoupledXY> CoupledXY::create(Mesh* mesh, Options* options,
                                             const std::string& prefix) {
  return CoupledXYFactory::getInstance().create(
      mesh != nullptr ? mesh : bout::globals::mesh, options, prefix);
}
