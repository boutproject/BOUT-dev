#include "bout/fv_ops.hxx"
#include "fmt/format.h"
#include "bout/array.hxx"
#include "bout/build_defines.hxx"
#include "bout/fv_ops_impl.hxx"

#include "bout/assert.hxx"
#include "bout/bout_types.hxx"
#include "bout/boutexception.hxx"
#include "bout/build_config.hxx"
#include "bout/coordinates.hxx"
#include "bout/field2d.hxx"
#include "bout/field3d.hxx"
#include "bout/globals.hxx"
#include "bout/msg_stack.hxx"
#include "bout/output.hxx"
#include "bout/region.hxx"
#include "bout/utils.hxx"
#include <bout/yboundary_regions.hxx>

#if BOUT_HAS_PETSC
#include <bout/petsclib.hxx>
#include <petscmat.h>
#include <petscsys.h>
#include <petscsystypes.h>
#include <petscvec.h>
#endif

#include <cstddef>
#include <limits>
#include <map>
#include <math.h>
#include <memory>
#include <vector>

#if !BOUT_HAS_PETSC
using PetscInt = int;
#endif

namespace {
template <class T>
struct Slices {
  T c;
  T up;
  T down;
  Slices(bool use_slices, const T& field)
      : c(use_slices ? field : toFieldAligned(field)), up(use_slices ? field.yup() : c),
        down(use_slices ? field.ydown() : c) {}
};
template <class T>
Slices<T> makeslices(bool use_slices, const T& field) {
  return Slices<T>(use_slices, field);
}
} // namespace

namespace FV {

Field3D Div_a_Grad_perp(const Field3D& a, const Field3D& f) {
  ASSERT2(a.getLocation() == f.getLocation());

  Mesh* mesh = a.getMesh();

  Field3D result{zeroFrom(f)};

  Coordinates* coord = f.getCoordinates();

  // Flux in x

  const int xs = mesh->xstart - 1;
  const int xe = mesh->xend;
  if (xs >= 0) {
    for (int i = xs; i <= xe; i++) {
      for (int j = mesh->ystart; j <= mesh->yend; j++) {
        for (int k = mesh->zstart; k <= mesh->zend; k++) {
          // Calculate flux from i to i+1

          const BoutReal fout = 0.5 * (a(i, j, k) + a(i + 1, j, k))
                                * (coord->J(i, j, k) * coord->g11(i, j, k)
                                   + coord->J(i + 1, j, k) * coord->g11(i + 1, j, k))
                                * (f(i + 1, j, k) - f(i, j, k))
                                / (coord->dx(i, j, k) + coord->dx(i + 1, j, k));

          result(i, j, k) += fout / (coord->dx(i, j, k) * coord->J(i, j, k));
          result(i + 1, j, k) -= fout / (coord->dx(i + 1, j, k) * coord->J(i + 1, j, k));
        }
      }
    }
  } else {
    ASSERT1(mesh->xend == 0);
  }

  const bool fci = f.hasParallelSlices() && a.hasParallelSlices();

  if (bout::build::use_metric_3d and fci) {
    // 3D Metric, need yup/ydown fields.
    // Requires previous communication of metrics
    // -- should insert communication here?
    if (!coord->g23().hasParallelSlices() || !coord->g_23().hasParallelSlices()
        || !coord->dy().hasParallelSlices() || !coord->dz().hasParallelSlices()
        || !coord->Bxy().hasParallelSlices() || !coord->J().hasParallelSlices()) {
      throw BoutException("metrics have no yup/down!");
    }
  }

  // A singleton global Y mesh has no Y derivatives, even if guards exist.
  const bool y_derivatives = mesh->GlobalNy > 1;
  ASSERT1(!y_derivatives || mesh->ystart > 0);

  // Y fluxes and the mixed part of the Z flux require Y derivatives.

  // Fields containing values along the magnetic field

  // Values on this y slice (centre).
  // This is needed because toFieldAligned may modify the field
  const auto f_slice = makeslices(fci, f);
  const auto a_slice = makeslices(fci, a);

  // Only in 3D case with FCI do the metrics have parallel slices
  const bool metric_fci = fci and bout::build::use_metric_3d;
  const auto g23 = makeslices(metric_fci, coord->g23());
  const auto g_23 = makeslices(metric_fci, coord->g_23());
  const auto J = makeslices(metric_fci, coord->J());
  const auto dy = makeslices(metric_fci, coord->dy());
  const auto dz = makeslices(metric_fci, coord->dz());
  const auto Bxy = makeslices(metric_fci, coord->Bxy());

  // Result of the Y and Z fluxes
  Field3D yzresult(0.0, mesh);
  if (!fci) {
    yzresult.setDirectionY(YDirectionType::Aligned);
  }

  // Y flux
  if (y_derivatives) {
    BOUT_FOR(i, yzresult.getRegion("RGN_NOBNDRY")) {
      auto ikp = i.zp();
      auto ikm = i.zm();
      {
        const BoutReal coef = 0.5
                              * (g_23.c[i] / SQ(J.c[i] * Bxy.c[i])
                                 + g_23.up[i.yp()] / SQ(J.up[i.yp()] * Bxy.up[i.yp()]));

        // Calculate Z derivative at y boundary
        const BoutReal dfdz = 0.5
                              * (f_slice.c[ikp] - f_slice.c[ikm] + f_slice.up[ikp.yp()]
                                 - f_slice.up[ikm.yp()])
                              / (dz.c[i] + dz.up[i.yp()]);

        // Y derivative
        const BoutReal dfdy =
            2. * (f_slice.up[i.yp()] - f_slice.c[i]) / (dy.up[i.yp()] + dy.c[i]);

        const BoutReal fout = 0.25 * (a_slice.c[i] + a_slice.up[i.yp()])
                              * (J.c[i] * g23.c[i] + J.up[i.yp()] * g23.up[i.yp()])
                              * (dfdz - coef * dfdy);

        yzresult[i] += fout / (dy.c[i] * J.c[i]);
      }
      {
        // Calculate flux between j and j-1
        const BoutReal coef =
            0.5
            * (g_23.c[i] / SQ(J.c[i] * Bxy.c[i])
               + g_23.down[i.ym()] / SQ(J.down[i.ym()] * Bxy.down[i.ym()]));

        const BoutReal dfdz = 0.5
                              * (f_slice.c[ikp] - f_slice.c[ikm] + f_slice.down[ikp.ym()]
                                 - f_slice.down[ikm.ym()])
                              / (dz.c[i] + dz.down[i.ym()]);

        const BoutReal dfdy =
            2. * (f_slice.c[i] - f_slice.down[i.ym()]) / (dy.c[i] + dy.down[i.ym()]);

        const BoutReal fout = 0.25 * (a_slice.c[i] + a_slice.down[i.ym()])
                              * (J.c[i] * g23.c[i] + J.down[i.ym()] * g23.down[i.ym()])
                              * (dfdz - coef * dfdy);

        yzresult[i] -= fout / (dy.c[i] * J.c[i]);
      }
    }
  }

  // Z flux exists independently of Y guards or Y derivatives.
  BOUT_FOR(i, yzresult.getRegion("RGN_NOBNDRY")) {
    const auto ikm = i.zm();
    const auto ikp = i.zp();

    const BoutReal cell_area = J.c[i] * dz.c[i];
    const BoutReal coef =
        y_derivatives ? g_23.c[i] / (dy.up[i.yp()] + (2. * dy.c[i]) + dy.down[i.ym()])
                            / SQ(J.c[i] * Bxy.c[i])
                      : 0.0;
    const BoutReal f_slice_coeff =
        y_derivatives ? f_slice.up[i.yp()] - f_slice.down[i.ym()] : 0.0;

    {
      // Flux between k+1 and k
      const BoutReal y_correction =
          y_derivatives
              ? coef * (f_slice_coeff + f_slice.up[ikp.yp()] - f_slice.down[ikp.ym()])
              : 0.0;

      const BoutReal fout =
          0.25 * (a_slice.c[i] + a_slice.c[ikp])
          * ((J.c[i] * coord->g33()[i]) + (J.c[ikp] * coord->g33()[ikp]))
          * (((f_slice.c[ikp] - f_slice.c[i]) / dz.c[i]) - y_correction);

      yzresult[i] += fout / cell_area;
    }
    {
      // Flux between k and k-1
      const BoutReal y_correction =
          y_derivatives
              ? coef * (f_slice_coeff + f_slice.up[ikm.yp()] - f_slice.down[ikm.ym()])
              : 0.0;

      const BoutReal fout =
          0.25 * (a_slice.c[i] + a_slice.c[ikm])
          * ((J.c[i] * coord->g33()[i]) + (J.c[ikm] * coord->g33()[ikm]))
          * (((f_slice.c[i] - f_slice.c[ikm]) / dz.c[ikm]) - y_correction);

      yzresult[i] -= fout / cell_area;
    }
  }

  // Check if we need to transform back
  if (fci) {
    result += yzresult;
  } else {
    result += fromFieldAligned(yzresult);
  }

  return result;
}

Field3D Div_par_K_Grad_par(const Field3DParallel& Kin, const Field3DParallel& fin,
                           bool bndry_flux) {

  ASSERT2(Kin.getLocation() == fin.getLocation());

  const Mesh* mesh = Kin.getMesh();

  const bool use_parallel_slices = (Kin.hasParallelSlices() && fin.hasParallelSlices());

  const auto& K = use_parallel_slices ? Kin : toFieldAligned(Kin, "RGN_NOX");
  const auto& f = use_parallel_slices ? fin : toFieldAligned(fin, "RGN_NOX");

  Field3D result{zeroFrom(f)};

  // K and f fields in yup and ydown directions
  const auto& Kup = use_parallel_slices ? Kin.yup() : K;
  const auto& Kdown = use_parallel_slices ? Kin.ydown() : K;
  const auto& fup = use_parallel_slices ? fin.yup() : f;
  const auto& fdown = use_parallel_slices ? fin.ydown() : f;

  const Coordinates* coord = fin.getCoordinates();
  const auto& yboundary = coord->getYBoundary();

  BOUT_FOR(i, result.getRegion("RGN_NOBNDRY")) {
    // Calculate flux at upper surface

    if (bndry_flux
        || (not K.isFci()
            and (mesh->periodicY(i.x()) || !mesh->lastY(i.x()) || (i.y() != mesh->yend)))
        or (K.isFci() and yboundary.contains<+1>(i))) {
      const auto iyp = i.yp();
      const BoutReal c = 0.5 * (K[i] + Kup[iyp]); // K at the upper boundary
      const BoutReal J = 0.5 * (coord->J()[i] + coord->J()[iyp]); // Jacobian at boundary
      const BoutReal g_22 = 0.5 * (coord->g_22()[i] + coord->g_22()[iyp]);

      const BoutReal gradient =
          2. * (fup[iyp] - f[i]) / (coord->dy()[i] + coord->dy()[iyp]);

      const BoutReal flux = c * J * gradient / g_22;

      result[i] += flux / (coord->dy()[i] * coord->J()[i]);
    }

    // Calculate flux at lower surface
    if (bndry_flux
        || (not K.isFci()
            and (mesh->periodicY(i.x()) || !mesh->firstY(i.x())
                 || (i.y() != mesh->ystart)))
        or (K.isFci() and yboundary.contains<-1>(i))) {
      const auto iym = i.ym();
      const BoutReal c = 0.5 * (K[i] + Kdown[iym]); // K at the lower boundary
      const BoutReal J = 0.5 * (coord->J()[i] + coord->J()[iym]); // Jacobian at boundary

      const BoutReal g_22 = 0.5 * (coord->g_22()[i] + coord->g_22()[iym]);

      const BoutReal gradient =
          2. * (f[i] - fdown[iym]) / (coord->dy()[i] + coord->dy()[iym]);

      const BoutReal flux = c * J * gradient / g_22;

      result[i] -= flux / (coord->dy()[i] * coord->J()[i]);
    }
  }

  if (!use_parallel_slices) {
    // Shifted to field aligned coordinates, so need to shift back
    result = fromFieldAligned(result, "RGN_NOBNDRY");
  }

  return result;
}

Field3D D4DY4(const Field3D& d_in, const Field3D& f_in) {
  ASSERT1_FIELDS_COMPATIBLE(d_in, f_in);

  const Mesh* mesh = d_in.getMesh();

  Coordinates* coord = f_in.getCoordinates();

  ASSERT2(d_in.getDirectionY() == f_in.getDirectionY());
  const bool are_unaligned = ((d_in.getDirectionY() == YDirectionType::Standard)
                              and (f_in.getDirectionY() == YDirectionType::Standard));

  // Convert to field aligned coordinates
  Field3D d = are_unaligned ? toFieldAligned(d_in, "RGN_NOX") : d_in;
  Field3D f = are_unaligned ? toFieldAligned(f_in, "RGN_NOX") : f_in;

  Field3D result{zeroFrom(f)};

  for (int i = mesh->xstart; i <= mesh->xend; i++) {
    // Check for boundaries
    const bool yperiodic = mesh->periodicY(i);
    const bool has_upper_boundary = !yperiodic && mesh->lastY(i);
    const bool has_lower_boundary = !yperiodic && mesh->firstY(i);

    // Always calculate fluxes at upper Y cell boundary
    const int ystart =
        has_lower_boundary
            ? mesh->ystart
            : // Don't calculate flux from boundary mesh->ystart-1 into domain
            mesh->ystart - 1; // Calculate flux from last guard cell into domain

    const int yend = has_upper_boundary
                         ? mesh->yend - 1
                         : // Don't calculate flux from mesh->yend into boundary
                         mesh->yend;

    for (int j = ystart; j <= yend; j++) {
      for (int k = mesh->zstart; k <= mesh->zend; k++) {
        const BoutReal dy3 = SQ(coord->dy(i, j, k)) * coord->dy(i, j, k);
        // 3rd derivative at upper boundary

        const BoutReal d3fdy3 =
            (f(i, j + 2, k) - 3. * f(i, j + 1, k) + 3. * f(i, j, k) - f(i, j - 1, k))
            / dy3;

        const BoutReal flux = 0.5 * (d(i, j, k) + d(i, j + 1, k))
                              * (coord->J(i, j, k) + coord->J(i, j + 1, k)) * d3fdy3;

        result(i, j, k) += flux / (coord->J(i, j, k) * coord->dy(i, j, k));
        result(i, j + 1, k) -= flux / (coord->J(i, j + 1, k) * coord->dy(i, j + 1, k));
      }
    }
  }

  // Convert result back to non-aligned coordinates
  return are_unaligned ? fromFieldAligned(result, "RGN_NOBNDRY") : result;
}

Field3D D4DY4_Index(const Field3D& f_in, bool bndry_flux) {
  const Mesh* mesh = f_in.getMesh();

  // Convert to field aligned coordinates
  const bool is_unaligned = (f_in.getDirectionY() == YDirectionType::Standard);
  Field3D f = is_unaligned ? toFieldAligned(f_in, "RGN_NOX") : f_in;

  Field3D result{zeroFrom(f)};

  Coordinates* coord = f_in.getCoordinates();

  for (int i = mesh->xstart; i <= mesh->xend; i++) {
    const bool yperiodic = mesh->periodicY(i);

    const bool has_upper_boundary = !yperiodic && mesh->lastY(i);
    const bool has_lower_boundary = !yperiodic && mesh->firstY(i);

    for (int j = mesh->ystart; j <= mesh->yend; j++) {

      // Right boundary

      if (bndry_flux || (j != mesh->yend) || !has_upper_boundary) {
        // Calculate the fluxes

        if (j != mesh->yend || !has_upper_boundary) {

          for (int k = mesh->zstart; k <= mesh->zend; k++) {
            // Right boundary common factors
            const BoutReal common_factor = 0.25
                                           * (coord->dy(i, j, k) + coord->dy(i, j + 1, k))
                                           * (coord->J(i, j, j) + coord->J(i, j + 1, k));

            const BoutReal factor_rc =
                common_factor / (coord->J(i, j, k) * coord->dy(i, j, k));
            const BoutReal factor_rp =
                common_factor / (coord->J(i, j + 1, k) * coord->dy(i, j + 1, k));

            // Not on domain boundary
            // 3rd derivative at right cell boundary

            const BoutReal d3fdx3 = (f(i, j + 2, k) - (3. * f(i, j + 1, k))
                                     + (3. * f(i, j, k)) - f(i, j - 1, k));

            result(i, j, k) += d3fdx3 * factor_rc;
            result(i, j + 1, k) -= d3fdx3 * factor_rp;
          }
        } else {
          // At a domain boundary
          // Use a one-sided difference formula

          for (int k = mesh->zstart; k <= mesh->zend; k++) {
            // Right boundary common factors
            const BoutReal common_factor = 0.25
                                           * (coord->dy(i, j, k) + coord->dy(i, j + 1, k))
                                           * (coord->J(i, j, j) + coord->J(i, j + 1, k));

            const BoutReal factor_rc =
                common_factor / (coord->J(i, j, k) * coord->dy(i, j, k));
            const BoutReal factor_rp =
                common_factor / (coord->J(i, j + 1, k) * coord->dy(i, j + 1, k));

            const BoutReal d3fdx3 =
                -(((16. / 5) * 0.5 * (f(i, j + 1, k) + f(i, j, k))) // Boundary value f_b
                  - (6. * f(i, j, k))                               // f_0
                  + (4. * f(i, j - 1, k))                           // f_1
                  - ((6. / 5) * f(i, j - 2, k))                     // f_2
                );

            result(i, j, k) += d3fdx3 * factor_rc;
            result(i, j + 1, k) -= d3fdx3 * factor_rp;
          }
        }
      }

      // Left cell boundary

      if (bndry_flux || (j != mesh->ystart) || !has_lower_boundary) {
        // Calculate the fluxes

        if (j != mesh->ystart || !has_lower_boundary) {
          for (int k = mesh->zstart; k <= mesh->zend; k++) {
            const BoutReal common_factor = 0.25
                                           * (coord->dy(i, j, k) + coord->dy(i, j + 1, k))
                                           * (coord->J(i, j, k) + coord->J(i, j - 1, k));

            const BoutReal factor_lc =
                common_factor / (coord->J(i, j, k) * coord->dy(i, j, k));
            const BoutReal factor_lm =
                common_factor / (coord->J(i, j - 1, k) * coord->dy(i, j - 1, k));

            // Not on a domain boundary
            const BoutReal d3fdx3 = (f(i, j + 1, k) - (3. * f(i, j, k))
                                     + (3. * f(i, j - 1, k)) - f(i, j - 2, k));

            result(i, j, k) -= d3fdx3 * factor_lc;
            result(i, j - 1, k) += d3fdx3 * factor_lm;
          }
        } else {
          // On a domain (Y) boundary
          for (int k = mesh->zstart; k <= mesh->zend; k++) {
            const BoutReal common_factor = 0.25
                                           * (coord->dy(i, j, k) + coord->dy(i, j + 1, k))
                                           * (coord->J(i, j, k) + coord->J(i, j - 1, k));

            const BoutReal factor_lc =
                common_factor / (coord->J(i, j, k) * coord->dy(i, j, k));
            const BoutReal factor_lm =
                common_factor / (coord->J(i, j - 1, k) * coord->dy(i, j - 1, k));
            const BoutReal d3fdx3 =
                -((-(16. / 5) * 0.5 * (f(i, j - 1, k) + f(i, j, k))) // Boundary value f_b
                  + (6. * f(i, j, k))                                // f_0
                  - (4. * f(i, j + 1, k))                            // f_1
                  + ((6. / 5) * f(i, j + 2, k))                      // f_2
                );

            result(i, j, k) -= d3fdx3 * factor_lc;
            result(i, j - 1, k) += d3fdx3 * factor_lm;
          }
        }
      }
    }
  }

  // Convert result back to non-aligned coordinates
  return is_unaligned ? fromFieldAligned(result, "RGN_NOBNDRY") : result;
}

void communicateFluxes(Field3D& f) {
  Mesh* mesh = f.getMesh();

  // Use X=0 as temporary buffer
  if (mesh->xstart != 2) {
    throw BoutException("communicateFluxes: Sorry!");
  }

  const int size = mesh->LocalNy * mesh->LocalNz;
  comm_handle xin = nullptr;
  comm_handle xout = nullptr;
  // Cache results to silence spurious compiler warning about xin,
  // xout possibly being uninitialised when used
  const bool not_first = mesh->periodicX || !mesh->firstX();
  const bool not_last = mesh->periodicX || !mesh->lastX();

  if (not_first) {
    xin = mesh->irecvXIn(f(0, 0), size, 0);
  }
  if (not_last) {
    xout = mesh->irecvXOut(f(mesh->LocalNx - 1, 0), size, 1);
  }
  // Send X=1 values
  if (not_first) {
    mesh->sendXIn(f(1, 0), size, 1);
  }
  if (not_last) {
    mesh->sendXOut(f(mesh->LocalNx - 2, 0), size, 0);
  }
  // Wait
  if (not_first) {
    mesh->wait(xin);
    // Add to cells
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      for (int z = mesh->zstart; z <= mesh->zend; z++) {
        f(2, y, z) += f(0, y, z);
      }
    }
  }
  if (not_last) {
    mesh->wait(xout);
    // Add to cells
    for (int y = mesh->ystart; y <= mesh->yend; y++) {
      for (int z = mesh->zstart; z <= mesh->zend; z++) {
        f(mesh->LocalNx - 3, y, z) += f(mesh->LocalNx - 1, y, z);
      }
    }
  }
}

Field3D Div_Perp_Lap(const Field3D& a, const Field3D& f, CELL_LOC outloc) {

  Field3D result = 0.0;

  //////////////////////////////////////////
  // X-Z diffusion
  //
  //            Z
  //            |
  //
  //     o --- gU --- o
  //     |     nU     |
  //     |            |
  //    gL nL      nR gR    -> X
  //     |            |
  //     |     nD     |
  //     o --- gD --- o
  //
  Coordinates* coords = a.getCoordinates(outloc);
  const Mesh* mesh = f.getMesh();

  for (int i = mesh->xstart; i <= mesh->xend; i++) {
    for (int j = mesh->ystart; j <= mesh->yend; j++) {
      for (int k = 0; k < mesh->LocalNz; k++) {

        // wrap k-index around as Z is (currently) periodic.
        const int kp = (k + 1) % (mesh->LocalNz);
        const int km = (k - 1 + mesh->LocalNz) % (mesh->LocalNz);

        // Calculate gradients on cell faces -- assumes constant grid spacing

        const BoutReal gR =
            ((coords->g11(i, j, k) + coords->g11(i + 1, j, k))
             * (f(i + 1, j, k) - f(i, j, k))
             / (coords->dx(i + 1, j, k) + coords->dx(i, j, k)))
            + (0.5 * (coords->g13(i, j, k) + coords->g13(i + 1, j, k))
               * (f(i + 1, j, kp) - f(i + 1, j, km) + f(i, j, kp) - f(i, j, km))
               / (4. * coords->dz(i, j, k)));

        const BoutReal gL =
            ((coords->g11(i - 1, j, k) + coords->g11(i, j, k))
             * (f(i, j, k) - f(i - 1, j, k))
             / (coords->dx(i - 1, j, k) + coords->dx(i, j, k)))
            + (0.5 * (coords->g13(i - 1, j, k) + coords->g13(i, j, k))
               * (f(i - 1, j, kp) - f(i - 1, j, km) + f(i, j, kp) - f(i, j, km))
               / (4 * coords->dz(i, j, k)));

        const BoutReal gD =
            (coords->g13(i, j, k)
             * (f(i + 1, j, km) - f(i - 1, j, km) + f(i + 1, j, k) - f(i - 1, j, k))
             / (4. * coords->dx(i, j, k)))
            + (coords->g33(i, j, k) * (f(i, j, k) - f(i, j, km)) / coords->dz(i, j, k));

        const BoutReal gU =
            (coords->g13(i, j, k)
             * (f(i + 1, j, kp) - f(i - 1, j, kp) + f(i + 1, j, k) - f(i - 1, j, k))
             / (4. * coords->dx(i, j, k)))
            + (coords->g33(i, j, k) * (f(i, j, kp) - f(i, j, k)) / coords->dz(i, j, k));

        // Flow right
        BoutReal flux = gR * 0.25 * (coords->J(i + 1, j, k) + coords->J(i, j, k))
                        * (a(i + 1, j, k) + a(i, j, k));
        result(i, j, k) += flux / (coords->dx(i, j, k) * coords->J(i, j, k));

        // Flow left
        flux = gL * 0.25 * (coords->J(i - 1, j, k) + coords->J(i, j, k))
               * (a(i - 1, j, k) + a(i, j, k));
        result(i, j, k) -= flux / (coords->dx(i, j, k) * coords->J(i, j, k));

        // Flow up
        flux = gU * 0.25 * (coords->J(i, j, k) + coords->J(i, j, kp))
               * (a(i, j, k) + a(i, j, kp));
        result(i, j, k) += flux / (coords->dz(i, j, k) * coords->J(i, j, k));

        // Flow down
        flux = gD * 0.25 * (coords->J(i, j, km) + coords->J(i, j, k))
               * (a(i, j, km) + a(i, j, k));
        result(i, j, k) += flux / (coords->dz(i, j, k) * coords->J(i, j, k));
      }
    }
  }

  return result;
}

// Explicit instantiations of flux-limited finite volume methods
template Field3D Div_par_fvv<Upwind>(const Field3D& f_in, const Field3D& v_in,
                                     const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<Upwind>(const Field3D& f_in, const Field3D& v_in,
                                 const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<Upwind>(const Field3D& n_in, const Vector3D& v, bool bndry_flux);
template Field3D Div_par_mod<Upwind>(const Field3D& f_in, const Field3D& v_in,
                                     const Field3D& wave_speed_in, Field3D& flow_ylow,
                                     bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<Upwind>(const Field3D& f_in, const Field3D& v_in,
                                             const Field3D& wave_speed_in,
                                             Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<Upwind>(const Field3D& a, const Field3D& g,
                                               const Field3D& f);

template Field3D Div_par_fvv<Fromm>(const Field3D& f_in, const Field3D& v_in,
                                    const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<Fromm>(const Field3D& f_in, const Field3D& v_in,
                                const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<Fromm>(const Field3D& n_in, const Vector3D& v, bool bndry_flux);
template Field3D Div_par_mod<Fromm>(const Field3D& f_in, const Field3D& v_in,
                                    const Field3D& wave_speed_in, Field3D& flow_ylow,
                                    bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<Fromm>(const Field3D& f_in, const Field3D& v_in,
                                            const Field3D& wave_speed_in,
                                            Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<Fromm>(const Field3D& a, const Field3D& g,
                                              const Field3D& f);

template Field3D Div_par_fvv<MinMod>(const Field3D& f_in, const Field3D& v_in,
                                     const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<MinMod>(const Field3D& f_in, const Field3D& v_in,
                                 const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<MinMod>(const Field3D& n_in, const Vector3D& v, bool bndry_flux);
template Field3D Div_par_mod<MinMod>(const Field3D& f_in, const Field3D& v_in,
                                     const Field3D& wave_speed_in, Field3D& flow_ylow,
                                     bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<MinMod>(const Field3D& f_in, const Field3D& v_in,
                                             const Field3D& wave_speed_in,
                                             Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<MinMod>(const Field3D& a, const Field3D& g,
                                               const Field3D& f);

template Field3D Div_par_fvv<MC>(const Field3D& f_in, const Field3D& v_in,
                                 const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<MC>(const Field3D& f_in, const Field3D& v_in,
                             const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<MC>(const Field3D& n_in, const Vector3D& v, bool bndry_flux);
template Field3D Div_par_mod<MC>(const Field3D& f_in, const Field3D& v_in,
                                 const Field3D& wave_speed_in, Field3D& flow_ylow,
                                 bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<MC>(const Field3D& f_in, const Field3D& v_in,
                                         const Field3D& wave_speed_in, Field3D& flow_ylow,
                                         bool fixflux);
template Field3D Div_a_Grad_perp_limit<MC>(const Field3D& a, const Field3D& g,
                                           const Field3D& f);

template Field3D Div_par_fvv<Superbee>(const Field3D& f_in, const Field3D& v_in,
                                       const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<Superbee>(const Field3D& f_in, const Field3D& v_in,
                                   const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<Superbee>(const Field3D& n_in, const Vector3D& v,
                                   bool bndry_flux);
template Field3D Div_par_mod<Superbee>(const Field3D& f_in, const Field3D& v_in,
                                       const Field3D& wave_speed_in, Field3D& flow_ylow,
                                       bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<Superbee>(const Field3D& f_in, const Field3D& v_in,
                                               const Field3D& wave_speed_in,
                                               Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<Superbee>(const Field3D& a, const Field3D& g,
                                                 const Field3D& f);

template Field3D Div_par_fvv<VanAlbada>(const Field3D& f_in, const Field3D& v_in,
                                        const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<VanAlbada>(const Field3D& f_in, const Field3D& v_in,
                                    const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<VanAlbada>(const Field3D& n_in, const Vector3D& v,
                                    bool bndry_flux);
template Field3D Div_par_mod<VanAlbada>(const Field3D& f_in, const Field3D& v_in,
                                        const Field3D& wave_speed_in, Field3D& flow_ylow,
                                        bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<VanAlbada>(const Field3D& f_in, const Field3D& v_in,
                                                const Field3D& wave_speed_in,
                                                Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<VanAlbada>(const Field3D& a, const Field3D& g,
                                                  const Field3D& f);

template Field3D Div_par_fvv<VanAlbadaSmooth>(const Field3D& f_in, const Field3D& v_in,
                                              const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<VanAlbadaSmooth>(const Field3D& f_in, const Field3D& v_in,
                                          const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<VanAlbadaSmooth>(const Field3D& n_in, const Vector3D& v,
                                          bool bndry_flux);
template Field3D Div_par_mod<VanAlbadaSmooth>(const Field3D& f_in, const Field3D& v_in,
                                              const Field3D& wave_speed_in,
                                              Field3D& flow_ylow, bool fixflux,
                                              bool dissipative);
template Field3D Div_par_fvv_heating<VanAlbadaSmooth>(const Field3D& f_in,
                                                      const Field3D& v_in,
                                                      const Field3D& wave_speed_in,
                                                      Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<VanAlbadaSmooth>(const Field3D& a,
                                                        const Field3D& g,
                                                        const Field3D& f);

template Field3D Div_par_fvv<WENO3>(const Field3D& f_in, const Field3D& v_in,
                                    const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_par<WENO3>(const Field3D& f_in, const Field3D& v_in,
                                const Field3D& wave_speed_in, bool fixflux);
template Field3D Div_f_v<WENO3>(const Field3D& n_in, const Vector3D& v, bool bndry_flux);
template Field3D Div_par_mod<WENO3>(const Field3D& f_in, const Field3D& v_in,
                                    const Field3D& wave_speed_in, Field3D& flow_ylow,
                                    bool fixflux, bool dissipative);
template Field3D Div_par_fvv_heating<WENO3>(const Field3D& f_in, const Field3D& v_in,
                                            const Field3D& wave_speed_in,
                                            Field3D& flow_ylow, bool fixflux);
template Field3D Div_a_Grad_perp_limit<WENO3>(const Field3D& a, const Field3D& g,
                                              const Field3D& f);

std::map<Mesh*, std::weak_ptr<Div_a_Grad_perp_FCI>>
    Div_a_Grad_perp_FCI_structured::op_cache;
std::map<Mesh*, std::weak_ptr<Div_a_Grad_perp_FCI>>
    Div_a_Grad_perp_FCI_unstructured::op_cache;
std::shared_ptr<Div_a_Grad_perp_FCI>
Div_a_Grad_perp_FCI_structured::create(Mesh* mesh, BoutReal rho_s0) {
  if (auto search = Div_a_Grad_perp_FCI_structured::op_cache.find(mesh);
      search != Div_a_Grad_perp_FCI_structured::op_cache.end()) {
    if (std::shared_ptr<Div_a_Grad_perp_FCI> spt = search->second.lock()) {
      return spt;
    }
    output_warn.write("\tPreformance Warning: DIV_A_GRAD_PERP needs to be re-created!\n");
  }
  auto dagp = std::make_shared<Div_a_Grad_perp_FCI_structured>(mesh);
  dagp->volume /= rho_s0 * rho_s0;
  Div_a_Grad_perp_FCI_structured::op_cache[mesh] = dagp;
  return dagp;
}

Div_a_Grad_perp_FCI_structured::Div_a_Grad_perp_FCI_structured(Mesh* mesh)
    : fac_XX(mesh), fac_XZ(mesh), fac_ZX(mesh), fac_ZZ(mesh), volume(mesh) {
  ASSERT0(mesh->get(fac_XX, "dagp_fv_XX", 0.0, false) == 0);
  ASSERT0(mesh->get(fac_XZ, "dagp_fv_XZ", 0.0, false) == 0);
  ASSERT0(mesh->get(fac_ZX, "dagp_fv_ZX", 0.0, false) == 0);
  ASSERT0(mesh->get(fac_ZZ, "dagp_fv_ZZ", 0.0, false) == 0);
  ASSERT0(volume.hasParallelSlices() == false);
  ASSERT0(mesh->get(volume, "dagp_fv_volume", 0.0, false) == 0);
  ASSERT0(volume.hasParallelSlices() == false);
  volume.setRegion("RGN_NOBNDRY");
  if (!mesh->hasRegion3D("RGN_dapg_fv_xbndry")) {
    mesh->addRegion("RGN_dapg_fv_xbndry",
                    Region<>(mesh->xstart - 1, mesh->xstart - 1, mesh->ystart, mesh->yend,
                             mesh->zstart, mesh->zend, mesh->LocalNy, mesh->LocalNz));
  }
}

Field3D Div_a_Grad_perp_FCI_structured::operator()(const Field3D& a, const Field3D& f,
                                                   Field3D& flow_xlow, Field3D& flow_zlow,
                                                   bool upwinding) const {
  if (upwinding) {
    return operator()<true, true>(a, f, &flow_xlow, &flow_zlow);
  }
  return operator()<true, false>(a, f, &flow_xlow, &flow_zlow);
}

Field3D Div_a_Grad_perp_FCI_structured::operator()(const Field3D& a, const Field3D& f,
                                                   bool upwinding) const {
  if (upwinding) {
    return operator()<false, true>(a, f, nullptr, nullptr);
  }
  return operator()<false, false>(a, f, nullptr, nullptr);
}

template <bool extra, bool upwinding>
Field3D Div_a_Grad_perp_FCI_structured::operator()(const Field3D& a, const Field3D& f,
                                                   Field3D* flow_xlow,
                                                   Field3D* flow_zlow) const {
  auto result{zeroFrom(f)};
  ASSERT1_FIELDS_COMPATIBLE(a, f);
#if BOUT_HAS_OPENMP
  bool parallel = omp_get_max_threads() > 1;
#else
  bool parallel = false;
#endif
  if constexpr (extra) {
    flow_xlow->allocate();
    flow_zlow->allocate();
  }
  Field3D xtmp, ztmp;
  if (parallel and not extra) {
    xtmp = emptyFrom(f);
    flow_xlow = &xtmp;
    ztmp = emptyFrom(f);
    flow_zlow = &ztmp;
  }
  if (not parallel) {
    BOUT_FOR(i, f.getRegion("RGN_dapg_fv_xbndry")) {
      const auto xf = xflux<upwinding>(a, f, i);
      result[i.xp()] = xf;
      if constexpr (extra) {
        (*flow_xlow)[i.xp()] = xf;
      }
    }
    BOUT_FOR(i, f.getRegion("RGN_NOBNDRY")) {
      const auto xf = xflux<upwinding>(a, f, i);
      result[i.xp()] = xf;
      result[i] -= xf;
      if constexpr (extra) {
        (*flow_xlow)[i.xp()] = xf;
      }
      const auto zf = zflux<upwinding>(a, f, i);
      result[i.zp()] += zf;
      result[i] -= zf;
      if constexpr (extra) {
        (*flow_zlow)[i.zp()] = zf;
      }
    }
  } else {
    BOUT_FOR(i, f.getRegion("RGN_dapg_fv_xbndry")) {
      (*flow_xlow)[i] = xflux<upwinding>(a, f, i.xm());
      ;
    }
    BOUT_FOR(i, f.getRegion("RGN_NOBNDRY")) {
      (*flow_xlow)[i] = xflux<upwinding>(a, f, i.xm());
      (*flow_zlow)[i] = zflux<upwinding>(a, f, i.zm());
    }
    BOUT_FOR(i, f.getRegion("RGN_NOBNDRY")) {
      result[i] =
          (*flow_xlow)[i] - (*flow_xlow)[i.xm()] + (*flow_zlow)[i] - (*flow_zlow)[i.zm()];
    }
  }
  result.setRegion("RGN_NOBNDRY");
  if constexpr (extra) {
    flow_xlow->setRegion("RGN_NOBNDRY");
    flow_zlow->setRegion("RGN_NOBNDRY");
    *flow_xlow /= volume;
    *flow_zlow /= volume;
  }
  return result / volume;
}

template <bool upwinding>
inline BoutReal Div_a_Grad_perp_FCI_structured::xflux(const Field3D& a, const Field3D& f,
                                                      const Ind3D& i) const {
  const auto ixp = i.xp();
  const auto dx = f[ixp] - f[i];
  BoutReal av = BoutNaN;
  if constexpr (upwinding) {
    av = dx > 0 ? a[ixp] : a[i];
  } else {
    av = 0.5 * (a[i] + a[ixp]);
  };
  const auto dz = 0.5 * (f[i.zp()] - f[i.zm()] + f[i.zp().xp()] - f[i.zm().xp()]);
  return -((fac_XX[i] * dx) + (fac_XZ[i] * dz)) * av;
}

template <bool upwinding>
inline BoutReal Div_a_Grad_perp_FCI_structured::zflux(const Field3D& a, const Field3D& f,
                                                      const Ind3D& i) const {
  const auto izp = i.zp();
  const auto dz = f[izp] - f[i];
  BoutReal av = BoutNaN;
  if constexpr (upwinding) {
    av = dz > 0 ? a[izp] : a[i];
  } else {
    av = 0.5 * (a[i] + a[izp]);
  }
  const auto dx = 0.5 * (f[i.xp()] - f[i.xm()] + f[izp.xp()] - f[izp.xm()]);
  return -((fac_ZX[i] * dx) + (fac_ZZ[i] * dz)) * av;
}

namespace {
template <typename T>
Array<T> meshGetArray(Mesh* mesh, const std::string& name) {
  Array<T> result;
  if (mesh->get(result, name) != 0) {
    throw BoutException("Div_a_Grad_perp_FCI_unstructured requires array '{}'", name);
  }
  ASSERT1(!result.empty());
  return result;
}
PetscInt meshGetInt(Mesh* mesh, const std::string& name) {
  int result;
  if (mesh->get(result, name) != 0) {
    throw BoutException("Div_a_Grad_perp_FCI_unstructured requires array '{}'", name);
  }
  ASSERT0(result <= std::numeric_limits<PetscInt>::max());
  return static_cast<PetscInt>(result);
}

#if BOUT_HAS_PETSC

struct StartEnd {
  PetscInt start;
  PetscInt end;
};

struct SizeSplitter {
  SizeSplitter(Mesh* mesh)
      : mesh(mesh), nproc(mesh->getNXPE() * mesh->getNYPE() * mesh->getNZPE()),
        thisproc(mesh->getProcIndex(mesh->getXProcIndex(), mesh->getYProcIndex(),
                                    mesh->getZProcIndex())) {};
  StartEnd getSplit(size_t size, bool check = true) const {
    PetscInt locsize = size / nproc;
    PetscInt left = size % nproc;
    auto start = locsize * thisproc + (left < thisproc ? left : thisproc);
    auto end = start + locsize + (left <= thisproc ? 0 : 1);
    if (thisproc + 1 == nproc) {
      ASSERT1(static_cast<size_t>(end) == size);
    } else {
      if (check) {
        ASSERT1(SizeSplitter(nproc, thisproc + 1).getSplit(size, false).start == end);
      }
    }
    if (thisproc > 0) {
      if (check) {
        ASSERT1(SizeSplitter(nproc, thisproc - 1).getSplit(size, false).end == start);
      }
    } else {
      ASSERT1(start == 0);
    }
    return StartEnd{start, end};
  }

private:
  Mesh* mesh;
  PetscInt nproc;
  PetscInt thisproc;
  SizeSplitter(PetscInt nproc, PetscInt thisproc)
      : mesh(nullptr), nproc(nproc), thisproc(thisproc) {};
};

Mat assembleParallelMatrix(Mesh* mesh, const std::string& name) {
  const SizeSplitter splitter{mesh};
  auto rows = meshGetArray<PetscInt>(mesh, fmt::format("{}_rows", name));
  auto rowsplit = splitter.getSplit(rows.size() - 1);
  ASSERT2(not rows.empty());
  auto n_cols = meshGetInt(mesh, fmt::format("{}_ncols", name));
  auto colsplit = splitter.getSplit(n_cols);
  auto cols = meshGetArray<PetscInt>(mesh, fmt::format("{}_columns", name));
  ASSERT0(cols.size() <= std::numeric_limits<PetscInt>::max());
  auto data = meshGetArray<BoutReal>(mesh, fmt::format("{}_weights", name));
  std::vector<PetscInt> d_nnz(rowsplit.end - rowsplit.start, 0);
  std::vector<PetscInt> o_nnz(rowsplit.end - rowsplit.start, 0);
  for (PetscInt i = rowsplit.start; i < rowsplit.end; ++i) {
    for (PetscInt j = rows[i]; j < rows[i + 1]; ++j) {
      auto jt = cols[j];
      if (colsplit.start <= jt and jt < colsplit.end) {
        d_nnz[i - rowsplit.start] += 1;
      } else {
        o_nnz[i - rowsplit.start] += 1;
      }
    }
  }
  Mat mat;
  BOUT_DO_PETSC(MatCreateAIJ(BoutComm::get(), rowsplit.end - rowsplit.start,
                             colsplit.end - colsplit.start, PETSC_DETERMINE,
                             PETSC_DETERMINE, 0, d_nnz.data(), 0, o_nnz.data(), &mat));
  PetscInt M, N;
  BOUT_DO_PETSC(MatGetSize(mat, &M, &N));
  PetscInt m, n;
  BOUT_DO_PETSC(MatGetLocalSize(mat, &m, &n));
  for (int i = rowsplit.start; i < rowsplit.end; ++i) {
    BOUT_DO_PETSC(MatSetValues(mat, 1, &i, rows[i + 1] - rows[i], &cols[rows[i]],
                               &data[rows[i]], INSERT_VALUES));
  }
  BOUT_DO_PETSC(MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY));
  BOUT_DO_PETSC(MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY));
  return mat;
}
void setVecFromField(Vec vec, Field3D f) {
  auto mesh = f.getMesh();
  ASSERT1(mesh->getNZPE() == 1);
  BoutReal* ptr = nullptr;
  BOUT_DO_PETSC(VecGetArray(vec, &ptr));
  int j = 0;
  BOUT_FOR(i, f.getRegion("RGN_NO_HALO")) { ptr[j++] = f[i]; }
  BOUT_DO_PETSC(VecRestoreArray(vec, &ptr));
}
Field3D FieldFromVec(Vec vec, const Field3D& ref) {
  auto ret = emptyFrom(ref);
  int j = 0;
  const BoutReal* ptr = nullptr;
  BOUT_DO_PETSC(VecGetArrayRead(vec, &ptr));
  BOUT_FOR(i, ret.getRegion("RGN_NO_HALO")) { ret[i] = ptr[j++]; }
  BOUT_DO_PETSC(VecRestoreArrayRead(vec, &ptr));
  return ret;
}
#else
int* assembleParallelMatrix(Mesh* mesh, const std::string& name) {}
#endif
} // namespace

std::shared_ptr<Div_a_Grad_perp_FCI>
Div_a_Grad_perp_FCI_unstructured::create(Mesh* mesh, BoutReal rho_s0) {
  if (auto search = Div_a_Grad_perp_FCI_unstructured::op_cache.find(mesh);
      search != Div_a_Grad_perp_FCI_unstructured::op_cache.end()) {
    if (std::shared_ptr<Div_a_Grad_perp_FCI> spt = search->second.lock()) {
      return spt;
    }
    output_warn.write("\tPreformance Warning: DIV_A_GRAD_PERP needs to be re-created!\n");
  }
  auto dagp = std::make_shared<Div_a_Grad_perp_FCI_unstructured>(mesh, rho_s0);
  Div_a_Grad_perp_FCI_unstructured::op_cache[mesh] = dagp;
  return dagp;
}

Div_a_Grad_perp_FCI_unstructured::Div_a_Grad_perp_FCI_unstructured(Mesh* mesh,
                                                                   BoutReal rho_s0)
    : mesh(mesh) {
#if not BOUT_HAS_PETSC
  throw BoutException("Compile BOUT++ with PETSc to run on unstructured meshes!");
#else
  Div = assembleParallelMatrix(mesh, "dagp_us_div");
  Grad = assembleParallelMatrix(mesh, "dagp_us_gradp");
  Interp = assembleParallelMatrix(mesh, "dagp_us_value");
  BOUT_DO_PETSC(MatScale(Div, SQ(rho_s0)));
  if (not mesh->hasRegion3D("RGN_NO_HALO")) {
    mesh->addRegion3D("RGN_NO_HALO",
                      Region<Ind3D>(mesh->firstX() ? 0 : mesh->xstart,
                                    mesh->lastX() ? mesh->LocalNx - 1 : mesh->xend,
                                    mesh->ystart, mesh->yend, mesh->zstart, mesh->zend,
                                    mesh->LocalNy, mesh->LocalNz,
                                    mesh->maxregionblocksize));
  }

  BOUT_DO_PETSC(VecCreate(BoutComm::get(), &inField));
  BOUT_DO_PETSC(VecCreate(BoutComm::get(), &inA));
  BOUT_DO_PETSC(VecCreate(BoutComm::get(), &result));
  BOUT_DO_PETSC(VecCreate(BoutComm::get(), &vecGrad));
  BOUT_DO_PETSC(VecCreate(BoutComm::get(), &vecInterp));
  BOUT_DO_PETSC(VecCreate(BoutComm::get(), &multiplied));
  PetscInt M, N;
  BOUT_DO_PETSC(MatGetSize(Div, &M, &N));
  PetscInt m, n;
  BOUT_DO_PETSC(MatGetLocalSize(Div, &m, &n));
  for (auto vec : {inField, inA, result, vecGrad, vecInterp, multiplied}) {
    BOUT_DO_PETSC(VecSetType(vec, VECSTANDARD));
  }
  BOUT_DO_PETSC(VecSetSizes(inField, m, M));
  BOUT_DO_PETSC(VecSetSizes(inA, m, M));
  BOUT_DO_PETSC(VecSetSizes(result, m, M));
  BOUT_DO_PETSC(VecSetSizes(vecGrad, n, N));
  BOUT_DO_PETSC(VecSetSizes(vecInterp, n, N));
  BOUT_DO_PETSC(VecSetSizes(multiplied, n, N));
#endif
}

Field3D Div_a_Grad_perp_FCI_unstructured::operator()(const Field3D& a, const Field3D& f,
                                                     bool upwinding) const {
#if BOUT_HAS_PETSC
  if (upwinding) {
    throw BoutException("Upwinding currently not supported");
  }
  setVecFromField(inField, f);
  BOUT_DO_PETSC(MatMult(Grad, inField, vecGrad));
  setVecFromField(inA, a);
  BOUT_DO_PETSC(MatMult(Interp, inA, vecInterp));
  BOUT_DO_PETSC(VecPointwiseMult(multiplied, vecGrad, vecInterp));
  BOUT_DO_PETSC(MatMult(Div, multiplied, result));
  return FieldFromVec(result, f);
#endif
  throw BoutException("Needs PETSc");
}

Field3D Div_a_Grad_perp_FCI_unstructured::operator()(const Field3D& a, const Field3D& f,
                                                     Field3D& flow_xlow,
                                                     Field3D& flow_zlow,
                                                     bool upwinding) const {
  flow_xlow = zeroFrom(f);
  flow_zlow = zeroFrom(f);
  return (*this)(a, f, upwinding);
}

} // Namespace FV
