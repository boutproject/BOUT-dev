.. _sec-parallel-transforms:

Parallel Transforms
===================

In most BOUT++ simulations the Y coordinate is parallel to the
magnetic field. In particular if the magnetic field :math:`\mathbf{B}`
can be expressed as

.. math::
   \mathbf{B} = \nabla z \times \nabla x

then the Clebsch operators can be used. See section :ref:`sec-diffops`
for more details.

The structure of the magnetic field can be simple, as in a slab
geometry, but in many cases it is quite complicated. In a tokamak, for
example, the magnetic shear causes deformation of grid cells and
numerical issues. One way to overcome this is to transform between
local coordinate systems, interpolating in the toroidal (Z) direction
when calculating gradients along the magnetic field. This is called
the *shifted metric* method. In more general geometries such as
stellarators, the magnetic field can have a 3D structure and
stochastic regions. In this case the interpolation becomes 2D (in X
and Z), and is known as the Flux Coordinate Independent (FCI) method.

To handle these different cases in the same code, the BOUT++ mesh
implements different `ParallelTransform` classes. Each `Field3D` class
contains a pointer to the values up and down in the Y direction,
called yup and ydown.  These values are calculated during
communication (unless explicitly disabled, see
:ref:`sec-aligned-transform`)::

   Field3D f(0.0);  // f allocated, set to zero
   f.yup();    // error: f.yup not allocated

   mesh->communicate(f);
   f.yup(); // ok

   f.ydown()(0,1,0); // ok


In the case of slab geometry, yup and ydown point to the original
field (f).  For this reason the value of f along the magnetic field
from f(x,y,z) is given by f.ydown(x,y-1,z) and f.yup(x,y+1,z). To take
a centred difference along Y using the Field3D iterators (section
:ref:`sec-iterating`)::

   Field3D result;
   result.allocate(); // Need to allocate before indexing

   for(const auto &i : result.region(RGN_NOBNDRY)) {
     result[i] = f.yup()[i.yp()] - f.ydown()[i.ym()];
   }

Note the use of yp() and ym() to increase and decrease the Y index.

Parallel derivatives or interpolations can also be calculated by
transforming to a globally field aligned grid,
:ref:`sec-aligned-transform`. This method is also used as a fallback
when the input does not have parallel slices calculated when using
:ref:`sec-shifted-metric`.

Field-aligned grid
------------------

The default `ParallelTransform` is the identity transform, which sets
yup() and ydown() to point to the same field. In the input options the
setting is

.. code-block:: cfg

   [mesh:paralleltransform]
   type = identity


This then uses the `ParallelTransformIdentity` class to calculate the
yup and ydown fields.

This is mostly useful for slab geometries, where for a straight magnetic field
the grid is either periodic in the y-direction or ends on a y-boundary. By
setting the global option ``TwistShift = true`` and providing a ``ShiftAngle``
in the gridfile or ``[mesh]`` options a branch cut can be introduced between
the beginning and end of the y-domain.

`ParallelTransformIdentity` can also be used in non-slab geometries. Then
``TwistShift = true`` should be set so that a twist-shift boundary condition is
applied on closed field lines, as field-line following coordinates are not
periodic in poloidal angle. Note that it is not recommended to use
`ParallelTransformIdentity` with toroidal geometries, as magnetic shear will
make the radial derivatives inaccurate away from the outboard midplane (which
is normall chosen as the zero point for the integrated shear).

.. _sec-shifted-metric:

Shifted metric
--------------

The shifted metric method is selected using:

.. code-block:: cfg

   [mesh:paralleltransform]
   type = shifted

so that mesh uses the `ShiftedMetric` class to calculate parallel
transforms.  During initialisation, this class reads a quantity zShift
from the input or grid file. If zShift is not found then qinty is read
instead. If qinty is not found then the angle is zero, and this method
becomes the same as the identity transform.  For each X and Z index,
the zShift variable should contain the toroidal angle of a magnetic
field line at :math:`z=0` starting at :math:`\phi=0` at a reference
location :math:`\theta_0`:

.. math::

   \mathtt{zShift} = \int_{\theta_0}^\theta \frac{B_\phi h_\theta}{B_\theta R} d\theta

Note that here :math:`\theta_0` does not need to be constant in X
(radius), since it is only the relative shifts between Y locations
which matters.

When BOUT++ is built with CUDA, the shifted-metric implementation also
has a GPU path for the ``shiftZ`` work used to calculate parallel
slices during communication. This is most useful in the standard
shifted-metric workflow with

.. code-block:: cfg

   [mesh:paralleltransform]
   type = shifted
   calcParallelSlices_on_communicate = true

If ``calcParallelSlices_on_communicate = false`` is used, BOUT++ is in
the aligned-transform mode described below, so those precomputed
parallel slices are not generated on communicate.

Special handling is needed for parallel boundary conditions, see
:ref:`sec-parallel-bc-shifted-metric`.

.. _sec-aligned-transform:

Aligned transform
-----------------

The aligned transform method is a variation of shifted metric.
Parallel derivatives are calculated by transforming their argument to
a globally field aligned mesh, by toroidal interpolation using zShift,
calculating the derivative or interpolation on the globally aligned
grid, and then transforming the result back to the standard toroidal
grid.

The aligned transform scheme is implemented using the
``ShiftedMetric`` class for parallel transforms, by disabling the
calculation of parallel slices. Select it by using:

.. code-block:: cfg

   [mesh:paralleltransform]
   type = shifted
   calcParallelSlices_on_communicate = false

With these settings, inputs to parallel derivative or interpolation
operators will be implicitly transformed to the globally aligned grid,
and the results transformed back.

Using implicit transformations can result in more interpolations than
absolutely necessary being done. For example, when using y-staggered
grids, most variables will need both a parallel interpolation between
``CELL_CENTRE`` and ``CELL_YLOW`` and also at least one parallel
derivative. To optimise such cases, the field aligned version of a
variable can be calculated and stored in a separate object. BOUT++
operators return their result on the same grid as the input argument,
so if the result of an operation on a field aligned variable is needed
on the toroidal grid, it must be transformed explicitly. For example,
parallel diffusion of a variable ``f`` in this scheme might look
something like::

    f_aligned = toFieldAligned(f);

    ddt(f) = D_par * fromFieldAligned(Grad2_par2(f_aligned));

Special handling is needed for parallel boundary conditions, see
:ref:`sec-parallel-bc-aligned-transform`.

.. _sec-shifted-cell:

Shifted metric on cells
-------------------------

For meshes whose cells are not stored in field-line order along Y, for
example meshes that are unstructured in X and Y but structured in Z,
the neighbour of each cell along the magnetic field can be given by a
map in the grid file instead:

.. code-block:: cfg

   [mesh:paralleltransform]
   type = shiftedcell

For ``forward`` and ``backward``, the grid file contains 2D variables
``pmap_forward_x`` and ``pmap_forward_y`` (the global X index, counting
guard cells, and the Y index of the neighbour) and ``pmap_forward_dzeta``,
the toroidal angle by which the field line advances from the cell to
the neighbour. Where the field line crosses a branch cut this angle
includes the twist-shift, so ``ShiftAngle`` is not used. The
`ShiftedCell` class then calculates the
parallel slices by shifting the neighbour's values in Z with FFTs, as
the shifted metric method does for the neighbour at Y+1. On a mesh
stored in field-line order the two methods give the same slices.

Where a field line ends on a target, ``pmap_forward_x`` is below the
interior (``-1``) or beyond it (``nx``), as ``forward_xt_prime`` on FCI
grids. The cell then gets a point half a cell away in the inner or
outer parallel boundary region, and parallel boundary conditions
(:ref:`sec-parallel-bc-fci`) set its slice there; until then the slice
holds the cell's own values. As on FCI meshes, the default Y boundary
iterator visits only the outer regions, so targets are normally marked
with ``nx``.

With ``MYG = 2`` the second slices are the neighbours' neighbours, at the
sum of the two angles. A field line that ends after its first step gets
its boundary point one and a half cells away, so parallel boundary
conditions set both of its slices beyond that point.

The neighbours across the flux surfaces can be given too, as 2D
variables ``xmap_inner_x``, ``xmap_inner_y``, ``xmap_outer_x`` and
``xmap_outer_y``: the cell at X-1 and at X+1 of the structured grid the
cells came from, indexed as above, at the same Z; outside the interior
if there is none. Operators get their values with
``ShiftedCell::radialNeighbours`` (the cell's own values where there is
no neighbour), and ``hasInner`` and ``hasOuter`` tell where there is one.

As with the FCI method, fields cannot be transformed to a field-aligned
grid (with ``MYG = 0`` there are no parallel slices or targets), and
with 3D metrics the metric at the neighbours is read from the grid file
(``forward_g_22`` etc., ``forward_g_22_2`` for the second slices; these
may be 2D), as are the Y faces (``g_22_cell_ylow``, ``By``,
``By_cell_ylow`` etc.). The area of a Y face is taken from the cell on
one side, so a cell and its neighbours along the field must have the
same ``dx``, as on a field-aligned mesh; this is checked when the
transform is created.

.. _sec-fci:

FCI method
----------

To use the FCI method for parallel transforms, set

.. code-block:: cfg

   [mesh:paralleltransform]
   type = fci

which causes the `FCITransform` class to be used for parallel
transforms.  This reads four variables (3D fields) from the input
grid: `forward_xt_prime`, `forward_zt_prime`, `backward_xt_prime`, and
`backward_zt_prime`. These give the cell indices, not in general
integers, in the forward (yup) and backward (ydown) directions. These
are arranged so that forward_xt_prime(x,y,z) is the x index at
y+1. Hence f.yup()(x,y+1,z) is calculated using
forward_xt_prime(x,y,z) and forward_zt_prime(x,y,z), whilst
f.ydown()(x,y-1,z) is calculated using backward_xt_prime(x,y,z) and
backward_zt_prime(x,y,z).

Tools for calculating these mappings include Zoidberg, a Python tool
which carries out field-line tracing and generates FCI inputs.

For PETSc-based support-operator discretisations built from these FCI mappings,
see :ref:`sec-parallel-operators-petsc-fci`.

Special handling is needed for parallel boundary conditions, see
:ref:`sec-parallel-bc-fci`.
