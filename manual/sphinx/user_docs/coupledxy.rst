.. _sec-coupledxy:

Coupled X-Y solves
==================

``CoupledXY`` solves linear systems of cell-centred ``Field2D`` unknowns,
such as the reduced systems in a physics-based preconditioner
(see :doc:`preconditioning`).
Each equation can contain a five-point stencil for each unknown. To solve
:math:`a u + b v = r_u` and :math:`c u + d v = r_v` with spatially
varying coefficients, a model can use the following code.

.. code-block:: cpp

   #include <bout/invert/coupledxy.hxx>

   auto solver = CoupledXY::create(mesh);
   solver->setCoefs(2, [&](CoupledXY::Matrix& matrix) {
     BOUT_FOR_SERIAL(i, mesh->getRegion2D("RGN_NOBNDRY")) {
       matrix.add(i, 0, 0, a[i]);
       matrix.add(i, 0, 1, b[i]);
       matrix.add(i, 1, 0, c[i]);
       matrix.add(i, 1, 1, d[i]);
     }
   });
   auto x = solver->solve({r_u, r_v});  // x[0] is u, x[1] is v

The stencil weights are ordered centre, x-minus, x-plus, y-minus, y-plus.
For example, ``{2.0, -1.0, -1.0}`` adds a radial second difference
with a positive diagonal at an interior cell. A stencil puts every
neighbour that is an unknown into the sparsity pattern, even with a zero
weight, so the pattern does not change between ``setCoefs`` calls; pass a
scalar instead for a point coupling. Fold physical boundary
conditions into the stencil and RHS. ``isUnknown(i.yp())``, for example,
includes a neighbour on another rank and excludes a physical guard cell.
Returned fields have zero guard cells. Communicate them before taking a
spatial derivative.

Solver options
--------------

Call ``solve`` again for a new RHS and ``setCoefs`` when the operator
changes. The PETSc backend reads its settings from the ``[petsc]``
subsection of the options passed to ``create`` (``[coupledxy:petsc]`` by
default). They apply to the KSP, the preconditioner and the matrix. The
fields are interleaved with the PETSc block size set to the number of fields,
so ``mat_type = baij`` gives a point-block ILU and ``pc_type = fieldsplit``
splits by field. ``solve`` throws if the Krylov solver fails. For an inexact
solve inside a preconditioner, set ``accept_iteration_limit = true`` in
``[coupledxy]`` to return the last iterate when the solver reaches
``ksp_max_it``, then check ``relativeResidual()`` if needed.
