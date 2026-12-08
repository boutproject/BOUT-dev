.. _sec-coupledxy:

Coupled X-Y solver
==================

``CoupledXY`` solves linear systems of cell-centred ``Field2D`` unknowns,
such as the reduced systems used in a physics-based preconditioner
(see :doc:`preconditioning`). To solve

.. math::

  \begin{aligned}
  a u + b v &= r_u \\
  c u + d v &= r_v
  \end{aligned}

with spatially varying coefficients, a model can use the following code:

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

The coefficients :math:`a, b, c, d` can be scalars (as above) or five-point
stencils, thereby supporting finite difference operations in the equation system
being solved.

The stencil weights are ordered centre, x-minus, x-plus, y-minus, y-plus.
For example, ``{2.0, -1.0, -1.0}`` adds a second difference in x. A stencil
puts every neighbour that is an unknown into the sparsity pattern, even with
a zero weight, so the pattern does not change between ``setCoefs`` calls;
pass a scalar instead for a point coupling. Fold physical boundary conditions
into the stencil and RHS. ``isUnknown(i.yp())``, for example, includes a
neighbour on another rank and excludes a physical guard cell. Returned fields
have zero guard cells. Communicate them before taking a spatial derivative.

An alternative interface which supports existing BOUT++ differential operators 
is the `setOperator` method. For example, to solve the system

.. math::

  \begin{aligned}
  n + \Delta t B \Nabla \dot (\mathbf{b} j) &= r_n \\
  j + \Delta t \nabla_\parallel n &= r_j
  \end{aligned}

we would use:

.. code-block:: cpp

    #include <bout/difops.hxx>
    #include <bout/invert/coupledxy.hxx>
    #include <bout/mesh.hxx>

    // Inside a model method, with mesh, dt, r_n and r_j in scope.
    auto solver = CoupledXY::create(mesh);

    solver->setOperator(2, [&](CoupledXY::Fields& fields) -> CoupledXY::Fields {
      auto& n = fields[0];
      auto& j = fields[1];
      mesh->communicate(n, j);

      return {
          n + dt * Div_par(j, CELL_CENTRE, "C2"),   // = r_n
          j + dt * Grad_par(n, CELL_CENTRE, "C2"),  // = r_j
      };
    });

    auto solution = solver->solve({r_n, r_j});
    // solution[0] is n, solution[1] is j.

If the coefficients change during a run then ``setOperator`` will need to be called again. 

Physics example
----------------
The purpose of this interface is to facilitate advanced preconditioning schemes,
where it is sometimes useful to solve a reduced set of equations (containing the
stiff terms) to approximate the complete set solved by CVODE. As an example, in
the 3D drift-reduced Braginskii equations the block consisting of

.. math::

  \begin{aligned}
  \frac{\partial nv}{\partial t} &= n\nabla_\parallel \phi \\
  \frac{\partial \varpi}{\partial t} &= \nabla \cdot \left( \mathbf{b}J_\parallel \right) \\
  \varpi&= \nabla \cdot \left[ \frac{A}{B^2} \nabla_\perp \left( \phi + p_i \right)  \right]
  \end{aligned}

contains the electrostatic Shear Alfven wave, which is numerically stiff. Here,
:math:`nv` is the parallel electron momentum, :math:`\phi` is the potential and
:math:`\varpi` is the vorticity.

In solving this sub-system via Newton iteration (i.e. :math:`(I-\gamma J) \delta y = r`),
it is possible via linearisation and toroidal averaging to reduce this to

.. math::

  \begin{aligned}
  \delta \bar{nv} - \gamma \bar{n} \nabla_\parallel \delta \bar{\phi} &= \bar{r}_{nv} \\
  \gamma \frac{m_i}{m_e} \nabla \cdot \left( \mathbf{b} \delta \bar{nv} \right) + L \delta \bar{\phi} &= \bar{r}_{\varpi}
  \end{aligned}

where :math:`\delta X` is the residual of :math:`X`, :math:`\bar{X}` is the toroidal
average of :math:`X`, :math:`r_{nv}` and :math:`r_{\varpi}` are the Krylov residuals,
and :math:`L=\nabla \cdot \left( \frac{A}{B^2}\nabla_\perp \right)`.

`CoupledXY` can be used to solve this reduced equation set in a preconditioner call and
reduce the number of iterations required for convergence of the complete linear solve.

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
