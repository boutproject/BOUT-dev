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
For example, ``{2.0, -1.0, -1.0}`` adds a second difference in x. Note that a 
stencil puts every neighbour that is an unknown into the sparsity pattern, even 
with a zero weight, so the pattern does not change between ``setCoefs`` calls. 
Physical boundary conditions should be handled via the stencil / RHS. Note also
that returned fields have zero guard cells, and should be communicated before 
taking a spatial derivative.

An alternative interface which supports existing BOUT++ differential operators 
is the `setOperator` method. For example, to solve the system

.. math::

  \begin{aligned}
  n + \Delta t \nabla \cdot \left( \mathbf{b} f \right) &= r_n \\
  f + \Delta t \nabla_\parallel n &= r_f
  \end{aligned}

for variables :math:`n` and :math:`f` we would use:

.. code-block:: cpp

    #include <bout/difops.hxx>
    #include <bout/invert/coupledxy.hxx>
    #include <bout/mesh.hxx>

    // Inside a model method, with mesh, dt, r_n and r_f in scope.
    auto solver = CoupledXY::create(mesh);

    solver->setOperator(2, [&](CoupledXY::Fields& fields) -> CoupledXY::Fields {
      auto& n = fields[0];
      auto& f = fields[1];
      mesh->communicate(n, f);

      return {
          n + dt * Div_par(f, CELL_CENTRE, "C2"),   // = r_n
          f + dt * Grad_par(n, CELL_CENTRE, "C2"),  // = r_f
      };
    });

    auto solution = solver->solve({r_n, r_f});
    // solution[0] is n, solution[1] is f.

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

The PETSc backend reads its settings from the ``[petsc]``
subsection of the options passed to ``create`` (``[coupledxy:petsc]`` by
default). They apply to the KSP, the preconditioner and the matrix. 

By default ``solve`` throws if the Krylov solver fails. In some circumstances 
a failed solve may be acceptable, e.g. an inexact solve inside a preconditioner. 
In this situation set ``accept_iteration_limit = true`` in
``[coupledxy]`` to return the last iteration when the solver reaches
``ksp_max_it``, then check ``relativeResidual()`` if needed.
