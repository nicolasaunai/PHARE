==================================
Numerics common to hybrid and MHD
==================================

What both solvers share: the staggered grid, the time step, adaptive mesh refinement and
how the divergence of B is kept. The domain boundaries page is here too: the conditions on the
fields. What the ions do at a face is on :doc:`/user_guide/hybrid_boundaries`.

.. toctree::
   :maxdepth: 1

   grid
   time_integration
   domain_boundary_conditions
   amr
   div_b
