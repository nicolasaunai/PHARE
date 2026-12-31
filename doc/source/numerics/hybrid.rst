================
Hybrid numerics
================

How the hybrid solver (kinetic ions as macro-particles, fluid electrons) advances one step:
the time scheme, Ohm's law on the grid (written so that it conserves energy), and the particles
(shapes, pusher, interpolation, deposit). The grid,
the time step, mesh refinement and the conditions on the fields at the domain boundaries are shared
with MHD: see :doc:`common`.

.. toctree::
   :maxdepth: 1

   hybrid_time_integration
   hybrid_ohm
   particles
