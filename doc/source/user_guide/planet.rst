=========================
Planet absorbing the ions
=========================

**Goal:** put a planet in a hybrid run: a disc (2D) or a sphere (3D) that absorbs the ions
reaching it, and read what it has absorbed.

.. warning::

   Only the ions see the planet. The fields and the electrons go through it as through an empty
   region. The density is 0 inside and nearly 0 in the wake of a fast wind: with a magnetic
   field, use the ``hall_limiter`` of the electron model (see :doc:`electrons`).


Minimal example
---------------

The block goes after ``Simulation`` and before the diagnostics:

.. code-block:: python

    import pyphare.pharein as ph

    sim = ph.Simulation(
        # ... a 2D grid and time, as in the first simulation ...
    )

    ph.Planet(center=(30.0, 20.0), radius=8.0)

    # ... ph.MaxwellianFluidModel(...) and ph.ElectronModel(...) ...

    ph.InfoDiagnostics(quantity="absorbed_ions")

``center`` is measured from the lower corner of the domain. The planet must stay at least two
cells of the coarsest level away from the faces of the domain. It needs a 2D or 3D run with the
:term:`hybrid model` alone.


Which ions are absorbed
-----------------------

A cell is in the planet if its centre is at most ``radius`` away from ``center``. An ion is
removed at the end of the time step that brings it into such a cell. On each :term:`level` the
cells and the time step are those of the level.

* The surface is a staircase of cells. Refine it if its shape matters.
* An ion that cuts a corner of the staircase within one step, in and out, is not absorbed.
* No ion is loaded in the planet.


What is counted
---------------

For each population, from the start of the run and over the whole domain: the number of
macro-particles, their mass, momentum and kinetic energy. Each ion is counted once, by the finest
level covering the cell where it is absorbed.

.. code-block:: python

    from pyphare.pharesee.run import Run

    absorbed = Run("path/to/run").GetAbsorbedIons("protons")
    mass_flux = np.diff(absorbed.mass) / np.diff(absorbed.times)

``absorbed.momentum`` has the shape (times, 3). The totals are written at every time step, or at
the ``write_timestamps`` you give. They cannot be used with the ``fine_dump_lvl_max`` option of the
diagnostics.

Ions removed for another reason are not counted: those not loaded inside, and those that the
splitting of coarse ions puts inside when a refined level is created, moves, or is fed at its
border. The budget of a run with refined levels is thus not closed to round-off.

.. note::

   A refined level gets its ions from those of the coarser one, which has none in its own
   staircase. Where the coarse staircase goes beyond the fine one, the new fine cells start
   empty: a layer of at most one coarse cell around the planet, which the plasma fills again.
   The absorbed flux is a little too low until then.


Restarts
--------

The totals go on from their value in the restart file. The planet is the one of the script that
restarts. If it is new, or larger, the ions it now covers are absorbed, and counted, at the first
time step, except those that leave it within that step.
