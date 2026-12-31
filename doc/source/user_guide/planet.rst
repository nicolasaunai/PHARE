======
Planet
======

**Goal:** put a planet in a hybrid run: a disc (2D) or a sphere (3D) that absorbs the ions
reaching it, read what it has absorbed, and give it a conducting core and a resistive mantle.

.. warning::

   Without a core or a mantle (`Electric field inside`_) only the ions see the planet. The
   fields and the electrons go through it as through an empty region.

   The density is 0 inside and nearly 0 in the wake of a fast wind: with a magnetic field, use the
   ``hall_limiter`` of the electron model (see :doc:`electrons`).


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

Ions removed for another reason are not counted: those not loaded inside, those that the
splitting of coarse ions puts inside when a refined level is created, moves, or is fed at its
border, and those that the redraw of the coarse ions from the fine ones (:doc:`amr`) puts inside.
The budget of a run with refined levels is thus not closed to round-off.

.. note::

   A refined level gets its ions from those of the coarser one, which has none in its own
   staircase. Where the coarse staircase goes beyond the fine one, the new fine cells start
   empty: a layer of at most one coarse cell around the planet, which the plasma fills again.
   The absorbed flux is a little too low until then.


Electric field inside
---------------------

.. code-block:: python

    ph.Planet(center=(30.0, 20.0), radius=8.0, core_radius=6.0, mantle_resistivity=2.0)

With ``core_radius``, ``mantle_resistivity`` or both, :term:`Ohm's law` is replaced in the planet
(:math:`r` is the distance from its centre):

.. list-table::
   :header-rows: 1

   * - Region
     - Electric field
     - Magnetic field
   * - mantle, ``core_radius`` < r :math:`\le` ``radius``
     - :math:`\eta_m \mathbf{J}` + electron pressure term
     - diffuses
   * - core, r :math:`\le` ``core_radius``
     - 0 (perfect conductor)
     - never changes: it keeps its initial value

There is no plasma inside, so neither the convection term, nor the Hall term, nor the
hyper-resistivity. The pressure term is kept as it is outside: it is a gradient, and cutting it at
the surface would create a magnetic field.

* Without ``core_radius`` the whole planet is mantle. With ``core_radius`` equal to ``radius``
  it is all core, and ``mantle_resistivity`` must not be given.
* What evolves is the field without the external one (see :doc:`external_field`). With a dipole
  in the core, start with an evolved field of 0 in the core.
* Each component of the electric field is in or out according to its own position on the mesh,
  whereas the ions are absorbed according to the centre of their cell: at the surface the two
  differ by at most half a cell.
* The electrons are stopped on the nodes that touch the planet, so the first electric field points
  outside see half of the convection and Hall terms. Cut sharply at the surface, these terms would
  give the field an energy that the ions do not lose, and a wind would make it grow without limit.
* The ions just out of the planet feel the electric field of a few points inside, without
  :math:`\eta_m \mathbf{J}`, which is a friction in the rock, not on them.

**Time step.** The mantle limits it as a resistivity does: the run is stable for
:math:`\Delta t\, \eta_m \sum_i 4 / \Delta x_i^2 < 2`, that is
:math:`\eta_m \Delta t / \Delta x^2 < 0.25` in 2D with square cells, on all levels alike.
``Simulator.run()`` refuses a larger value, and warns above half of it. A mantle one cell thick would
hold a value up to 1.4 times larger: it is refused too.

**What to set.**

* Use the ``hall_limiter``: the plasma behind the planet is nearly empty. Where it acts, the ions get
  only a part of the force :math:`\mathbf{J} \times \mathbf{B}`. With a coarse time step
  it acts in the wind too, and the field in front of the planet, with an interior or not, can pass
  the pressure of the wind: check it with a smaller time step.
* Make the mantle at least two cells thick, so that the density is 0 where the core starts.
* Give the planet to the finest level, see `Refined levels`_.
* Keep the planet out of the damping and mask layers of the faces: it is refused otherwise.

In a uniform field, once the currents of the mantle have decayed, a core of radius :math:`a` raises
the field on its equator to :math:`1 + a^2/r^2` times the field in 2D. The field crosses a mantle
without core of radius :math:`a` in a time :math:`a^2 / (5.78\, \eta_m)` in 2D.


Refined levels
--------------

The border of a refined level must not cross the mantle of a planet, and no level may appear over its
core during the run. Beyond the border the electric field comes from the coarser mesh, where the
staircase of the planet is another one: the ions next to the mantle would feel a part of
:math:`\eta_m \mathbf{J}`. Where a level appears over the core, the field interpolated from the
coarser level would stay there for ever.

**With** ``refinement="tagging"``, PHARE sees to it. The cells of a planet that has an interior, and
those within 2 cells of it, are refined on every level, whatever the criterion says. The margin is
``nesting_buffer``, the smallest gap in coarse cells between the borders of two levels, if it is larger
than 2. So all the levels, up to ``max_nbr_levels``, exist from the start and cover the planet.

* These cells hold no ion, which makes them cheap: on one rank, a fifth to a third of the time of a
  fine cell with 50 ions, with patches of 20 and 10 cells.
* The ``tags`` diagnostic shows the cells that the criterion asks for, not those added for the planet.

**With** ``refinement_boxes``, a level whose border crosses a planet with a mantle, or is less than 2
cells of the coarser level away from it, is refused: its boxes must cover the planet and these 2 cells,
or none of them. A planet that is all core may be crossed: fixed levels never appear over it.

A planet without interior, which only absorbs, may be crossed in both cases.


Restarts
--------

The totals go on from their value in the restart file. The planet is the one of the script that
restarts. If it is new, or larger, the ions it now covers are absorbed, and counted, at the first
time step, except those that leave it within that step.

With tagging, a planet that is new or larger may be only partly covered by the refined levels of the
restart file. They cover it from the first regrid, at most two steps of the coarsest level later. Its
core then keeps the field interpolated from the coarser level.

The core and the mantle may be changed too. The electric field of the restart file is used for the
first half of the first step.
