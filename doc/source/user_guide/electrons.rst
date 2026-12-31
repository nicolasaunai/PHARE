=========
Electrons
=========

**Goal:** set the electron fluid of a hybrid run, and the dissipation terms of
Ohm's law that go with it.

In the :term:`hybrid model`, ions are particles but electrons are a massless
fluid. PHARE never moves electrons: it uses their momentum equation to compute
the electric field. What you choose is the electron :term:`closure` (how the
electron pressure is computed) and, in the ``Simulation`` block, the
resistivity and hyper-resistivity. An MHD run does not use this page.


Minimal example
---------------

.. code-block:: python

   import pyphare.pharein as ph

   sim = ph.Simulation(
       # ... grid and time, as in the first simulation ...
       resistivity=0.001,          # eta, optional
       hyper_resistivity=0.01,     # nu, optional
       hyper_mode="spatial",       # optional
   )

   # ... ph.MaxwellianFluidModel(...) ...

   ph.ElectronModel(closure="isothermal", Te=0.01)

``ElectronModel`` is required in every hybrid run. The three ``Simulation``
keywords are optional (defaults below).


What PHARE computes from the electrons
--------------------------------------

At every step, PHARE builds the electron fluid from the ions and the magnetic
field, then gets :math:`\mathbf{E}` from Ohm's law (in
:doc:`normalized units </theory/normalization>`):

* **Density:** the plasma is quasineutral, so the electron density is the ion
  charge density, :math:`n_e = \sum_s q_s n_s` over all ion populations.
* **Velocity:** electrons carry the part of the current the ions do not,
  :math:`\mathbf{V}_e = \left(\sum_s q_s n_s \mathbf{V}_s - \mathbf{J}\right)/n_e`,
  with :math:`\mathbf{J} = \nabla\times\mathbf{B}`.
* **Pressure:** with the isothermal closure,
  :math:`P_e = n_e T_e`, with :math:`T_e` the same everywhere and at all
  times.
* **Ohm's law:**

  .. math::

     \mathbf{E} = -\mathbf{V}_e\times\mathbf{B} - \frac{\nabla P_e}{n_e}
                  + \eta\,\mathbf{J} - \nu\,\nabla^2\mathbf{J}

  The first two terms are the ideal and pressure terms. The last two are the
  resistive term (:math:`\eta`, ``resistivity``) and the hyper-resistive term
  (:math:`\nu`, ``hyper_resistivity``).

The equations and how they are solved are in :doc:`/theory/hybridpic`.


Regions with few or no ions
---------------------------

Ohm's law divides by the density, which has no meaning where there is no ion
(a wake, the inside of a planet, an expansion into vacuum). Below
``density_floor``, written :math:`n_f`, PHARE therefore:

* takes :math:`n_f` instead of :math:`n_e` under the current only,
  :math:`\mathbf{V}_e = \sum_s q_s n_s \mathbf{V}_s / n_e
  - \mathbf{J}/\max(n_e, n_f)`: the ions, however few, still carry the field
  with them. The ion part is 0 where there is no ion;
* takes :math:`-\nabla P_e / n_f` as pressure term. It is still the gradient of
  a function of the density, so it creates no magnetic field at the edge of an
  empty region.

A run where the density stays above :math:`n_f` is not changed at all. If your
plasma is really more tenuous than 0.05 somewhere, lower the floor. It does not
protect against a time step too large for the whistler waves, whose speed grows
as :math:`|\mathbf{B}|/\max(n_e, n_f)`: this is what the Hall limiter is for.


The Hall limiter
----------------

The fastest wave a hybrid run can hold is the whistler wave with a wavelength of
two cells. Its frequency, on a mesh whose smallest cell side is
:math:`\Delta x`, is

.. math::

   \omega = \frac{4\,|\mathbf{B}|}{n_e\,\Delta x^2}

in 1D, 2D and 3D. The run blows up in a few steps where
:math:`\omega\,\Delta t > 2`: a strong field or a low density, even in a small
part of the box, sets the time step of the whole run.

.. code-block:: python

   ph.ElectronModel(closure="isothermal", Te=0.01, hall_limiter=True)

The Hall term :math:`\mathbf{J}\times\mathbf{B}/n_e` of Ohm's law is then divided by
a density large enough for :math:`\omega\,\Delta t \le 1`:

.. math::

   \mathbf{E} = -\frac{\sum_s q_s n_s \mathbf{V}_s}{n_e}\times\mathbf{B}
                + \frac{\mathbf{J}\times\mathbf{B}}{n_H} + \dots,
   \qquad
   n_H = \max\left(n_e,\ n_f,\ C\,|\mathbf{B}|\right),
   \qquad
   C = \frac{4\,\Delta t}{\Delta x^2}

:math:`\mathbf{B}` is the total field, external field included. PHARE computes
:math:`C` from the time step and the mesh; it is the same on all levels, since
the time step is divided by 4 when the cell size is divided by 2.

The division by :math:`n_H` is made where each component of :math:`\mathbf{B}` is known
(the middle of a cell face), with the :math:`|\mathbf{B}|` of that same place. The bound
:math:`|\mathbf{B}|/n_H \le 1/C` then holds point by point, whatever the profiles of the density
and of the field: :math:`\omega\,\Delta t \le 2`, the stability limit, even where a strong field
reverses over a few cells in a tenuous plasma. This is proved on a periodic mesh, with the density
and the field frozen during a step; at the border of a refined level or at an open or inflow face
it is not. Where :math:`n_H = n_e` the option changes
nothing, to the last bit.

**What it costs.** Where :math:`n_e < C\,|\mathbf{B}|`:

* the force :math:`\mathbf{J}\times\mathbf{B}` on the ions is reduced by the
  factor :math:`n_e/n_H`: momentum is lost there;
* the energy of the ions and of the field is not conserved: the plasma moves as if it
  had an added inertia :math:`n_H - n_e`, and ions that push against the field create
  energy (:doc:`/numerics/hybrid_ohm`);
* whistler waves are slowed down by the same factor, at all scales.

The convection field :math:`-\mathbf{V}_i\times\mathbf{B}` and the pressure term
are untouched: ions and field still move together. A smaller time step makes
the limited region smaller. To know where it is, compare
:math:`n_e` with :math:`C\,|\mathbf{B}|` in the output.

The limiter is off by default, and does not replace the hyper-resistivity: at the
edges of refined levels short whistlers can grow slowly even when
:math:`\omega\,\Delta t < 1`.


Why hyper-resistivity
---------------------

In a hybrid code, the shortest waves on the grid (whistler waves) are the
fastest, and they collect numerical noise at the scale of one cell. The
hyper-resistive term :math:`-\nu\nabla^2\mathbf{J}` damps the smallest scales
much more than the large ones, so it removes this noise while leaving the
physics at larger scales almost untouched. This is why it is on by default,
with a small value.

These two terms have their own limit on the time step. With
:math:`S = \sum_i 4/\Delta x_i^2`, the run blows up if
:math:`\Delta t\,(\eta S + \nu S^2) > 2`. PHARE computes this number for the
finest level when the run starts (with the local factor of the ``"spatial"`` mode, see
below, in the initial state): it stops if the number is above 2 everywhere and warns
if it is above 1 somewhere.
The damping layer of an open face counts too, for the warning only (see
:doc:`hybrid_boundaries`). A script that calls ``advance()`` itself, not ``run()``, is warned and never
stopped.

``hyper_mode`` chooses how :math:`\nu` varies:

* ``"constant"``: :math:`\nu` is ``hyper_resistivity`` everywhere.
* ``"spatial"``: the coefficient depends on the local field and density, and
  on the mesh :term:`level` :math:`\ell` (0 for the coarsest):

  .. math::

     \nu_{\text{eff}} = \nu\,\left(\frac{|\mathbf{B}|}{n_e + 0.1} + 1\right)\frac{1}{4^{\ell}}

  It damps more where the whistler speed, which grows with :math:`|\mathbf{B}|/n`,
  is large, and less on finer levels, whose cells are smaller (the factor
  :math:`1/4^\ell` follows the square of the cell size, as :math:`\nabla^2` does).


Options
-------

``ElectronModel``:

.. list-table::
   :header-rows: 1
   :widths: 25 55 20

   * - Option
     - Meaning
     - Default
   * - ``closure``
     - how the electron pressure is computed; only ``"isothermal"`` exists
     - required
   * - ``Te``
     - electron temperature, uniform and constant (pressure = ``Te`` times
       density)
     - 0.1
   * - ``density_floor``
     - :math:`n_f`, density used by Ohm's law below that value (see above);
       must be > 0
     - 0.05
   * - ``hall_limiter``
     - ``True`` to keep the whistler waves slow enough for the time step (see
       above)
     - ``False``

In ``Simulation``:

.. list-table::
   :header-rows: 1
   :widths: 25 55 20

   * - Option
     - Meaning
     - Default
   * - ``resistivity``
     - :math:`\eta`, resistive term :math:`\eta\mathbf{J}`
     - 0
   * - ``hyper_resistivity``
     - :math:`\nu`, hyper-resistive term :math:`-\nu\nabla^2\mathbf{J}`
     - 1e-4
   * - ``hyper_mode``
     - ``"constant"`` or ``"spatial"`` (see above)
     - ``"constant"``

``Te`` is in the units of :doc:`/theory/normalization` (temperatures in
:math:`m_p v_0^2`), like the ion temperature :math:`m v_{th}^2`: with
``Te=0.01`` and ion thermal velocity 0.1, protons and electrons have the same
temperature.

MHD runs have their own dissipation keywords (``eta``, ``nu``): see
:doc:`mhd_inputs`.


Common mistakes
---------------

* ``RuntimeError: Error - no electrons registered to this Simulation`` — a
  hybrid run needs ``ph.ElectronModel(...)``.
* ``ValueError: Error: electron closure '...' is not supported`` — ``closure`` is
  not ``"isothermal"``, the only closure that exists. Check the spelling.
* ``ValueError: Error: hyper_mode should be 'constant' or 'spatial'`` — the
  value is case-sensitive.
* ``ValueError: Error: the run would blow up: dt (resistivity S + ...`` — the
  resistivity or hyper-resistivity is too large for the time step and the
  finest cell size. Lower one of them.
* The run stops with ions that move more than 2 cells, in a region of low
  density or strong field — the time step is too large for the whistler waves:
  lower it or use ``hall_limiter=True``.
* Grid-scale wiggles in E or B that grow with time — the hyper-resistivity may
  be too small for your cell size and time step. Increase ``hyper_resistivity``
  a little, or try ``hyper_mode="spatial"``.


Reference
---------

.. autoclass:: pyphare.pharein.ElectronModel
