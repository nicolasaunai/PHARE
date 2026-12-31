============================
Boundaries of a hybrid run
============================

**Goal:** let a plasma flow through a hybrid box: a wind enters by one face, and leaves by the
others.

How to declare a face, and the rules common to both models, are on :doc:`boundary_conditions`.


Minimal example
---------------

A wind along x, periodic along y:

.. code-block:: python

    import pyphare.pharein as ph
    from pyphare.simulator.simulator import Simulator

    n, V, vth, Bz = 1.0, 5.0, 0.3, 1.0

    sim = ph.Simulation(
        cells=(60, 20),
        dl=(0.4, 0.4),
        time_step=0.005,
        final_time=1.0,
        domain_boundaries={
            "xlower": {
                "type": "super-magnetofast-hybrid-inflow",
                "velocity": V,
                "B": [0.0, 0.0, Bz],
                "populations": {"protons": {"density": n, "vth": [vth] * 3}},
            },
            "xupper": {"type": "open"},
        },
        diag_options={"format": "phareh5", "options": {"dir": "wind", "mode": "overwrite"}},
    )

    ph.MaxwellianFluidModel(  # the box starts full of the wind
        bx=lambda x, y: 0.0 * x,
        by=lambda x, y: 0.0 * x,
        bz=lambda x, y: Bz + 0.0 * x,
        protons={
            "charge": 1,
            "density": lambda x, y: n + 0.0 * x,
            "vbulkx": lambda x, y: V + 0.0 * x,
            "vthx": lambda x, y: vth + 0.0 * x,
            "vthy": lambda x, y: vth + 0.0 * x,
            "vthz": lambda x, y: vth + 0.0 * x,
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)

    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=[0.0, 1.0])

    Simulator(sim).run()

PHARE prints a warning about the open face: it is a reminder of its limit, see `Open face`_.


Which face, and when it is right
--------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   * - ``type``
     - What it does
     - Right when
   * - ``super-magnetofast-hybrid-inflow``
     - ions of a wind enter; B, and E = -V x B, are those of the wind
     - the wind enters faster than the fast wave
   * - ``open``
     - ions leave, none comes back; B and E have no gradient across the face
     - the plasma leaves faster than the fast wave
   * - ``reflective``
     - B and E are those at a perfect conductor. **The ions are not reflected yet: they are lost**
     - not for ions that touch the wall

The fast wave goes at :math:`\sqrt{v_A^2 + c_s^2}` (in :doc:`normalized units
</theory/normalization>`, :math:`v_A = B/\sqrt{n}`), and what counts is the velocity normal to the
face. PHARE does not measure it: it is for you to check.

.. warning::

   At a ``reflective`` face of a hybrid run, the ions that reach the wall leave the box, as at an open
   face: the wall empties the plasma next to it. PHARE does not warn. Do not use it for a wall that
   must hold a plasma.


Inflow face
-----------

.. list-table::
   :header-rows: 1
   :widths: 20 60 20

   * - Key
     - Meaning
     - Default
   * - ``B``
     - the magnetic field of the wind, 3 components
     - required
   * - ``populations``
     - the wind of each population that enters: ``{name: {"density": ..., "vth": [x, y, z]}}``. The names
       are those of ``MaxwellianFluidModel``
     - required
   * - ``velocity``
     - 3 components, or a number: the speed into the box. Given for the face, or in each
       population, not both
     - none
   * - ``mask_layer``
     - see `Mask layer`_
     - none

* A population that is not listed does not enter; it leaves freely.
* A normal velocity of 0 is a source that only the thermal motion feeds. A wind that points out of the box
  is refused.
* The density, and each component of ``velocity``, ``vth`` and ``B``, may be a function of the
  coordinates, or of the coordinates and the time: ``f(x, y)`` or ``f(x, y, t)`` in 2D. It is called with
  arrays, and beyond the face too (x < 0 at ``xlower``): a structure carried by the wind is
  ``f(x - V * t, y)``.
* PHARE does not check that your functions are a solution, for instance that the pressure is
  balanced along the face.
* The normal component of the initial field must be that of ``B`` on the whole face, or the run is
  refused: the face keeps it.
* With an :doc:`external field <external_field>`, ``B`` is the wind's field minus the external one.

**Time step.** The ions that enter come from a layer of ghost cells beyond the face: 1 cell with
``interp_order=1``, 2 with 2 or 3. PHARE warns if a fast ion can cross it in one time
step, :math:`(|V_n| + 3 v_{th,n})\,\Delta t > w\,\Delta x`: the wind would enter with too
low a flux.


Open face
---------

Nothing comes back from outside. Where the plasma leaves slower than the fast wave (a plasma at
rest, a plasma behind a shock), the ions that should come back are missing: the density falls near the
face, by 20 to 40 % in our tests, and the fall moves into the box. A damping layer does not
cure it, as it acts on the fields only. Put the face where the flow is fast again, or far enough for
the fall not to reach the region you study before the end of the run.


Damping layer
-------------

For the waves that reach an open face and come back. Next to the face, the layer adds a resistivity
and a hyper-resistivity to :term:`Ohm's law`:

.. plot::
   :include-source: False
   :caption: What the two layers do along x, with an inflow face at x = 0 and an open face at x = 40.
      Between the layers nothing is changed.

   import matplotlib.pyplot as plt
   import numpy as np

   x = np.linspace(0, 40, 400)
   ramp = lambda d, L: np.where(d < L, (1 - d / L) ** 2, 0)
   fig, ax = plt.subplots(figsize=(6.2, 3.1))
   ax.fill_between(x, ramp(x, 8), color="#2a7ab9", alpha=0.4, lw=0)
   ax.fill_between(x, ramp(40 - x, 10), color="#e07a1f", alpha=0.4, lw=0)
   ax.text(4.0, 0.62, "mask layer\nstrength", color="#1d5a8a", fontsize=12)
   ax.text(36.0, 0.62, "damping layer\neta_max, nu_max", color="#a8530d", fontsize=12, ha="right")
   ax.annotate("wind", (25, 0.3), (15, 0.3), va="center", ha="right", fontsize=13,
               arrowprops=dict(arrowstyle="->", lw=1.8))
   for face in (0, 40):
       ax.axvline(face, color="k", lw=2)
   ax.set_xticks([0, 40], ["inflow face", "open face"], fontsize=12)
   ax.set_yticks([0, 1], ["0", "max"], fontsize=12)
   ax.set_xlim(-0.5, 40.5)
   ax.set_ylim(0, 1.1)
   for side in ("top", "right"):
       ax.spines[side].set_visible(False)
   fig.tight_layout()

.. code-block:: python

    right_face = {"type": "open", "damping_layer": {"thickness": 10, "eta_max": 2.0}}

.. list-table::
   :header-rows: 1
   :widths: 20 60 20

   * - Key
     - Meaning
     - Default
   * - ``thickness``
     - number of cells of the coarsest level
     - required
   * - ``eta_max``
     - resistivity added at the face
     - 0
   * - ``nu_max``
     - hyper-resistivity added at the face
     - 0

At a distance d of the face, :math:`(1 - d/L)^2` of these values is added, with L the thickness. At
least one of the two must be positive.

**How strong.** The layer has the limit on the time step of the other resistive terms (see
:doc:`electrons`). With :math:`S = \sum_i 4/\Delta x_i^2`, PHARE warns if, at the face,

.. math::

   \Delta t\,\left[(\eta + \eta_{max})\,S + (\nu + \nu_{max})\,S^2\right] > 1

(:math:`\nu` with its local factor in the ``"spatial"`` mode, and multiplied by 4 per refined level in the
``"constant"`` one). A uniform plasma blows up above 2. A layer is thin and may hold a little
further, but not when the plasma is itself near the limit: the resistivity and
hyper-resistivity of the whole box count as much as the layer.


Mask layer
----------

For the waves that go back to an inflow face, faster than the wind: whistler waves, for instance. After each
time step, the tangential part of :math:`\mathbf{B} - \mathbf{B}_{wind}` is multiplied by
:math:`1 - s\,(1 - d/L)^2`, with s the ``strength``. The wind itself is left alone.

.. code-block:: python

    left_face = {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": V,
        "B": [0.0, 0.0, Bz],
        "populations": {"protons": {"density": n, "vth": [vth] * 3}},
        "mask_layer": {"thickness": 12, "strength": 0.01},
    }

.. list-table::
   :header-rows: 1
   :widths: 20 60 20

   * - Key
     - Meaning
     - Default
   * - ``thickness``
     - number of cells of the coarsest level
     - required
   * - ``strength``
     - part of the departure from the wind removed at the face by each time step of the coarsest level,
       in ]0, 1]
     - 0.01
   * - ``ions``
     - ``True`` to pull also the density and the mean velocity of the ions to those of the wind
     - ``False``

The layer does not make a slow wind right: it must still enter faster than the fast wave. The method is that
of Li, Fu & Dorfman (2022), `doi:10.3847/1538-4357/ac32c0 <https://doi.org/10.3847/1538-4357/ac32c0>`_.

A :doc:`planet` must stay out of both layers.


Common mistakes
---------------

* **The name of a population is not in the model**: ``xlower super-magnetofast-hybrid-inflow lists
  population 'protns', which the model does not have``. PHARE stops when the model is declared.
* **The box starts with another normal field than the wind**: ``the initial x magnetic field on the
  inflow boundary 'xlower' must equal the boundary value``. Change ``bx`` or ``B``.
* **B grows against the inflow face until the run stops**: the wind enters slower than the fast wave, or a
  shock has reached the face.
* **The density falls next to an open face**: the plasma leaves too slowly, see `Open face`_.
