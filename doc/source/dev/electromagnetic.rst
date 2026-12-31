.. _dev-electromagnetic:

======================================
Faraday, Ampère, Ohm and the electrons
======================================

.. container:: breadcrumb

   You are here: :doc:`/dev/index` › :doc:`/dev/one_time_step` › Faraday, Ampère, Ohm

**In one sentence:** in the hybrid model, four small per-patch operators turn B and the ion
moments into J, the electron pressure term, and E; each
:term:`PPC` stage runs them in that order. Physics: :doc:`/theory/hybridpic`; the discrete
Ohm's law and why it conserves energy: :doc:`/numerics/hybrid_ohm`.

One stage, on the grid
----------------------

.. plot::
   :include-source: False
   :caption: What each operator reads (arrows) and writes (highlighted circle), on the
      hybrid Yee grid: B on faces; E, J and the electron flux G on edges; moments on nodes.

   from phare_draw import *
   from matplotlib.patches import Circle

   T = ["Faraday", "Ampère", "Electrons", "Ohm"]
   fig, ax = strip(4, titles=T, phone=True)
   grid(ax[0], (0, 0, 1, 1))
   for a in ax[1:]:
       grid(a, (0, 0, 2, 2))

   # 1 Faraday: Bz(cell centre) <- Ex (bottom/top edges), Ey (left/right edges)
   a = ax[0]
   for (x, y) in [(0.5, 0), (0.5, 1)]:
       arrow(a, (x - 0.22, y), (x + 0.22, y), color=C["E"], lw=2.2, ms=12)
   for (x, y) in [(0, 0.5), (1, 0.5)]:
       arrow(a, (x, y - 0.22), (x, y + 0.22), color=C["E"], lw=2.2, ms=12)
   a.add_patch(Circle((0.5, 0.5), 0.13, fc=C["hi"], ec=C["B"], lw=2, zorder=4))
   mark(a, "primal", 0.5, 0.5, color=C["B"])
   text(a, 0.5, 0.5 - 0.3, "Bz", color=C["B"], bold=True)
   text(a, 0.5, -0.22, "Ex", color=C["E"]); text(a, 1.22, 0.5, "Ey", color=C["E"])

   # 2 Ampere: Jz(node (1,1)) <- Bx (faces x=1), By (faces y=1)
   a = ax[1]
   for (x, y) in [(1, 0.5), (1, 1.5)]:
       arrow(a, (x - 0.22, y), (x + 0.22, y), color=C["B"], lw=2.2, ms=12)
   for (x, y) in [(0.5, 1), (1.5, 1)]:
       arrow(a, (x, y - 0.22), (x, y + 0.22), color=C["B"], lw=2.2, ms=12)
   a.add_patch(Circle((1, 1), 0.13, fc=C["hi"], ec=C["J"], lw=2, zorder=4))
   mark(a, "primal", 1, 1, color=C["J"])
   text(a, 1.25, 1.25, "Jz", color=C["J"], bold=True)
   text(a, 1.25, 0.5, "Bx", color=C["B"]); text(a, 0.5, 1.25, "By", color=C["B"])

   # 3 Electrons: on the Ex edge (0.5,1), Gx = Jix - Jx (both already there, no averaging);
   #   the pressure term on the same edge from n at the nodes (0,1), (1,1)
   a = ax[2]
   for x in (0, 1):
       mark(a, "primal", x, 1, color=C["rho"])
       arrow(a, (x, 1), (0.5 + (x - 0.5) * 0.35, 1), color=C["grey"], lw=1.4, ms=10)
   a.add_patch(Circle((0.5, 1), 0.13, fc=C["hi"], ec=C["J"], lw=2, zorder=4))
   text(a, 0.5, 1.4, "Gx = Jix − Jx", color=C["J"], bold=True)
   text(a, 0.5, 0.6, "−Te ∂x ln n", color=C["rho"])
   text(a, -0.25, 1, "n", color=C["rho"])
   a.plot([-0.5, 2], [1, 1], alpha=0)  # room for the labels

   # 4 Ohm: Ex at (0.5,1) <- G, n and B around it (the ideal term: next figure)
   a = ax[3]
   for x in (0, 1):
       mark(a, "primal", x, 1, color=C["ion"])
       arrow(a, (x, 1), (0.5 + (x - 0.5) * 0.35, 1), color=C["grey"], lw=1.4, ms=10)
   for y in (0.5, 1.5):
       mark(a, "primal", 0.5, y, color=C["B"])
       arrow(a, (0.5, y), (0.5, 1 + (y - 1) * 0.4), color=C["grey"], lw=1.4, ms=10)
   a.add_patch(Circle((0.5, 1), 0.13, fc=C["hi"], ec=C["E"], lw=2, zorder=4))
   text(a, 0.88, 1.22, "Ex", color=C["E"], bold=True)
   text(a, -0.3, 1, "Gz\nn", color=C["ion"], fs=11)
   text(a, 0.95, 0.45, "Bz Gy/n", color=C["B"])
   a.plot([-0.5, 2], [1, 1], alpha=0)  # room for the labels
   finish(fig, ax)

#. **Faraday**: :math:`B_z \mathrel{-}= \Delta t\,(\partial_x E_y - \partial_y E_x)`, domain values only.
#. **Ampère**: :math:`J_z = \partial_x B_y - \partial_y B_x`, on the domain plus one layer, never exchanged.
#. **Electrons**: pressure term :math:`-\nabla P_e/N = -T_e\nabla \ln N` (isothermal), on the
   E edges.
#. **Ohm**: :math:`\mathbf{E} = -\mathbf{G}\times\mathbf{B}/N - \nabla P_e/N + \eta\mathbf{J}
   - \nu\nabla^2\mathbf{J}`, with the electron flux
   :math:`\mathbf{G} = N\mathbf{V}_e = \mathbf{J}_i - \mathbf{J}` and :math:`\mathbf{J}_i` the ion
   charge flux averaged to the E edges (:doc:`/dev/moments`); the ideal term is built on the B
   nodes (next section).

* The four calls are in ``predictor1_``, ``predictor2_``, ``corrector_``
  (:src:`src/amr/solvers/solver_ppc.hpp#L411-L533`); which B, E and moments go in at each
  stage is on :doc:`/numerics/hybrid_time_integration`.
* Derivatives come from ``curl``, ``grad``, ``laplacian``
  (:src:`src/core/numerics/differential_operators.hpp`): lazy views evaluated where read,
  primal → dual and dual → primal.
* Averaging to another position: ``GridLayout::project<Source, Destination>``
  (:doc:`/dev/gridlayout`).
* Ghosts of B and E are filled afterwards by the messengers (:doc:`/dev/messengers`).

The ideal term, built on the B nodes
------------------------------------

.. plot::
   :include-source: False
   :caption: The G_y B_z part of E_x, in 2D. 1: G_y, on the four E_y edges, is averaged to
      each B_z node and multiplied by B_z/N there. 2: the two products are averaged back to
      the E_x edge. The G_x B_z part of E_y uses the transposes of these two averages, in
      reverse order (E_x edge to B_z node, B_z node to E_y edge): the two parts then cancel in
      the work G·E.

   from phare_draw import *
   from matplotlib.patches import Circle

   fig, ax = strip(2, titles=["Gy to each Bz node, times Bz/N", "Back to the Ex edge"],
                   phone=True)
   for a in ax:
       grid(a, (0, 0, 1, 2))
   a = ax[0]
   for y in (0.5, 1.5):
       for x in (0, 1):
           mark(a, "primal", x, y, color=C["E"])
           arrow(a, (x, y), (0.5 + (x - 0.5) * 0.35, y), color=C["grey"], lw=1.4, ms=10)
       a.add_patch(Circle((0.5, y), 0.12, fc=C["hi"], ec=C["B"], lw=2, zorder=4))
       text(a, 0.5, y + 0.27, r"$(B_z/N)\,\bar G_y$", color=C["B"])
   text(a, -0.3, 0.5, "Gy", color=C["E"]); text(a, 1.3, 0.5, "Gy", color=C["E"])
   a.plot([-0.5, 1.5], [0, 0], alpha=0)  # room for the labels
   a = ax[1]
   for y in (0.5, 1.5):
       mark(a, "primal", 0.5, y, color=C["B"])
       arrow(a, (0.5, y), (0.5, 1 + (y - 1) * 0.45), color=C["grey"], lw=1.4, ms=10)
   a.add_patch(Circle((0.5, 1), 0.12, fc=C["hi"], ec=C["E"], lw=2, zorder=4))
   text(a, 0.9, 1.0, "Ex", color=C["E"], bold=True)
   finish(fig, ax)

* Each product :math:`(B_c/N)\,\bar G_q` is formed on the :math:`B_c` node, then averaged
  to the E edge:
  :math:`E_x = -P_{B_z\to E_x}(w_z P_{E_y\to B_z} G_y) + P_{B_y\to E_x}(w_y P_{E_z\to B_y} G_z)`,
  :math:`\mathbf{w} = \mathbf{B}/N`, cyclic for :math:`E_y, E_z`
  (``IdealTerm``, :src:`src/core/numerics/ohm/ideal_term.hpp`: the products of a patch are made
  once, in a scratch buffer, and read by the E edges around).
* :math:`P_{a\to b}` is ``GridLayout::project``: a 2-point average along each direction where
  a and b differ in centering. It also averages a product computed on the fly, which no field
  stores (``core::project``, :src:`src/core/data/grid/gridlayoutdefs.hpp#L57-L67`). N goes to the
  B node the same way.
* In 2D, :math:`B_y` sits on the :math:`E_x` edge: there the second average is the identity.
* Why: :math:`P_{a\to b}` and :math:`P_{b\to a}` are transposes of each other, so the map
  :math:`\mathbf{G}\to\mathbf{E}` is antisymmetric and :math:`\sum \mathbf{G}\cdot\mathbf{E} = 0`
  over the grid: the ideal term does no work on the electrons (:doc:`/numerics/hybrid_ohm`).

Where each operator is
----------------------

* **Faraday** — ``Faraday::operator()``, domain box of each B component
  (:src:`src/core/numerics/faraday/faraday.hpp#L27-L56`).
* **Ampère** — ``Ampere::operator()`` (:src:`src/core/numerics/ampere/ampere.hpp#L35-L63`);
  hybrid uses ``AmpereBox{GrownPhysical, 1}``, the layer Ohm reads
  (:src:`src/amr/solvers/solver_field_evolvers.hpp#L113-L117`).
* **Electrons** — ``Electrons::update``: ``computePressure``, ``computePressureTerm``, and the
  drift term of ions of unequal charges (:src:`src/core/data/electrons/electrons.hpp`).
* **Pressure term** — ``IsothermalPressureTerm``, called by the electron pressure closure
  (:src:`src/core/numerics/pressure_term/pressure_term.hpp#L24-L65`).
* **Ohm** — ``Ohm::operator()(n, Ji, pressureTerm, B, J, G, E)`` refuses an ion current or pressure
  term that is not E-centred (:src:`src/core/numerics/ohm/ohm.hpp`). G is the drift term of ions of
  unequal charges, ``nullptr`` without it. The ideal term is ``IdealTerm``
  (:src:`src/core/numerics/ohm/ideal_term.hpp`); ``Ohm`` adds the pressure term, :math:`\eta J`,
  :math:`\eta G` and :math:`-\nu\nabla^2 J`. ``OhmLevelTransformer`` passes it the
  ion charge density and ``ions.chargeFluxE()``
  (:src:`src/amr/solvers/solver_hybrid_field_evolvers.hpp#L29-L41`).

The tricks
----------

An ideal term that does no work on the electrons
   **Problem.** Averaging :math:`\mathbf{V}_e` and B separately to the E edge and multiplying
   there gives :math:`\sum\mathbf{G}\cdot\mathbf{E}\neq 0`: particle noise heats the plasma.
   **Fix.** Products on the B nodes, averaged back with the transposed average
   (:src:`src/core/numerics/ohm/ideal_term.hpp`). :issue:`1577` (energy-conserving Ohm).

The ion current E works on
   **Problem.** The ions + B energy closes only if :math:`\mathbf{J}_i\cdot\mathbf{E}` is the
   work E does on the particles, and Ohm's law divides that current by the density averaged
   from the nodes: the two must have the same shape, or the density behind a strong shock
   empties.
   **Fix.** :math:`\mathbf{J}_i` is the charge flux averaged from the nodes to the E edges
   (``chargeFluxE``, :doc:`/dev/moments`), and E is gathered with the transpose of that
   average: the node weights averaged to the E edges.
   :math:`\mathbf{G} = \mathbf{J}_i - \mathbf{J}`, charge-weighted, not mass-weighted. :issue:`1466` (electron velocity
   from charge).

A density under the Hall current that is not N
   **Problem.** Where ions are few, :math:`\mathbf{J}/N` has no bound: the time step of the
   whistlers goes to zero.
   **Fix.** Ohm takes :math:`\mathbf{V}_e = \mathbf{J}_i/N - \mathbf{J}/N_H`,
   :math:`N_H = \max(N, N_f, C|\mathbf{B}|)` (``HallDensity``,
   :src:`src/core/data/electrons/hall_density.hpp`), on the B nodes like the rest of the term.
   The Hall part does no work on the field whatever :math:`N_H` is, and
   :math:`|\mathbf{B}|/N_H \le 1/C` on every node bounds the frequency of the whistlers.

Electrons that stop at a planet
   **Problem.** The ideal term is 0 inside a planet with an interior. Set to 0 on the E edges
   only, it no longer gives the ions what it takes from the field.
   **Fix.** The product :math:`B V_e` is 0 on each B node that an E edge of the planet averages
   (``PlanetOhm::forEachNodeWhereElectronsStop``, :src:`src/core/numerics/ohm/planet_ohm.hpp`): the
   operator stays antisymmetric.

Ohm reads one node beyond the box
   **Problem.** ``IdealTerm`` averages :math:`\mathbf{J}_i`, J and N from one node outside the box E
   is computed on.
   **Fix.** Ampère and ``computeChargeFluxOnENodes`` fill J and :math:`\mathbf{J}_i` on the box
   grown by one. N and :math:`\mathbf{J}_i` there are complete after the border sums; on a refined
   level they are refined from the coarser level, and beyond a physical face they follow its
   boundary condition, a zero gradient (``fillIonMomentGhosts``, :doc:`/dev/moments`).

A pressure term whose curl is zero
   **Problem.** :math:`-\nabla P_e/N` written as a gradient divided by N has a discrete curl
   that is not zero in 2D: density noise creates B (:issue:`1527`).
   **Fix.** The closure computes :math:`-T_e\nabla\ln N`, the discrete gradient of a node
   quantity, whose discrete curl vanishes; Ohm only adds it
   (:src:`src/core/numerics/pressure_term/pressure_term.hpp#L15-L26`). :pr:`1528` (pressure
   term without curl).

Dropping η or ν at no cost
   **Problem.** Testing ``eta > 0`` / ``nu > 0`` in every cell costs time.
   **Fix.** ``Constexprifier`` turns the two flags into template arguments once per call,
   so the compiler builds one loop per combination (:src:`src/core/numerics/ohm/ohm.hpp`).

The same bits on every patch that holds a node
   **Problem.** With FMA instructions (``-march=native``), gcc chooses which product of a sum is
   fused with the addition, and may choose otherwise in the vectorized loop, in its remainder, and
   in the loop of a patch that no damping layer reaches. Two patches then hold E one rounding apart
   on the nodes they share (:issue:`1611`).
   **Fix.** Every product added to E goes through ``addProduct``, always fused the same way
   (:src:`src/core/utilities/fixed_fma.hpp`).

Hyper-resistivity that follows the mesh
   **Problem.** Constant ν damps grid noise four times more on each finer level; the
   older law ν|B|/n vanished at X points.
   **Fix.** ``hyper_mode="spatial"``: :math:`\nu\,(|\mathbf{B}|/(n+0.1)+1)/4^{\ell}`
   (:src:`src/core/numerics/ohm/ohm.hpp`). :pr:`911` (safer hyper-resistivity).
   MHD has its own law, :math:`\nu\,\Delta x^2(|\mathbf{B}|/\rho+1)` (:doc:`/dev/mhd_solver`).

Go deeper
---------

* :doc:`/numerics/hybrid_ohm` — the discrete Ohm's law, its energy budget.
* :doc:`/dev/moments` — how the ion current on the E edges is formed.
* :doc:`/dev/gridlayout` — centerings, ``project``, loop boxes.
* :doc:`/dev/fields` — what ``Field`` and ``VecField`` are.

Related
-------

* :doc:`/dev/one_time_step` (up) · :doc:`/dev/ppc_order` · :doc:`/dev/moments` ·
  :doc:`/dev/messengers` · :doc:`/dev/mhd_solver`
