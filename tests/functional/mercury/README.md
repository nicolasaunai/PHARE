# Mercury in hybrid PIC: Python side

Everything the Mercury runs need that is not C++: the 2D and 3D decks, units, fields of the initial state and
of the faces, known answers for the tests, measurements. `scan` without its level 1 has reached its end (steady from t = 99
on); `scan` itself was stopped near t = 59, when its shock was seen to be held (below).

| file | content |
|---|---|
| `mercury_2d.py`, `mercury_3d.py` | the scripts to run |
| `mercury_deck.py` | what they share: the declaration of the simulation, the command line, `--restart` |
| `mercury_run.py` | what the parameters of the 2D and the 3D runs share: wind, mesh, time, box, start |
| `mercury_parameters.py`, `mercury_parameters_3d.py` | the parameters of the runs, box, refined levels; each number with its reason |
| `mercury_budget.py`, `mercury_budget_3d.py` | what to read before launching: stability, geometry, cost; refuses a run that breaks a budget |
| `mercury_level_edges.py` | is the border of a refined level near enough to the shock or the magnetopause to hold it? |
| `mercury_2d_look.py` | first look at a run: boundaries, limiter, absorbed flux, maps, movie frames |
| `mercury_3d_look.py` | the same in 3D: boundaries, day-side flux, shock towards the sides and the corners of level 1, maps |
| `mercury_units.py` | SI to PHARE units for a solar wind, Mercury's constants with their sources, the scaled planet, Aizawa et al. 2021 case (a) |
| `mercury_fields.py` | the dipole with the convention of `ph.DipoleExternalField`, the image-dipole start, the face functions |
| `derive_start_field.py` | sympy derivation of these fields, written apart; run it to prove the identities |
| `derive_bow_shock_2d.py` | 2D gas flow past a magnetopause: position and settling time of the bow shock (4 min) |
| `mercury_references.py` | analytic answers of the test ladder, stability numbers |
| `mercury_reconnection.py` | for `southward`: X points ahead of the planet and in the tail, their rates, closed and open flux, mass budget |
| `test_mercury_reconnection.py` | its checks, on fields whose X points are known |
| `mercury_analysis.py` | boundary finders, Hall limiter map and lost force, budgets, on plain arrays |
| `test_mercury_python.py` | the checks: `python3 test_mercury_python.py`, 2 s, one core, no compiled PHARE |
| `test_mercury_2d.py` | the checks of the deck, pharein's included: same, 20 s, with `<repo>/pyphare` in the `PYTHONPATH` |
| `test_mercury_3d.py` | the same for the 3D deck, 30 s |
| `made_up_run.py` | for the tests: the files of a run whose answer is known |

Needs numpy, scipy (both in `requirements.txt`), and sympy for `test_mercury_python.py` and
`derive_start_field.py` only (not in `requirements.txt`).

Units: length d_i, time 1/Omega_ci, velocity V_A, field B_IMF, density n_sw, temperature m V_A^2.
Frame: the wind blows along +x; north is y in 2D, z in 3D.

## Running the 2D deck

    export PYTHONPATH=<build>:<repo>/pyphare            # modules for 2D, order 1, 4 refined particles
    python3 mercury_2d.py --case scan --budget           # the numbers, no run
    mpirun -n 4  python3 -u mercury_2d.py --case smoke   # one or two minutes
    mpirun -n 16 python3 -u mercury_2d.py --case scan
    mpirun -n 16 python3 -u mercury_2d.py --case showcase
    python3 mercury_2d_look.py phare_outputs/mercury_2d/scan [--movie]

| case | for | levels | core-hours, ranks that wait included |
|---|---|---|---|
| `smoke` | every ingredient once; measures nothing | dx 2 / 1 | 0.2 |
| `scan` | standoff and its variants, **not the shock**; without level 1 (`--no-fine-level`) the shock | dx 1 / 0.5 | 66 to 80; 40 to 50 without level 1 |
| `showcase` | movie, magnetopause at dx 0.25 | dx 1 / 0.5 / 0.25, fixed steps round the magnetopause and the tail | 319 to 372 |
| `bands` | the same with levels that follow the fronts; the shock at dx 0.5 | dx 1 / 0.5 on shock, sheath and magnetopause / 0.25 on the magnetopause; `--nbr-band-levels 3` adds 0.125 there | see below |
| `southward` | reconnection ahead of the planet and in the tail; **no shock position to quote** | dx 1 / 0.5, fixed steps, down to 110 d_i in the tail | 108 to 130 |

The cost is for 16 ranks, as measured on `scan`; with more of them, more wait: the pushes, and 26 us per cell and step of its level for all the rest.
PHARE does not balance the load between ranks when the levels are given as boxes. `max_core_hours` stops
a mistake, it is not a reservation.

**The border of a refined level holds a slow front that is parallel to it.** Seen in `scan`: the nose of the bow shock
stopped on the edge of level 1, at 33 d_i, while it stands at 38.9 without that level. The cause is in the scheme: the two
levels do not agree on the pressure at the edge, the difference is a force that nobody receives back. The budget
refuses a run with a border parallel (less than 50 degrees) to the magnetopause, to the standing shock, or to the nose of the
shock where it slows down on its way out (32.3 d_i), nearer than 5 cells of the coarser level. `--budget` prints the
distances. A border across a front does no harm: every level lets the magnetopause out somewhere. Where the fronts stand
is measured, in the run without level 1 (`MeasuredFronts2D`), for one dipole strength; for the others they are scaled with
R0, around the dipole. For the magnetopause the rule comes from the formula, not from a run.

- **`scan` breaks this rule and is accepted**: its published numbers refer to this box. **Its level edge at 33 d_i holds the
  shock**, 6 d_i short of its place; for another dipole strength the box and the shock move together, so the same is
  expected. Do not quote its shock, nor its north flank, which the nose drags back by 3 to 6 d_i. North and south,
  level 1 also ends 1 to 4 cells from the flanks of the magnetopause, 20 d_i behind the planet's centre. Its subsolar magnetopause,
  12 d_i behind the edge, is at 21.0 d_i; without level 1 it is at 20.5 to 21.2, by two other measures.
- **`showcase` obeys it, but for the shock on its way out**: `STAIRCASES` in `mercury_parameters.py`, 5.3 cells or more. Its
  numbers are for the deck's dipole strength; the budget refuses another one. No run has used these steps yet.
  *What is accepted*: only the nose of the shock is checked on its way. The rows 10 to 20 d_i beside it slow down 27 to 29 d_i ahead
  of the planet, 1 to 3 cells from the upstream border of level 1 at 27, and are near it until t = 28 or so. No border can
  be 5 cells from them and from the magnetopause. In the run with an edge at 27 (`edge_27`, two levels, one seed) the shock went
  through, but was still 0.4 to 1.1 d_i behind the runs without this edge at t = 20 to 45, when it stopped. **So compare the
  shock of `showcase` with the one without refined level, late in the run, before quoting it.** A level 1 that begins at 45 d_i,
  beyond the shock, is the other way, and costs more.
- *Not a front, but slow*: behind the shock the sheath has oscillations that stand, up to the upstream border of level 1. By the
  formula the force there is half of what holds a front. If something looks wrong in `showcase`, look there first.

**`bands`: levels that follow the fronts.** Tags where a field changes by more than a threshold per cell (`SHOCK_TAGS`,
`MAGNETOPAUSE_TAGS` in `mercury_parameters.py`, with the numbers they come from). Bz makes level 1: it holds the bow shock **and the
whole sheath**. Bx and By make every level, along the magnetopause. The planet is covered on every level, as `ph.Planet` asks. A regrid
leaves 6 cells between the tags and the border, `regrid_margin` never less than 5: the rule above, kept while the fronts move. The
shock of the start crosses the border of level 2 at 25 d_i, while it is fast; with 8 cells this border was at 29 and held it.

*Why level 2 does not take the shock alone*: the plasma leaves it behind the shock, and is replaced there by the ions of level 1, which
crossed the shock without its fine fields. 1D, Mach 5, 0.5 / 0.25: half as hot and a fifth denser, wherever the level ends (8, 12, 16
d_i behind). To refine the shock further, refine the sheath too (`SHOCK_FINEST_LEVEL = 2`): on level 2 the waves of the sheath are
weaker per cell, look for holes.

The budget cannot know the borders of these levels before the run. Look at them after it, or during it:

    python3 mercury_2d_borders.py phare_outputs/mercury_2d/bands

`showcase` is for jobs of 3 hours on 192 cores: more than one, each goes on with `--restart` from the last checkpoint, 8 / Omega_ci
apart. The levels are cut in small patches there, `--largest-patch 12`: fixed boxes are shared by numbers of cells, and
the ions are three times denser behind the shock than ahead of it.

Options for the scans: `--dipole-strength-factor`, `--mantle-resistivity-factor`, `--no-core`,
`--no-fine-level`, `--time-step-factor`, `--half-width-factor` (1 or more), `--run-length` (in
R0/V), `--side-faces open`. The name of the output directory says what was changed. The box and the
duration follow the expected standoff R0, so the cost goes as R0^3; a run above the plan's cost asks
for `--max-core-hours`. The strength factor cannot go below about 0.6: the magnetopause would leave no
room for the front of the start. `--no-core` also changes the dipole strength, to keep R0; add
`--dipole-strength-factor 0.855` to compare with and without core at the same strength.
`--restart` goes on from the last checkpoint and writes in `<run>/from_<time>`. Without it, a directory
that already holds a run is refused: its checkpoints would be mixed with the new ones.

- **Mantle resistivity: 0.5 to 1.5**, not 2: with the hyper-resistivity of an empty cell at the surface, 2 is
  over the diffusion budget of 1.
- **Dipole strength 2.8: add `--hyper-resistivity-factor 0.5`**, for the same reason: the field at the surface is 27.
- **Time step: `--time-step-factor 0.5 --max-core-hours 200`.** The limiter constant C is halved with the time
  step, the hyper-resistivity is not changed: the run says what the limiter does.
- **To quote the bow shock: `--no-fine-level`.** `showcase` is made for it too, to be checked against it. The length of the run is enough: without level 1 the nose
  stands from t = 99 of 157 on, at 38.9 d_i (38.7 to 39.3). `mercury_2d_look.py` prints both the last quarter and its end.

- **`--no-steady-shock`** accepts a run too short, too small or too coarse to measure the bow shock.

### `southward`: a field of the wind that reconnects

`southward_IMF = b` turns a part of the wind's field into the plane, `(0, -b, sqrt(1 - b^2))`, against the planet's field at its
equator. |B| and the Mach number stay. A field out of the plane is carried round the planet. This one cannot be: it reconnects, or
it piles up. A northward one can only pile up, and is refused.

**A body with a conducting core has no steady state in 2D.** The field in the plane is `curl(A_z z)` and `dA_z/dt = -Ez`. Steady means
the same Ez everywhere, but the wind holds `Ez = V b` and the core `Ez = 0`. The flux between the inflow face and the core falls by V b per
unit time, whatever reconnects: the closed flux ahead of the core, 75 for b = 0.5, lasts 30 / Omega_ci. In 3D the lines closed in the tail come back
by the flanks; in 2D the planet is an infinite cylinder, and lines held by its core cannot go round it. The budget refuses such a run if it is longer
than that. So `southward` has no core: the lines go through a body of resistivity eta, which needs `Jz = V b / eta = 0.17`
in it. **That stands for the way round the planet, it is not a model of Mercury's interior**, and it has a price: this current takes about 1 from the field
at the magnetopause, so its place depends on eta.

- **b = 0.5, not 1.** At a rate of 0.1, b = 1 asks for more field ahead of the magnetopause (8 at n = 2) than the pressure of the wind holds (7.1). b = 0.5 asks
  for 4.6. It also keeps the flanks of the shock away from field lines parallel to its normal, where ions run ahead of it.
- **The start** has this field everywhere but in the core of the start (12 d_i), so it is open, with an X point 68 d_i behind the planet. The side
  faces hold the feet of its lines, at the speed of the wind.
- **The box ends 7 R0 behind the planet**, 3.5 in the other cases: the damping layer of the outflow face can reconnect a tail by itself.
  An X point less than 10 d_i from it is the layer's.
- **In a steady state both rates are V b, whatever breaks the lines**: this checks that the state is steady. What tells something is the place of the magnetopause and of
  the X points, the field that piles up, and the closed flux.
- The current sheet at an X point is as thin as the mesh allows, 1 to 1.5 d_i: nothing is claimed on its inside.

### `--exosphere sodium`: ions born around the planet

The planet absorbs ions, and with a field out of the plane nothing brings new ones: ahead of the planet the density falls
from 0.2 to 0.007 in 157 / Omega_ci. In nature sunlight ionises the sodium of the exosphere. `mercury_exosphere.py` turns
a published number of ions per second (1e24, uncertain by a factor 4 each way at least) into the `source` of a population:
0.013 n_sw Omega_ci at the subsolar point, a height scale of 1.4 d_i, nothing on the night side.

* A planet of 15 d_i keeps the density and the mass that sodium adds. Not its gyroradius, 4 times too large compared
  with the planet: nothing to say about dawn and dusk, nor about where the ions fall.
* `--exosphere protons` creates as many protons. Mercury does not: its hydrogen gives 50 to 500 times fewer. It is a test
  of the source, steady 5 times sooner.
* Sodium takes long to fill the day side: half of its density at 310 / Omega_ci, on paper. `--exosphere-at-start 1`
  starts with 1 n_sw of it at the subsolar point, the density expected in the end. Two starts tell whether it is.
* `smoke`, 4 ranks: mass created over the integral of the rate 0.985 (sodium, 558 macro-particles) and 0.999 (protons).

### The hyper-resistivity

PHARE's 'spatial' mode: `nu (|B| / (n + 0.1) + 1) / 4^level`, nu = 0.01 dx^2 with the dx of level 0. Two bounds:

- **Noise at the edge of a refined level** (milestone M3) is held by `0.0006 (|B| / n_H) dx^2`, n_H the density under the
  Hall current, dx that of the level. Both sides are divided by 4 on each finer level, so one nu does for all. The two densities
  differ, n + 0.1 against n_H: the worst point is n = 0.05, the floor, and not the void. `nu >= 0.0018 dx^2` is
  enough at every B and n (`smallest_hyper_resistivity`), whatever the time step; the deck has 5.6 times that. M3 measured its
  bound with the same nu on both levels, so with 4 times more than it asks for on the finer one. If the finer level is
  the one that needs it, 1.4 times is left.
- **Stability**: an empty cell at the surface, where |B| = 9.6 at the start, gives a dissipation number of 0.25, 0.73 with the mantle's 0.48.
  The budget of 1 is reached at |B| = 20.

The 'constant' mode, the same nu everywhere, needs 0.0375 dx^2 for the void: at dx = 0.5 that is much for a shock.

### The mesh at the bow shock

Two halves of a periodic box collide, B along z: a planar perpendicular shock, no planet. Speed of the front in the frame of the
shocked plasma and density behind it, M_A = 5.7. The jump conditions without any loss give 2.11 and 2.70.

| code | hyper-resistivity | dx | speed | density |
|---|---|---|---|---|
| 520879e79, energy-conserving Ohm's law (#1644) and gather of B (#1646) | spatial, nu = 0.01 | 1 | 1.97 | 2.82 |
| same | spatial, nu = 0.0025 | 0.5 | 2.00 | 2.74 |
| same | spatial, nu = 0.02 | 1 | 1.89 | 2.86 |
| same | constant, 0.075 | 1 | 1.91 | 2.97 |
| 367aeb31c, before them | constant, 0.075 | 1 | 2.98, accelerating | 2.27, falling |
| same | constant, 0.075 | 0.5 | 2.04 | 2.70 |

With the older code the scheme made energy at the front (22 % of the box's in 18 / Omega_ci at dx = 1), and in the first `scan` the bow shock
ran away. Now dx = 1 and 0.5 agree to 2 %, both 5 to 7 % slow. The density is a mean over a few cells at one time: two runs with
the same front differ by 0.2 or more. So the shock can stay on level 0, and must: a border on its way holds it (above). Not tried: a curved or oblique shock against the mesh, which the flanks are.

### The outflow face

An open face copies the field beyond itself. In a model of the face alone (frozen uniform plasma, Hall term, no flow, a
conductor 40 cells away) oblique whistlers come back amplified: at 0.4 to 0.6 Omega_ci for the B and n of the wake near the face
(B = 1 to 2, n = 0.01). Never measured in PHARE. A damping layer on the last 20 d_i, with a resistivity that rises to 15, takes this growth to 0;
to 0.1 with 5. Same resistivity as the mantle, so the same dissipation number. The layer starts 37 d_i behind level 1 of `scan`,
2 behind that of `showcase`. pharein
warns about it (eta dt / dx^2 = 0.06 for a limit of 0.003 measured on an older code); with the present ion
push it was stable up to 0.24 (milestone M0). **Leave the last 20 d_i of the wake out of any measurement.**

### What the Hall limiter costs

Where n < n_H the ions get n / n_H of J x B while the field gives all of it. The plasma then has the inertia of n_H
and ions + field are not conserved: they lose (1 - n / n_H) V.(J x B). It is measured, not avoided. The run at half the time step, where C is half, says how much it matters.

**What to look at first.** In `smoke`: no NaN, the output files are all there, div B1 at round-off
(single precision files: 1e-7), B1 frozen in the core, |B| on the side faces. In `scan`:
`mercury_2d_look.py`, the drift of the two boundaries before their positions, then the lost force.

### To check at the first run

Nothing below can be checked without running PHARE. In this order, `smoke` first:

1. The modules for 2D, order 1, 4 refined particles are built, and `Simulator` takes the deck.
2. No NaN, and the first 1/Omega_ci: `smoke` dumps it every 0.05. The start leaves up to |B| = 18 in the
   mantle and a strong J x B just outside the surface; ions there may reach 10 to 20 V_A for 0.2/Omega_ci.
3. div B1 at the round-off of the files, on both levels and at the edge of level 1.
4. B1 constant in the core, its outer cells and those of level 1 included.
5. By = 0 and Bz = 1 on the side faces, all along the run; the two corners with the inflow face and
   the two with the outflow face.
6. Speed of a coarse step, share of the busiest rank, memory: against the budget's.

Then `scan`:

7. Noise at the edge of level 1 in the wake, where the plasma empties and the limiter acts.
8. The outflow face and its damping layer: does the tail drain through it?
9. The two boundaries against the expected ones; a shock that comes back from the side faces.
10. The part of J x B lost to the limiter. It should be 1 or 2 % at the subsolar magnetopause, and
    everything is limited where the magnetosphere falls below n = 0.1.
11. `--restart`, on a short run.

And `showcase`: does the magnetopause go straight through the side of level 2 at x = 6 d_i, and is the shock where it is
without refined level?

### The side faces

A prescribed-wind face imposes `E = -V x B` on its own nodes, with the B it is given. On a side face
the wind is tangent, so `Ez = -V By`, and Faraday's law moves the normal field there at the constant
rate `dBy/dt = -V dBy/dx`: unless By is uniform along the face it grows for ever. The start of the
deck therefore ends its magnetosphere before the side faces (`MagnetosphereSides`): the total field
on them is the IMF, exactly. The field lines are then kept in by mirror dipoles 2H away, which add
0.2 % to the field at the subsolar magnetopause.

The width is set by the bow shock. By the gas estimate it is 8 to 10 R0 away from the axis where the box ends (measured
since: 7), and the faces, which hold the magnetic flux while the ions go through, are no exit for it. Hence a half-width
of 12 R0 (17 R_M). The box of the plan (8 R_M) would have had the shock on its side faces from the
planet's terminator on. The wide wings are cheap: they are on level 0.

## The 3D deck

    export PYTHONPATH=<build>:<repo>/pyphare                  # modules for 3D, order 1, 6 refined particles
    python3 mercury_3d.py --case small3d --budget
    mpirun -n 8 python3 -u mercury_3d.py --case smoke3d
    python3 mercury_3d_look.py phare_outputs/mercury_3d/small3d        # reads the parts written by --restart too

`smoke3d` has run to its end; the two others have not been run. Aizawa et al. 2021 case (a), with a planet of 8 d_i: B_eq = 10 B_IMF at R_M, core 0.8 R_M, dipole
0.2 R_M north, wind V = 5. Expected standoff R0 = 11.36 d_i = 1.42 R_M, with the dipole that the core induces.

| case | field of the wind | levels | core-hours, without and with ranks that wait |
|---|---|---|---|
| `smoke3d` | north | dx 2 / 1; every ingredient once, measures nothing | 0.45 seen on 8 ranks (3.4 min) |
| `small3d` | north | dx 1 / 0.5 | 698 to 945; 184 to 249 without level 1 |
| `small3d_south` | south | same | same |

The cost of a push and of a cell are measured, on 8 ranks at most and in a uniform wind. **How long the ranks wait for the busiest one is not**: PHARE gives
them equal numbers of cells, not of ions. The model of `m8/ranks_and_patches_3d.py` says 1.76 times for 192 ranks, and it said 1.3 to 2 times too much in 2D:
the budget takes 1.35. Two jobs of 3 hours on 192 cores are enough up to 1.55; at 1.76, 1230 core-hours, a third one. In `smoke3d`, whose level 1 is very small, 8 ranks wait 1.7. Memory: 32 GB, and 0.25 per rank. If a run is too long, from the least to the most harmful:
`--run-length 23` (10 % less), `--particles-per-cell 30` (15 %, 40 in the cases), `--no-fine-level` (74 %, and 1.6 cells in the mantle instead of 3.2).

**Both cases can be steady with a core**, unlike in 2D: lines go round a sphere, and those closed in the tail come back by the flanks.

### What a planet of 8 d_i can tell

The plan calls this run a demonstration of the code. It is one:

- **Mercury is 7 times larger**: 58.7 d_i in case (a). Here the ions' gyroradius in the sheath, 3 to 5 d_i for those that the shock reflects, is
  as large as the sheath (6 d_i) and as the distance from the magnetopause to the surface (3.4). Nothing on the inside of the sheath or of
  the magnetosphere carries over to Mercury: cusps, precipitation, tail, reconnection rate. The literature asks for a
  standoff of 20 d_i or more for a magnetosphere like a planet's (Omidi et al. 2004, recalled, NOT VERIFIED); this one has 11.
- **If the standoff agrees with the four codes of Aizawa et al., it is for a poor reason.** 1.42 R_M is the pressure balance of a plane
  magnetopause, put in the start; a blunt one is 9 % farther, 1.55. Their
  band, 1.30 to 1.50 R_M, is 10.4 to 12 d_i here: 1.6 d_i wide, 3 cells of level 1. To be in it says that the pressure balance holds in 3D, that is of
  the dipole, the core and the wind's face, not that the kinetic physics is right. To be out of it says that something is wrong or that the size matters.
- **The bow shock** (2.12 R_M in the codes, 1.99 to 2.21) is where the size should be seen first.
- The mantle has 3.2 cells at dx = 0.5, and the surface is a staircase. The core on the mesh acts as a sphere half a cell smaller
  (`m8/staircase_sphere.py`): 0.005 d_i on the standoff.
- What can be measured: that a run stands, and whether its start is forgotten. Then the *difference* between a northward and a southward field, with care:
  **the two starts differ already as erosion would make them**. The wind's field is added inside the magnetosphere at t = 0, so the day-side flux is 26 % smaller with a
  southward field, and the magnetopause 1.1 to 1.3 d_i nearer if that flux stays, without any reconnection. Reconnection is E along y at the magnetopause: E is in the
  files, no script reads it yet.
- **The tail is short**: the box ends 3.9 R0 behind the planet and the damping layer begins at 2.5. With a southward field the layer may close the tail by
  itself, and set how much flux comes back.

### The start and the side faces in 3D

The field of the wind is uniform everywhere out of the core at t = 0, magnetosphere included: it makes no current. In 2D, where it is out of the plane, it stops
at the front. The dipole and its image are ended before the side faces by a weight in y and one in z (`MagnetosphereSides`). On the four side faces
the total field is the wind's to round-off, so its normal component is 0 there, uniform along x as Faraday's law asks (above).

### The refined level in 3D

The fronts are surfaces of revolution around the line through the dipole, along the wind; the borders are rectangles. Same rule: no slow front less than 5 coarse
cells from a border it is parallel to, within 50 degrees. The magnetopause and the noses obey it. **The flanks of the shock do not, and
no box can make them.** Six cells separate the two fronts. The sides must be 25 d_i or more from the axis for the
magnetopause, 27 where it is widest and if it stands 9 % farther, and 22 or less for the shock to cross them at more than 50 degrees. Two boxes, 25 and then 28 on each side, let
it cross at 46 (44 for a near shock, 49 for a far one), which `smallest_shock_crossing` accepts: by the formula the force along the front's normal is a third of what it is on a parallel border. Sides at 45, to let the shock out downstream, cost 3 times more.

*How to see it*: the crossing is worst along the middle of each side, and above 50 degrees where |y| = |z|. `mercury_3d_look.py` prints the distance of the shock to the
axis in both directions. In a northward run the two should agree but for the anisotropy of the field; the run
with `--no-fine-level`, a quarter of the cost, tells the two causes apart.

### The numbers that differ from 2D

| | 2D | 3D | why |
|---|---|---|---|
| hyper-resistivity nu / dx^2 | 0.01 | 0.0025 | dissipation number `(eta k^2 + nu k^4) dt` with `k^2 = 12 / dx^2` instead of 8, and |B| = 40 instead of 10 at the surface |
| mantle resistivity | 15 | 8 | 15 scaled with R_M |
| damping layer | 20 d_i, 15 | 16 d_i, 15 | no whistler grows with it, in the model of the face; with 8 they grow at 0.07 |

nu is 1.4 times the bound that holds the noise at the edge of a level. If the finer level is the one that needs it, only 0.35 of it: **if
noise grows at the edge of level 1**, the remedy is `--time-step-factor 0.5 --hyper-resistivity-factor 2.9`, at twice the cost.
The dissipation number reaches 1 at |B| = 43 in an empty cell; the start has 38 at the north pole of the surface, 40 with the southward field.

### Is the start forgotten?

In 2D the flux ahead of the planet had no way out, and the start chose the magnetopause. In 3D the lines can go round the planet. One run cannot show it: the
start puts the front where it is expected. **`--start-front-factor 1.25`** begins with the front at 14.2 d_i: both runs must end at the same
place, with the same day-side flux. If the flux were kept, it would differ by 18 %, and the magnetopauses by 0.8 d_i or more. `--no-fine-level` is enough for the flux, not for the position.

### To check at the first 3D run

1. The list of 2D, `smoke3d` first: no NaN, div B1, B1 = 0 in the core, the total field on the four side faces and at the eight corners.
2. In the first 1 / Omega_ci, |B| at the poles of the surface: under 43 in cells that empty.
3. Seconds per step and memory, against the budget's.

## The dipole

Southward dipole of strength M: the field points north at the equator, `B = M / r^d`, d = 2 or 3.

    2D   A_z = +M x / r^2          moment = (0, -2 pi M)
    3D   A   =  M (y, -x, 0) / r^3   moment = (0, 0, -4 pi M)

2D dipole for R_M = 15, magnetopause wanted at 1.45 R_M, M_A = 5 (`strength_for_standoff`):

| | M | B_eq at R_M | moment |
|---|---|---|---|
| no core, C = 2 | 1673 | 7.4 | (0, -10509) |
| conducting core, first order, cavity field 0.557 | 1430 | 6.4 | (0, -8985) |

In 2D, B_eq / B_IMF is thus tuned to put the magnetopause at 1.45 R_M. Mercury's own ratio (10 in
case a), kept in 3D, would put it near 1.7 R_M in 2D: the line dipole falls more slowly.

S3 gives 1480 with a core. The two differ by 1.7 % on the standoff. 0.557 is S3's number, not
rederived here.

## The image-dipole start

A plane x = x_plane stands upstream of the planet. Ahead of it the total field is the IMF and the
plasma is the wind. Behind it the field is the dipole plus its mirror image, and the plasma is at
rest. By symmetry the parts of the two potentials along the plane cancel on it, so no field line
crosses it, and the field just behind is `2 M / D^d`: this holds the ram pressure if `D` is the standoff
for C = 2.

PHARE evolves `B1 = B_total - B0`. It is the curl of

    A1 = taper(r) (A_dipole(X) + A_image(X) + A_IMF - A_dipole(x) - grad chi)

- `X(x)` replaces a sharp step by a smooth one: X = x behind the plane, X = x_plane ahead of it.
  The total field is `(Bx, X' By, X' Bz)` read at X. It has no divergence and no overshoot.
- `taper` is 0 in the core and 1 beyond the surface, so B1 = 0 in the core.
- `grad chi` makes no field, but the taper would turn it into one (`curl(taper A)` contains
  `grad(taper) x A`). It is the image's potential at the planet's centre and, in 3D, the symmetric
  part of its gradient there.

**Give the deck's level-0 mesh as `mesh_size`.** B1 is then the difference of A1 over one cell,
which PHARE samples on its faces: div B1 is round-off (below 1e-10). Without it, B1 is the exact
curl and its discrete divergence is a truncation error: 0.4 at dx = 0.5 and 0.2 at 0.25 at worst,
which Faraday's law then keeps for the whole run.

## Known answers

| function | result | checked against |
|---|---|---|
| `diffusion_decay_time` | R^2/(5.783 eta) cylinder, R^2/(pi^2 eta) sphere, shell over a conductor | eigenvalues of a finite-difference radial operator, 5 core sizes |
| `conducting_core_equatorial_amplification` | 1 + a^2/r^2, 1 + a^3/(2 r^3) | finite-difference solution |
| `isothermal_fan` | n0 exp(-(1 + x/(c_s t))), u = c_s + x/t, E = Te/(c_s t); cold ions only | the equations by differences, mass |
| `standoff_distance`, `strength_for_standoff` | R = (C M / B_ram)^(1/d), B_ram = sqrt(2 n) V | pressure balance with the dipole of `mercury_fields` |
| `BowShock2D` | shock nose 2.23 to 2.80 R0 for a gas, a quarter too far: 1.79 R0 in PHARE (`MeasuredFronts2D`), not explained; settled to 3 % at 36 R0/V (flanks 6 %) | a coarser mesh (2 %); a cylinder at gamma = 1.4, against measurements (3 %); an independent solver for the circle (2.17) |
| `standoff_with_core` | standoff with the induced dipole | fixed point |
| `MeasuredFronts2D` | shape of the standing bow shock and of the magnetopause, d_i | not an answer to check: the mean of one run, dx = 1 |
| `perpendicular_shock_compression` | 2.62 for M_A = 5, beta_i = beta_e = 0.65, ions gamma = 2 | integrated viscous profile, no energy equation in it |
| `hall_limiter_constant` | 4 dt/dx^2, any dimension | eigenvalues of the Hall term on a periodic Yee mesh |
| `largest_resistivity` | dx^2/(4 d dt) | same, for the resistive terms |

For a shell of 0.2 R_M over the core, the decay time is `R^2 / (67.4 eta)` in 2D: 0.222 for
R_M = 15, eta = 15. The quarter-wave estimate gives 0.243.

The stability numbers hold for a uniform plasma with frozen ions. PHARE agrees, ions included
(milestones M0 and M3): stable up to `eta dt/dx^2 = 0.24`, crash at 0.27, for a boundary of 0.25 in 2D;
whistlers stable at 1.95, unstable at 2.05, for a boundary of 2.

## Where the boundaries are

On the line from the wind to the planet's centre, on profiles averaged over a stated time window:

- bow shock: first point where the density has made half of the expected jump;
- magnetopause: largest |J| = |curl B1|, at least `margin` away from the shock and the surface.

Each comes with its drift between the two halves of the window. Quote one with the other.

## Open points

1. **Side faces.** Without `sides`, the start's field on a side face is the dipole's plus its image's,
   which a prescribed-wind face cannot hold (see "The side faces").
2. **The mantle starts with a strong B1** (largest |B1| 10 to 12 in 2D, 7 to 8 in 3D, for R_M = 15): the image field
   kept out of the core is squeezed between the core and the surface. It relaxes in a mantle
   diffusion time (0.2 at eta = 15). Starting from the exact field around a conducting cylinder
   would avoid it, but it does not vanish on the plane.
3. The 2D bracket C = 1.80 to 2.15 and the cavity field 0.557 come from S3 and C1.
4. The literature numbers carry S3's tags; the papers were not opened again.
5. The dipole's sign and factor are checked against a copy
   of the C++ formula, not against the C++ itself: that is T2.3.

## What a deck calls

    wind   = NormalisedWind.of(AIZAWA_2021_CASE_A)          # .V .Ti .Te .ion_vth .beta_i .beta_e
    scaled = ScaledPlanet(radius)                           # .core_radius .dipole_north_offset

    planet = Planet(centre, radius, core_radius, dipole_north_offset=0.0)
    M      = strength_for_standoff(standoff, V, ndim, coefficient, n=1.0)
             dipole_strength(equatorial_surface_field, planet_radius, ndim)
    dipole = planet_dipole(planet, strength, uniform_radius)
    ph.DipoleExternalField(**dipole.external_field_arguments())

    start = ImageDipoleStart(planet, dipole, Wind(V, IMF, density=1.0), x_plane,
                             transition_width, density_at_rest, mesh_size=None, sides=None)
    bx, by, bz = start.magnetic_functions()                 # B1, for the model
    vx, vy, vz = start.velocity_functions()
    density    = start.density_function()
    B_face     = start.inflow_face_functions("xlower")      # B_wind - B0, for the face's "B"

    hall_limiter_constant(dt, dx)
    whistler_number(B, n, dt, dx)
    diffusion_number(resistivity, hyper_resistivity, dt, mesh_size)
    spatial_hyper_resistivity_factor(B, n)
    smallest_hyper_resistivity(dx, density_floor)
    largest_resistivity(dt, mesh_size, hyper_resistivity=0.0)

After the run:

    subsolar_boundaries(times, x, n, J_magnitude, window=, x_centre=, planet_radius=,
                        expected_compression=, margin=, n_wind=1.0)
    perpendicular_shock_compression(M_A, beta_i, beta_e, gamma_i=2.0)
    limiter_active(n, B_magnitude, limiter_constant, n_floor)
    lost_JxB_fraction(n, J, B, limiter_constant, n_floor, region=None)
    box_content(density, mesh_size)   outward_flux(flux, mesh_size)
    budget_residual(times, contents, outward_fluxes, absorbed=None)

The ions of the planet's interior are not removed by `density_function`: `ph.Planet` does it at
loading.
