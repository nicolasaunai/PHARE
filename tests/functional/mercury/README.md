# Mercury in hybrid PIC: Python side

Everything the Mercury runs need that is not C++: the 2D deck, units, fields of the initial state and
of the faces, known answers for the tests, measurements. `smoke` runs to its end; `scan` has not yet.

| file | content |
|---|---|
| `mercury_2d.py` | the 2D deck and its command line |
| `mercury_parameters.py` | the parameters of the runs (`smoke`, `scan`, `showcase`), box, refined levels, start; each number with its reason |
| `mercury_budget.py` | what to read before launching: stability, geometry, cost; refuses a run that breaks a budget |
| `mercury_2d_look.py` | first look at a run: boundaries, limiter, absorbed flux, maps, movie frames |
| `mercury_units.py` | SI to PHARE units for a solar wind, Mercury's constants with their sources, the scaled planet, Aizawa et al. 2021 case (a) |
| `mercury_fields.py` | the dipole with the convention of `ph.DipoleExternalField`, the image-dipole start, the face functions |
| `derive_start_field.py` | sympy derivation of these fields, written apart; run it to prove the identities |
| `derive_bow_shock_2d.py` | 2D gas flow past a magnetopause: position and settling time of the bow shock (4 min) |
| `mercury_references.py` | analytic answers of the test ladder, stability numbers |
| `mercury_analysis.py` | boundary finders, Hall limiter map and lost force, budgets, on plain arrays |
| `test_mercury_python.py` | the checks: `python3 test_mercury_python.py`, 2 s, one core, no compiled PHARE |
| `test_mercury_2d.py` | the checks of the deck, pharein's included: same, 20 s, with `<repo>/pyphare` in the `PYTHONPATH` |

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
| `smoke` | every ingredient once; measures nothing | dx 2 / 1 | 0.2 to 0.5 |
| `scan` | standoff, shock; variants below | dx 1 / 0.5 | 145 to 180 |
| `showcase` | movie | dx 1 / 0.5 / 0.25 | 350 to 430 |

The cost is measured on 16 ranks: the pushes, and 26 us per cell and step of its level for all the rest.
PHARE does not balance the load between ranks when the levels are given as boxes. `max_core_hours` stops
a mistake, it is not a reservation.

Options for the scans: `--dipole-strength-factor`, `--mantle-resistivity-factor`, `--no-core`,
`--no-fine-level`, `--time-step-factor`, `--half-width-factor` (1 or more), `--run-length` (in
R0/V), `--side-faces open`. The name of the output directory says what was changed. The box and the
duration follow the expected standoff R0, so the cost goes as R0^3; a run above the plan's cost asks
for `--max-core-hours`. The strength factor cannot go below about 0.6: the magnetopause would leave no
room for the front of the start. `--no-core` also changes the dipole strength, to keep R0; add
`--dipole-strength-factor 0.855` to compare with and without core at the same strength.
`--restart` goes on from the last checkpoint and writes in `<run>/from_<time>`. Without it, a directory
that already holds a run is refused: its checkpoints would be mixed with the new ones.

- **Mantle resistivity: 0.5 to 1.9**, not 2. The hyper-resistivity is twice the smallest one that holds
  the noise at the edge of level 1; with it, 2 is just over the diffusion budget of 1. On `showcase`
  1.9 is refused too (level 2).
- **Time step: `--time-step-factor 0.5 --hyper-resistivity-factor 1 --max-core-hours 400`**, which keeps
  the hyper-resistivity of `scan`. The limiter constant C is halved with the time step.
- **To quote the bow shock: `--run-length 48`.** At 36 R0/V its nose is 1 to 3 % short of its place, and
  a mean over the last quarter a little more (up to 5 %, 3 d_i). `mercury_2d_look.py` prints both
  the last quarter and its end. The magnetopause does not need it.

- **`--no-steady-shock`** accepts a run too short, too small or too coarse to measure the bow shock.

### The mesh at the bow shock

Two halves of a periodic box collide, B along z, hyper-resistivity 0.075: a planar perpendicular shock, no planet.
Speed of the front in the frame of the shocked plasma, against the jump conditions:

| dx | M_A | speed | expected | error |
|---|---|---|---|---|
| 1 | 5.7 | 2.98, accelerating | 2.11 | +41 % |
| 1 | 4.45 | 2.31 | 1.75 | +32 % |
| 1 | 3.5 | 1.82 | 1.52 | +20 % |
| 1 | 2.9 | 1.49 | 1.39 | +7 % |
| 0.5 | 5.7 | 2.04 | 2.11 | -3 % |

The time step, the noise, the Hall limiter and a drift along the front change nothing. At dx = 1 the scheme creates energy
(22 % of the box's in 18 / Omega_ci) and the front leaves its shocked plasma behind. At dx = 0.5 it still creates 6 %, and the
hyper-resistivity takes more: with a quarter of it the front is 9 % too fast. **0.5 is good enough, not converged:** over the first
10 / Omega_ci the front goes at 2.11 at dx = 0.5 and 1.75 at 0.25, where the scheme creates next to nothing and the
hyper-resistivity takes 10 %. The -3 % is two errors that offset each other.

Level 1 of `scan` therefore holds the nose, up to 3.15 R0 ahead and 3 R0 (4.35 R_M) on each side. **The flanks beyond
are on level 0.** For a parabola through the expected nose and the expected height at the outflow face, the shock leaves level 1 where
its normal is 24 degrees from the wind: a normal Mach number of about 4.6, where dx = 1 gives a front 30 % too fast.
It falls to 3.5 only 7 R0 from the axis. So the flanks are not measurements, and they may run away as they did in the first
`scan` (level 1 around the magnetopause only: the southern flank reached the side face at t = 65).

**What to look at first.** In `smoke`: no NaN, the output files are all there, div B1 at round-off
(single precision files: 1e-7), B1 frozen in the core, |B| on the side faces. In `scan`:
`mercury_2d_look.py`, the drift of the two boundaries before their positions, then the lost force.

### To check at the first run

Nothing below could be checked without running PHARE. In this order, `smoke` first:

1. The modules for 2D, order 1, 4 refined particles are built, and `Simulator` takes the deck: the
   dictionary pharein writes for C++ has not been made yet.
2. No NaN, and the first 1/Omega_ci: `smoke` dumps it every 0.05. The start leaves up to |B| = 18 in the
   mantle and a strong J x B just outside the surface; ions there may reach 10 to 20 V_A for 0.2/Omega_ci.
3. div B1 at the round-off of the files, on both levels and at the edge of level 1.
4. B1 constant in the core, its outer cells and those of level 1 included.
5. By = 0 and Bz = 1 on the side faces, all along the run; the two corners with the inflow face and
   the two with the outflow face.
6. Speed of a coarse step, share of the busiest rank, memory: against the budget's.

Then `scan`:

7. Noise at the edge of level 1 in the wake, where the plasma empties and the limiter acts.
8. The outflow face: does the tail drain through it?
9. The two boundaries against the expected ones; a shock that comes back from the side faces.
10. The part of J x B lost to the limiter. It should be 1 or 2 % at the subsolar magnetopause, and
    everything is limited where the magnetosphere falls below n = 0.1.
11. `--restart`, on a short run.

And `showcase`: three levels have never been run with a planet.

### The side faces

A prescribed-wind face imposes `E = -V x B` on its own nodes, with the B it is given. On a side face
the wind is tangent, so `Ez = -V By`, and Faraday's law moves the normal field there at the constant
rate `dBy/dt = -V dBy/dx`: unless By is uniform along the face it grows for ever. The start of the
deck therefore ends its magnetosphere before the side faces (`MagnetosphereSides`): the total field
on them is the IMF, exactly. The field lines are then kept in by mirror dipoles 2H away, which add
0.2 % to the field at the subsolar magnetopause.

The width is set by the bow shock. It is 8 to 10 R0 away from the axis where the box ends, and the
faces, which hold the magnetic flux while the ions go through, are no exit for it. Hence a half-width
of 12 R0 (17 R_M). The box of the plan (8 R_M) would have had the shock on its side faces from the
planet's terminator on. The wide wings are cheap: they are on level 0.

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
| `BowShock2D` | shock nose 2.23 to 2.80 R0, settled to 3 % at 36 R0/V (flanks 6 %) | a coarser mesh (2 %); a cylinder at gamma = 1.4, against measurements (3 %); an independent solver for the circle (2.17) |
| `standoff_with_core` | standoff with the induced dipole | fixed point |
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
   which a prescribed-wind face cannot hold (see "The side faces"). `sides` exists in 2D only: 3D
   needs its own answer.
2. **The mantle starts with a strong B1** (largest |B1| 10 to 12 in 2D, 7 to 8 in 3D, for R_M = 15): the image field
   kept out of the core is squeezed between the core and the surface. It relaxes in a mantle
   diffusion time (0.2 at eta = 15). Starting from the exact field around a conducting cylinder
   would avoid it, but it does not vanish on the plane.
3. The 2D bracket C = 1.80 to 2.15 and the cavity field 0.557 come from S3 and C1.
4. The literature numbers carry S3's tags; the papers were not opened again.
5. No PHARE run has used any of this yet. The dipole's sign and factor are checked against a copy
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
