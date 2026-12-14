#!/usr/bin/env python3
"""
Open boundary, driven reconnection: one Harris sheet, inflow driven through the y faces, open x faces.

        y ┤  y-upper: prescribed-hybrid-face, E_z fixed (the drive), B floating, lobe plasma drawn
          │  ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓ ↓        V_y = -V_in, B_x = +B0
   open   │  ─────────── B_x > 0 ────────────       open
   x-lower│  ←── exhaust ──  X  ── exhaust ──→      x-upper
          │  ─────────── B_x < 0 ────────────
          │  ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑ ↑        V_y = +V_in, B_x = -B0
          └────────────────────────────────── x     y-lower: same face type

THE DEMO (defaults), and why
    Units: PHARE's (B0 = 1, n0 = 1, so V_A0 = 1, d_i0 = 1, Omega_ci0 = 1).
    Lobes   n_b = 0.25: lobe V_A,b = B0 / sqrt(n_b) = 2, lobe d_i = 2. Lobe beta 0.2:
            n_b (T_i + T_e) = 0.1, so the total pressure is K = 0.1 + B0^2 / 2 = 0.6, uniform at t = 0.
    Sheet   n = n_b + 1 / cosh^2(y / L), L = 1 (2 cells at dx 0.5), T_i from K (T_e = 0.1 everywhere, isothermal).
            The open face fits its ghost plasma cell by cell, so a thin sheet no longer drains at the face.
    Seed    psi = p sigma exp(-r^2 / sigma^2), p = 0.2, sigma = 2 = 2 L: psi_0 = 0.4 B0 L, twice the GEM seed of
            PHARE's harris_2d (dB 0.1, sigma 1 on L = 0.5: 0.2 B0 L). The centre X point wins before the drive piles
            flux up: run demoB_vin02_nu reconnects at the centre from t ~ 30.
    Drive   V_in = 0.2 = 0.1 V_A,b: E_drive = -V_in B0 = -0.2 on both y faces (sign: E_z = V_y B_x),
            i.e. 0.1 B0 V_A,b, the usual fast-reconnection rate in lobe units. Ramp 20, sin^2 (T13, ramp.hpp).
    Box     96 x 64 cells, dx 0.5: L_x = 48 = 24 lobe d_i, L_y = 32: the exhaust travels 24 to each open face.
            dt 0.0025 (dump times must be multiples of it); ppc 100 as harris_2d (lobe cells hold 100 particles of
            weight n_b / 100); resistivity 0.001; hyper-resistivity 0.01 in PHARE's spatial mode (harris_3d: ~4 nu in
            the lobes and where the X point empties, nu in the sheet). harris_2d's 0.002 at dx 0.4 is 0.005 at dx 0.5,
            and with 0.005 the demo died at t = 84 when the big plasmoid reached the x-lower face (grid-scale E_z and
            J_z in the last 3 cells, n ~ 0.1-0.4): 0.01 runs to t = 120.
            No damping layer: one where the sheet crosses the face diffuses the sheet (run 2).
    Open    stiffness 0, wave_memory 0 (a = 0: the ghost is a copy of the inside, with no inward stream from the
            outside, c9773b804). A wave memory vents the driven compression: W lags w by tau dPi/dt, a ~ -0.05 in the
            sheet for tau = 15, and the sheet drains out of both faces (runs cf, cf_L1 detached at t = 68, 57).
    Time    T = 120. About 6.1e5 particles, 4.8e4 steps: 32 min on 8 ranks (measured, run demoB_vin02_nu).
    Result  (run demoB_vin02_nu) X point at the centre from t ~ 30; rate E_z(X) / E_drive 1.05-1.4, B_up 0.93-1.05,
            outflow 1.1-2.2 at both open faces; a big plasmoid (n 2.4) leaves THROUGH the x-lower face at t ~ 88, a
            small one through x-upper, and the X point keeps reconnecting to t = 120.

THE REFERENCE (--x-faces periodic --cells 480 64 --window 96)
    The same sheet, seed and drive in a box 5 times longer, periodic along x: no x face at all. The analysis reads
    its middle 96 cells only, so every "x face" number of the report is read on a virtual wall, at the place of the
    open run's faces, with real plasma on both sides. What the open face should do is what happens there.
    Valid until what the X point sends out comes round the long way: (240 - 24) / c_fast(lobe) = 216 / 2.24 ~ 96
    after it is sent (the seed's first waves from t = 0, reconnection's from t ~ 25).
    Not the same problem downstream: the driven sheet beyond the walls is real, it can tear by itself and push back
    on the exhaust; the open face assumes nothing pushes back. The particles differ too (other random draws):
    compare against the spread between two seeds of the open run, not dump by dump.

WHAT WE EXPECT (code units)
    rate      in a steady state curl E = 0 in 2D, so E_z is the same everywhere: E_z at the X point -> E_drive
              = -0.2, and so do E_z along the x faces (lobes: V_y B_x; exhaust: -V_x B_y). The reconnection
              rate normalised to the lobe, E_z / (B0 V_A,b) = 0.1. If the X line cannot reconnect that fast,
              flux piles up upstream (B_up > B0) until it can: watch B_up.
    outflow   ~ V_A,up = B_up / sqrt(n_up) ~ 2 (0.7 to 1 times it in hybrid runs), NOT imposed: it is what the
              open x face lets out. At the face, V_x(exhaust) B_y(exhaust) = 0.2 in a steady state.
    mass      influx through the two y faces = 2 n_b V_in L_x = 4.8 per unit time once ramped; the x faces must let as
              much out once steady, and d(mass)/dt + outflux - influx = 0 at every time (the faces count).
    inward particles at the open faces: in the lobes the plasma barely moves along x (u_x ~ 0, v_th,i ~ 0.55):
              half the particles there come IN through the open face; in the exhaust core u_x > v_th, almost none.

DIAGNOSTICS (report.txt and timeseries.npz)
    rate           E_z at the X point (where B_y changes sign on the mid-plane, near the centre), / E_drive
    E_z on faces   mean and spread of E_z along each face (y faces: the drive; x faces: flux leaving)
    flux budgets   d/dt of the B_y and B_x fluxes of the box from the dumps, against the face integrals of E_z
                   (dPhi_y/dt = int E_z(x-upper) - E_z(x-lower) dy; dPhi_x/dt = -int E_z(y-upper) - E_z(y-lower) dx)
    mass budget    flux through each face, and d(mass)/dt + net outflux
    outflow        V_x on the mid-plane: largest value, value at each x face; V_A,up measured 2 d_i above the X point
    stuck structure n, B_y and V_x on the mid-plane at the face node and 10 cells inside: their difference over time
                   (a plasmoid or a jump stuck at the face shows as a growing difference); 2 dx amplitude near the face
    inward flux    at the x-upper face, along y: the Maxwellian estimate of the inward particle flux from n, u_x and P_xx,
                   over the outward flux n u_x (large in the lobes, ~0 in the exhaust core)

Needs T13 (ramp_time on the prescribed face) for --ramp > 0; --ramp 0 runs without it (E_z steps at t = 0).

OUTPUT (in the run directory)
    report.txt        the tables below
    timeseries.npz    the numbers of every dump;  maps.npz: J_z, n, V_x, E_z, flux function A, level-1 boxes per dump
    timeseries.png    rate / E_drive, rate in upstream units, B_up, outflow at each x face / V_A,up, mass against
                      the drive's influx
    harris.mp4        (frames in harris_frames/) J_z with field lines, n, V_x, colour scales fixed over the run, and
                      the gross inward and outward particle fluxes along each open face with the v_th > u_out band
    harris_zoom.mp4   (frames in harris_zoom_frames/) the same on --zoom T0 T1 X0 X1 (default: the plasmoid leaving
                      through x-lower, t 75-100, x < 20)

Usage (8 patches of 24 x 32 at the defaults: one per rank on 8 ranks):
    mpirun --bind-to none -n 8 python3 harris_open.py                 # the demo, 32 min: build/runs/harris/vin0.2_r0_nb0.25_c96x64
    mpirun --bind-to none -n 8 python3 harris_open.py --refine sheet --tag _amr --compare <unrefined run dir>
    mpirun --bind-to none -n 8 python3 harris_open.py --refine tagging --tag _amr --compare <unrefined run dir>
    mpirun --bind-to none -n 12 python3 harris_open.py --cells 192 96 --largest-patch 32 48 --tag _big
    mpirun --bind-to none -n 16 python3 harris_open.py --x-faces periodic --cells 480 64 --window 96 --tag _periodic
    mpirun --bind-to none -n 12 python3 harris_open.py --cells 192 96 --largest-patch 32 48 \\
        --refine box --refine-box 160 191 36 59 --tag _big                       # level 1 on the x-upper face
    # the first case (the causal chain of openbc_discussion/ARTIFACT_OUTLINE.md): thick sheet, GEM-size seed
    mpirun --bind-to none -n 8 python3 harris_open.py --sheet 2 --perturbation 0.1 --perturbation-width 1 \\
        --cells 128 64 --largest-patch 32 --ramp 10 --ppc 50 --nu 0.005 --final-time 150 --tag _first
    python3 harris_open.py --analyse-only [same options]                # report, figure and movies from the dumps
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import (  # noqa: E402
    add_wave_memory_argument,
    level0_nodes,
    reference_options,
    reference_suffix,
    wave_memory_of,
    wave_memory_suffix,
)

WORKTREE = Path(__file__).resolve().parents[3]
B0 = 1.0
HARRIS_WAVE_MEMORY = 0.0  # see "Open" above
FREE_END_DEPTH = 8  # the free-end indicator compares the face node with the node this many cells inside
FACE_INSIDE_CELLS = 6  # the face numbers compare the face node with the node this many cells inside
PEAK_DENSITY = 1.0  # sheet density above the lobes


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--vin", type=float, default=0.2, help="driven inflow speed (code units)")
    parser.add_argument("--ramp", type=float, default=20.0, help="ramp time of the drive (T13); 0 = a step")
    parser.add_argument("--stiffness", type=float, default=0.0,
                        help="r of the open x faces; 0 (default): no anchor, the face follows the slow evolution of "
                             "the driven sheet (a fixed total_pressure is wrong once the drive raises B_up)")
    add_wave_memory_argument(parser)
    # the sheet is driven and evolves uniformly in x: any wave memory vents it (W lags w by tau dPi/dt), so a = 0
    parser.set_defaults(wave_memory=HARRIS_WAVE_MEMORY)
    parser.add_argument("--layer-nu", type=float, default=0.0,
                        help="nu_max of 10-cell damping layers at the x faces (default none: see layer_line)")
    parser.add_argument("--background", type=float, default=0.25, help="lobe density n_b")
    parser.add_argument("--lobe-beta", type=float, default=0.2)
    parser.add_argument("--sheet", type=float, default=1.0,
                        help="half thickness L of the sheet (default 1: 2 cells at dx 0.5, see resolution_line)")
    parser.add_argument("--perturbation", type=float, default=0.2)
    parser.add_argument("--perturbation-width", type=float, default=2.0,
                        help="width sigma of the X-point seed: psi = p sigma exp(-r^2 / sigma^2), so B_seed ~ p and the "
                             "seed flux is p sigma (GEM / PHARE harris_2d: p 0.1, sigma 1 on L = 0.5, i.e. psi = 0.2 B0 L)")
    parser.add_argument("--te", type=float, default=0.1)
    parser.add_argument("--cells", type=int, nargs=2, default=(96, 64))
    parser.add_argument("--largest-patch", type=int, nargs="+", default=[24, 32],
                        help="largest patch, in cells per direction: 24 32 cuts 96 x 64 into 8 equal patches, one per rank "
                             "on 8 ranks (one particle count per cell, weights carry n: the patches cost the same); "
                             "two values: along x and y")
    parser.add_argument("--refine", default="none", choices=("none", "sheet", "box", "tagging"),
                        help="level 1: sheet = a static box around the sheet, the whole length in x (it touches BOTH "
                             "open faces), |y - y_c| < --refine-half-width; box = --refine-box; tagging = PHARE's "
                             "tagging (2 levels, threshold 0.5 as harris_3d)")
    parser.add_argument("--refine-half-width", type=int, default=8,
                        help="--refine sheet: half width of the box in coarse cells (8 = 4 = 4 L at the defaults)")
    parser.add_argument("--refine-box", type=int, nargs=4, default=None, metavar=("X0", "X1", "Y0", "Y1"),
                        help="--refine box: a static level-1 box, coarse cells [X0, X1] x [Y0, Y1] (X1 = cells_x - 1: it "
                             "touches the x-upper open face)")
    parser.add_argument("--x-faces", default="open", choices=("open", "periodic"),
                        help="periodic: no x face at all. With a box much longer than the open one and --window, "
                        "the reference a virtual wall is read in (see THE REFERENCE)")
    parser.add_argument("--window", type=int, default=None, metavar="CELLS",
                        help="analyse only the middle CELLS cells along x: its two ends are virtual walls, read "
                        "as the x faces of the open run of that size")
    parser.add_argument("--compare", default=None,
                        help="run directory of the same case without refinement: the report compares the rate history "
                             "and the face table with it")
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.0025, help="dump times must be multiples of it")
    parser.add_argument("--nu", type=float, default=0.01,
                        help="hyper-resistivity: PHARE's harris_2d takes 0.002 at dx 0.4 (tests/functional/harris/"
                             "harris_2d.py:35), the same damping of the grid scale at dx 0.5 is 0.002 (0.5 / 0.4)^4 = 0.005; "
                             "the demo needs twice that (with 0.005 run demoB_vin02 died at t = 84, grid-scale E_z and J_z "
                             "in the last 3 cells when the plasmoid reached the x-lower face)")
    parser.add_argument("--hyper-mode", default="spatial", choices=("constant", "spatial"),
                        help="spatial (as harris_3d.py:35): nu (|B| / (n + 0.1) + 1) / 4^level, i.e. ~4 nu in the lobes "
                             "and where the X point empties, nu in the dense sheet")
    parser.add_argument("--eta", type=float, default=0.001, help="resistivity")
    parser.add_argument("--ppc", type=int, default=100)
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--final-time", type=float, default=120.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--no-movie", action="store_true", help="skip harris.mp4 and harris_zoom.mp4")
    parser.add_argument("--zoom", type=float, nargs=4, default=(75.0, 100.0, 0.0, 20.0), metavar=("T0", "T1", "X0", "X1"),
                        help="harris_zoom.mp4: dumps T0 <= t <= T1, x in [X0, X1], y within (X1 - X0) / 4 of the sheet "
                             "(default: the big plasmoid of the demo leaving through x-lower, t ~ 88)")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    args = parser.parse_args()
    # resolved here: the run name carries it. The x faces cross the lobes, where B is normal to them:
    # the open face's own wave speed there is the sound speed, c^2 = (3 n_b T_i + n_b T_e) / n_b
    lobe_speed = np.sqrt(3.0 * Sheet(args).lobe_ion_temperature + args.te)
    args.wave_memory = wave_memory_of(args, args.cells[0] * args.dx, lobe_speed)
    return args


class Sheet:
    """One Harris sheet in the middle of the box, in total-pressure balance with lobes of beta lobe_beta."""

    def __init__(self, args):
        self.args = args
        self.length = np.array(args.cells) * args.dx
        self.total_pressure = 0.5 * B0**2 * (1.0 + args.lobe_beta)  # K = n_b T + B0^2 / 2
        lobe_thermal = self.total_pressure - 0.5 * B0**2
        self.lobe_ion_temperature = lobe_thermal / args.background - args.te
        if self.lobe_ion_temperature <= 0:
            raise ValueError("the lobe ion temperature is not positive: lower --te or raise --lobe-beta")
        self.drive = -args.vin * B0  # E_z on both y faces
        self.lobe_alfven = B0 / np.sqrt(args.background)

    def _centred(self, x, y):
        return x - 0.5 * self.length[0], y - 0.5 * self.length[1]

    def density(self, x, y):
        _, y0 = self._centred(x, y)
        return self.args.background + PEAK_DENSITY / np.cosh(y0 / self.args.sheet) ** 2

    def bx(self, x, y):
        x0, y0 = self._centred(x, y)
        width = self.args.perturbation_width
        seed = -2 * self.args.perturbation * (y0 / width) * np.exp(-(x0**2 + y0**2) / width**2)
        return B0 * np.tanh(y0 / self.args.sheet) + seed

    def by(self, x, y):
        x0, y0 = self._centred(x, y)
        width = self.args.perturbation_width
        return 2 * self.args.perturbation * (x0 / width) * np.exp(-(x0**2 + y0**2) / width**2)

    def ion_temperature(self, x, y):
        b2 = self.bx(x, y) ** 2 + self.by(x, y) ** 2
        T = (self.total_pressure - 0.5 * b2) / self.density(x, y) - self.args.te
        assert np.all(T > 0), "ion temperature not positive"
        return T

    def vth(self, x, y):
        return np.sqrt(self.ion_temperature(x, y))


def out_dir(args):
    if args.out:
        return Path(args.out)
    sheet = f"_L{args.sheet:g}" if args.sheet != 1.0 else ""
    refined = "" if args.refine == "none" else f"_amr{args.refine}"
    name = (f"vin{args.vin:g}_r{args.stiffness:g}{wave_memory_suffix(args.wave_memory)}{reference_suffix(args)}"
            f"_nb{args.background:g}{sheet}"
            f"_c{args.cells[0]}x{args.cells[1]}{refined}{args.tag}")
    return WORKTREE / "build" / "runs" / "harris" / name


def boundaries(args, sheet):
    lobe_vth = float(np.sqrt(sheet.lobe_ion_temperature))

    def driven(side):  # side = -1 at y-lower (B_x = -B0, flow up), +1 at y-upper (B_x = +B0, flow down)
        entry = {
            "type": "prescribed-hybrid-face",
            "velocity": [0.0, -side * args.vin, 0.0],
            "B": [side * B0, 0.0, 0.0],
            "populations": {"protons": {"density": args.background, "vth": [lobe_vth] * 3}},
            "fixed_B": False,
            "fixed_E": True,
        }
        if args.ramp > 0:
            entry["ramp_time"] = args.ramp  # T13
        return entry

    def open_face():
        entry = {"type": "open", "stiffness": args.stiffness}
        if args.stiffness > 0:
            # the C++ takes B_n^2 / 2 off: lobes (B normal) hold n T, the sheet centre holds K
            entry["total_pressure"] = sheet.total_pressure
        if args.wave_memory > 0:
            entry["wave_memory"] = float(args.wave_memory)
        entry.update(reference_options(args))
        if args.layer_nu > 0:
            entry["damping_layer"] = {"thickness": 10, "nu_max": args.layer_nu}
        return entry

    # the x faces are open, so pyphare lists them as Hall-free faces (boundary.hall_free_faces); the driven
    # y faces impose E (fixed_E) and are not listed
    y_faces = {"ylower": driven(-1), "yupper": driven(+1)}
    if args.x_faces == "periodic":
        return y_faces
    return {"xlower": open_face(), "xupper": open_face(), **y_faces}


def analysed_cells(args):
    """Cells along x and y that the analysis reads: the whole box, or its middle --window cells along x."""
    return (args.window or args.cells[0], args.cells[1])


def analysed_nodes(args, hier, name):
    """level0_nodes of the analysed part of the box: [analysed cells_x + 1, cells_y + 1]. With --window its
    first and last rows are the virtual walls."""
    window = analysed_cells(args)[0]
    first = (args.cells[0] - window) // 2
    return level0_nodes(hier, name, tuple(args.cells))[first : first + window + 1, :]


def x_faces_line(args):
    if args.x_faces == "open":
        return f"open x faces, stiffness {args.stiffness:g}"
    walls = f", virtual walls around the middle {args.window} cells" if args.window else ""
    return f"periodic along x ({args.cells[0]} cells){walls}"


def timestamps_of(args):
    nbr = int(round(args.final_time / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


def static_box_of(args):
    """The static level-1 box [x0, x1, y0, y1] in coarse cells: --refine sheet or --refine box; None otherwise."""
    if args.refine == "sheet":
        nx, ny = args.cells
        half = args.refine_half_width
        return [0, nx - 1, ny // 2 - half, ny // 2 + half - 1]
    if args.refine == "box":
        if args.refine_box is None:
            raise ValueError("--refine box needs --refine-box X0 X1 Y0 Y1")
        return list(args.refine_box)
    return None


def refinement_of(args):
    """What ph.Simulation takes for the level-1 choice of --refine."""
    if args.refine == "tagging":
        return {"refinement": "tagging", "max_nbr_levels": 2, "tagging_threshold": 0.5}
    box = static_box_of(args)
    if box is None:
        return {}
    x0, x1, y0, y1 = box
    return {"refinement_boxes": {"L0": {"B0": [(x0, y0), (x1, y1)]}}}


def refinement_line(args):
    box = static_box_of(args)
    if box is not None:
        return f"level 1: static box, coarse cells x [{box[0]}, {box[1]}], y [{box[2]}, {box[3]}]"
    return "level 1: PHARE tagging, threshold 0.5" if args.refine == "tagging" else "level 0 only"


def level1_boxes(hier, args, max_boxes=32):
    """(x0, y0, x1, y1) of each level-1 patch in physical units, padded with NaN rows to max_boxes (the movie)."""
    boxes = []
    if 1 in hier.levels():
        dx_fine = 0.5 * args.dx
        boxes = [(p.box.lower[0] * dx_fine, p.box.lower[1] * dx_fine, (p.box.upper[0] + 1) * dx_fine,
                  (p.box.upper[1] + 1) * dx_fine) for p in hier.level(1).patches]
    return np.array(boxes + [(np.nan,) * 4] * (max_boxes - len(boxes)))[:max_boxes]


def fine_face_sheet_density(hier, args):
    """{face: mean level-1 face-node density in the sheet band |y - y_c| <= L}, NaN where no level-1 patch
    touches that face. Fine index along x: the x-lower face is node 0, the x-upper face node 2 cells_x."""
    out = {"xlower": np.nan, "xupper": np.nan}
    if 1 not in hier.levels():
        return out
    dx_fine = 0.5 * args.dx
    centre = 0.5 * args.cells[1] * args.dx
    for name, touches, column in (("xlower", lambda p: p.box.lower[0] == 0, 0),
                                  ("xupper", lambda p: p.box.upper[0] + 1 == 2 * args.cells[0], -1)):
        values = []
        for patch in hier.level(1).patches:
            if not touches(patch):
                continue
            pd = patch.patch_datas["value"] if "value" in patch.patch_datas else list(patch.patch_datas.values())[0]
            face = np.asarray(pd[patch.box])[column, :]  # domain nodes along y, both ends
            y = (patch.box.lower[1] + np.arange(face.size)) * dx_fine
            values.extend(face[np.abs(y - centre) <= args.sheet])
        if values:
            out[name] = float(np.mean(values))
    return out


def layer_line(args):
    """Why there is no damping layer by default (run 2, 2026-12-11): where a current sheet crosses the face, a
    hyper-resistive layer diffuses the sheet itself, nu k^4 ~ nu / L^4 per unit time, and drains it at the face."""
    if args.layer_nu <= 0:
        return ("damping layer: none. A layer must not sit where a current sheet crosses the face: its hyper-"
                "resistivity diffuses the sheet (nu k^4, k ~ 1 / L) and drains it at the face (run 2 crashed at t 24)")
    rate = args.layer_nu / args.sheet**4
    return (f"damping layer nu_max {args.layer_nu:g}: on the sheet nu / L^4 = {rate:.2g} per unit time, "
            f"{rate * args.final_time:.1f} e-folds over the run: it diffuses the sheet where it crosses the face")


def setup(args, sheet, out):
    import pyphare.pharein as ph

    sim = ph.Simulation(
        time_step=args.dt,
        final_time=args.final_time,
        cells=tuple(args.cells),
        dl=(args.dx, args.dx),
        largest_patch_size=tuple(args.largest_patch * (2 // len(args.largest_patch))),
        **refinement_of(args),
        interp_order=1,
        refined_particle_nbr=4,
        hyper_resistivity=args.nu,
        hyper_mode=args.hyper_mode,
        resistivity=args.eta,
        domain_boundaries=boundaries(args, sheet),
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
    )

    def zero(x, y):
        return 0.0 * x

    ph.MaxwellianFluidModel(
        bx=sheet.bx,
        by=sheet.by,
        bz=zero,
        protons={
            "charge": 1,
            "density": sheet.density,
            "vbulkx": zero,
            "vbulky": zero,
            "vbulkz": zero,
            "vthx": sheet.vth,
            "vthy": sheet.vth,
            "vthz": sheet.vth,
            "nbr_part_per_cell": args.ppc,
            "init": {"seed": args.seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)

    timestamps = timestamps_of(args)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    # what pharesee's GetPressure reads (momentum tensor, flux and density of the population)
    for quantity in ["momentum_tensor", "flux", "density"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps, population_name="protons")
    return sim


# --------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------


def along(values, dl):
    """Integral of node values along a line (trapezoid)."""
    return dl * (values.sum() - 0.5 * (values[0] + values[-1]))


def x_point(By_mid, centre, half_window):
    """Index on the mid-plane where B_y goes from negative to positive closest to the centre (B_y = d psi / dx
    changes sign there); the centre if none."""
    lo, hi = centre - half_window, centre + half_window
    crossings = [i for i in range(lo, hi) if By_mid[i] <= 0.0 < By_mid[i + 1]]
    return min(crossings, key=lambda i: abs(i - centre)) if crossings else centre


def inward_over_outward(n, u, P_xx):
    """For a drifting Maxwellian (density n, outward velocity u, P_xx = n T_xx): inward particle flux over the net
    outward flux n u. Inward flux = n [vt / sqrt(2 pi) exp(-u^2 / 2 vt^2) - u Phi(-u / vt)], vt^2 = P_xx / n."""
    from scipy.special import ndtr

    vt = np.sqrt(np.maximum(P_xx / np.maximum(n, 1e-12), 1e-12))
    inward = n * (vt / np.sqrt(2 * np.pi) * np.exp(-0.5 * (u / vt) ** 2) - u * ndtr(-u / vt))
    return inward / np.where(np.abs(n * u) > 1e-12, np.abs(n * u), np.nan)


def one_dump(run, t, args, sheet, maps=None):
    """The numbers of one dump; if `maps` is a dict of lists, the 2D maps of the movie are appended to it."""
    dl = args.dx
    nx, ny = analysed_cells(args)

    def nodes(hier, name):
        return analysed_nodes(args, hier, name)

    ion_density = run.GetNi(t)
    n = nodes(ion_density, "value")
    velocity = run.GetVi(t)
    Vx, Vy = nodes(velocity, "x"), nodes(velocity, "y")
    Ez = nodes(run.GetE(t, all_primal=False), "Ez")  # primal in x and y: no recentring
    B = run.GetB(t)  # recentred on the nodes: fine inside, the face values average a ghost
    Bx, By = nodes(B, "x"), nodes(B, "y")
    Bz = nodes(B, "z")

    iy = ny // 2
    ix = x_point(By[:, iy], nx // 2, nx // 4)
    up = min(ny, iy + int(round(2 * np.sqrt(1 / args.background) / dl)))  # 2 lobe d_i above the sheet
    outward = {"xlower": (np.s_[0, :], -Vx), "xupper": (np.s_[-1, :], Vx),
               "ylower": (np.s_[:, 0], -Vy), "yupper": (np.s_[:, -1], Vy)}
    numbers = {
        "x_point": ix * dl,
        "Ez_X": Ez[ix - 1 : ix + 2, iy - 1 : iy + 2].mean(),
        "B_up": Bx[ix, up],
        "VA_up": abs(Bx[ix, up]) / np.sqrt(max(n[ix, up], 1e-12)),
        "outflow_max": np.abs(Vx[:, iy]).max(),
        "outflow_xlower": -Vx[0, iy - 1 : iy + 2].mean(),
        "outflow_xupper": Vx[-1, iy - 1 : iy + 2].mean(),
        "mass": dl * dl * (n[:-1, :-1].sum()),
        "Phi_x": dl * dl * Bx[:-1, :-1].sum(),
        "Phi_y": dl * dl * By[:-1, :-1].sum(),
    }
    for name, (where, outward_velocity) in outward.items():
        numbers[f"mass_out_{name}"] = along((n * outward_velocity)[where], dl)
        numbers[f"Ez_mean_{name}"] = Ez[where].mean()
        numbers[f"Ez_spread_{name}"] = Ez[where].std()
    if maps is not None:
        from movies import flux_function

        maps["Jz"].append(np.gradient(By, dl, axis=0) - np.gradient(Bx, dl, axis=1))
        maps["n"].append(n)
        maps["Vx"].append(Vx)
        maps["Ez"].append(Ez)
        maps["A"].append(flux_function(Bx, By, dl, dl))
        maps["boxes"].append(level1_boxes(ion_density, args))
    # along each x face, per dump: the face node and the node FACE_INSIDE_CELLS inside (the band the fit reads
    # is 1-2 nodes inside: a face-made deficit shows as face < inside), outward u_x, E_z
    Pxx = nodes(run.GetPressure(t, "protons"), "Pxx")
    for name, face_index, inside_index, sign in (("xlower", 0, FACE_INSIDE_CELLS, -1.0),
                                                 ("xupper", -1, -1 - FACE_INSIDE_CELLS, 1.0)):
        # P_xx on the face node is NOT completed by the ghost layer (about half the inside value in run cf_wm0,
        # while n and the flux are complete): the face takes the temperature of the next node inside
        next_inside = 1 if face_index == 0 else -2
        Txx = Pxx[next_inside, :] / np.maximum(n[next_inside, :], 1e-12)
        numbers[f"face_Pxx_{name}"] = n[face_index, :] * Txx
        # free-end indicator: normal stress Pi = n T_xx + n T_e + B_t^2 / 2 and outward u_x, at the face node and
        # FREE_END_DEPTH cells inside (B recentred: the face value averages the mirror ghost, i.e. the inside)
        deep = FREE_END_DEPTH if face_index == 0 else -1 - FREE_END_DEPTH
        for where, index, pressure in (("face", face_index, numbers[f"face_Pxx_{name}"]), ("deep", deep, Pxx[deep, :])):
            numbers[f"{where}_Pi_{name}"] = pressure + args.te * n[index, :] + 0.5 * (By[index, :] ** 2 + Bz[index, :] ** 2)
            numbers[f"{where}_uout_{name}"] = sign * Vx[index, :]
        # the exhaust at the face: |B_x| < B0 / 2, read one node inside (the recentred face node averages a ghost)
        numbers[f"face_exhaust_{name}"] = np.abs(Bx[next_inside, :]) < 0.5 * B0
        numbers[f"face_n_{name}"] = n[face_index, :].copy()
        numbers[f"face_n_inside_{name}"] = n[inside_index, :].copy()
        numbers[f"face_uout_{name}"] = sign * Vx[face_index, :]
        numbers[f"face_Ez_{name}"] = Ez[face_index, :].copy()
    numbers["Ez_int_xlower"], numbers["Ez_int_xupper"] = along(Ez[0, :], dl), along(Ez[-1, :], dl)
    numbers["Ez_int_ylower"], numbers["Ez_int_yupper"] = along(Ez[:, 0], dl), along(Ez[:, -1], dl)
    # B_y flux across the mid-plane on each side of the X point, signed (B_y > 0 beyond X, < 0 before it):
    # the reconnected flux still in the box, plus any field line bent at the faces (a gap with Phi_rec)
    # refined runs: level-1 against level-0 face-node density in the sheet, per x face
    in_sheet = np.abs(np.arange(ny + 1) * dl - 0.5 * ny * dl) <= args.sheet
    for name, value in fine_face_sheet_density(ion_density, args).items():
        numbers[f"fine_sheet_n_{name}"] = value
        numbers[f"coarse_sheet_n_{name}"] = n[0 if name == "xlower" else -1, in_sheet].mean()
    numbers["Phi_mid"] = 0.5 * (along(By[ix:, iy], dl) - along(By[: ix + 1, iy], dl))
    inside = 10
    for name, field in (("n", n), ("By", By), ("Vx", Vx)):
        numbers[f"stuck_{name}_xupper"] = field[-1, iy - 1 : iy + 2].mean() - field[-1 - inside, iy - 1 : iy + 2].mean()
        numbers[f"stuck_{name}_xlower"] = field[0, iy - 1 : iy + 2].mean() - field[inside, iy - 1 : iy + 2].mean()
    return numbers


def face_profiles(run, t, args):
    """Profiles along the x-upper face at time t: n, u_x, E_z, and inward / outward particle flux."""
    density = analysed_nodes(args, run.GetNi(t), "value")
    n = density[-1, :]
    ux = analysed_nodes(args, run.GetVi(t), "x")[-1, :]
    Ez = analysed_nodes(args, run.GetE(t, all_primal=False), "Ez")[-1, :]
    pressure = run.GetPressure(t, "protons")
    # "protons_Pxx" (pharesee/run/utils.py:494); the face node's is not completed by the ghost layer: take the
    # temperature of the next node inside
    Pxx_inside = analysed_nodes(args, pressure, "Pxx")[-2, :]
    Pxx = n * Pxx_inside / np.maximum(density[-2, :], 1e-12)
    return n, ux, Ez, inward_over_outward(n, ux, Pxx)


def particle_split(n, u_out, Pxx):
    """Gross particle fluxes through a face node for a drifting Maxwellian (n, outward u, P_xx = n T_xx):
    (inward, outward), outward - inward = n u_out. Particles enter through the open face wherever the
    thermal speed is not small against u_out."""
    from scipy.special import ndtr

    vt = np.sqrt(np.maximum(Pxx / np.maximum(n, 1e-12), 1e-12))
    inward = n * (vt / np.sqrt(2 * np.pi) * np.exp(-0.5 * (u_out / vt) ** 2) - u_out * ndtr(-u_out / vt))
    return inward, inward + n * u_out, vt


def reconnection_lines(series, args, sheet):
    """Per dump: the reconnected flux (time integral of the rate, and what is still in the box), the rate in
    upstream units E_z(X) / (B_up V_A,up), the exhaust outflow at each x face over V_A,up, and the particles
    injected through each open face: total inward flux, inward / outward in the exhaust and in the lobes, and
    the share of the face where v_th > u_out (there the open side must inject)."""
    t = series["t"]
    rate = np.abs(series["Ez_X"])
    reconnected = running_integral(rate, t)
    up_rate = rate / np.maximum(series["B_up"] * series["VA_up"], 1e-12)
    lines = ["", "Reconnection and injection per dump: Phi_rec = int |E_z(X)| dt (the reconnected flux); Phi_mid = "
             "signed B_y flux across the mid-plane from the X point (reconnected flux in the box + field lines bent at "
             "the faces); rate_up = |E_z(X)| / (B_up V_A,up); u_ex = max outward u_x in the exhaust at the face "
             "(|B_x| < B0/2) / V_A,up; injected = int inward particle flux dy; in/out = sum inward / sum outward gross "
             "flux over the exhaust | the lobes (1: as many in as out); vth>u = share of the face where v_th > u_out",
             "     t | Phi_rec Phi_mid rate_up |  x-lo: u_ex  injected  in/out ex|lobes  vth>u |"
             "  x-up: u_ex  injected  in/out ex|lobes  vth>u"]
    for k in range(t.size):
        columns = []
        for name in ("xlower", "xupper"):
            n, u_out, Pxx = (series[f"face_{key}_{name}"][k] for key in ("n", "uout", "Pxx"))
            exhaust = series[f"face_exhaust_{name}"][k].astype(bool)
            inward, outward, vt = particle_split(n, u_out, Pxx)
            u_ex = (u_out[exhaust].max() if exhaust.any() else np.nan) / max(series["VA_up"][k], 1e-12)

            def in_over_out(band):
                total_out = outward[band].sum()
                return inward[band].sum() / total_out if band.any() and total_out > 0 else np.nan

            columns.append(f"{u_ex:5.2f}  {along(inward, args.dx):8.3f}  {in_over_out(exhaust):6.2f}|"
                           f"{in_over_out(~exhaust):5.2f}  {np.mean(vt > u_out):5.2f}")
        lines.append(f"{t[k]:6.1f} | {reconnected[k]:7.2f} {series['Phi_mid'][k]:7.2f} {up_rate[k]:7.3f} |        "
                     + " |        ".join(columns))
    return lines


def face_lines(series, args, sheet):
    """Per dump, along each x face: in the sheet (|y - y_c| <= L) the face-node density over the density
    FACE_INSIDE_CELLS inside and the outward u_x; in the lobes (|y - y_c| >= 4 L) the outward u_x; the lowest
    face-node density. Inflow through the sheet (u_out < 0) with face < inside is the run-mb failure."""
    y = np.arange(args.cells[1] + 1) * args.dx
    centre = 0.5 * args.cells[1] * args.dx
    in_sheet = np.abs(y - centre) <= args.sheet
    in_lobes = np.abs(y - centre) >= 4 * args.sheet
    lines = ["", f"x faces per dump: sheet = |y - {centre:g}| <= {args.sheet:g}, lobes = |y - {centre:g}| >= "
             f"{4 * args.sheet:g}; n face / n {FACE_INSIDE_CELLS} cells inside (sheet), outward u_x (sheet, lobes), "
             "min n on the face",
             "     t |  x-lo: n_f/n_in  u_out sheet  u_out lobes  min n |  x-up: n_f/n_in  u_out sheet  u_out lobes  min n"]
    for k, t in enumerate(series["t"]):
        columns = []
        for name in ("xlower", "xupper"):
            face_n, inside_n = series[f"face_n_{name}"][k], series[f"face_n_inside_{name}"][k]
            uout = series[f"face_uout_{name}"][k]
            ratio = face_n[in_sheet].mean() / max(inside_n[in_sheet].mean(), 1e-12)
            columns.append(f"{ratio:9.3f}  {uout[in_sheet].mean():+11.3f}  {uout[in_lobes].mean():+11.3f}  "
                           f"{face_n.min():5.3f}")
        lines.append(f"{t:6.1f} |        " + " |        ".join(columns))
    return lines


def resolution_line(args):
    """Cells per sheet half-thickness, next to PHARE's own Harris test. The open face no longer smooths its fitted
    state along the face (it took (dy / L)^2 / 2 off the sheet peak at every exchange: 12.5 % at L = 2 cells, run 3)."""
    return (f"sheet half-thickness L = {args.sheet:g} = {args.sheet / args.dx:g} cells (PHARE's harris_2d: L 0.5 at "
            "dx 0.4, 1.25 cells)")


def free_end_lines(series, args):
    """Per dump, per x face, over the sheet / exhaust (|B_x| < B0/2 at the face, or |y - y_c| <= L): outward u_x
    FREE_END_DEPTH cells in, its change at the face (du = u_face - u_in) and (Pi_face - Pi_in) / Pi_in.
    Transparent: du ~ 0, dPi ~ 0. Free end (the face holds the pressure, the velocity doubles): du -> +u_in and
    dPi < 0 once the exhaust arrives (u_in of order V_A,up). Wall: du -> -u_in, dPi > 0."""
    y = np.arange(args.cells[1] + 1) * args.dx
    in_sheet = np.abs(y - 0.5 * args.cells[1] * args.dx) <= args.sheet
    lines = ["", f"Free-end indicator over the sheet / exhaust: u_in = outward u_x {FREE_END_DEPTH} cells in, du = u_face - "
             "u_in, dPi/Pi = (Pi face - Pi in) / Pi in; transparent du ~ 0 and dPi ~ 0, free end du -> +u_in and dPi < 0, "
             "wall du -> -u_in and dPi > 0",
             "     t |  x-lo:  u_in     du   dPi/Pi |  x-up:  u_in     du   dPi/Pi"]
    for k, t in enumerate(series["t"]):
        columns = []
        for name in ("xlower", "xupper"):
            band = series[f"face_exhaust_{name}"][k].astype(bool) | in_sheet
            u_face, u_deep = series[f"face_uout_{name}"][k][band].mean(), series[f"deep_uout_{name}"][k][band].mean()
            pi_face, pi_deep = series[f"face_Pi_{name}"][k][band].mean(), series[f"deep_Pi_{name}"][k][band].mean()
            columns.append(f"{u_deep:+6.3f} {u_face - u_deep:+6.3f}  {(pi_face - pi_deep) / pi_deep:+6.3f}")
        lines.append(f"{t:6.1f} |        " + " |        ".join(columns))
    return lines


def refined_face_lines(series, args):
    """Per dump, per x face: level-1 and level-0 face-node density in the sheet (|y - y_c| <= L), and their ratio.
    A refined patch on the face must not change what the face holds: ratio ~ 1."""
    lines = ["", "Refined level at the x faces: face-node density in the sheet, level 1 | level 0 | ratio "
             "(nan: no level-1 patch on that face)",
             "     t |  x-lo: fine  coarse  ratio |  x-up: fine  coarse  ratio"]
    for k, t in enumerate(series["t"]):
        columns = []
        for name in ("xlower", "xupper"):
            fine, coarse = series[f"fine_sheet_n_{name}"][k], series[f"coarse_sheet_n_{name}"][k]
            columns.append(f"{fine:5.3f}  {coarse:6.3f}  {fine / coarse if coarse > 0 else np.nan:5.3f}")
        lines.append(f"{t:6.1f} |        " + " |        ".join(columns))
    return lines


def comparison_lines(series, args, sheet):
    """The same case without refinement (--compare): rate history, B_up, reconnected flux, and the face table
    (sheet face/inside density ratio, outward u_x in the sheet) side by side, at the dumps both runs have."""
    other = dict(np.load(Path(args.compare) / "timeseries.npz"))
    common = np.intersect1d(np.round(series["t"], 6), np.round(other["t"], 6))
    pick = lambda data: np.searchsorted(np.round(data["t"], 6), common)
    mine, theirs = pick(series), pick(other)
    y = np.arange(args.cells[1] + 1) * args.dx
    in_sheet = np.abs(y - 0.5 * args.cells[1] * args.dx) <= args.sheet

    def rate(data, k):
        return data["Ez_X"][k] / sheet.drive

    def face_ratio(data, k, name):
        return data[f"face_n_{name}"][k][in_sheet].mean() / max(data[f"face_n_inside_{name}"][k][in_sheet].mean(), 1e-12)

    def reconnected(data):
        return running_integral(np.abs(data["Ez_X"]), data["t"])

    phi_mine, phi_theirs = reconnected(series), reconnected(other)
    lines = ["", f"Against the unrefined run {Path(args.compare).name} (refined | unrefined): rate E_z(X)/E_drive, B_up, "
             "Phi_rec, sheet face/inside density per x face, outward u_x in the sheet per x face",
             "     t |     rate     |     B_up    |   Phi_rec   |  x-lo n_f/n_in |  x-up n_f/n_in |  x-lo u_out  |  x-up u_out"]
    for a, b in list(zip(mine, theirs))[:: max(1, len(common) // 30)]:
        cells = [f"{rate(series, a):+5.2f} {rate(other, b):+5.2f}",
                 f"{series['B_up'][a]:5.2f} {other['B_up'][b]:5.2f}",
                 f"{phi_mine[a]:5.2f} {phi_theirs[b]:5.2f}"]
        cells += [f"{face_ratio(series, a, name):6.3f} {face_ratio(other, b, name):6.3f}" for name in ("xlower", "xupper")]
        cells += [f"{series[f'face_uout_{name}'][a][in_sheet].mean():+5.2f} {other[f'face_uout_{name}'][b][in_sheet].mean():+5.2f}"
                  for name in ("xlower", "xupper")]
        lines.append(f"{series['t'][a]:6.1f} | " + " | ".join(cells))
    difference = np.abs(rate(series, mine) - rate(other, theirs))
    lines.append(f"largest |rate difference| {difference.max():.2f} at t = {common[difference.argmax()]:g}; "
                 f"reconnected flux at the end {phi_mine[mine[-1]]:.2f} | {phi_theirs[theirs[-1]]:.2f}")
    return lines


def analyse(args, sheet, out):
    path = out / "timeseries.npz"
    has_face_numbers = path.exists() and "deep_Pi_xupper" in np.load(path).files and "free_end_v2" in np.load(path).files
    if args.analyse_only and path.exists() and has_face_numbers:
        series = dict(np.load(path))
        run = None
    else:
        from pyphare.pharesee.run import Run

        run, times = Run(str(out)), timestamps_of(args)
        maps = {name: [] for name in ("Jz", "n", "Vx", "Ez", "A", "boxes")}
        dumps = [one_dump(run, t, args, sheet, maps) for t in times]
        series = {key: np.array([dump[key] for dump in dumps]) for key in dumps[0]}
        series["t"] = times
        series["free_end_v2"] = np.array(True)
        np.savez(path, **series)
        np.savez(out / "maps.npz", t=times, **{name: np.array(value, dtype=np.float32) for name, value in maps.items()})

    t = series["t"]
    faces = ("xlower", "xupper", "ylower", "yupper")
    net_out = sum(series[f"mass_out_{name}"] for name in faces)
    mass_budget = np.gradient(series["mass"], t) + net_out
    # Faraday: dPhi_y/dt = int E_z(x-upper) - E_z(x-lower) dy ; dPhi_x/dt = -(int E_z(y-upper) - E_z(y-lower) dx)
    flux_y_budget = np.gradient(series["Phi_y"], t) - (series["Ez_int_xupper"] - series["Ez_int_xlower"])
    flux_x_budget = np.gradient(series["Phi_x"], t) + (series["Ez_int_yupper"] - series["Ez_int_ylower"])

    lines = [
        f"[{out.name}]  V_in {args.vin:g} = {args.vin / sheet.lobe_alfven:.2f} V_A,b; E_drive {sheet.drive:+g} "
        f"= {sheet.drive / sheet.lobe_alfven:+.2f} B0 V_A,b; {x_faces_line(args)}; ramp {args.ramp:g}",
        f"influx expected once ramped: {2 * args.background * args.vin * analysed_cells(args)[0] * args.dx:.2f} per unit time",
        resolution_line(args) + f"; wave_memory {args.wave_memory:g}",
        layer_line(args),
        refinement_line(args),
        "",
        "     t | E_z(X)/E_drv  x_X  B_up  V_A,up | E_z mean on faces: x-lo  x-up  y-lo  y-up | V_x out: x-lo  x-up  max"
        " | mass  budget | flux budgets: Phi_y  Phi_x | stuck x-up: n  B_y  V_x",
    ]
    for k in range(0, t.size, max(1, t.size // 25)):
        lines.append(
            f"{t[k]:6.1f} | {series['Ez_X'][k] / sheet.drive:+6.2f}  {series['x_point'][k]:5.1f}  {series['B_up'][k]:+.2f}  "
            f"{series['VA_up'][k]:.2f} |           "
            + "  ".join(f"{series[f'Ez_mean_{name}'][k]:+.3f}" for name in faces)
            + f" |          {series['outflow_xlower'][k]:+.2f}  {series['outflow_xupper'][k]:+.2f}  {series['outflow_max'][k]:.2f}"
            f" | {series['mass'][k]:7.1f}  {mass_budget[k]:+.2f} |             {flux_y_budget[k]:+.3f}  {flux_x_budget[k]:+.3f}"
            f" |             {series['stuck_n_xupper'][k]:+.3f}  {series['stuck_By_xupper'][k]:+.3f}  {series['stuck_Vx_xupper'][k]:+.3f}"
        )
    lines += face_lines(series, args, sheet)
    lines += reconnection_lines(series, args, sheet)
    if args.refine != "none":
        lines += refined_face_lines(series, args)
    lines += free_end_lines(series, args)
    if args.compare:
        lines += comparison_lines(series, args, sheet)
    if run is not None:
        n, ux, Ez, ratio = face_profiles(run, t[-1], args)
        lines += ["", f"x-upper face at t = {t[-1]:g}, along y (every 4th node): n, u_x, E_z, inward/outward particle flux"]
        for j in range(0, n.size, 4):
            lines.append(f"   y {j * args.dx:5.1f}   n {n[j]:.3f}   u_x {ux[j]:+.3f}   E_z {Ez[j]:+.3f}   in/out {ratio[j]:.2f}")
    text = "\n".join(lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    timeseries_figure(args, sheet, out, series)
    if not args.no_movie and (out / "maps.npz").exists():
        movie(args, out, series)


FIELD_LINES = 24  # field lines across the box at t = 0; their flux spacing is kept for the whole movie
MOVIE_FPS = 8
ZOOM_FPS = 4  # one dump per unit time: the zoom has ~25 frames
JZ_LABEL = "J_z, field lines (equal flux between two, one through the X point)"
FACE_TITLES = {"xlower": "x-lower face (outside on the left)", "xupper": "x-upper face (outside on the right)"}


def running_integral(values, t):
    """int_0^t values dt (trapezoid), at every dump."""
    return np.concatenate([[0.0], np.cumsum(0.5 * (values[1:] + values[:-1]) * np.diff(t))])


def ramp_factor(t, duration):
    """The drive's rise, as ramp.hpp:28-37: sin^2(pi t / 2 duration) up to duration, then 1."""
    if duration <= 0:
        return np.ones_like(t)
    return np.sin(0.5 * np.pi * np.clip(t / duration, 0.0, 1.0)) ** 2


def run_scales(maps):
    """One colour scale per map for the whole run (a growing structure shows as growing): +-99.9th percentile
    of |J_z| and |V_x|, 0 to the 99.9th percentile of n."""
    def symmetric(values):
        limit = float(np.nanpercentile(np.abs(values), 99.9))
        return -limit, limit

    return {JZ_LABEL: symmetric(maps["Jz"]), "n": (0.0, float(np.nanpercentile(maps["n"], 99.9))),
            "V_x": symmetric(maps["Vx"])}


def face_fluxes(series):
    """{x face: (inward, outward, hot)} per dump and face node: the gross particle fluxes of particle_split and
    hot = v_th > u_out, where the open side must inject."""
    fluxes = {}
    for name in ("xlower", "xupper"):
        u_out = series[f"face_uout_{name}"]
        inward, outward, vt = particle_split(series[f"face_n_{name}"], u_out, series[f"face_Pxx_{name}"])
        fluxes[name] = (inward, outward, vt > u_out)
    return fluxes


def field_line_levels(A, A_at_x_point, spacing):
    """Contour levels of the flux function A every `spacing`, one of them through the X point."""
    first = A_at_x_point - spacing * np.ceil((A_at_x_point - A.min()) / spacing)
    return np.arange(first, A.max() + 0.5 * spacing, spacing)


def face_flux_plot(fluxes, y, faces, k, top, y_range):
    """Side panel: along each open face in `faces` (y vertical, as in the maps), the gross outward and inward
    particle fluxes at dump k, shaded where v_th > u_out."""
    def plot(ax):
        fig = ax.figure
        grid = ax.get_subplotspec().subgridspec(1, len(faces), wspace=0.08)
        ax.remove()
        for column, name in enumerate(faces):
            inward, outward, hot = (values[k] for values in fluxes[name])
            sub = fig.add_subplot(grid[column])
            sub.fill_betweenx(y, 0, top, where=hot, color="tab:blue", alpha=0.12, step="mid",
                              label="v_th > u_out (the open side injects)")
            sub.plot(outward, y, color="tab:red", lw=1.2, label="outward")
            sub.plot(inward, y, color="tab:blue", lw=1.2, label="inward")
            sub.set_xlim((top, 0.0) if name == "xlower" else (0.0, top))
            sub.set_ylim(*y_range)
            sub.set_title(FACE_TITLES[name], fontsize=9)
            sub.set_xlabel("particles per unit time and length", fontsize=8)
            if column > 0:
                sub.set_yticklabels([])
        fig.axes[-len(faces)].legend(fontsize=7, loc="lower left" if faces[0] == "xlower" else "lower right")
    return plot


def render_movie(args, out, series, maps, dumps, x_nodes, y_nodes, name, fps):
    """name.mp4 (frames in name_frames/) of `dumps` on the node window x_nodes x y_nodes: J_z with field lines,
    n, V_x on the colour scales of the whole run, and the particle fluxes through the open faces in the window."""
    from movies import assemble, map_frame, render_frames

    nx, ny = analysed_cells(args)
    x, y = x_nodes * args.dx, y_nodes * args.dx
    extent = (x[0], x[-1], y[0], y[-1])
    open_faces = [face for face, node in (("xlower", 0), ("xupper", nx)) if node in x_nodes]
    drawn_faces = {face: "open" for face in open_faces}
    drawn_faces |= {face: "driven" for face, node in (("ylower", 0), ("yupper", ny)) if node in y_nodes}
    scales = run_scales(maps)
    fluxes = face_fluxes(series)
    top = 1.05 * max(float(np.nanpercentile(values, 99.9)) for face in fluxes.values() for values in face[:2])
    spacing = float(np.ptp(maps["A"][0])) / FIELD_LINES
    window = np.ix_(x_nodes, y_nodes)
    y_all = np.arange(ny + 1) * args.dx

    def draw(fig, frame):
        k = dumps[frame]
        A = maps["A"][k]
        A_at_x_point = A[int(round(series["x_point"][k] / args.dx)), ny // 2]
        boxes = [tuple(b) for b in maps["boxes"][k] if np.all(np.isfinite(b))] if "boxes" in maps else []
        map_frame(fig, {JZ_LABEL: maps["Jz"][k][window], "n": maps["n"][k][window], "V_x": maps["Vx"][k][window]},
                  extent, drawn_faces, f"{out.name}   t = {maps['t'][k]:.1f}   (orange: open faces, blue: driven faces)",
                  boxes=boxes, contours=A[window], contour_levels=field_line_levels(A[window], A_at_x_point, spacing),
                  scales=scales,
                  side_plot=face_flux_plot(fluxes, y_all, open_faces, k, top, extent[2:]) if open_faces else None)

    frames = render_frames(out / f"{name}_frames", len(dumps), draw, figsize=(14, 9.5))
    assemble(frames, out / f"{name}.mp4", fps=fps)


def movie(args, out, series):
    """harris.mp4 on the whole box and every dump; harris_zoom.mp4 on the --zoom window."""
    if "face_Pxx_xupper" not in series:
        raise ValueError("timeseries.npz has no face numbers: run --analyse-only once more without the cache")
    maps = dict(np.load(out / "maps.npz"))
    t = maps["t"]
    nx, ny = analysed_cells(args)
    every_x, every_y = np.arange(nx + 1), np.arange(ny + 1)
    render_movie(args, out, series, maps, np.arange(t.size), every_x, every_y, "harris", MOVIE_FPS)
    t0, t1, x0, x1 = args.zoom
    dumps = np.flatnonzero((t >= t0) & (t <= t1))
    x_nodes = every_x[(every_x * args.dx >= x0) & (every_x * args.dx <= x1)]
    y_nodes = every_y[np.abs(every_y * args.dx - 0.5 * ny * args.dx) <= 0.25 * (x1 - x0)]
    if dumps.size and x_nodes.size > 1:
        render_movie(args, out, series, maps, dumps, x_nodes, y_nodes, "harris_zoom", ZOOM_FPS)


def timeseries_figure(args, sheet, out, series):
    """timeseries.png: the rate against the drive and in upstream units, B_up, the outflow at each x face over
    V_A,up, and the box mass against what the drive brings in."""
    from movies import _pyplot

    plt = _pyplot()
    t = series["t"]
    drive = ramp_factor(t, args.ramp)
    up_rate = np.abs(series["Ez_X"]) / np.maximum(series["B_up"] * series["VA_up"], 1e-12)
    expected_influx = 2 * args.background * args.vin * analysed_cells(args)[0] * args.dx * drive
    measured_influx = -(series["mass_out_ylower"] + series["mass_out_yupper"])
    outflux = series["mass_out_xlower"] + series["mass_out_xupper"]

    fig, axes = plt.subplots(5, 1, figsize=(9, 13), sharex=True, constrained_layout=True)
    axes[0].plot(t, series["Ez_X"] / sheet.drive, color="tab:red", label="E_z(X point) / E_drive")
    for name, style in (("xlower", "-"), ("xupper", "--")):
        axes[0].plot(t, series[f"Ez_mean_{name}"] / sheet.drive, color="tab:orange", ls=style, lw=0.9,
                     label=f"mean E_z on the x-{name[1:]} face / E_drive")
    axes[0].plot(t, drive, color="0.5", ls=":", label="the drive (ramp)")
    axes[0].set_ylabel("/ E_drive")
    axes[0].set_title(f"{out.name}: reconnection rate against the drive (1: the X point keeps up)", fontsize=10)
    axes[1].plot(t, up_rate, color="tab:green", label="E_z(X) / (B_up V_A,up)")
    axes[1].axhline(0.1, color="k", ls=":", lw=0.8)
    axes[1].set_ylabel("rate, upstream units")
    axes[1].set_ylim(0, max(0.4, float(np.nanpercentile(up_rate, 99))))
    axes[2].plot(t, series["B_up"], color="tab:blue", label="B_x, 2 lobe d_i above the X point")
    axes[2].axhline(B0, color="k", ls=":", lw=0.8)
    axes[2].set_ylabel("B_up / B0")
    for name, style in (("xlower", "-"), ("xupper", "--")):
        axes[3].plot(t, series[f"outflow_{name}"] / np.maximum(series["VA_up"], 1e-12), color="tab:purple", ls=style,
                     label=f"outward V_x on the mid-plane at the x-{name[1:]} face / V_A,up")
    axes[3].axhline(1.0, color="k", ls=":", lw=0.8)
    axes[3].set_ylabel("outflow / V_A,up")
    axes[4].plot(t, series["mass"] - series["mass"][0], color="k", lw=1.6, label="box mass - mass at t = 0")
    axes[4].plot(t, running_integral(expected_influx, t), color="tab:blue", ls="--",
                 label=f"what the drive brings in: 2 n_b V_in L_x = {expected_influx[-1]:.2f} per unit time, ramped")
    axes[4].plot(t, running_integral(measured_influx, t), color="tab:blue", lw=0.9, label="in through the y faces (measured)")
    axes[4].plot(t, running_integral(outflux, t), color="tab:orange", lw=0.9, label="out through the open x faces")
    axes[4].plot(t, running_integral(measured_influx - outflux, t), color="tab:red", ls=":",
                 label="in - out (on the black line if the faces account for every particle)")
    axes[4].set_ylabel("mass")
    axes[4].set_xlabel("t")
    for ax in axes:
        ax.legend(fontsize=8, loc="upper left")
    fig.savefig(out / "timeseries.png", dpi=110)
    plt.close(fig)
    print(f"[harris] {out / 'timeseries.png'}")


def main():
    args = parse()
    sheet = Sheet(args)
    out = out_dir(args)
    if args.analyse_only:
        analyse(args, sheet, out)
        return

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, sheet, out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, sheet, out)


if __name__ == "__main__":
    main()
