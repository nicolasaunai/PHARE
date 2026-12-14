#!/usr/bin/env python3
"""
Open boundary with a refined level touching the face: checks F1 and F2 of IMPL_SPEC_AMR_v1.

The warm uniform wind of wind.py (n 1, V 0.5, B_z 1, vth 0.3, T_e 0.1: V = 0.43 c_f) in a 2D box of 80 x 20
cells (dx 0.5, periodic in y), in at x-lower, out at x-upper, and a STATIC level-1 box of 16 x 16 coarse cells
touching x-upper (pyphare accepts it since A10). Nothing should happen, on either level.

    --bx, --by     B along x (through the face) and y; B_z stays 1 unless one of them is given (then 0 unless
                   --bz). With B_x != 0 the open face holds the incoming Alfven wave on its nodes, on every level,
                   from level-0 references per coarse face cell: the checks below marked (B_n) look at that.

    --face open    the open face (its reference read inside the box: --reference-inside, open_common.py)
    --face s1      the known wind drawn at the face (prescribed-hybrid-face, fixed_B = fixed_E = False)
    --refine none  the same run without level 1: the reference of F1

F1 (needs --ref <the --refine none run of the same face>):
    level 0 of the refined run against the unrefined run, every node (late means, in sigma)
    level 1 against the unrefined run interpolated to the fine nodes, up to the fine face node
    fine and coarse face flux n V_x against the coarse influx: a measured bias, gated against the unrefined run's
    2 dx at the fine face (last 6 fine values) and the fine face node along y (the coarse-fine corners, A6)
(B_n) with B_x != 0, on every run, also without --ref:
    transverse drift     B_t and V_t about the wind, mean over y and over the last 10 coarse cells (level 0) or
                         20 fine cells (level 1): late mean and worst over the run
    along the fine face  B_t (last fine cell) and V_t (face node) along y: the 2-fine-cell staircase the coarse
                         references could print, against the same number on inner columns, and the values at the
                         two coarse-fine corners against the middle of the face
    coarse-fine B_t      level 1 (mean over 2 fine cells) against level 0 under the box, per coarse cell
F2 (needs --same <the same run on another number of ranks>): level 0 and level 1 identical, or the last time
    they agree to 1e-9.
Movie: maps of n and V_x on level 0 with the level-1 patches drawn and the faces coloured, plus the profiles of
level 0, level 1 and the unrefined run along x.

Usage (from the worktree, PYTHONPATH set as for wind.py):
    mpirun --bind-to none -n 2 python3 tests/functional/hybrid_open/amr_wind.py --face open --refine none
    mpirun --bind-to none -n 2 python3 tests/functional/hybrid_open/amr_wind.py --face open --ref build/runs/amr_wind/open_r0.5_wm137_none
    mpirun --bind-to none -n 1 python3 tests/functional/hybrid_open/amr_wind.py --face open --tag _1rank \\
        --same build/runs/amr_wind/open_r0.5_wm137_static
    B = B_x (run names start with bx1_):
    mpirun --bind-to none -n 2 python3 tests/functional/hybrid_open/amr_wind.py --bx 1 --refine none
    mpirun --bind-to none -n 2 python3 tests/functional/hybrid_open/amr_wind.py --bx 1 \\
        --ref build/runs/amr_wind/bx1_open_r0.5_wm263_none
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from open_common import (  # noqa: E402
    _patch_data,
    add_wave_memory_argument,
    collect_profiles,
    effective_samples,
    face_wave_speed,
    level0_map,
    level0_nodes,
    odd_even,
    odd_even_in_sigma,
    reference_options,
    reference_suffix,
    stiffness_of,
    wave_memory_of,
    wave_memory_suffix,
    yee_profile,
)

WORKTREE = HERE.parents[2]
DENSITY = 1.0
RATIO = 2
FINE_FIELDS = ("n", "Vx", "Vy", "Vz", "By", "Bz", "Ey", "Ex")
TRANSVERSE = ("By", "Bz", "Vy", "Vz")  # B_t and V_t of an x face
FACE_OHM = ("Ey", "Ez")  # what Ohm puts on the face node
FACE_FLUX = ("Fy", "Fz")  # the tangential ion charge flux rule 4 writes (dumped when B_x != 0)
FACE_COLUMN_OFFSETS = (0, 4, 6, 8, 10, 12)  # fine cells inside the fine face: 0 is the face, the others its noise
DRIFT_BAND = {0: 10, 1: 20}  # values before the face, per level: 10 coarse cells, the same length on level 1
DRIFT_LIMIT = 0.02  # worst |band mean| of B_t - B_t,wind and V_t: the 1D winds reached 5-8 % without the Alfven
#                     rule and <= 1.1 % with it (a1); provisional


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--face", default="open", choices=("open", "s1"))
    parser.add_argument("--stiffness", type=float, default=None,
                        help="r of the open face (default: 0, or 0.5 with --reference-inside 0)")
    add_wave_memory_argument(parser)
    parser.add_argument("--refine", default="static", choices=("static", "none"))
    parser.add_argument("--box-cells", type=int, default=16, help="coarse cells of the level-1 box along x and y")
    parser.add_argument("--velocity", type=float, default=0.5)
    parser.add_argument("--bx", type=float, default=0.0)
    parser.add_argument("--by", type=float, default=0.0)
    parser.add_argument("--bz", type=float, default=None, help="default 1, or 0 when --bx or --by is given")
    parser.add_argument("--vth", type=float, default=0.3)
    parser.add_argument("--te", type=float, default=0.1)
    parser.add_argument("--cells", type=int, nargs=2, default=(80, 20))
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.01)
    parser.add_argument("--ppc", type=int, default=100)
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--final-time", type=float, default=120.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--late-span", type=float, default=40.0)
    parser.add_argument("--ref", default=None, help="run directory of the --refine none run (F1)")
    parser.add_argument("--same", default=None, help="run directory of the same run on other ranks (F2)")
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--no-movie", action="store_true")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    args = parser.parse_args()
    if args.bz is None:
        args.bz = 1.0 if args.bx == 0.0 and args.by == 0.0 else 0.0
    # resolved here: the run name carries it (L / c_f of the level-0 box along x, as wind.py)
    args.stiffness = stiffness_of(args)
    args.wave_memory = wave_memory_of(args, args.cells[0] * args.dx,
                                      face_wave_speed(DENSITY, args.vth, args.te, field_of(args)))
    return args


def field_of(args):
    return np.array([args.bx, args.by, args.bz])


class Wind:
    def __init__(self, args):
        self.V = np.array([args.velocity, 0.0, 0.0])
        self.B = field_of(args)
        self.E = -np.cross(self.V, self.B)
        # the whole B^2 / 2, as wind.py: the face takes B_n^2 / 2 off itself (normal stress P_tot,ref - B_n^2 / 2)
        self.total_pressure = DENSITY * (args.vth**2 + args.te) + 0.5 * float(self.B @ self.B)

    def crosses_the_face(self):
        """B_n != 0: the open face holds the incoming Alfven wave (rule 4)."""
        return self.B[0] != 0.0

    def transverse(self, name):
        """The wind's value of B_y, B_z, V_y or V_z."""
        vector = self.B if name.startswith("B") else self.V
        return float(vector["xyz".index(name[1])])


def out_dir(args):
    if args.out:
        return Path(args.out)
    face = (f"open_r{args.stiffness:g}{wave_memory_suffix(args.wave_memory)}{reference_suffix(args)}"
            if args.face == "open" else "s1")
    only_bz = args.bx == 0.0 and args.by == 0.0 and args.bz == 1.0  # the names of the first runs
    fields = "" if only_bz else "_".join(f"{c}{getattr(args, c):g}" for c in ("bx", "by", "bz") if getattr(args, c)) + "_"
    return WORKTREE / "build" / "runs" / "amr_wind" / f"{fields}{face}_{args.refine}{args.tag}"


def timestamps_of(args):
    nbr = int(round(args.final_time / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


def level1_box(args):
    """Coarse cells of the static box: the last box_cells along x (touching x-upper), centred along y."""
    nx, ny = args.cells
    half = args.box_cells // 2
    return [(nx - args.box_cells, ny // 2 - half), (nx - 1, ny // 2 + half - 1)]


def setup(args, wind, out):
    import pyphare.pharein as ph

    known = {"velocity": [float(v) for v in wind.V], "B": [float(b) for b in wind.B],
             "populations": {"protons": {"density": DENSITY, "vth": [args.vth] * 3}}}
    upper = ({"type": "prescribed-hybrid-face", **known, "fixed_B": False, "fixed_E": False} if args.face == "s1"
             else {"type": "open", "stiffness": args.stiffness,
                   **({"total_pressure": wind.total_pressure} if args.stiffness > 0 else {}),
                   **({"wave_memory": float(args.wave_memory)} if args.wave_memory > 0 else {}),
                   **reference_options(args)})
    refinement = {}
    if args.refine == "static":
        refinement = {"refinement_boxes": {"L0": {"B0": level1_box(args)}}}
    sim = ph.Simulation(
        smallest_patch_size=10,
        largest_patch_size=(40, args.cells[1]),
        time_step=args.dt,
        final_time=args.final_time,
        cells=tuple(args.cells),
        dl=(args.dx, args.dx),
        interp_order=1,
        refined_particle_nbr=4,
        hyper_resistivity=args.nu,
        domain_boundaries={"xlower": {"type": "super-magnetofast-hybrid-inflow", **known}, "xupper": upper},
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
        **refinement,
    )

    def const(value):
        return lambda x, y: value + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(args.bx), by=const(args.by), bz=const(args.bz),
        protons={"charge": 1, "density": const(DENSITY), "vbulkx": const(args.velocity), "vbulky": const(0.0),
                 "vbulkz": const(0.0), "vthx": const(args.vth), "vthy": const(args.vth), "vthz": const(args.vth),
                 "nbr_part_per_cell": args.ppc, "init": {"seed": args.seed}},
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)
    timestamps = timestamps_of(args)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    fluid = ["charge_density", "bulkVelocity"] + (["charge_flux"] if wind.crosses_the_face() else [])
    for quantity in fluid:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


# --------------------------------------------------------------------------------------------
# reading
# --------------------------------------------------------------------------------------------


def fine_profiles(run, times, cells, box):
    """Level-1 profiles along x (mean over the fine nodes along y), per dump, and the fine face node along y.
    Returns {name: [time, node]}, {name + '_index': fine indices along x}, 'face_n_y': [time, fine node along y]."""
    out = {name: [] for name in FINE_FIELDS}
    with_flux = (Path(run.path) / "ions_charge_flux.h5").exists()
    column_fields = TRANSVERSE + FACE_OHM + (FACE_FLUX if with_flux else ())
    columns = {column_key(offset, name): [] for offset in FACE_COLUMN_OFFSETS for name in column_fields}
    under_box = {"coarse_" + name: [] for name in ("By", "Bz")}
    fine_index = {}
    face_along_y = []
    for t in times:
        sources = {"n": (run.GetNi(t), "value")}
        velocity = run.GetVi(t)
        sources.update({"Vx": (velocity, "x"), "Vy": (velocity, "y"), "Vz": (velocity, "z")})
        B, E = run.GetB(t, all_primal=False), run.GetE(t, all_primal=False)
        sources.update({"By": (B, "By"), "Bz": (B, "Bz"), "Ey": (E, "Ey"), "Ex": (E, "Ex")})
        along_face = {**sources, "Ez": (E, "Ez")}
        if with_flux:
            flux = run.GetChargeFlux(t)
            along_face.update({"Fy": (flux, "y"), "Fz": (flux, "z")})
        for offset in FACE_COLUMN_OFFSETS:
            for name in column_fields:
                columns[column_key(offset, name)].append(fine_column_along_y(*along_face[name], offset))
        for name in ("By", "Bz"):
            under_box["coarse_" + name].append(level0_under_box(B, name, cells, box))
        for name, (hier, key) in sources.items():
            if 1 not in hier.levels(t):
                raise RuntimeError(f"no level 1 at t = {t}")
            index, values = yee_profile(hier, key, level=1)
            fine_index[name + "_index"] = index  # node (primal) or cell (dual) index along x, fine level
            out[name].append(values)
        face_along_y.append(fine_face_node_along_y(run.GetNi(t)))
    result = {name: np.array(series) for name, series in {**out, **columns, **under_box}.items()}
    result.update(fine_index)
    result["face_n_y"] = np.array(face_along_y)
    return result


def fine_face_node_along_y(hier):
    """n on the level-1 face node (largest fine x index), along y, over the level-1 patches that touch it:
    every fine node from the lower coarse-fine corner to the upper one."""
    level = hier.level(1)
    face_x = max(patch.box.upper[0] for patch in level.patches) + 1
    column = {}
    for patch in level.patches:
        if patch.box.upper[0] + 1 != face_x:
            continue
        pd = patch.patch_datas["value"] if "value" in patch.patch_datas else list(patch.patch_datas.values())[0]
        values = np.asarray(pd[patch.box])  # domain nodes, +1 per direction
        # every node, both ends included: a node shared by two patches holds one value, and the
        # last node of the last patch is the upper coarse-fine corner
        for j in range(values.shape[1]):
            column[patch.box.lower[1] + j] = values[-1, j]
    return np.array([column[j] for j in sorted(column)])


def column_key(offset, name):
    return f"column{offset}_{name}"


def fine_column_along_y(hier, name, cells_inside):
    """Field `name` of level 1 along y, `cells_inside` fine cells inside the fine face: on the face node for a
    field primal in x (V), on the last fine cell for a dual one (B_y, B_z), shifted by `cells_inside`.
    Every value along y once, corner to corner (a node shared by two patches holds one value)."""
    level = hier.level(1)
    face_x = max(patch.box.upper[0] for patch in level.patches) + 1
    column = {}
    for patch in level.patches:
        if patch.box.upper[0] + 1 != face_x:
            continue
        pd = _patch_data(patch, name)
        data, ghosts = np.asarray(pd.dataset[:]), np.asarray(pd.ghosts_nbr)
        primal = [centering == "primal" for centering in pd.centerings]
        last_x = ghosts[0] + patch.box.shape[0] - (0 if primal[0] else 1)
        if cells_inside > last_x - ghosts[0]:
            raise ValueError(f"the face patch is narrower than {cells_inside} fine cells")
        size_y = patch.box.shape[1] + (1 if primal[1] else 0)
        for j in range(size_y):
            column[patch.box.lower[1] + j] = data[last_x - cells_inside, ghosts[1] + j]
    return np.array([column[j] for j in sorted(column)])


def level0_under_box(hier, name, cells, box):
    """Level-0 `name` (B_y or B_z, read with all_primal=False) per x index, mean over the y rows of the level-1
    box: what level 1 is coarsened into."""
    values = level0_map(hier, name, cells)
    (_, y0), (_, y1) = box
    primal_y = values.shape[1] == cells[1] + 1
    return values[:, y0 : y1 + (2 if primal_y else 1)].mean(axis=1)


def level1_boxes(hier, dx_fine):
    """(x0, y0, x1, y1) of each level-1 patch, in physical units."""
    if 1 not in hier.levels():
        return []
    return [(p.box.lower[0] * dx_fine, p.box.lower[1] * dx_fine, (p.box.upper[0] + 1) * dx_fine,
             (p.box.upper[1] + 1) * dx_fine) for p in hier.level(1).patches]


def fine_face_node_count(args):
    """Fine nodes along y on the face of the static box, corner to corner."""
    return RATIO * args.box_cells + 1


def stale_face_column(path, args):
    """True for a profiles_l1.npz written before the face column kept its upper corner node, or before the
    transverse fields and the face columns were read."""
    if not path.exists():
        return False
    saved = np.load(path)
    expected = list(FINE_FIELDS) + [column_key(offset, name) for offset in FACE_COLUMN_OFFSETS
                                    for name in TRANSVERSE + FACE_OHM]
    return saved["face_n_y"].shape[1] != fine_face_node_count(args) or any(key not in saved for key in expected)


def read_everything(args, out):
    """profiles_l0.npz (as wind.py), profiles_l1.npz (refined runs), maps.npz (movie)."""
    paths = {name: out / f"{name}.npz" for name in ("profiles_l0", "profiles_l1", "maps")}
    if args.analyse_only and paths["profiles_l0"].exists() and not stale_face_column(paths["profiles_l1"], args):
        return {name: dict(np.load(path)) if path.exists() else None for name, path in paths.items()}
    from pyphare.pharesee.run import Run

    run, times = Run(str(out)), timestamps_of(args)
    level0 = collect_profiles(run, times, args.cells[0])
    level0.update(t=times, dx=args.dx, cells=args.cells[0])
    np.savez(paths["profiles_l0"], **level0)
    level1 = None
    if args.refine == "static":
        level1 = fine_profiles(run, times, tuple(args.cells), level1_box(args))
        level1.update(t=times, dx=args.dx / RATIO)
        np.savez(paths["profiles_l1"], **level1)
    maps = {"n": [], "Vx": [], "boxes": []}
    for t in times:
        maps["n"].append(level0_nodes(run.GetNi(t), "value", tuple(args.cells)))
        maps["Vx"].append(level0_nodes(run.GetVi(t), "x", tuple(args.cells)))
        boxes = level1_boxes(run.GetNi(t), args.dx / RATIO) if args.refine == "static" else []
        maps["boxes"].append(np.array(boxes + [(np.nan,) * 4] * (8 - len(boxes)))[:8])
    maps = {key: np.array(value) for key, value in maps.items()}
    maps["t"] = times
    np.savez(paths["maps"], **maps)
    return {"profiles_l0": level0, "profiles_l1": level1, "maps": maps}


# --------------------------------------------------------------------------------------------
# checks
# --------------------------------------------------------------------------------------------


def late_mean_sigma(series):
    series = np.asarray(series)
    return series.mean(axis=0), series.std(axis=0) / np.sqrt(effective_samples(series))


class Checks:
    def __init__(self):
        self.lines, self.failed = [], []

    def say(self, text=""):
        self.lines.append(text)

    def gate(self, name, ok, text):
        self.say(f"  [{'ok  ' if ok else 'FAIL'}] {name}: {text}")
        if not ok:
            self.failed.append(name)


def z_score(difference, sigma):
    """difference / sigma; 0 where both are 0 (a value both runs impose, e.g. E_y on the inflow face node), inf
    where only sigma is 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(sigma > 0, difference / sigma, np.where(difference == 0, 0.0, np.inf))


def check_level0(checks, mine, theirs, late):
    checks.say("F1 level 0 against the unrefined run, late means in sigma  [worst inside | last 5 nodes ... face]")
    for name in ("n", "Vx", "Bz", "Ey"):
        a, sa = late_mean_sigma(mine[name][late])
        b, sb = late_mean_sigma(theirs[name][late])
        z = z_score(a - b, np.sqrt(sa**2 + sb**2))
        checks.gate(f"L0 {name}", bool(np.max(np.abs(z[:-5])) <= 4.5 and np.max(np.abs(z[-5:])) <= 3.0),
                    f"{np.max(np.abs(z[:-5])):.1f} | " + " ".join(f"{v:+.1f}" for v in z[-5:]))


def check_level1(checks, fine, coarse, late, dx):
    checks.say("F1 level 1 against the unrefined run interpolated to the fine nodes  [worst | last 5 fine ... face]")
    dx_fine = dx / RATIO
    for name in ("n", "Vx", "Bz", "Ey"):
        dual = name in ("Bz", "Ex")
        x_fine = (fine[name + "_index"] + (0.5 if dual else 0.0)) * dx_fine
        x_coarse = (np.arange(coarse[name].shape[1]) + (0.5 if dual else 0.0)) * dx
        a, sa = late_mean_sigma(fine[name][late])
        b, sb = late_mean_sigma(coarse[name][late])
        b, sb = np.interp(x_fine, x_coarse, b), np.interp(x_fine, x_coarse, sb)
        z = z_score(a - b, np.sqrt(sa**2 + sb**2))
        checks.gate(f"L1 {name}", bool(np.max(np.abs(z[:-5])) <= 4.5 and np.max(np.abs(z[-5:])) <= 3.0),
                    f"{np.max(np.abs(z[:-5])):.1f} | " + " ".join(f"{v:+.1f}" for v in z[-5:]))


def check_fluxes(checks, fine, level0, late, unrefined):
    """Particle flux n V_x of the refined run, fine face out and coarse face out against the coarse influx: measured
    biases (number, sigma, % of the influx). The box is still filling in the late window (dM/dt > 0) in the unrefined
    run as well: open_r0.5_wm137_none{lf,mb} lose 0.7 % between the faces, where their refined twins lose 1.0 and
    0.9 %. So the gate is the refined run's bias minus the unrefined run's: what the refinement adds."""
    coarse_in = (level0["n"] * level0["Vx"])[late][:, 0]
    biases = {"fine face out - coarse in": (fine["n"] * fine["Vx"])[late][:, -1] - coarse_in,
              "coarse face out - coarse in": (level0["n"] * level0["Vx"])[late][:, -1] - coarse_in}
    unrefined_bias = unrefined_sigma = None
    if unrefined is not None:
        unrefined_flux = (unrefined["n"] * unrefined["Vx"])[late_window(unrefined, late, level0)]
        unrefined_bias, unrefined_sigma = late_mean_sigma(unrefined_flux[:, -1] - unrefined_flux[:, 0])
    for label, series in biases.items():
        mean, sigma = late_mean_sigma(series)
        measured = (f"{mean:+.4f} = {mean / sigma if sigma > 0 else np.nan:+.1f} sigma "
                    f"({100 * mean / coarse_in.mean():+.2f} %)")
        if unrefined is None:
            checks.say(f"  [bias] {label}: {measured}   (measured; no unrefined run to gate it against)")
            continue
        # independent noise assumed: the refined run shares the seed but not the particle history
        excess, excess_sigma = mean - unrefined_bias, np.hypot(sigma, unrefined_sigma)
        checks.gate(f"{label}, minus the unrefined run's", bool(abs(excess) <= 3 * excess_sigma),
                    f"{measured}; unrefined {unrefined_bias:+.4f} ({100 * unrefined_bias / coarse_in.mean():+.2f} %); "
                    f"difference {excess:+.4f} = {excess / excess_sigma:+.1f} sigma")


def late_window(other, late, mine):
    """The dumps of `other` in the late window of `mine` (the runs may not end at the same time)."""
    start = mine["t"][late][0]
    return other["t"] >= start - 1e-9


def check_fine_face(checks, fine, late):
    for name in ("n", "Vx", "Bz"):
        amplitude, in_sigma = odd_even_in_sigma(fine[name][late].mean(axis=0))
        checks.gate(f"L1 {name} 2dx", bool(not np.isfinite(in_sigma) or in_sigma <= 3.0),
                    f"{amplitude:.2e}, {in_sigma:.1f} x interior")
    # the corner node and the next one at each end of the fine face, against the middle of the face
    along_y, sigma = late_mean_sigma(fine["face_n_y"][late])
    middle = along_y[4:-4].mean()
    near_corners = [0, 1, -2, -1]
    ends = along_y[near_corners]
    z = (ends - middle) / np.maximum(sigma[near_corners], 1e-12)
    checks.gate("L1 face node at the coarse-fine corners", bool(np.all(np.abs(z) <= 3.0)),
                "n at the lower corner, next node | next node, upper corner: "
                + " ".join(f"{value:.4f}" for value in ends[:2]) + " | " + " ".join(f"{value:.4f}" for value in ends[2:])
                + f" vs middle {middle:.4f} (" + ", ".join(f"{value:+.1f}" for value in z) + " sigma)")


def check_same(checks, mine, other_dir, names=("n", "Vx", "Bz", "Ey", "Ex")):
    checks.say("F2 the same run on other ranks")
    for level in ("profiles_l0", "profiles_l1"):
        path = Path(other_dir) / f"{level}.npz"
        if mine[level] is None or not path.exists():
            continue
        theirs = dict(np.load(path))
        nbr = min(mine[level]["t"].size, theirs["t"].size)
        worst_per_dump = [max(np.max(np.abs(mine[level][n][k] - theirs[n][k])) / max(np.max(np.abs(theirs[n][k])), 1e-30)
                              for n in names) for k in range(nbr)]
        identical = max(worst_per_dump) == 0.0
        last_agreeing = max([k for k, w in enumerate(worst_per_dump) if w <= 1e-9], default=-1)
        checks.gate(f"{level} identical", identical,
                    "bit for bit" if identical else f"agree to 1e-9 until t = {mine[level]['t'][last_agreeing] if last_agreeing >= 0 else 'never'}, "
                    f"worst {max(worst_per_dump):.1e}")


def check_transverse_drift(checks, wind, level0, level1, late):
    """(B_n) B_t and V_t about the wind, mean over y and over the last DRIFT_BAND values before the face of each
    level, in % (B in units of |B|, V in units of |B| / sqrt(n)): late mean, worst over the run."""
    checks.say(f"(B_n) transverse drift, last {DRIFT_BAND[0]} coarse / {DRIFT_BAND[1]} fine cells, mean over y, "
               f"in %: late mean (worst over the run)")
    scale = float(np.linalg.norm(wind.B))
    for level, profiles in ((0, level0), (1, level1)):
        if profiles is None:
            continue
        band = DRIFT_BAND[level]
        departures = {name: (profiles[name][:, -band:].mean(axis=1) - wind.transverse(name)) / scale
                      for name in TRANSVERSE}
        worst = max(np.max(np.abs(series)) for series in departures.values())
        checks.gate(f"L{level} transverse drift", bool(worst <= DRIFT_LIMIT),
                    "  ".join(f"{name} {100 * series[late].mean():+.2f} ({100 * np.max(np.abs(series)):.2f})"
                              for name, series in departures.items()) + f"   limit {100 * DRIFT_LIMIT:g}")


def staircase_in_sigma(fine, name, late):
    """The 2-fine-cell pattern along y of the late mean of `name` on the face column, and in units of the rms of
    the same number on the inner columns (FACE_COLUMN_OFFSETS > 0)."""
    def pattern(offset):
        return odd_even(fine[column_key(offset, name)][late].mean(axis=0))

    inner = np.sqrt(np.mean([pattern(offset) ** 2 for offset in FACE_COLUMN_OFFSETS[1:]]))
    return pattern(0), pattern(0) / inner if inner > 0 else np.nan


def check_along_fine_face(checks, fine, late):
    """(B_n) the fine face along y: the 2-fine-cell staircase the per-coarse-cell references could print, and the
    two coarse-fine corners against the middle of the face."""
    checks.say("(B_n) along the fine face (B_t on the last fine cell; V_t, E_t and the charge flux F_t on the "
               "face node)")
    for name in TRANSVERSE + FACE_OHM + FACE_FLUX:
        if column_key(0, name) not in fine:
            continue
        amplitude, in_sigma = staircase_in_sigma(fine, name, late)
        checks.gate(f"L1 {name} 2-fine-cell staircase along y", bool(not np.isfinite(in_sigma) or in_sigma <= 3.0),
                    f"{amplitude:.2e}, {in_sigma:.1f} x the inner columns")
    for name in TRANSVERSE:
        along_y, sigma = late_mean_sigma(fine[column_key(0, name)][late])
        middle = along_y[4:-4].mean()
        near_corners = [0, 1, -2, -1]
        z = (along_y[near_corners] - middle) / np.maximum(sigma[near_corners], 1e-12)
        checks.gate(f"L1 {name} at the coarse-fine corners", bool(np.all(np.abs(z) <= 3.0)),
                    "lower corner, next | next, upper corner: " + ", ".join(f"{value:+.1f}" for value in z)
                    + f" sigma (middle {middle:+.4f})")


def check_coarse_fine_transverse(checks, fine, args, late):
    """(B_n) level 1, mean over each pair of fine cells and over the box along y, against level 0 under the box,
    per coarse cell of the box: late means in sigma, and the worst difference over the run."""
    checks.say("(B_n) level 1 against level 0 under it, per coarse cell of the box  [worst | last 5 ... face]")
    for name in ("By", "Bz"):
        pairs = fine[name][:, : 2 * args.box_cells].reshape(fine[name].shape[0], args.box_cells, 2).mean(axis=2)
        under = fine["coarse_" + name][:, -args.box_cells :]
        difference = pairs - under
        mean, sigma = late_mean_sigma(difference[late])
        z = z_score(mean, sigma)
        checks.gate(f"L1/L0 {name}", bool(np.max(np.abs(z)) <= 4.5),
                    f"{np.max(np.abs(z)):.1f} | " + " ".join(f"{v:+.1f}" for v in z[-5:])
                    + f" sigma; worst |difference| over the run {np.max(np.abs(difference)):.1e}")


def analyse(args, wind, out):
    data = read_everything(args, out)
    level0, level1 = data["profiles_l0"], data["profiles_l1"]
    t = level0["t"]
    late = t >= t[-1] - args.late_span - 1e-9
    checks = Checks()
    checks.say(f"[{out.name}]  face {args.face}" + (f" r {args.stiffness:g}" if args.face == "open" else "")
               + f", refine {args.refine}, late = last {args.late_span:g}")
    reference = None
    if args.ref:
        reference = dict(np.load(Path(args.ref) / "profiles_l0.npz"))
        check_level0(checks, level0, reference, late)
        if level1 is not None:
            check_level1(checks, level1, reference, late, args.dx)
    if level1 is not None:
        check_fluxes(checks, level1, level0, late, reference)
        check_fine_face(checks, level1, late)
    if wind.crosses_the_face():
        check_transverse_drift(checks, wind, level0, level1, late)
        if level1 is not None:
            check_along_fine_face(checks, level1, late)
            check_coarse_fine_transverse(checks, level1, args, late)
    if args.same:
        check_same(checks, data, args.same)
    checks.say("ALL CHECKS OK" if not checks.failed else "FAILED: " + ", ".join(checks.failed))
    text = "\n".join(checks.lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    if not args.no_movie:
        movie(args, out, data, reference)


def movie(args, out, data, reference):
    from movies import assemble, map_frame, render_frames

    maps, level0, level1 = data["maps"], data["profiles_l0"], data["profiles_l1"]
    t = maps["t"]
    extent = (0.0, args.cells[0] * args.dx, 0.0, args.cells[1] * args.dx)
    faces = {"xlower": "inflow", "xupper": "open" if args.face == "open" else "s1"}

    def draw(fig, k):
        def profiles(ax):
            x0 = np.arange(level0["n"].shape[1]) * args.dx
            if reference is not None:
                ax.plot(x0, reference["n"][min(k, reference["n"].shape[0] - 1)], color="0.6", lw=1, label="unrefined")
            ax.plot(x0, level0["n"][k], color="tab:blue", lw=1, label="level 0")
            if level1 is not None:
                ax.plot(level1["n_index"] * args.dx / RATIO, level1["n"][k], color="magenta", lw=1, label="level 1")
            ax.axvline(extent[1], color="tab:orange", lw=2)
            ax.set_ylim(0.9, 1.1)
            ax.set_xlabel("x")
            ax.set_ylabel("n (mean over y)")
            ax.legend(fontsize=8)

        boxes = [tuple(b) for b in maps["boxes"][k] if np.all(np.isfinite(b))]
        map_frame(fig, {"n (level 0)": maps["n"][k], "V_x (level 0)": maps["Vx"][k]}, extent, faces,
                  f"{out.name}   t = {t[k]:.1f}   (magenta: level-1 patches)", boxes=boxes, side_plot=profiles)

    frames = render_frames(out / "frames", t.size, draw, figsize=(13, 7))
    assemble(frames, out / "amr_wind.mp4")


def main():
    args = parse()
    wind = Wind(args)
    out = out_dir(args)
    if args.analyse_only:
        analyse(args, wind, out)
        return
    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, wind, out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, wind, out)


if __name__ == "__main__":
    main()
