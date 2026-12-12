#!/usr/bin/env python3
"""
Open boundary with a refined level touching the face: checks F1 and F2 of IMPL_SPEC_AMR_v1.

The warm uniform wind of wind.py (n 1, V 0.5, B_z 1, vth 0.3, T_e 0.1: V = 0.43 c_f) in a 2D box of 80 x 20
cells (dx 0.5, periodic in y), in at x-lower, out at x-upper, and a STATIC level-1 box of 16 x 16 coarse cells
touching x-upper (pyphare accepts it since A10). Nothing should happen, on either level.

    --face open    the open face (default stiffness 0.5, total_pressure = the wind's)
    --face s1      the known wind drawn at the face (prescribed-hybrid-face, fixed_B = fixed_E = False)
    --refine none  the same run without level 1: the reference of F1

F1 (needs --ref <the --refine none run of the same face>):
    level 0 of the refined run against the unrefined run, every node (late means, in sigma)
    level 1 against the unrefined run interpolated to the fine nodes, up to the fine face node
    fine and coarse face flux n V_x against the coarse influx: a measured bias, gated against the unrefined run's
    2 dx at the fine face (last 6 fine values) and the fine face node along y (the coarse-fine corners, A6)
F2 (needs --same <the same run on another number of ranks>): level 0 and level 1 identical, or the last time
    they agree to 1e-9.
Movie: maps of n and V_x on level 0 with the level-1 patches drawn and the faces coloured, plus the profiles of
level 0, level 1 and the unrefined run along x.

Usage (from the worktree, PYTHONPATH set as for wind.py):
    mpirun --bind-to none -n 2 python3 tests/functional/hybrid_open/amr_wind.py --face open --refine none
    mpirun --bind-to none -n 2 python3 tests/functional/hybrid_open/amr_wind.py --face open --ref build/runs/amr_wind/open_r0.5_wm137_none
    mpirun --bind-to none -n 1 python3 tests/functional/hybrid_open/amr_wind.py --face open --tag _1rank \\
        --same build/runs/amr_wind/open_r0.5_wm137_static
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from open_common import (  # noqa: E402
    add_wave_memory_argument,
    collect_profiles,
    effective_samples,
    face_wave_speed,
    level0_nodes,
    odd_even_in_sigma,
    wave_memory_of,
    wave_memory_suffix,
    yee_profile,
)

WORKTREE = HERE.parents[2]
DENSITY = 1.0
RATIO = 2
FINE_FIELDS = ("n", "Vx", "Bz", "Ey", "Ex")


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--face", default="open", choices=("open", "s1"))
    parser.add_argument("--stiffness", type=float, default=0.5)
    add_wave_memory_argument(parser)
    parser.add_argument("--refine", default="static", choices=("static", "none"))
    parser.add_argument("--box-cells", type=int, default=16, help="coarse cells of the level-1 box along x and y")
    parser.add_argument("--velocity", type=float, default=0.5)
    parser.add_argument("--bz", type=float, default=1.0)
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
    # resolved here: the run name carries it (L / c_f of the level-0 box along x)
    args.wave_memory = wave_memory_of(args, args.cells[0] * args.dx,
                                      face_wave_speed(DENSITY, args.vth, args.te, np.array([0.0, 0.0, args.bz])))
    return args


class Wind:
    def __init__(self, args):
        self.V = np.array([args.velocity, 0.0, 0.0])
        self.B = np.array([0.0, 0.0, args.bz])
        self.E = -np.cross(self.V, self.B)
        self.total_pressure = DENSITY * (args.vth**2 + args.te) + 0.5 * args.bz**2


def out_dir(args):
    if args.out:
        return Path(args.out)
    face = f"open_r{args.stiffness:g}{wave_memory_suffix(args.wave_memory)}" if args.face == "open" else "s1"
    return WORKTREE / "build" / "runs" / "amr_wind" / f"{face}_{args.refine}{args.tag}"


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
                   **({"wave_memory": float(args.wave_memory)} if args.wave_memory > 0 else {})})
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
        bx=const(0.0), by=const(0.0), bz=const(args.bz),
        protons={"charge": 1, "density": const(DENSITY), "vbulkx": const(args.velocity), "vbulky": const(0.0),
                 "vbulkz": const(0.0), "vthx": const(args.vth), "vthy": const(args.vth), "vthz": const(args.vth),
                 "nbr_part_per_cell": args.ppc, "init": {"seed": args.seed}},
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)
    timestamps = timestamps_of(args)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


# --------------------------------------------------------------------------------------------
# reading
# --------------------------------------------------------------------------------------------


def fine_profiles(run, times):
    """Level-1 profiles along x (mean over the fine nodes along y), per dump, and the fine face node along y.
    Returns {name: [time, node]}, {name + '_index': fine indices along x}, 'face_n_y': [time, fine node along y]."""
    out = {name: [] for name in FINE_FIELDS}
    fine_index = {}
    face_along_y = []
    for t in times:
        sources = {"n": (run.GetNi(t), "value")}
        velocity = run.GetVi(t)
        sources["Vx"] = (velocity, "x")
        B, E = run.GetB(t, all_primal=False), run.GetE(t, all_primal=False)
        sources.update({"Bz": (B, "Bz"), "Ey": (E, "Ey"), "Ex": (E, "Ex")})
        for name, (hier, key) in sources.items():
            if 1 not in hier.levels(t):
                raise RuntimeError(f"no level 1 at t = {t}")
            index, values = yee_profile(hier, key, level=1)
            fine_index[name + "_index"] = index  # node (primal) or cell (dual) index along x, fine level
            out[name].append(values)
        face_along_y.append(fine_face_node_along_y(run.GetNi(t)))
    result = {name: np.array(series) for name, series in out.items()}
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
    """True for a profiles_l1.npz written before the face column kept its upper corner node."""
    if not path.exists():
        return False
    return np.load(path)["face_n_y"].shape[1] != fine_face_node_count(args)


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
        level1 = fine_profiles(run, times)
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
