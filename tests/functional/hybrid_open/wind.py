#!/usr/bin/env python3
"""
Open boundary, uniform wind matrix (PLAN_v4 section 4). Nothing should happen.

A uniform plasma (n = 1, velocity (V, u_y, 0), uniform B) fills a thin 2D box, 10 periodic cells
in y. Plasma comes in at x-lower and leaves at x-upper. The uniform state is an exact steady
state: every departure is made by the faces (or by the scheme: see the periodic reference).

        y ┤ periodic (10 cells)
 x-lower  │ ─► n = 1, (V, u_y) ─►  ─►  ─►  ─►  ─►     x-upper = the face under test
          └────────────────────────────────────── x

The face under test, --upper:
    s1        known ghost state: prescribed-hybrid-face, fixed_B = fixed_E = False (mirror fields),
              particles drawn from the known wind, also when it points out of the box
    exact     the same with fixed_B = fixed_E = True (B and E imposed)
    open      the open face of IMPL_SPEC_v1 (keys stiffness, total_pressure); stiffness 0 = a
              neutral face: the ghost state is the fit, no wave
    periodic  no face at all: the noise reference of the same box
--lower: inflow (super-magnetofast-hybrid-inflow, default), or s1 / exact / open.
(The old "mirror" control, particles leave and nothing comes in, no longer exists: {"type": "open"}
is now the open face with stiffness 0.)

Cases of the ladder (speeds in units of the fast speed c_f printed at start-up):
    fields    --bz 1 (across, in plane E)   --by 1 (across, out-of-plane E)   --bx 1 (normal)
              --bx 0.7 --by 0.7 (oblique, W1)   --bx 1 --uy 0.2 (lobe case, W2)
    winds     --velocity 2 c_f (super-fast, sanity), 0.4 c_f (sub-fast), 0 (rest)

Output, in <out>/ (default <worktree>/build/runs/wind/<name>):
    profiles.npz   time series of the profiles along x, mean over y, each field at its own nodes
    face_maps.npz  time series of the 2D maps of B_z, B_x, n (level 0, own nodes, float32)
    report.txt     the gates of PLAN_v4 section 4 (also printed)
    spacetime.png, profiles.mp4   the y-averaged run (movies.wind_movie)
    face.mp4       the last 30 cells in 2D (B_z, B_x, n) and the rms over y versus x and t
                   (movies.face_movie): a pattern along the face is invisible in every y mean

Usage:
    mpirun --bind-to none -n 4 python3 wind.py --velocity 0.5 --bz 1 --upper s1
    python3 wind.py --velocity 0.5 --bz 1 --upper s1 --analyse-only --ref <periodic run>/profiles.npz
"""

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import (  # noqa: E402
    alfven_characteristics,
    collect_profiles,
    effective_samples,
    face_wave_speed,
    fast_speed,
    level0_map,
    odd_even_in_sigma,
    structure_along_face,
    trend,
    wave_memory_of,
    reference_options,
    reference_suffix,
    wave_memory_suffix,
    add_wave_memory_argument,
)

WORKTREE = Path(__file__).resolve().parents[3]
DENSITY = 1.0
CELLS_Y = 10  # PHARE needs >= 10 cells per direction
FACE_KINDS = ("s1", "exact", "open")
SKIPPED_NEAR_FACES = 10  # nodes left out at both ends when a gate says "away from the faces"
FACE_MAP_FIELDS = {"Bz": "B", "Bx": "B", "n": "n"}  # 2D maps kept for the structure gate and face.mp4
NEAR_FACE_CELLS = 5  # the structure gate looks at the nodes within this distance of x-upper
STRUCTURE_LIMIT = 3.0  # rms over y near the face, in units of the same rms inside the box


def parse(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--velocity", type=float, required=True, help="wind speed along x")
    parser.add_argument("--uy", type=float, default=0.0, help="uniform flow along the face (W2)")
    parser.add_argument("--bx", type=float, default=0.0)
    parser.add_argument("--by", type=float, default=0.0)
    parser.add_argument("--bz", type=float, default=0.0)
    parser.add_argument("--vth", type=float, default=0.1)
    parser.add_argument("--te", type=float, default=0.5)
    parser.add_argument("--upper", default="s1", choices=FACE_KINDS + ("periodic",))
    parser.add_argument("--lower", default="inflow", choices=("inflow",) + FACE_KINDS)
    parser.add_argument("--stiffness", type=float, default=0.0,
                        help="r of the open face: the pull towards the wind's total pressure (0: none)")
    parser.add_argument("--max-amplitude", type=float, default=None, help="open face key max_amplitude")
    add_wave_memory_argument(parser)
    parser.add_argument("--pref-factor", type=float, default=1.0,
                        help="open face: total_pressure = factor x the wind's total pressure")
    parser.add_argument("--layer-nu", type=float, default=0.0,
                        help="nu_max of a 10-cell damping layer at an open x-upper face (0: none)")
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--ppc", type=int, default=200)
    parser.add_argument("--cells", type=int, default=200, help="cells along x")
    parser.add_argument("--cells-y", type=int, default=CELLS_Y, help="cells along the face")
    parser.add_argument("--patch-y", type=int, default=None,
                        help="largest patch along the face (default: one patch); half of --cells-y "
                             "cuts the face in two: the results must not depend on it")
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.01, help="hyper-resistivity")
    parser.add_argument("--final-time", type=float, default=80.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--late-span", type=float, default=20.0, help="the gates average over the last span")
    parser.add_argument("--ref", default=None, help="profiles.npz of a reference run (see --ref-mode)")
    parser.add_argument("--ref-mode", default="nominal", choices=("nominal", "direct", "aged"),
                        help="nominal: target = the wind, noise sigma from the reference (a periodic run); "
                             "direct: the reference is a run of the same wind box (s1 / exact), compared node by "
                             "node, sigma of the difference series; aged: the periodic box at the age x / V of the "
                             "plasma (does not describe a wind box: diagnostic only)")
    parser.add_argument("--analyse-only", action="store_true", help="do not run, read <out> again")
    parser.add_argument("--no-movie", action="store_true", help="skip spacetime.png, profiles.mp4 and face.mp4")
    parser.add_argument("--out", default=None, help="output directory")
    parser.add_argument("--tag", default="")
    args = parser.parse_args(argv)
    # resolved here: the run name carries it
    args.wave_memory = wave_memory_of(args, args.cells * args.dx,
                                      face_wave_speed(DENSITY, args.vth, args.te, np.array([args.bx, args.by, args.bz])))
    return args


class Wind:
    """The uniform state of a run and the numbers derived from it."""

    def __init__(self, args):
        self.V = np.array([args.velocity, args.uy, 0.0])
        self.B = np.array([args.bx, args.by, args.bz])
        self.vth, self.Te = args.vth, args.te
        self.E = -np.cross(self.V, self.B)
        self.fast = fast_speed(DENSITY, self.vth, self.Te, self.B)
        self.total_pressure = DENSITY * (self.vth**2 + self.Te) + 0.5 * float(self.B @ self.B)
        self.length = args.cells * args.dx
        # the time a signal needs to cross the box: with the wind, else at the fast speed
        self.transit = self.length / args.velocity if args.velocity > 0 else np.inf
        self.fast_crossing = self.length / self.fast
        self.period = min(self.transit, self.fast_crossing)


def run_name(args):
    fields = "".join(f"_{c}{getattr(args, c):g}" for c in ("bx", "by", "bz") if getattr(args, c) != 0.0)
    flow = f"_uy{args.uy:g}" if args.uy != 0.0 else ""
    faces = "periodic" if args.upper == "periodic" else f"{args.lower}-{args.upper}"
    has_open_face = "open" in (args.upper, args.lower)
    stiff = (f"_r{args.stiffness:g}{wave_memory_suffix(args.wave_memory)}{reference_suffix(args)}"
             if has_open_face else "")
    plasma = "" if (args.vth, args.te) == (0.1, 0.5) else f"_vth{args.vth:g}_te{args.te:g}"
    layout = ""
    if args.cells_y != CELLS_Y or args.patch_y:
        layout = f"_ny{args.cells_y}" + (f"p{args.patch_y}" if args.patch_y else "")
    return f"V{args.velocity:g}{flow}{fields or '_b0'}{plasma}_{faces}{stiff}{layout}_seed{args.seed}{args.tag}"


def out_dir(args):
    return Path(args.out) if args.out else WORKTREE / "build" / "runs" / "wind" / run_name(args)


def face(kind, args, wind):
    """The domain_boundaries entry of one x face."""
    known = {
        "velocity": [float(v) for v in wind.V],
        "B": [float(b) for b in wind.B],
        "populations": {"protons": {"density": DENSITY, "vth": [args.vth] * 3}},
    }
    if kind == "inflow":
        return {"type": "super-magnetofast-hybrid-inflow", **known}
    if kind == "s1":
        return {"type": "prescribed-hybrid-face", **known, "fixed_B": False, "fixed_E": False}
    if kind == "exact":
        return {"type": "prescribed-hybrid-face", **known, "fixed_B": True, "fixed_E": True}
    entry = {"type": "open", "stiffness": args.stiffness}  # kind == "open"
    if args.stiffness > 0:
        entry["total_pressure"] = args.pref_factor * wind.total_pressure
    for key in ("max_amplitude",):
        if getattr(args, key) is not None:
            entry[key] = getattr(args, key)
    if args.wave_memory > 0:
        entry["wave_memory"] = float(args.wave_memory)
    entry.update(reference_options(args))
    return entry


def boundaries(args, wind):
    if args.upper == "periodic":
        return {}
    upper = face(args.upper, args, wind)
    if args.layer_nu > 0:
        if args.upper != "open":
            raise ValueError("--layer-nu: only an open face takes a damping layer")
        upper["damping_layer"] = {"thickness": 10, "nu_max": args.layer_nu}
    return {"xlower": face(args.lower, args, wind), "xupper": upper}


def timestamps_of(args):
    nbr = int(round(args.final_time / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


def setup(args, wind, out):
    import pyphare.pharein as ph

    sim = ph.Simulation(
        smallest_patch_size=10,
        largest_patch_size=(40, args.patch_y or args.cells_y),
        time_step=args.dt,
        final_time=args.final_time,
        cells=(args.cells, args.cells_y),
        dl=(args.dx, args.dx),
        interp_order=1,
        refined_particle_nbr=4,  # the only 2D permutation built
        hyper_resistivity=args.nu,
        domain_boundaries=boundaries(args, wind),
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
    )

    def const(value):
        return lambda x, y: value + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(wind.B[0]),
        by=const(wind.B[1]),
        bz=const(wind.B[2]),
        protons={
            "charge": 1,
            "density": const(DENSITY),
            "vbulkx": const(wind.V[0]),
            "vbulky": const(wind.V[1]),
            "vbulkz": const(wind.V[2]),
            "vthx": const(args.vth),
            "vthy": const(args.vth),
            "vthz": const(args.vth),
            "nbr_part_per_cell": args.ppc,
            "init": {"seed": args.seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)

    timestamps = timestamps_of(args)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    # charge_flux: what Ohm reads (Ve = (F - J) / n), so the face check sees an override of it
    for quantity in ["charge_density", "bulkVelocity", "charge_flux"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


# --------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------


def read_profiles(args, wind, out):
    """Read every dump once and write profiles.npz; an existing file is reused by --analyse-only."""
    path = out / "profiles.npz"
    if args.analyse_only and path.exists():
        return dict(np.load(path))
    from pyphare.pharesee.run import Run

    times = timestamps_of(args)
    data = collect_profiles(Run(str(out)), times, args.cells,
                            charge_flux=(out / "ions_charge_flux.h5").exists())
    data.update(
        t=times, dx=args.dx, dt=args.dt, V=wind.V, B=wind.B, vth=args.vth, Te=args.te,
        ppc=args.ppc, seed=args.seed, fast=wind.fast,
    )
    np.savez(path, **data)
    return data


def read_face_maps(args, out):
    """Read every dump once and write face_maps.npz: B_z, B_x, n of level 0 at their own nodes,
    [time, x node, y node]. The y nodes are the cells_y distinct ones (the periodic image of a primal
    node is left out). Offsets: where node 0 sits, in cells, along x and y."""
    path = out / "face_maps.npz"
    if args.analyse_only and path.exists():
        return dict(np.load(path))
    from pyphare.pharesee.run import Run

    run = Run(str(out))
    times = timestamps_of(args)
    cells = (args.cells, args.cells_y)
    maps = {name: [] for name in FACE_MAP_FIELDS}
    for t in times:
        hierarchies = {"B": run.GetB(t, all_primal=False), "n": run.GetNi(t)}
        for name, source in FACE_MAP_FIELDS.items():
            key = "value" if source == "n" else name
            maps[name].append(level0_map(hierarchies[source], key, cells)[:, : args.cells_y].astype(np.float32))
    content = {name: np.array(series) for name, series in maps.items()}
    content.update(t=times, dx=args.dx, cells=np.array(cells),
                   Bz_offset=np.array([0.5, 0.5]), Bx_offset=np.array([0.0, 0.5]), n_offset=np.array([0.0, 0.0]))
    np.savez(path, **content)
    return content


def structure_numbers(maps, late):
    """Per field of face_maps: the late rms over y at each x node, the worst of the nodes within
    NEAR_FACE_CELLS of x-upper, the interior level (mean away from both faces) and their ratio."""
    numbers = {}
    for name in FACE_MAP_FIELDS:
        rms = structure_along_face(maps[name])  # [time, x node]
        late_rms = rms[late].mean(axis=0)
        near_face = late_rms[-NEAR_FACE_CELLS:]
        interior = late_rms[SKIPPED_NEAR_FACES:-SKIPPED_NEAR_FACES].mean()
        numbers[name] = {"rms": rms, "near_face": float(near_face.max()), "interior": float(interior),
                         "ratio": float(near_face.max() / interior) if interior > 0 else np.inf}
    return numbers


def report_structure(report, maps, wind, late):
    """Gate: no pattern along the face. The rms over y (y mean removed) of B_z, B_x, n within
    NEAR_FACE_CELLS of x-upper must stay within STRUCTURE_LIMIT times its level inside the box: the
    y-averaged gates cannot see a mode exp(i k_y y) growing on the face (oblique B, matrix m1)."""
    B = max(float(np.linalg.norm(wind.B)), 1e-12)
    numbers = structure_numbers(maps, late)
    t = maps["t"]
    report.say(f"Structure along the face: rms over y within {NEAR_FACE_CELLS} cells of x-upper vs inside, "
               f"late mean (B in % of |B|, n in % of n)")
    for name, number in numbers.items():
        scale = 100 / (B if name.startswith("B") else DENSITY)
        report.gate(f"{name:2s} along face", bool(number["ratio"] <= STRUCTURE_LIMIT),
                    f"{scale * number['near_face']:.2f} % near the face, {scale * number['interior']:.2f} % inside: "
                    f"{number['ratio']:.1f} x")
    picks = np.unique(np.linspace(0, t.size - 1, 6).round().astype(int))
    near = {name: number["rms"][:, -NEAR_FACE_CELLS:].max(axis=1) for name, number in numbers.items()}
    report.say("    t        " + "  ".join(f"{t[k]:7.1f}" for k in picks) + "   (near-face rms, % as above)")
    for name in numbers:
        scale = 100 / (B if name.startswith("B") else DENSITY)
        report.say(f"    {name:7s}  " + "  ".join(f"{scale * near[name][k]:7.2f}" for k in picks))
    return max(number["ratio"] for number in numbers.values())


def late_of(data, span):
    t = data["t"]
    return t >= t[-1] - span - 1e-9


def mean_and_sigma(series):
    """Late mean per node and the sigma of that mean (independent samples, not dumps)."""
    series = np.asarray(series)
    return series.mean(axis=0), series.std(axis=0) / np.sqrt(effective_samples(series))


def aged_reference(reference, name, wind, args, times):
    """What the periodic reference says `name` should be at each node of the wind box, at `times`.

    The periodic box is not steady (a cold beam crossing the grid slows down, see the report of
    the reference run). Its plasma has been in the box since t = 0; in the wind box the plasma at x
    came in through x-lower x / V ago. So the reference is read at the AGE of the plasma:

        age(x, t) = min(t, x / V)          (t everywhere for a box at rest)

    and its box mean at that age is the target. This is an upper bound of what the drag does in
    the wind box: there the inflow face holds E_t, which resists a loss of V_x B_t.
    Returns [time, node] for the nodes of `name` (primal or dual along x)."""
    series = reference[name].mean(axis=1)  # box mean of the reference at each of its dumps
    nodes = reference[name].shape[1]
    offset = 0.5 if nodes == args.cells else 0.0  # dual fields sit half a cell further
    x = (np.arange(nodes) + offset) * args.dx
    age_of_arrival = x / wind.V[0] if wind.V[0] > 0 else np.full(nodes, np.inf)
    age = np.minimum(np.asarray(times)[:, None], age_of_arrival[None, :])
    return np.interp(age, reference["t"], series)


def report_reference_drift(report, reference, data, wind, args, late):
    """What the periodic box does on its own, and the deceleration it implies in the wind box."""
    t = reference["t"]
    last = t <= data["t"][-1] + 1e-9
    report.say("Periodic reference, box means: it is NOT a steady state if these move")
    for name, value in (("Vx", wind.V[0]), ("Ey", wind.E[1]), ("Ez", wind.E[2]), ("n", DENSITY)):
        if value == 0:
            continue
        series = reference[name].mean(axis=1)[last]
        report.say(f"    {name}: {100 * (series[-1] / series[0] - 1):+.2f} % from t = 0 to {t[last][-1]:g}"
                   f"   (rate at the end {100 * np.gradient(series, t[last])[-10:].mean() / value:+.4f} % per unit time)")
    grid_noise = reference["n"].std(axis=1)[last]
    report.say(f"    rms of n along x: {grid_noise[:5].mean():.4f} at the start, {grid_noise.max():.4f} at most, "
               f"{grid_noise[-5:].mean():.4f} at the end")
    if wind.V[0] > 0:
        implied = aged_reference(reference, "Vx", wind, args, data["t"][late]).mean(axis=0)
        measured = data["Vx"][late].mean(axis=0)
        where = [0, args.cells // 4, args.cells // 2, 3 * args.cells // 4, args.cells]
        report.say("  V_x along x implied by this drag at the age x / V of the plasma, and measured, in % of the wind")
        report.say("    x        " + "  ".join(f"{i * args.dx:7.1f}" for i in where))
        report.say("    implied  " + "  ".join(f"{100 * (implied[i] / wind.V[0] - 1):+7.2f}" for i in where))
        report.say("    measured " + "  ".join(f"{100 * (measured[i] / wind.V[0] - 1):+7.2f}" for i in where))
        report.say("  (a slowing of this size is the box's own, not a pile-up made by the face)")


def reference_target(name, value, data, late, reference, wind, args):
    """Late mean of `name` per node, the target and the sigma of (mean - target), per --ref-mode."""
    mean, sigma = mean_and_sigma(data[name][late])
    if reference is None:
        return mean, np.full_like(mean, value), sigma
    if reference[name].shape[1] != mean.size:
        raise ValueError("--ref: the reference run has another number of cells along x")
    span = data["t"][-1] - data["t"][late][0]
    if args.ref_mode == "direct":
        nbr = min(data["t"].size, reference["t"].size)
        common_late = late[:nbr]
        difference = data[name][:nbr][common_late] - reference[name][:nbr][common_late]
        # same seed: the two runs share their noise until the face's influence arrives, so the sigma is the
        # one of the difference series (0 where they are identical)
        target = reference[name][:nbr][common_late].mean(axis=0)
        sigma = difference.std(axis=0) / np.sqrt(effective_samples(difference))
        return data[name][:nbr][common_late].mean(axis=0), target, sigma
    _, ref_sigma = mean_and_sigma(reference[name][late_of(reference, span)])
    if args.ref_mode == "aged":
        return mean, aged_reference(reference, name, wind, args, data["t"][late]).mean(axis=0), np.sqrt(sigma**2 + ref_sigma**2)
    return mean, np.full_like(mean, value), np.sqrt(sigma**2 + ref_sigma**2)  # nominal


def reference_label(reference, args):
    if reference is None:
        return "the wind itself, with the noise of this run alone (no --ref)"
    return {"nominal": "the wind, with the noise of the reference run",
            "direct": "the reference run of the same box, node by node",
            "aged": "the periodic reference at the age of the plasma"}[args.ref_mode]


def z_score(difference, sigma):
    """difference / sigma, 0 where both are 0 (identical runs), inf where only sigma is 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(sigma > 0, difference / sigma, np.where(difference == 0, 0.0, np.inf))
    return z


def tangential_fields(wind):
    """(name, index) of the B components along the face that the wind carries."""
    return [(name, c) for name, c in (("By", 1), ("Bz", 2)) if wind.B[c] != 0.0]


class Report:
    """Lines of the one-screen report, and the gates that failed."""

    def __init__(self):
        self.lines, self.failed, self.gates = [], [], []

    def say(self, line=""):
        self.lines.append(line)

    def gate(self, name, ok, text):
        self.say(f"  [{'ok  ' if ok else 'FAIL'}] {name}: {text}")
        self.gates.append({"name": name.strip(), "ok": bool(ok), "text": text})
        if not ok:
            self.failed.append(name)


def report_profiles(report, data, wind, late, reference, args):
    """Gate: late profiles within 3 sigma of the periodic reference (of the wind, without one)."""
    expected = {"n": DENSITY, "Vx": wind.V[0], "Vy": wind.V[1], "By": wind.B[1], "Bz": wind.B[2],
                "Ey": wind.E[1], "Ez": wind.E[2]}
    report.say(f"Profiles, late mean, in sigma of {reference_label(reference, args)}  "
               "[inner worst | last 5 nodes ... face]")
    report.say("  (35 values near the face: one isolated value near 3 is expected by chance in 1 run out of 10)")
    for name, value in expected.items():
        mean, target, sigma = reference_target(name, value, data, late, reference, wind, args)
        z = z_score(mean - target, sigma)
        inner = slice(SKIPPED_NEAR_FACES, mean.size - SKIPPED_NEAR_FACES)
        worst_inner, near_face = np.max(np.abs(z[inner])), z[-5:]
        scale = abs(value) if value != 0 else 1.0
        report.gate(
            f"{name:2s} profile",
            # the largest of ~200 unit Gaussians is ~3.5 on average: 4.5 inside, 3 on the 5 last nodes
            bool(np.max(np.abs(near_face)) <= 3.0 and worst_inner <= 4.5),
            f"{worst_inner:5.1f} | " + " ".join(f"{v:+5.1f}" for v in near_face)
            + f"   (face {100 * (mean[-1] - value) / scale:+.2f} % of {'the wind' if value != 0 else '1'})",
        )


def report_flux(report, data, late, reference, args):
    """Particle flux n V_x through the box, out - in, late mean: a measured bias (number, sigma, % of the influx).
    The box is still filling in the late window: the wind slows as it crosses the grid (see aged_reference) and the
    box mass rises with the s1 face too (f2: -0.4 % for B_z, -2.9 % for B_y, 4.6 sigma), so out - in alone is not
    the face's doing. The gate is out - in minus the same-box reference's (--ref-mode direct); without one the bias
    is stated, not gated (the box mass trend gate still catches a face that loses or gains mass)."""
    flux = data["n"] * data["Vx"]
    out_minus_in = flux[:, -1] - flux[:, 0]
    inflow, outflow = flux[late][:, 0].mean(), flux[late][:, -1].mean()
    mean, sigma = mean_and_sigma(out_minus_in[late])
    relative = 100 * mean / abs(inflow) if inflow != 0 else np.nan
    measured = (f"in {inflow:+.4f}, out {outflow:+.4f}, out - in {mean:+.4f} = "
                f"{mean / sigma if sigma > 0 else np.nan:+.1f} sigma ({relative:+.2f} %)")
    report.say("Particle flux n V_x, late mean")
    if reference is None or args.ref_mode != "direct":
        report.say(f"  [bias] flux out - in: {measured}   (measured; no same-box reference to gate it against)")
        return
    reference_flux = reference["n"] * reference["Vx"]
    theirs = reference_flux[:, -1] - reference_flux[:, 0]
    nbr = min(out_minus_in.size, theirs.size)
    common_late = late[:nbr]
    # same seed: the two runs share their noise until the face's influence arrives (as reference_target)
    difference = out_minus_in[:nbr][common_late] - theirs[:nbr][common_late]
    excess, excess_sigma = mean_and_sigma(difference)
    report.gate("flux out - in, minus the reference's", bool(abs(excess) <= 3 * excess_sigma),
                f"{measured}; reference {theirs[:nbr][common_late].mean():+.4f}; difference {excess:+.4f} = "
                f"{excess / excess_sigma if excess_sigma > 0 else np.nan:+.1f} sigma")


def box_series(data, wind, args):
    """Box mass and box magnetic flux of each tangential B component, per dump."""
    dx = args.dx
    series = {"box mass": dx * (data["n"].sum(axis=1) - 0.5 * (data["n"][:, 0] + data["n"][:, -1]))}
    for name, _ in tangential_fields(wind):
        series[f"box flux of {name}"] = dx * data[name].sum(axis=1)
    return series


def report_trends(report, data, wind, args, reference):
    """Gate: no trend of the box mass and magnetic flux over the second half of the run; with a direct
    reference (same box), the trend minus the reference's own."""
    t = data["t"]
    second_half = t >= 0.5 * t[-1]
    periods = (t[-1] - t[second_half][0]) / wind.period
    kind = "transits" if np.isfinite(wind.transit) and wind.transit <= wind.fast_crossing else "fast crossings"
    relative = reference is not None and args.ref_mode == "direct"
    report.say(f"Trends over the second half ({periods:.1f} {kind}), in % per {kind[:-1]}"
               + (", minus the reference run's" if relative else "") + "  [total change since t = 0]")
    own = box_series(data, wind, args)
    theirs = box_series(reference, wind, args) if relative else {}
    for name, values in own.items():
        slope = 100 * trend(t[second_half], values[second_half], wind.period)
        total = 100 * (values[-1] / values[0] - 1)
        text = f"{slope:+.3f} %   [{total:+.2f} %]"
        if relative:
            ref_t = reference["t"]
            ref_half = ref_t >= 0.5 * t[-1]
            ref_slope = 100 * trend(ref_t[ref_half], theirs[name][ref_half], wind.period)
            slope -= ref_slope
            text = f"{slope:+.3f} %   (own {slope + ref_slope:+.3f}, reference {ref_slope:+.3f})   [{total:+.2f} %]"
        report.gate(name, bool(abs(slope) <= 0.1), text)


def report_face_E(report, data, wind, late, reference, args):
    """Gate: bias of the tangential E on the face nodes below 1 % (it is the flux of B through the face)."""
    expected = "-V x B" if reference is None else reference_label(reference, args)
    report.say(f"E_t on the face nodes, late mean (expected: {expected})")
    scale = max(np.abs(wind.E[1:]).max(), 1e-12)
    for name, wind_value in (("Ey", wind.E[1] + 0.0), ("Ez", wind.E[2] + 0.0)):  # + 0.0: no "-0"
        means, targets, sigmas = reference_target(name, wind_value, data, late, reference, wind, args)
        for where, node in (("x-lower", 0), ("x-upper", -1)):
            mean, value, sigma = means[node], targets[node], sigmas[node]
            bias = mean - value
            if scale > 1e-12:
                text = f"{mean:+.5f} (expected {value:+.5f}): bias {100 * bias / scale:+.2f} % of |E_t|, {bias / sigma if sigma > 0 else np.nan:+.1f} sigma"
                ok = abs(bias) / scale <= 0.01
            else:
                text = f"{mean:+.2e} (expected 0), {bias / sigma if sigma > 0 else np.nan:+.1f} sigma"
                ok = abs(bias) <= 3 * sigma
            report.gate(f"{name} {where}", bool(ok), text)


# rms of E_t - ideal Ohm on an open face node: 1e-4 to 1.5e-3 measured without an override (the y mean of a
# product is not the product of the y means), 1.5e-2 to 2.6e-2 with one
FACE_OHM_TOLERANCE = 3e-3


def ideal_face_E(data, velocity, node):
    """E_y, E_z = -(V x B) on a face node [time], B_t from the last cell and its ghost (mean over y: the
    Hall and pressure terms have no tangential part there, the mirror makes d/dx B_t = 0)."""
    side = 0 if node == 0 else 1
    cell = 0 if node == 0 else -1
    B = {name: 0.5 * (data[name][:, cell] + data[name + "_ghost"][:, side]) for name in ("By", "Bz")}
    B["Bx"] = data["Bx"][:, node]
    V = {c: velocity[c][:, node] for c in "xyz"}
    return {"Ey": -(V["z"] * B["Bx"] - V["x"] * B["Bz"]), "Ez": -(V["x"] * B["By"] - V["y"] * B["Bx"])}


def report_face_ohm(report, data, args):
    """Gate: Ohm on each face node used the velocity of the dumps (F / n when the charge flux is dumped,
    what Ohm reads; else the bulk velocity). A face that overrides the velocity Ohm reads shows here."""
    has_flux = "Fx" in data
    velocities = {"bulk V": {c: data["V" + c] for c in "xyz"}}
    if has_flux:
        velocities["F / n"] = {c: data["F" + c] / data["n"] for c in "xyz"}
    gated = "F / n" if has_flux else "bulk V"
    after_start = data["t"] > 0
    report.say("Ohm on the face nodes: rms over the dumps of E_t - ideal Ohm from each velocity  [Ey  Ez]"
               + ("" if has_flux else "   (charge_flux not dumped: Ohm reads it, not the bulk V)"))
    open_faces = [(where, node) for where, node, face in (("x-lower", 0, args.lower), ("x-upper", -1, args.upper))
                  if face == "open"]
    for where, node in open_faces:
        texts, worst = [], 0.0
        for label, velocity in velocities.items():
            ideal = ideal_face_E(data, velocity, node)
            rms = [np.sqrt(np.mean((data[name][after_start, node] - ideal[name][after_start]) ** 2))
                   for name in ("Ey", "Ez")]
            texts.append(f"{label}: {rms[0]:.1e} {rms[1]:.1e}")
            if label == gated:
                worst = max(rms)
        report.gate(f"face Ohm {where}", bool(worst <= FACE_OHM_TOLERANCE),
                    "   ".join(texts) + f"   (gate on {gated}, {FACE_OHM_TOLERANCE:g})")


TRANSVERSE_DRIFT_LIMIT = 0.01  # |W_in| (velocity of the inward Alfven wave): f2 0.02-0.08, periodic and super <= 0.006
DRIFT_BAND = 10  # nodes: the face band and the middle band of the drift


def alfven_direction(wind):
    """Unit vector (y, z) of n x B_t, the Alfven polarisation along x; None when B_t = 0 (both are)."""
    B_t = np.asarray(wind.B[1:], dtype=float)
    size = np.linalg.norm(B_t)
    return None if size == 0 else np.array([-B_t[1], B_t[0]]) / size


def report_transverse_drift(report, data, wind):
    """Gate: the inward Alfven wave the x-upper face sends in (W_left, y-uniform), worst over the run, in the
    last DRIFT_BAND nodes; the middle band and, with B oblique, the in-plane component for information."""
    if wind.B[0] == 0:
        return  # no Alfven wave along x
    inward = alfven_characteristics(data)["left"]
    inward = inward - inward[0].mean(axis=0)  # the departure from the initial wind
    direction = alfven_direction(wind)
    bands = {"face": slice(-DRIFT_BAND, None),
             "middle": slice(inward.shape[1] // 2 - DRIFT_BAND // 2, inward.shape[1] // 2 + DRIFT_BAND // 2)}

    def worst(band, project):
        series = inward[:, band].mean(axis=1)
        values = np.linalg.norm(series, axis=1) if project is None else np.abs(series @ project)
        return values.max(), data["t"][values.argmax()]

    face, at = worst(bands["face"], direction)
    middle, _ = worst(bands["middle"], direction)
    in_plane = "" if direction is None else (
        f"; in plane (fast / slow, information) {worst(bands['face'], np.array([-direction[1], direction[0]]))[0]:.4f}")
    report.say("Transverse drift: the inward Alfven wave W_in = (V_t + s B_t / sqrt(n)) / 2, y mean, worst over the run")
    report.gate("transverse drift", bool(face <= TRANSVERSE_DRIFT_LIMIT),
                f"last {DRIFT_BAND} nodes {face:.4f} (t = {at:g}), middle {middle:.4f}{in_plane}   "
                f"(limit {TRANSVERSE_DRIFT_LIMIT:g})")


def report_frozen_in(report, data, wind, late):
    """Gate: B_t / n flat through the last cells (the flux leaves with the plasma)."""
    fields = tangential_fields(wind)
    if not fields:
        return
    report.say("B_t / n in the last 5 cells, late mean, in % of the wind's  [cell N-5 ... N-1]")
    n_mid = 0.5 * (data["n"][late][:, :-1] + data["n"][late][:, 1:])
    for name, c in fields:
        ratio = data[name][late] / n_mid / (wind.B[c] / DENSITY) - 1.0
        mean, sigma = mean_and_sigma(ratio[:, -5:])
        report.gate(f"{name} / n", bool(np.all(np.abs(mean) <= np.maximum(3 * sigma, 0.01))),
                    " ".join(f"{100 * m:+.2f}" for m in mean) + f"   (sigma {100 * sigma.max():.2f})")


def report_odd_even(report, data, wind, late):
    """Indicator: 2 dx mode in the last 6 values, in units of the same number inside the box."""
    report.say("Odd-even (2 dx) amplitude of the last 6 values, late mean  [amplitude, in rms of the interior]")
    names = ["n", "Vx"] + [name for name, _ in tangential_fields(wind)] + ["Ex"]
    for name in names:
        amplitude, in_sigma = odd_even_in_sigma(data[name][late].mean(axis=0))
        report.gate(f"{name:2s} 2dx", bool(not np.isfinite(in_sigma) or in_sigma <= 3.0),
                    f"{amplitude:.2e}, {in_sigma:.1f} x interior")


def report_momentum_budget(report, data, wind, late, args):
    """Table: what pushes the ions along x in the last 10 cells (late-mean profiles).

    At the dual node i + 1/2:  E_x = -grad(Pe)/n + ideal + Hall + rest
        -grad(Pe)/n = -Te (n[i+1] - n[i]) / (dx n_mid)
        ideal       = -(V_y B_z - V_z B_y)                   ion bulk velocity
        Hall        = (J_y B_z - J_z B_y) / n_mid            J_y = -dB_z/dx, J_z = dB_y/dx (y mean)
        rest        = resistive and hyper-resistive terms, products of fluctuations, noise
    J on the face node reads the first ghost B beyond the face, as the code does."""
    dx, Te = args.dx, args.te
    mean = {name: data[name][late].mean(axis=0) for name in ("n", "Vx", "Vy", "Vz", "By", "Bz", "Ex")}
    ghost = {name: data[name + "_ghost"][late].mean(axis=0) for name in ("By", "Bz")}
    cells = mean["Ex"].size
    n_mid = 0.5 * (mean["n"][:-1] + mean["n"][1:])
    to_dual = lambda primal: 0.5 * (primal[:-1] + primal[1:])  # noqa: E731

    def current_on_nodes(name, sign):
        with_ghosts = np.concatenate([[ghost[name][0]], mean[name], [ghost[name][1]]])
        return sign * np.diff(with_ghosts) / dx  # on the cells + 1 primal nodes

    Jy, Jz = current_on_nodes("Bz", -1.0), current_on_nodes("By", +1.0)
    pressure = -Te * np.diff(mean["n"]) / (dx * n_mid)
    ideal = -(to_dual(mean["Vy"]) * mean["Bz"] - to_dual(mean["Vz"]) * mean["By"])
    hall = (to_dual(Jy) * mean["Bz"] - to_dual(Jz) * mean["By"]) / n_mid
    rest = mean["Ex"] - pressure - ideal - hall

    report.say("Ion momentum budget along x, last 10 cells, late mean  (nan: a ghost value is not in the file)")
    report.say("    x(i+1/2)    E_x        -gradPe/n   ideal      Hall       rest     |  n[i+1]   V_x[i+1]  nV_x[i+1]")
    flux = (data["n"] * data["Vx"])[late].mean(axis=0)
    for i in range(cells - 10, cells):
        report.say(
            f"    {(i + 0.5) * dx:8.2f}  {mean['Ex'][i]:+.2e}  {pressure[i]:+.2e}  {ideal[i]:+.2e}  {hall[i]:+.2e}  "
            f"{rest[i]:+.2e} |  {mean['n'][i + 1]:.4f}   {mean['Vx'][i + 1]:+.4f}   {flux[i + 1]:+.4f}"
        )
    kick = np.sum(mean["Ex"][-10:]) * dx
    report.say(f"    work of E_x on an ion over these 10 cells: {kick:+.3e}"
               + (f" = {100 * kick / (0.5 * wind.V[0] ** 2):+.2f} % of V^2 / 2" if wind.V[0] != 0 else ""))


def key_numbers(data, wind, args, late, face_structure):
    """The few numbers a summary table shows, in % (face = x-upper face node); face_structure: the
    worst near-face / inside ratio of report_structure."""
    t = data["t"]
    mean = {name: data[name][late].mean(axis=0) for name in ("n", "Vx", "Ey", "Ez")}
    flux = (data["n"] * data["Vx"])[late].mean(axis=0)
    second_half = t >= 0.5 * t[-1]
    mass = args.dx * (data["n"].sum(axis=1) - 0.5 * (data["n"][:, 0] + data["n"][:, -1]))
    E_scale = max(np.abs(wind.E[1:]).max(), 1e-12)
    E_face = mean["Ey"][-1] - wind.E[1] if abs(wind.E[1]) >= abs(wind.E[2]) else mean["Ez"][-1] - wind.E[2]
    numbers = {
        "face_n": 100 * (mean["n"][-1] / DENSITY - 1),
        "face_Vx": 100 * (mean["Vx"][-1] / wind.V[0] - 1) if wind.V[0] != 0 else float(mean["Vx"][-1]),
        "face_Et_bias": 100 * E_face / E_scale if E_scale > 1e-12 else float(E_face),
        "flux_out_minus_in": 100 * (flux[-1] - flux[0]) / abs(flux[0]) if flux[0] != 0 else float(flux[-1] - flux[0]),
        "mass_trend_per_period": 100 * trend(t[second_half], mass[second_half], wind.period),
        "mass_total": 100 * (mass[-1] / mass[0] - 1),
        "face_structure": face_structure,
    }
    return {key: float(value) for key, value in numbers.items()}


def write_gates(out, args, report, numbers, reference_text):
    """gates.json: what the matrix runner (wind_matrix.py) reads back."""
    content = {"run": out.name, "args": vars(args), "passed": not report.failed, "reference": reference_text,
               "gates": report.gates, "numbers": numbers}
    (out / "gates.json").write_text(json.dumps(content, indent=1, default=str) + "\n")


def analyse(args, wind, out):
    data = read_profiles(args, wind, out)
    reference = dict(np.load(args.ref)) if args.ref else None
    late = late_of(data, args.late_span)

    report = Report()
    report.say(f"[{out.name}]")
    report.say(
        f"V = {wind.V[0]:g} = {wind.V[0] / wind.fast:.2f} c_f (c_f = {wind.fast:.3f}), V / vth = "
        f"{wind.V[0] / args.vth:.1f}, u_y = {wind.V[1]:g}, B = {tuple(float(b) for b in wind.B)}, "
        f"faces {args.lower if args.upper != 'periodic' else '-'} | {args.upper}"
    )
    report.say(
        f"box {wind.length:g}, transit {wind.transit:.1f}, fast crossing {wind.fast_crossing:.1f}, run "
        f"{data['t'][-1]:g}; late = last {args.late_span:g} ({int(late.sum())} dumps, "
        f"{effective_samples(data['n'][late]):.1f} independent)"
    )
    reference_text = reference_label(reference, args) + (f" ({Path(args.ref).parent.name})" if args.ref else "")
    report.say(f"Reference of every gate: {reference_text}; wave_memory {args.wave_memory:.4g}")
    report.say()
    if reference is not None and args.ref_mode != "direct":
        report_reference_drift(report, reference, data, wind, args, late)
    report_profiles(report, data, wind, late, reference, args)
    report_flux(report, data, late, reference, args)
    report_trends(report, data, wind, args, reference)
    report_face_E(report, data, wind, late, reference, args)
    report_face_ohm(report, data, args)
    report_transverse_drift(report, data, wind)
    report_frozen_in(report, data, wind, late)
    report_odd_even(report, data, wind, late)
    report_momentum_budget(report, data, wind, late, args)
    maps = read_face_maps(args, out)
    face_structure = report_structure(report, maps, wind, late_of(maps, args.late_span))
    report.say()
    report.say("ALL GATES OK" if not report.failed else "FAILED: " + ", ".join(report.failed))

    text = "\n".join(report.lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    write_gates(out, args, report, key_numbers(data, wind, args, late, face_structure), reference_text)
    if not args.no_movie:
        from movies import face_movie, wind_movie

        same_box_reference = Path(args.ref).parent if (args.ref and args.ref_mode == "direct") else None
        wind_movie(out, same_box_reference, wind, title=out.name)
        face_movie(out, wind, title=out.name)
    return not report.failed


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
