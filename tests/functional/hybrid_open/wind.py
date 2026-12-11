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
    open      the open face of IMPL_SPEC_v1 (keys stiffness, total_pressure)
    mirror    today's "open": mirror fields, particles leave, none comes in (known-bad control)
    periodic  no face at all: the noise reference of the same box
--lower: inflow (super-magnetofast-hybrid-inflow, default), or s1 / exact / open / mirror.

Cases of the ladder (speeds in units of the fast speed c_f printed at start-up):
    fields    --bz 1 (across, in plane E)   --by 1 (across, out-of-plane E)   --bx 1 (normal)
              --bx 0.7 --by 0.7 (oblique, W1)   --bx 1 --uy 0.2 (lobe case, W2)
    winds     --velocity 2 c_f (super-fast, sanity), 0.4 c_f (sub-fast), 0 (rest)

Output, in <out>/ (default <worktree>/build/runs/wind/<name>):
    profiles.npz   time series of the profiles along x, mean over y, each field at its own nodes
    report.txt     the gates of PLAN_v4 section 4 (also printed)

Usage:
    mpirun -n 4 python3 wind.py --velocity 0.5 --bz 1 --upper s1
    python3 wind.py --velocity 0.5 --bz 1 --upper s1 --analyse-only --ref <periodic run>/profiles.npz
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import (  # noqa: E402
    collect_profiles,
    effective_samples,
    fast_speed,
    odd_even_in_sigma,
    trend,
)

WORKTREE = Path(__file__).resolve().parents[3]
DENSITY = 1.0
CELLS_Y = 10  # PHARE needs >= 10 cells per direction
FACE_KINDS = ("s1", "exact", "open", "mirror")
SKIPPED_NEAR_FACES = 10  # nodes left out at both ends when a gate says "away from the faces"


def parse():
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
    parser.add_argument("--stiffness", type=float, default=0.0, help="r of the open face (0 = mirror)")
    parser.add_argument("--pref-factor", type=float, default=1.0,
                        help="open face: total_pressure = factor x the wind's total pressure")
    parser.add_argument("--layer-nu", type=float, default=0.0,
                        help="nu_max of a 10-cell damping layer at an open / mirror x-upper face (0: none)")
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--ppc", type=int, default=200)
    parser.add_argument("--cells", type=int, default=200, help="cells along x")
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.01, help="hyper-resistivity")
    parser.add_argument("--final-time", type=float, default=80.0)
    parser.add_argument("--dump-dt", type=float, default=1.0)
    parser.add_argument("--late-span", type=float, default=20.0, help="the gates average over the last span")
    parser.add_argument("--ref", default=None, help="profiles.npz of the periodic reference run")
    parser.add_argument("--analyse-only", action="store_true", help="do not run, read <out> again")
    parser.add_argument("--out", default=None, help="output directory")
    parser.add_argument("--tag", default="")
    return parser.parse_args()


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
    stiff = f"_r{args.stiffness:g}" if "open" in (args.upper, args.lower) else ""
    return f"V{args.velocity:g}{flow}{fields or '_b0'}_{faces}{stiff}_seed{args.seed}{args.tag}"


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
    if kind == "open":
        entry = {"type": "open", "stiffness": args.stiffness}
        if args.stiffness > 0:
            entry["total_pressure"] = args.pref_factor * wind.total_pressure
        return entry
    return {"type": "open"}  # mirror: today's open face


def boundaries(args, wind):
    if args.upper == "periodic":
        return {}
    upper = face(args.upper, args, wind)
    if args.layer_nu > 0:
        if args.upper not in ("open", "mirror"):
            raise ValueError("--layer-nu: only open and mirror faces take a damping layer")
        upper["damping_layer"] = {"thickness": 10, "nu_max": args.layer_nu}
    return {"xlower": face(args.lower, args, wind), "xupper": upper}


def timestamps_of(args):
    nbr = int(round(args.final_time / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


def setup(args, wind, out):
    import pyphare.pharein as ph

    sim = ph.Simulation(
        smallest_patch_size=10,
        largest_patch_size=(40, CELLS_Y),
        time_step=args.dt,
        final_time=args.final_time,
        cells=(args.cells, CELLS_Y),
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
    for quantity in ["charge_density", "bulkVelocity"]:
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
    data = collect_profiles(Run(str(out)), times, args.cells)
    data.update(
        t=times, dx=args.dx, dt=args.dt, V=wind.V, B=wind.B, vth=args.vth, Te=args.te,
        ppc=args.ppc, seed=args.seed, fast=wind.fast,
    )
    np.savez(path, **data)
    return data


def late_of(data, span):
    t = data["t"]
    return t >= t[-1] - span - 1e-9


def mean_and_sigma(series):
    """Late mean per node and the sigma of that mean (independent samples, not dumps)."""
    series = np.asarray(series)
    return series.mean(axis=0), series.std(axis=0) / np.sqrt(effective_samples(series))


def tangential_fields(wind):
    """(name, index) of the B components along the face that the wind carries."""
    return [(name, c) for name, c in (("By", 1), ("Bz", 2)) if wind.B[c] != 0.0]


class Report:
    """Lines of the one-screen report, and the gates that failed."""

    def __init__(self):
        self.lines, self.failed = [], []

    def say(self, line=""):
        self.lines.append(line)

    def gate(self, name, ok, text):
        self.say(f"  [{'ok  ' if ok else 'FAIL'}] {name}: {text}")
        if not ok:
            self.failed.append(name)


def report_profiles(report, data, wind, late, reference):
    """Gate: late profiles within 3 sigma of the periodic reference (of the wind, without one)."""
    expected = {"n": DENSITY, "Vx": wind.V[0], "Vy": wind.V[1], "By": wind.B[1], "Bz": wind.B[2],
                "Ey": wind.E[1], "Ez": wind.E[2]}
    against = "the periodic reference" if reference is not None else "the wind (no --ref given)"
    report.say(f"Profiles, late mean, in sigma of {against}  [inner worst | last 5 nodes ... face]")
    report.say("  (35 values near the face: one isolated value near 3 is expected by chance in 1 run out of 10)")
    for name, value in expected.items():
        mean, sigma = mean_and_sigma(data[name][late])
        if reference is not None:
            ref_mean, ref_sigma = mean_and_sigma(reference[name][late_of(reference, data["t"][-1] - data["t"][late][0])])
            if ref_mean.size != mean.size:
                raise ValueError("--ref: the reference run has another number of cells along x")
            target, sigma = ref_mean, np.sqrt(sigma**2 + ref_sigma**2)
        else:
            target = value
        z = (mean - target) / np.where(sigma > 0, sigma, np.inf)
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


def report_flux(report, data, late):
    flux = (data["n"] * data["Vx"])[late]
    inflow, _ = mean_and_sigma(flux[:, 0])
    outflow, _ = mean_and_sigma(flux[:, -1])
    difference = flux[:, -1] - flux[:, 0]
    mean = difference.mean()
    sigma = difference.std() / np.sqrt(effective_samples(difference))
    relative = 100 * mean / abs(inflow) if inflow != 0 else np.nan
    report.say("Particle flux n V_x, late mean")
    report.gate("flux out = in", bool(abs(mean) <= 3 * sigma),
                f"in {inflow:+.4f}, out {outflow:+.4f}, out - in {mean:+.4f} = {mean / sigma if sigma > 0 else np.nan:+.1f} sigma"
                f" ({relative:+.2f} %)")


def report_trends(report, data, wind, args):
    """Gate: no trend of the box mass and magnetic flux over the second half of the run."""
    t, dx = data["t"], args.dx
    second_half = t >= 0.5 * t[-1]
    mass = dx * (data["n"].sum(axis=1) - 0.5 * (data["n"][:, 0] + data["n"][:, -1]))
    periods = (t[-1] - t[second_half][0]) / wind.period
    kind = "transits" if np.isfinite(wind.transit) and wind.transit <= wind.fast_crossing else "fast crossings"
    report.say(f"Trends over the second half ({periods:.1f} {kind}), in % per {kind[:-1]}  [total change since t = 0]")
    series = {"box mass": mass}
    for name, _ in tangential_fields(wind):
        series[f"box flux of {name}"] = dx * data[name].sum(axis=1)
    for name, values in series.items():
        slope = 100 * trend(t[second_half], values[second_half], wind.period)
        total = 100 * (values[-1] / values[0] - 1)
        report.gate(name, bool(abs(slope) <= 0.1), f"{slope:+.3f} %   [{total:+.2f} %]")


def report_face_E(report, data, wind, late):
    """Gate: bias of the tangential E on the face nodes below 1 % (it is the flux of B through the face)."""
    report.say("E_t on the face nodes, late mean (expected -V x B)")
    scale = max(np.abs(wind.E[1:]).max(), 1e-12)
    for name, value in (("Ey", wind.E[1] + 0.0), ("Ez", wind.E[2] + 0.0)):  # + 0.0: no "-0"
        for where, node in (("x-lower", 0), ("x-upper", -1)):
            mean, sigma = mean_and_sigma(data[name][late][:, node])
            bias = mean - value
            if scale > 1e-12:
                text = f"{mean:+.5f} (expected {value:+.5f}): bias {100 * bias / scale:+.2f} % of |E_t|, {bias / sigma if sigma > 0 else np.nan:+.1f} sigma"
                ok = abs(bias) / scale <= 0.01
            else:
                text = f"{mean:+.2e} (expected 0), {bias / sigma if sigma > 0 else np.nan:+.1f} sigma"
                ok = abs(bias) <= 3 * sigma
            report.gate(f"{name} {where}", bool(ok), text)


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
    report.say()
    report_profiles(report, data, wind, late, reference)
    report_flux(report, data, late)
    report_trends(report, data, wind, args)
    report_face_E(report, data, wind, late)
    report_frozen_in(report, data, wind, late)
    report_odd_even(report, data, wind, late)
    report_momentum_budget(report, data, wind, late, args)
    report.say()
    report.say("ALL GATES OK" if not report.failed else "FAILED: " + ", ".join(report.failed))

    text = "\n".join(report.lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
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
