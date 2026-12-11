#!/usr/bin/env python3
"""
Open boundary, pulses leaving a box with two open faces (PLAN_v4 "T-waves").

A plasma at rest, a small pulse in the middle of a thin 2D box (10 periodic cells in y). The pulse
splits in two halves that travel to the two x faces. What comes back is the reflection.

    --kind fast    B = B_z (along the faces). n and B_z raised together by eps: the two halves are
                   fast waves, across B. Tests the datum of the open face (PLAN_v4 section 3).
    --kind sound   B = B_x (normal to the faces). n raised by eps: two sound waves along B.
                   Tests the face where B is normal (lobe side of a Harris x face).

    faces: --faces s1 (known state at rest, mirror fields), open (--stiffness, 0 = neutral face), periodic

How the reflection is measured: against a longer periodic box holding the same pulse in its
middle (--faces periodic --cells 4 x). Until the pulse comes round, the middle window of that run
is what an unbounded plasma does. With d = this run minus the window of the reference,

    energy(d) = sum dx [ n0 dV^2 / 2 + c_s^2 dn^2 / (2 n0) + dB_t^2 / 2 ]

    before the pulse reaches the faces   energy(d) = noise of the two runs (they differ in every
                                         particle): the floor
    after it has left                    energy(d) - floor = reflected energy
    reflected fraction                   over the energy of the pulse (reference window at t = 0,
                                         minus the noise of one run)

Expected for the open face (continuum estimate of PLAN_v4, to be measured): amplitude -r / (2 + r).

Usage:
    mpirun -n 4 python3 pulse.py --kind fast --faces periodic --cells 800       # the reference
    mpirun -n 4 python3 pulse.py --kind fast --faces s1 --ref <reference>/profiles.npz
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from open_common import collect_profiles, fast_speed  # noqa: E402

WORKTREE = Path(__file__).resolve().parents[3]
DENSITY = 1.0
CELLS_Y = 10
PULSE_HALF_EXTENT = 3.0  # the pulse is "inside" within 3 widths of its centre


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--kind", required=True, choices=("fast", "sound"))
    parser.add_argument("--faces", default="open", choices=("s1", "open", "periodic"))
    parser.add_argument("--eps", type=float, default=0.1, help="relative amplitude of the pulse")
    parser.add_argument("--width", type=float, default=10.0, help="Gaussian width of the pulse, in cells")
    parser.add_argument("--b0", type=float, default=1.0)
    parser.add_argument("--vth", type=float, default=0.1)
    parser.add_argument("--te", type=float, default=0.5)
    parser.add_argument("--stiffness", type=float, default=0.5, help="r of the open faces (0 drifts: not for sub-fast)")
    parser.add_argument("--max-amplitude", type=float, default=None, help="open face key max_amplitude")
    parser.add_argument("--fit-memory", type=float, default=None, help="open face key fit_memory")
    parser.add_argument("--layer-nu", type=float, default=0.0, help="nu_max of 10-cell damping layers (open faces)")
    parser.add_argument("--seed", type=int, default=12334)
    parser.add_argument("--ppc", type=int, default=400)
    parser.add_argument("--cells", type=int, default=200, help="cells along x")
    parser.add_argument("--dx", type=float, default=0.5)
    parser.add_argument("--dt", type=float, default=0.005)
    parser.add_argument("--nu", type=float, default=0.01)
    parser.add_argument("--final-time", type=float, default=None, help="default: the pulse leaves, comes back half-way")
    parser.add_argument("--dump-dt", type=float, default=0.5)
    parser.add_argument("--ref", default=None, help="profiles.npz of the longer periodic run")
    parser.add_argument("--analyse-only", action="store_true")
    parser.add_argument("--no-movie", action="store_true", help="skip pulse.mp4")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tag", default="")
    return parser.parse_args()


class Pulse:
    def __init__(self, args):
        self.B = np.array([0.0, 0.0, args.b0]) if args.kind == "fast" else np.array([args.b0, 0.0, 0.0])
        self.speed = fast_speed(DENSITY, args.vth, args.te, self.B) if args.kind == "fast" else np.sqrt(
            args.te + 3.0 * args.vth**2
        )
        self.sound2 = args.te + 3.0 * args.vth**2
        self.length = args.cells * args.dx
        self.centre = 0.5 * self.length
        self.width = args.width * args.dx
        reach = PULSE_HALF_EXTENT * self.width
        self.arrival = (0.5 * self.length - reach) / self.speed  # the front touches the faces
        self.exit = (0.5 * self.length + reach) / self.speed  # the tail has left
        self.total_pressure = DENSITY * (args.vth**2 + args.te) + 0.5 * float(self.B @ self.B)

    def shape(self, x):
        return np.exp(-0.5 * ((x - self.centre) / self.width) ** 2)


def final_time(args, pulse):
    # the reflected halves are back in the middle of the box at exit + L / (2 c)
    return args.final_time if args.final_time else np.ceil(pulse.exit + 0.5 * pulse.length / pulse.speed)


def out_dir(args):
    if args.out:
        return Path(args.out)
    stiff = f"_r{args.stiffness:g}" if args.faces == "open" else ""
    name = f"{args.kind}_{args.faces}{stiff}_cells{args.cells}_seed{args.seed}{args.tag}"
    return WORKTREE / "build" / "runs" / "pulse" / name


def face(args, pulse):
    if args.faces == "s1":
        return {
            "type": "prescribed-hybrid-face",
            "velocity": [0.0, 0.0, 0.0],
            "B": [float(b) for b in pulse.B],
            "populations": {"protons": {"density": DENSITY, "vth": [args.vth] * 3}},
            "fixed_B": False,
            "fixed_E": False,
        }
    entry = {"type": "open", "stiffness": args.stiffness}
    if args.stiffness > 0:
        entry["total_pressure"] = pulse.total_pressure  # the background's; the C++ takes B_n^2 / 2 off
    for key in ("max_amplitude", "fit_memory"):
        if getattr(args, key) is not None:
            entry[key] = getattr(args, key)
    if args.layer_nu > 0:
        entry["damping_layer"] = {"thickness": 10, "nu_max": args.layer_nu}
    return entry


def timestamps_of(args, pulse):
    nbr = int(round(final_time(args, pulse) / args.dump_dt)) + 1
    return np.round(args.dump_dt * np.arange(nbr), 10)


def setup(args, pulse, out):
    import pyphare.pharein as ph

    faces = {} if args.faces == "periodic" else {"xlower": face(args, pulse), "xupper": face(args, pulse)}
    sim = ph.Simulation(
        smallest_patch_size=10,
        largest_patch_size=(40, CELLS_Y),
        time_step=args.dt,
        final_time=float(final_time(args, pulse)),
        cells=(args.cells, CELLS_Y),
        dl=(args.dx, args.dx),
        interp_order=1,
        refined_particle_nbr=4,
        hyper_resistivity=args.nu,
        domain_boundaries=faces,
        diag_options={"format": "phareh5", "options": {"dir": str(out), "mode": "overwrite"}},
    )

    def raised(value):  # the pulse: value x (1 + eps shape)
        return lambda x, y: value * (1.0 + args.eps * pulse.shape(x))

    def const(value):
        return lambda x, y: value + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(pulse.B[0]),
        by=const(0.0),
        bz=raised(pulse.B[2]) if args.kind == "fast" else const(0.0),
        protons={
            "charge": 1,
            "density": raised(DENSITY),
            "vbulkx": const(0.0),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            "vthx": const(args.vth),
            "vthy": const(args.vth),
            "vthz": const(args.vth),
            "nbr_part_per_cell": args.ppc,
            "init": {"seed": args.seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=args.te)

    timestamps = timestamps_of(args, pulse)
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


# --------------------------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------------------------


def read_profiles(args, pulse, out):
    path = out / "profiles.npz"
    if args.analyse_only and path.exists():
        return dict(np.load(path))
    from pyphare.pharesee.run import Run

    times = timestamps_of(args, pulse)
    data = collect_profiles(Run(str(out)), times, args.cells)
    data.update(t=times, dx=args.dx, cells=args.cells, B=pulse.B, vth=args.vth, Te=args.te, eps=args.eps)
    np.savez(path, **data)
    return data


def middle_window(reference, cells):
    """The profiles of the reference run in its middle `cells` cells (same nodes as the short box)."""
    ref_cells = int(reference["cells"])
    if ref_cells < cells or (ref_cells - cells) % 2:
        raise ValueError(f"--ref: {ref_cells} cells cannot hold a centred window of {cells} cells")
    first = (ref_cells - cells) // 2
    window = {}
    for name in ("n", "Vx", "Vy", "Vz"):
        window[name] = reference[name][:, first : first + cells + 1]
    for name in ("By", "Bz"):
        window[name] = reference[name][:, first : first + cells]
    return window


def energy(perturbation, sound2, dx):
    """Energy per unit length along y of a perturbation {n, Vx, Vy, Vz, By, Bz}, at each time."""
    on_nodes = 0.5 * DENSITY * sum(perturbation["V" + c] ** 2 for c in "xyz")
    on_nodes = on_nodes + 0.5 * sound2 * perturbation["n"] ** 2 / DENSITY
    on_nodes[:, 0] *= 0.5  # trapezoid: the two face nodes hold half a cell
    on_nodes[:, -1] *= 0.5
    in_cells = 0.5 * (perturbation["By"] ** 2 + perturbation["Bz"] ** 2)
    return dx * (on_nodes.sum(axis=1) + in_cells.sum(axis=1))


def analyse(args, pulse, out):
    data = read_profiles(args, pulse, out)
    lines = [f"[{out.name}]",
             f"{args.kind} pulse, eps {args.eps:g}, width {pulse.width:g}; wave speed {pulse.speed:.3f}; box {pulse.length:g}; "
             f"front at the faces t = {pulse.arrival:.1f}, tail out t = {pulse.exit:.1f}"]
    if not args.ref:
        lines.append("no --ref: profiles.npz written, nothing to compare with")
    else:
        reference = dict(np.load(args.ref))
        nbr = min(data["t"].size, reference["t"].size)
        if not np.allclose(data["t"][:nbr], reference["t"][:nbr]):
            raise ValueError("--ref: the two runs were not dumped at the same times")
        t = data["t"][:nbr]
        window = middle_window(reference, args.cells)
        background = {"n": DENSITY, "Vx": 0.0, "Vy": 0.0, "Vz": 0.0, "By": pulse.B[1], "Bz": pulse.B[2]}
        of_reference = {name: window[name][:nbr] - background[name] for name in background}
        difference = {name: data[name][:nbr] - window[name][:nbr] for name in background}
        # a uniform offset of the short box (two neutral open faces let its mean drift) is not a
        # reflection: only the waves count
        difference = {name: values - values.mean(axis=1, keepdims=True) for name, values in difference.items()}

        # the pulse comes round in the reference when its front re-enters the window
        ref_length = int(reference["cells"]) * args.dx
        comes_round = (ref_length - 0.5 * pulse.length - PULSE_HALF_EXTENT * pulse.width) / pulse.speed
        before = (t > 0) & (t < pulse.arrival)
        # the reflected halves stay inside the box from `exit` until they reach the other face
        after = (t > pulse.exit) & (t < min(pulse.exit + pulse.arrival, comes_round))
        if before.sum() < 2 or after.sum() < 2:
            raise ValueError("not enough dumps before the pulse reaches the faces or after it has left")

        of_difference = energy(difference, pulse.sound2, args.dx)
        floor, floor_sigma = of_difference[before].mean(), of_difference[before].std()
        one_run_noise = 0.5 * floor  # two independent runs: the difference holds twice the noise
        pulse_energy = energy(of_reference, pulse.sound2, args.dx)[0] - one_run_noise
        reflected = of_difference[after].mean() - floor
        fraction = reflected / pulse_energy
        sigma = floor_sigma / np.sqrt(after.sum()) / pulse_energy
        amplitude = np.sign(fraction) * np.sqrt(abs(fraction))
        lines += [
            f"energy of the pulse {pulse_energy:.3e}; noise floor of the difference {floor:.3e} +- {floor_sigma:.1e} "
            f"({before.sum()} dumps before t = {pulse.arrival:.1f})",
            f"reflected energy {reflected:+.3e} ({after.sum()} dumps, t in ({pulse.exit:.1f}, "
            f"{min(pulse.exit + pulse.arrival, comes_round):.1f}))",
            f"REFLECTED FRACTION: energy {100 * fraction:+.2f} % +- {100 * sigma:.2f} %, amplitude ~ {100 * amplitude:+.1f} %",
        ]
        if pulse_energy < 5 * floor_sigma:
            lines.append("WARNING: the pulse is not above the noise: raise --eps or --ppc")
        if args.faces == "open":
            r = args.stiffness
            lines.append(f"continuum estimate for stiffness {r:g}: amplitude {100 * r / (2 + r):.1f} %, "
                         f"energy {100 * (r / (2 + r)) ** 2:.2f} %")
    text = "\n".join(lines)
    print("\n" + text)
    (out / "report.txt").write_text(text + "\n")
    if not args.no_movie:
        from movies import pulse_movie

        background = {"n": DENSITY, **({"Bz": float(pulse.B[2])} if args.kind == "fast" else {})}
        pulse_movie(out, Path(args.ref).parent if args.ref else None, background, title=out.name)


def main():
    args = parse()
    pulse = Pulse(args)
    out = out_dir(args)
    if args.analyse_only:
        analyse(args, pulse, out)
        return

    import pyphare.pharein as ph
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    ph.NO_GUI()
    startMPI()
    os.makedirs(out, exist_ok=True)
    Simulator(setup(args, pulse, out)).run()
    if cpp.mpi_rank() == 0:
        analyse(args, pulse, out)


if __name__ == "__main__":
    main()
