#!/usr/bin/env python3
"""
Hybrid inflow: a restart gives the same run. 2D, root level, MPI.

    run 0:   t = 0 ──────────── T/2 ──────────── T        restart files written at T/2
    run 1:                      T/2 ──────────── T        started from them

The stock (the wind particles beyond the face, in levelGhostParticles) is written in the
restart files, and it must be: a restart does not draw it again (no Init), and the first push
after the restart needs the stock of the start of that step. So at T both runs must be equal,
bit for bit: E, B, n, V and the domain particles.

Same setup as inflow_steady_2d.py (inflow x-lower, open x-upper, y periodic), shorter.

Equal means: the same number of particles, and every value equal to round-off (fields 1e-12,
particles 1e-10). Not bit for bit: a restart stores the particles in another order (sorted),
so the deposits are summed in another order. The exact differences are printed. A stock lost or
drawn twice at the restart would give differences of 1e-2, not 1e-15.

--periodic: the same run without any physical face (all periodic), to see what a restart
gives without the inflow.
--functions: the face given as functions of y and t (n, Bz, vth), changing fast between T/2
and T: the restarted run must read them at the same times as run 0 (the time of the run, not
the time since the restart).

--order 1|2|3: interpolation order (default 1).

Usage:  mpirun -n 4 python3 inflow_restart_2d.py [--periodic | --functions] [--order N]
"""

import argparse

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

V0 = 0.5
VTH = 0.3
TIME_STEP = 0.005
N_STEPS = 40
T_RESTART = TIME_STEP * N_STEPS / 2
T_END = TIME_STEP * N_STEPS
OUT = "phare_outputs/hybrid_inflow_restart_2d"


FIELD_TOLERANCE = 1e-12
PARTICLE_TOLERANCE = 1e-10


LY = 32 * 0.2


def face_density(x, y, t):
    return 1.0 + 0.2 * np.cos(2 * np.pi * y / LY) + 2.0 * t + 0.0 * x


def face_bz(x, y, t):
    return 0.3 * np.sin(2 * np.pi * y / LY) + t + 0.0 * x


def face_vth(x, y, t):
    return VTH * (1.0 + t) + 0.0 * x


def simulation(diag_dir, restart_options, periodic, functions=False, order=1):
    ph.global_vars.sim = None
    boundaries = {
        "xlower": {
            "type": "super-magnetofast-hybrid-inflow",
            "velocity": [V0, 0.0, 0.0],
            "B": [1.0, 0.0, 0.0],
            "populations": {"protons": {"density": 1.0, "vth": [VTH] * 3}},
        },
        "xupper": {"type": "open"},
    }
    if functions:
        boundaries["xlower"]["B"] = [1.0, 0.0, face_bz]
        boundaries["xlower"]["populations"] = {
            "protons": {"density": face_density, "vth": [face_vth] * 3}
        }
    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        time_step_nbr=N_STEPS,
        cells=(40, 32),
        dl=(0.2, 0.2),
        interp_order=order,
        hyper_resistivity=0.01,
        domain_boundaries={} if periodic else boundaries,
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
        restart_options=restart_options,
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(1.0),
        by=const(0.0),
        bz=const(0.0),
        protons={
            "charge": 1,
            "density": const(1.0),
            "vbulkx": const(V0),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            "vthx": const(VTH),
            "vthy": const(VTH),
            "vthz": const(VTH),
            "nbr_part_per_cell": 50,
            "init": {"seed": 777},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)

    timestamps = np.array([T_END])
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    ph.ParticleDiagnostics(quantity="domain", population_name="protons", write_timestamps=timestamps)
    return sim


def sorted_particles(particles):
    """one row per particle (cell, delta, v, weight), rows sorted"""
    rows = np.column_stack(
        [particles.iCells, particles.deltas, particles.v, particles.weights]
    ).astype(float)
    return rows[np.lexsort(rows.T[::-1])]


def compare(dir0, dir1, label):
    from pyphare.pharesee.hierarchy.fromh5 import get_all_available_quantities_from_h5
    from pyphare.pharesee.hierarchy.patchdata import ParticleData

    h0 = get_all_available_quantities_from_h5(dir0, T_END)
    h1 = get_all_available_quantities_from_h5(dir1, T_END)
    assert set(h0.quantities()) == set(h1.quantities())

    compared, bitwise, failures = 0, 0, []
    worst_field = worst_particle = 0.0
    for p0, p1 in zip(h0.level(0).patches, h1.level(0).patches):
        assert p0.box == p1.box, f"patches differ: {p0.box} {p1.box}"
        for key, pd0 in p0.patch_datas.items():
            pd1 = p1.patch_datas[key]
            compared += 1
            if isinstance(pd0, ParticleData):
                # the restart may store the particles in another order: compare sorted sets
                a, b = sorted_particles(pd0.dataset), sorted_particles(pd1.dataset)
                if a.shape != b.shape:
                    failures.append(f"{key} {p0.box}: {len(a)} particles against {len(b)}")
                    continue
                diff = float(np.max(np.abs(a - b))) if a.size else 0.0
                worst_particle = max(worst_particle, diff)
                if diff > PARTICLE_TOLERANCE:
                    failures.append(f"{key} {p0.box}: particles differ by {diff}")
            else:
                diff = float(np.nanmax(np.abs(pd0.dataset[:] - pd1.dataset[:])))
                worst_field = max(worst_field, diff)
                if diff > FIELD_TOLERANCE:
                    failures.append(f"{key} {p0.box}: max difference {diff}")
            bitwise += diff == 0.0
    print(
        f"[measured] C5 restart ({label}): {compared} patch datas at t = {T_END}, "
        f"{bitwise} bit for bit; max difference fields {worst_field:.2e} (<= {FIELD_TOLERANCE}), "
        f"particles {worst_particle:.2e} (<= {PARTICLE_TOLERANCE}), same particle counts: "
        f"{not any('particles against' in f for f in failures)}"
    )
    assert not failures, "the restarted run differs:\n" + "\n".join(failures)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--periodic", action="store_true")
    parser.add_argument("--functions", action="store_true")
    parser.add_argument("--order", type=int, default=1, choices=(1, 2, 3))
    args = parser.parse_args()

    out = OUT + ("_periodic" if args.periodic else "") + ("_functions" if args.functions else "")
    out += f"_o{args.order}" if args.order > 1 else ""
    dir0, dir1 = f"{out}/run0", f"{out}/run1"
    restart_dir = f"{out}/restarts"

    sim = simulation(
        dir0, dict(dir=restart_dir, mode="overwrite", timestamps=[T_RESTART]), args.periodic,
        args.functions,
        args.order,
    )
    Simulator(sim).run().reset()

    sim = simulation(
        dir1, dict(dir=restart_dir, mode="overwrite", restart_time=T_RESTART), args.periodic,
        args.functions,
        args.order,
    )
    Simulator(sim).run().reset()

    if cpp.mpi_rank() == 0:
        label = "periodic, no inflow" if args.periodic else "inflow x-lower"
        label += ", face as functions of y, t" if args.functions else ""
        compare(dir0, dir1, label + (f", order {args.order}" if args.order > 1 else ""))


if __name__ == "__main__":
    startMPI()
    main()
