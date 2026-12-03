#!/usr/bin/env python3
"""
Hybrid outflow with a damping layer: a restart gives the same run. 2D, root level, MPI.

    run 0:   t = 0 ──────────── T/2 ──────────── T        restart files written at T/2
    run 1:                      T/2 ──────────── T        started from them

Both x faces are open (outflow), the plasma drifts out through x-upper, and x-upper has a
damping layer (η and ν). The outflow keeps nothing between steps and the layer is read from the
input, so a restart has nothing of its own to save: at T both runs must be equal to round-off
(fields 1e-12, particles 1e-10; not bit for bit because a restart stores the particles in
another order). A layer lost at the restart (η, ν back to the bulk values) would change E far
above round-off.

Usage:  mpirun -n 4 python3 outflow_restart_2d.py
"""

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
OUT = "phare_outputs/hybrid_outflow_restart_2d"
LAYER = {"thickness": 8, "eta_max": 0.005, "nu_max": 0.003}  # ν dt (Σ4/dx²)² = 1.6 at the face

FIELD_TOLERANCE = 1e-12
PARTICLE_TOLERANCE = 1e-10


def simulation(diag_dir, restart_options):
    ph.global_vars.sim = None
    sim = ph.Simulation(
        smallest_patch_size=16,
        largest_patch_size=16,
        time_step=TIME_STEP,
        time_step_nbr=N_STEPS,
        cells=(40, 32),
        dl=(0.2, 0.2),
        interp_order=1,
        resistivity=0.001,
        hyper_resistivity=0.005,
        domain_boundaries={
            "xlower": {"type": "open"},
            "xupper": {"type": "open", "damping_layer": dict(LAYER)},
        },
        diag_options={"format": "phareh5", "options": {"dir": diag_dir, "mode": "overwrite"}},
        restart_options=restart_options,
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(1.0),
        by=const(0.3),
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
            "init": {"seed": 1357},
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


def compare(dir0, dir1):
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
        f"[measured] P6 restart (outflow both x faces, layer at x-upper): {compared} patch datas "
        f"at t = {T_END}, {bitwise} bit for bit; max difference fields {worst_field:.2e} "
        f"(<= {FIELD_TOLERANCE}), particles {worst_particle:.2e} (<= {PARTICLE_TOLERANCE})"
    )
    assert not failures, "the restarted run differs:\n" + "\n".join(failures)


def main():
    dir0, dir1 = f"{OUT}/run0", f"{OUT}/run1"
    restart_dir = f"{OUT}/restarts"

    sim = simulation(dir0, dict(dir=restart_dir, mode="overwrite", timestamps=[T_RESTART]))
    Simulator(sim).run().reset()

    sim = simulation(dir1, dict(dir=restart_dir, mode="overwrite", restart_time=T_RESTART))
    Simulator(sim).run().reset()

    if cpp.mpi_rank() == 0:
        compare(dir0, dir1)


if __name__ == "__main__":
    startMPI()
    main()
