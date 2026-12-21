#!/usr/bin/env python3
"""
A warm plasma at rest in a line dipole, with a refined level around the dipole.

A uniform Maxwellian is an equilibrium of any static magnetic field: the exact B1 is 0. The
particle noise makes an E = -V x B0, hence a B1 that must

* scale as 1 / sqrt(particles per cell),
* stay at the level it saturates at,
* have no part common to two seeds: such a part would be a force of the scheme (a curl of B0 in
  the current, a B0 that differs between the levels...), hidden under the noise of one run.

The hyper-resistivity is needed: B0 jumps by twice its core value over one cell on the circle
r = radius of the dipole, and without dissipation B1 grows there from the noise until the run dies
(t = 0.52, the same with half the time step; a smooth core of the same strength is stable). This
is a limit of the Hall term on a field that varies over one cell, which this test does not cover.

B1 is measured on the refined level only, and up to t = 2: the corners of a box of reflecting walls
slowly empty, with or without an external field, and B grows there.
"""

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

cells, dl = (40, 40), (0.4, 0.4)
time_step, nbr_steps = 0.004, 500
strength = 10.0  # equatorial field strength / r^2
times = time_step * nbr_steps * np.array([0.25, 0.5, 0.75, 1.0])
few_particles, many_particles = 25, 100


def uniform(value):
    return lambda x, y: value + 0.0 * x


def run(ppc, seed):
    ph.global_vars.sim = None
    diag_dir = f"phare_outputs/hybrid_external_field/noise_{ppc}_{seed}"
    ph.Simulation(
        time_step=time_step,
        time_step_nbr=nbr_steps,
        cells=cells,
        dl=dl,
        hyper_resistivity=0.002,
        refinement_boxes={"L0": {"B0": [(12, 12), (27, 27)]}},
        domain_boundaries={
            f"{direction}{side}": {"type": "reflective"}
            for direction in "xy"
            for side in ("lower", "upper")
        },
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
    )
    ph.DipoleExternalField(
        position=(8.0, 8.0), moment=(0.0, -2.0 * np.pi * strength), radius=1.5
    )
    ph.MaxwellianFluidModel(
        protons={
            "charge": 1,
            "density": uniform(1.0),
            **{f"vbulk{c}": uniform(0.0) for c in "xyz"},
            **{f"vth{c}": uniform(0.3) for c in "xyz"},
            "nbr_part_per_cell": ppc,
            "init": {"seed": seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=0.1)
    ph.ElectromagDiagnostics(quantity="B1", write_timestamps=times)
    Simulator(ph.global_vars.sim).run().reset()
    return Run(diag_dir)


def evolved_field(run, time):
    """B1 on the domain nodes of the refined level, whose patches are the same in all the runs."""
    level = run.GetB1(time, all_primal=False).levels(time)[1]
    patches = sorted(level.patches, key=lambda patch: tuple(patch.box.lower))
    return np.concatenate(
        [
            pd.dataset[:][tuple(slice(g, -g) for g in pd.ghosts_nbr)].ravel()
            for patch in patches
            for pd in patch.patch_datas.values()
        ]
    )


def rms(values):
    return np.sqrt(np.mean(values**2))


def main():
    startMPI()
    runs = {
        (ppc, seed): run(ppc, seed)
        for ppc in (few_particles, many_particles)
        for seed in (1, 2)
    }
    if cpp.mpi_rank() != 0:
        return

    B1 = {key: [evolved_field(run, t) for t in times] for key, run in runs.items()}
    noise = {
        ppc: [np.mean([rms(B1[ppc, seed][i]) for seed in (1, 2)]) for i in range(4)]
        for ppc in (few_particles, many_particles)
    }
    ratio = np.mean(noise[few_particles]) / np.mean(noise[many_particles])
    growth = {ppc: values[-1] / values[1] for ppc, values in noise.items()}
    common = {
        ppc: [
            np.mean(a * b) / (rms(a) * rms(b)) for a, b in zip(B1[ppc, 1], B1[ppc, 2])
        ]
        for ppc in noise
    }
    print("rms of B1", {ppc: np.round(values, 5) for ppc, values in noise.items()})
    print("ratio", ratio, "growth", growth)
    print("correlation of two seeds", {p: np.round(c, 3) for p, c in common.items()})

    expected_ratio = np.sqrt(many_particles / few_particles)
    assert abs(ratio / expected_ratio - 1.0) < 0.15
    for ppc in noise:
        assert growth[ppc] < 1.25
        # the share of the energy of B1 that two seeds have in common
        assert abs(np.mean(common[ppc])) < 0.15


if __name__ == "__main__":
    main()
