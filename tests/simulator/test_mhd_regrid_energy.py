"""A mesh that moves over a sheared flow conserves the total energy to round-off.

Without magnetic field each operation on the cells is exactly conservative: the total energy is
distributed over the new fine cells, the internal plus kinetic energy is averaged when they are
merged, and the fluxes are corrected at the level borders. A density blob carried by the sheared
flow drags the refined level along, so that cells are refined and merged all the time.
"""

import os
import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

cells = (32, 32)
time_step = 8e-4
time_step_nbr = 50
timestamps = [time_step, time_step * time_step_nbr]
shear_speed = 6.0


def uniform(value):
    return lambda x, y: value + 0.0 * x


def density(x, y):
    return 1.0 + 2.0 * np.exp(-((x - 0.5) ** 2 + (y - 0.5) ** 2) / 0.1**2)


def vx(x, y):
    return shear_speed * np.sin(2 * np.pi * y)


def config(diag_dir):
    sim = ph.Simulation(
        smallest_patch_size=8,
        time_step=time_step,
        time_step_nbr=time_step_nbr,
        cells=cells,
        dl=(1.0 / cells[0], 1.0 / cells[1]),
        refinement="tagging",
        tagging={
            "method": "lohner-per-direction",
            "quantities": {"rho": {"threshold": 0.2, "reltol": 0.01}},
        },
        refinement_limiter="minmod",
        clustering="berger",
        nesting_buffer=1,
        max_nbr_levels=2,
        max_mhd_level=2,
        eta=0.0,
        nu=0.0,
        gamma=5.0 / 3.0,
        reconstruction="Linear",
        limiter="VanLeer",
        riemann="Rusanov",
        mhd_timestepper="TVDRK2",
        model_options=["MHDModel"],
        strict=True,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
    )
    zero = uniform(0.0)
    ph.MHDModel(
        density=density,
        vx=vx,
        vy=zero,
        vz=zero,
        bx=zero,
        by=zero,
        bz=zero,
        p=uniform(1.0),
    )
    ph.MHDDiagnostics(quantity="Etot", write_timestamps=timestamps)
    return sim


class MHDRegridEnergyTest(SimulatorTest):
    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def test_total_energy_is_conserved_by_a_moving_mesh(self):
        diag_dir = "phare_outputs/mhd_regrid_energy"
        self.register_diag_dir_for_cleanup(diag_dir)
        Simulator(config(diag_dir)).run().reset()

        energy_file = os.path.join(diag_dir, "mhd_Etot.h5")

        def level_at(ilvl, time):
            return hierarchy_from(h5_filename=energy_file, times=time).level(ilvl, time)

        start, end = timestamps
        self.assertNotEqual(
            boxes(level_at(1, start)), boxes(level_at(1, end)), "the mesh did not move"
        )

        # level 0 spans the whole box, and under level 1 it holds the means of the fine cells
        energy_start = total_energy(level_at(0, start))
        energy_end = total_energy(level_at(0, end))
        round_off = 1e-7 if stored_in_float32(level_at(0, start)) else 1e-12
        self.assertLess(abs(energy_end / energy_start - 1), round_off)


def boxes(level):
    return {str(patch.box) for patch in level.patches}


def total_energy(level):
    energies = (patch.patch_datas["mhdEtot"] for patch in level.patches)
    return sum(
        pd.dataset[:][tuple(slice(n, -n) for n in pd.ghosts_nbr)].sum(dtype=np.float64)
        for pd in energies
    )


def stored_in_float32(level):
    return level.patches[0].patch_datas["mhdEtot"].dataset.dtype == np.float32


if __name__ == "__main__":
    unittest.main()
