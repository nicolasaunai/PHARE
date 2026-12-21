#!/usr/bin/env python3
#
# A slab of plasma with cold ions and isothermal electrons expands into vacuum on both sides. B = 0:
# the electron pressure alone pulls the ions out. With s the distance to the initial edge (s > 0 in
# the vacuum) and c_s = sqrt(Te / m) the ion sound speed, the exact solution is the self-similar fan
# (Gurevich, Pariiskaya & Pitaevskii 1966, Sov. Phys. JETP 22, 449)
#
#     n = n0 exp(-(1 + s / (c_s t))),     u = c_s + s / t,     s > -c_s t
#
# It holds while the two rarefactions have not met in the middle of the slab. It is compared
#
#   - down to the density floor of Ohm's law: more tenuous ions feel a weaker field;
#   - on the vacuum side (s > 0) only. Behind, where n > n0/e, the ions drift slowly through the
#     grid and are so cold that a grid-scale noise grows: 10 to 20 % on n, less with warmer ions,
#     not less with more particles, as in the finite-grid instability of cold ions in hybrid codes
#     (Rambo 1995, J. Comput. Phys. 118, 152).
#
# The box holds empty cells for most of the run: this is also the test that a run survives them. It
# does not test the value of the field below the floor (nothing comes back from there to the fan):
# the unit tests of the pressure term and of the electrons do.
#

import unittest

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI
from tests.simulator import SimulatorTest

ph.NO_GUI()

diag_dir = "phare_outputs/vacuum_expansion_1d"

cells = 600
dx = 0.1
box_length = cells * dx
slab_half_width = 8.0
time_step = 0.01
final_time = 5.0
mid_time = 2.0  # there are still empty cells

n0 = 1.0
Te = 1.0
ion_vth = 0.1  # Ti / Te = 0.01: the ions add 3 Ti / 2 Te = 1.5 % at most to c_s
sound_speed = np.sqrt(Te)
density_floor = 0.05


def config(seed=1966):
    def density(x):
        return np.where(np.abs(x - box_length / 2) < slab_half_width, n0, 0.0)

    def zero(x):
        return 0.0 * x

    def vth(x):
        return 0.0 * x + ion_vth

    sim = ph.Simulation(
        time_step=time_step,
        final_time=final_time,
        cells=cells,
        dl=dx,
        largest_patch_size=50,  # patches without any ion
        resistivity=0.0,
        hyper_resistivity=0.0,
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
    )
    ph.MaxwellianFluidModel(
        bx=zero,
        by=zero,
        bz=zero,
        protons={
            "charge": 1,
            "density": density,
            "vbulkx": zero,
            "vbulky": zero,
            "vbulkz": zero,
            "vthx": vth,
            "vthy": vth,
            "vthz": vth,
            "nbr_part_per_cell": 1600,
            "init": {"seed": seed},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=Te, density_floor=density_floor)
    timestamps = [0.0, mid_time, final_time]
    for quantity in ["E", "B"]:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=timestamps)
    for quantity in ["charge_density", "bulkVelocity"]:
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=timestamps)
    return sim


def open_h5(filename):
    import h5py

    return h5py.File(f"{diag_dir}/{filename}.h5", "r")


def patches_at(h5_file, time):
    return h5_file["t"][f"{time:.10f}"]["pl0"].values()


def on_domain_nodes(filename, dataset, time):
    """a node-centred quantity on the nodes of the periodic domain, each node once"""
    values = np.full(cells, np.nan)
    with open_h5(filename) as h5_file:
        for patch in patches_at(h5_file, time):
            first, last = patch.attrs["lower"][0], patch.attrs["upper"][0]
            data = patch[dataset][()].astype(np.float64)
            nbr_ghosts = (data.size - (last - first + 2)) // 2
            values[first : last + 1] = data[nbr_ghosts : nbr_ghosts + last - first + 1]
    return values


def rms(values):
    return np.sqrt(np.mean(values**2))


class VacuumExpansion1D(SimulatorTest):
    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def test_expansion_follows_the_self_similar_fan(self):
        self.register_diag_dir_for_cleanup(diag_dir)
        Simulator(config()).run().reset()

        cpp.mpi_barrier()  # before the assertions, so a failure on rank 0 cannot skip it
        if cpp.mpi_rank() == 0:
            self.check_everything_is_finite()
            self.check_mass_is_conserved()
            self.check_fan()

    def check_everything_is_finite(self):
        """ghost nodes included"""
        for filename in ("EM_E", "EM_B", "ions_charge_density", "ions_bulkVelocity"):
            with open_h5(filename) as h5_file:
                for time in (0.0, mid_time, final_time):
                    for patch in patches_at(h5_file, time):
                        for name, data in patch.items():
                            self.assertTrue(
                                np.isfinite(data[()]).all(), f"{name} t={time}"
                            )

        n = on_domain_nodes("ions_charge_density", "charge_density", mid_time)
        self.assertGreater(np.count_nonzero(n == 0), 0)

    def check_mass_is_conserved(self):
        mass = [
            on_domain_nodes("ions_charge_density", "charge_density", t).sum()
            for t in (0.0, final_time)
        ]
        self.assertAlmostEqual(mass[1] / mass[0], 1.0, delta=1e-6)

    def check_fan(self):
        n = on_domain_nodes("ions_charge_density", "charge_density", final_time)
        u = on_domain_nodes("ions_bulkVelocity", "bulkVelocity_x", final_time)

        distance_to_middle = np.arange(cells) * dx - box_length / 2
        outward_u = u * np.sign(distance_to_middle)
        s = np.abs(distance_to_middle) - slab_half_width
        fan_n = n0 * np.exp(-(1 + s / (sound_speed * final_time)))
        fan_u = sound_speed + s / final_time

        fan = (s > 0) & (fan_n > 1.1 * density_floor)
        log_n_error = np.log(n[fan] / fan_n[fan])
        u_error = (outward_u[fan] - fan_u[fan]) / sound_speed
        print(
            f"fan: {fan.sum()} nodes, ln(n) mean {log_n_error.mean():+.4f} rms {rms(log_n_error):.4f}, "
            f"u/c_s mean {u_error.mean():+.4f} rms {rms(u_error):.4f}"
        )
        # over 12 seeds: means within 0.013 and -0.010 (the 1.5 % on c_s and the finite cell), rms up
        # to 0.033 and 0.032 (particle noise). A c_s wrong by 5 % moves the mean of ln(n) by 0.05
        self.assertLess(np.abs(log_n_error.mean()), 0.03)
        self.assertLess(rms(log_n_error), 0.06)
        self.assertLess(np.abs(u_error.mean()), 0.03)
        self.assertLess(rms(u_error), 0.05)


if __name__ == "__main__":
    startMPI()
    unittest.main()
