#!/usr/bin/env python3
"""
The whistler waves of the smallest scales limit the time step of the hybrid model, and the
limiter of the Hall current (ElectronModel(hall_limiter=True)) removes that limit.

On a mesh of size dx, the fastest whistler has the frequency w = K |B| / (n dx^2) and the time
scheme amplifies it as soon as w dt > 2. With the stencils of the Hall term, for an in-plane B at
an angle a of the x axis:

    w = |k| |k . b| B/n    k = 2/dx (sin(kx dx/2), sin(ky dx/2))
                           b = (cos(a) cos(ky dx/2), sin(a) cos(kx dx/2))

(the cosines come from the averages of J from the edges to the nodes of B, and back). The largest value is
K = 4, for B along an axis. In 3D |k| has a third component, and b one more factor, cos(kz dz/2): for the B
of these tests the largest value is that of 2D, at kz = 0. The electrons are cold and the ions at rest, so that nothing moves but
the waves of the small out-of-plane field given at the start.
"""

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

cells, dx = 20, 0.2
seed_amplitude = 1e-6


def uniform(value):
    return lambda *x: value + 0.0 * x[0]


def as_function(value):
    return value if callable(value) else uniform(value)


def noise(amplitude):
    """A value at random in each half cell, the same on all the ranks and patches."""

    def at(*x):
        half_cells = sum(
            prime * np.floor(2 * xi / dx + 0.25) for prime, xi in zip((1, 57, 113), x)
        )
        return amplitude * (2 * np.modf(np.abs(np.sin(half_cells) * 43758.5453))[0] - 1)

    return at


def fastest_whistler(angle):
    """K for an in-plane B at this angle (radians) of the x axis."""
    half_phases = np.linspace(0, np.pi / 2, 201)
    kx, ky = np.meshgrid(half_phases, half_phases)
    k_dot_b = np.sin(kx) * np.cos(ky) * np.cos(angle)
    k_dot_b += np.sin(ky) * np.cos(kx) * np.sin(angle)
    return 4 * np.max(np.hypot(np.sin(kx), np.sin(ky)) * k_dot_b)


class HallLimiterTest(SimulatorTest):
    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def rms_change(self, name, **deck):
        initial, final = self.run_deck(name, **deck)
        return np.sqrt(np.mean((final - initial) ** 2))

    def run_deck(
        self,
        name,
        B,
        time_step,
        nbr_steps,
        density=1.0,
        thermal=0.0,
        ppc=400,
        seed=seed_amplitude,
        electrons=None,
        external_field=None,
        nbr_cells=None,
        **simulation,
    ):
        """The values of B at the start and at the end, all the levels and components together.
        B: the in-plane components, numbers or functions, and the out-of-plane one if it is not
        the seed."""
        ph.global_vars.sim = None
        ndim = simulation.pop("ndim", 2)
        sim = self.simulation(
            cells=nbr_cells or (cells,) * ndim,
            dl=(dx,) * ndim,
            time_step=time_step,
            time_step_nbr=nbr_steps,
            diag_options={
                "format": "phareh5",
                "options": {
                    "dir": f"phare_outputs/hall_limiter/{name}",
                    "mode": "overwrite",
                },
            },
            **{"hyper_resistivity": 0.0, **simulation},
        )
        evolved = B[:2]
        if external_field is not None:
            external_field()
            evolved = (0.0, 0.0)
        ph.MaxwellianFluidModel(
            **{name: as_function(b) for name, b in zip(("bx", "by"), evolved)},
            bz=B[2] if len(B) > 2 else noise(seed),
            protons={
                "density": as_function(density),
                **{f"vbulk{c}": uniform(0.0) for c in "xyz"},
                **{f"vth{c}": uniform(thermal) for c in "xyz"},
                "nbr_part_per_cell": ppc,
                "init": {"seed": 1337},
            },
        )
        ph.ElectronModel(closure="isothermal", **{"Te": 0.0, **(electrons or {})})
        final_time = nbr_steps * time_step
        ph.ElectromagDiagnostics(quantity="B", write_timestamps=[0.0, final_time])
        Simulator(sim).run().reset()

        run = Run(sim.diag_options["options"]["dir"])
        return [
            np.concatenate(
                [
                    patch.patch_datas[f"B{c}"].dataset[:].ravel()
                    for level in run.GetB(t, all_primal=False).levels(t).values()
                    for patch in level.patches
                    for c in "xyz"
                ]
            )
            for t in (0.0, final_time)
        ]


@ddt
class WhistlerBoundaryTest(HallLimiterTest):
    """Without the limiter: the measured boundary is w dt = 2, which is what K = 4 rests on."""

    time_step = 0.002

    def rms_after(self, whistler_number, angle, nbr_steps=25, **simulation):
        """whistler_number: w dt of the fastest whistler."""
        strength = whistler_number * dx**2 / (fastest_whistler(angle) * self.time_step)
        return self.rms_change(
            "boundary",
            B=(strength * np.cos(angle), strength * np.sin(angle)),
            time_step=self.time_step,
            nbr_steps=nbr_steps,
            **simulation,
        )

    @data(
        dict(angle=0.0),
        dict(angle=np.pi / 4),
        dict(angle=np.pi / 6),
        # 4 steps of the fine level in each step
        dict(
            angle=0.0,
            refinement_boxes={"L0": {"B0": [(5, 5), (14, 14)]}},
            nbr_steps=9,
        ),
        dict(angle=0.0, ndim=3, nbr_cells=(12, 10, 10), ppc=100),
        dict(angle=np.pi / 6, ndim=3, nbr_cells=(12, 10, 10), ppc=100),
    )
    def test_the_boundary_is_2(self, case):
        """The amplitude of the fastest wave is multiplied by 0.7 at 1.8 and 1.5 at 2.2."""
        self.assertLess(self.rms_after(1.8, **case), seed_amplitude)
        self.assertGreater(self.rms_after(2.2, **case), 1e2 * seed_amplitude)


def with_a_void(x, y):
    """A strip 50 times more tenuous than the rest."""
    in_the_plasma = 0.5 * (1 - np.tanh((np.abs(x - 0.5 * cells * dx) - 1.0) / 0.2))
    return 0.02 + 0.98 * in_the_plasma


@ddt
class LowDensityTest(HallLimiterTest):
    """Warm plasma next to a tenuous one where, without the limiter, w dt is 12: 6 times the
    boundary. The limiter brings it to 1, the budget, wherever n < 0.25 |B|."""

    B = np.array((np.cos(0.3), np.sin(0.3)))
    deck = dict(
        time_step=0.25 * dx**2 / 4,
        density=with_a_void,
        thermal=0.3,
        ppc=50,
    )

    def all_external(self):
        """B is all in the external field, but for the seed."""
        bx, by = self.B
        ph.UserDefinedExternalField(a0z=lambda x, y: bx * y - by * x)

    def rms_after(self, nbr_steps, hall_limiter, **deck):
        return self.rms_change(
            "low_density",
            B=self.B,
            nbr_steps=nbr_steps,
            electrons={"Te": 0.1, "density_floor": 0.01, "hall_limiter": hall_limiter},
            **{**self.deck, **deck},
        )

    def test_without_the_limiter_the_run_blows_up(self):
        """In 2 steps B1 is as large as B; at the 4th the ions would cross 2 cells, an error."""
        self.assertGreater(self.rms_after(2, hall_limiter=False), 0.5)

    @data(
        dict(),
        dict(refinement_boxes={"L0": {"B0": [(2, 5), (11, 14)]}}, hyper_resistivity=2e-4),
        dict(external=True),
    )
    def test_with_the_limiter_it_does_not(self, case):
        case = dict(case)
        if case.pop("external", False):
            case["external_field"] = self.all_external
        self.assertLess(self.rms_after(200, hall_limiter=True, **case), 0.05)

    def test_with_the_limiter_a_3d_run_does_not_blow_up(self):
        """B along no axis. w dt of the fastest whistler is over 12 without the limiter, at most 2 with it:
        the bound for any B and n in 2D and 3D, 1 where they are uniform. Without it the ions cross 2 cells
        at the third step, an error."""
        deck = dict(
            ndim=3,
            nbr_cells=(20, 10, 10),
            density=lambda x, y, z: with_a_void(x, y),
            ppc=20,
            B=(0.7, 0.5, lambda x, y, z: 0.5 + noise(seed_amplitude)(x, y, z)),
        )
        electrons = {"Te": 0.1, "density_floor": 0.01}
        without, limited = (
            self.rms_change(
                "low_density_3d",
                nbr_steps=nbr_steps,
                electrons={**electrons, "hall_limiter": hall_limiter},
                **{**self.deck, **deck},
            )
            for hall_limiter, nbr_steps in ((False, 2), (True, 100))
        )
        print(f"LIMITER 3D rms change of B: without, 2 steps {without:.3f}; with, 100 steps {limited:.4f}")
        self.assertGreater(without, 0.1)
        self.assertLess(limited, 0.05)

    @data(False, True)
    def test_the_limited_density_is_4_dt_B_over_dx2_on_all_levels(self, external):
        """In a uniform B this is a uniform floor of the density of the Hall term."""
        case = dict(
            B=self.B,
            density=0.02,
            time_step=self.deck["time_step"],
            nbr_steps=5,
            seed=1e-3,
            refinement_boxes={"L0": {"B0": [(5, 5), (14, 14)]}},
        )
        electrons = {"density_floor": 0.01, "hall_limiter": True}
        if external:
            case["external_field"] = self.all_external
        _, limited = self.run_deck("limited", electrons=electrons, **case)
        start, floored = self.run_deck(
            "floored", electrons={"density_floor": 0.25}, **case
        )
        self.assertGreater(np.max(np.abs(floored - start)), 5e-4)
        np.testing.assert_allclose(limited, floored, rtol=0, atol=2e-6)

    @data(dict(thermal=0.0, ppc=100), dict(thermal=0.3, ppc=50))
    def test_with_the_limiter_a_reversed_field_does_not_blow_up(self, ions):
        """B in the plane, with nulls and reversals 5 cells apart in a tenuous plasma. With
        Ve x B made on the edges of the mesh, the limiter did not prevent the crash of these two
        runs before 20 steps: Ve, large where B is 0, multiplied the B of the next edge."""
        k = 2 * np.pi / (cells * dx)
        B = (lambda x, y: np.sin(k * y), lambda x, y: 0.3 * np.sin(k * x))
        self.assertLess(
            self.rms_change(
                "reversal",
                B=B,
                time_step=self.deck["time_step"],
                nbr_steps=100,
                density=0.02,
                electrons={"Te": 0.0, "density_floor": 0.01, "hall_limiter": True},
                **ions,
            ),
            0.5,
        )

    def test_the_limited_hall_term_is_second_order_in_time(self):
        """Its B must be the one of the current predictor or corrector, not that of the start of
        the step. The limiter is on but the density is above the limited one."""
        k = 2 * np.pi / (cells * dx)
        B = (
            lambda x, y: 0.8 + 0.4 * np.sin(k * y),
            lambda x, y: 0.4 * np.sin(k * x),
            lambda x, y: 0.4 * np.cos(k * x) + 0.4 * np.sin(k * y),
        )
        coarse, medium, fine = (
            self.run_deck(
                "time_order",
                B=B,
                time_step=0.16 / nbr_steps,
                nbr_steps=nbr_steps,
                density=2.0,
                ppc=100,
                electrons={"hall_limiter": True},
            )[1]
            for nbr_steps in (16, 32, 64)
        )
        order = np.log2(np.std(coarse - medium) / np.std(medium - fine))
        self.assertAlmostEqual(order, 2.0, delta=0.2)


if __name__ == "__main__":
    import unittest

    unittest.main()
