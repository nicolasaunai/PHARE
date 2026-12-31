import unittest
import warnings
from unittest import mock

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare.pharein import global_vars
from pyphare.pharein.hybrid_time_step import (
    check_dissipation,
    damping_layers_dissipation_number,
    dissipation_number_range,
    warn_if_dissipation_may_blow_up,
)
from pyphare.simulator.simulator import Simulator

dt, dl = 0.001, 0.1


def declare_simulation(ndim=2, **kwargs):
    global_vars.sim = None
    settings = dict(
        time_step=dt,
        time_step_nbr=10,
        cells=(20,) * ndim,
        dl=(dl,) * ndim,
        hyper_resistivity=0.0,
    )
    return ph.Simulation(**{**settings, **kwargs})


NOVEMBER = dict(dl=(0.2, 0.2), time_step=0.005)


def damped_outflow(**layer):
    return {
        "xlower": {"type": "open"},
        "xupper": {"type": "open", "damping_layer": {"thickness": 5, **layer}},
    }


def limiter_coefficient(**kwargs):
    electrons = ph.ElectronModel(closure="isothermal", hall_limiter=True, **kwargs)
    return dict(electrons.dict_path())["electrons/hall_limiter_coefficient"]


@ddt
class HallLimiterCoefficientTest(unittest.TestCase):
    def tearDown(self):
        global_vars.sim = None

    @data(1, 2, 3)
    def test_is_4_dt_over_dx2_in_any_dimension(self, ndim):
        declare_simulation(ndim)
        self.assertAlmostEqual(limiter_coefficient(), 0.4)

    def test_takes_the_smallest_cell_size(self):
        declare_simulation(3, dl=(0.2, 0.1, 0.4))
        self.assertAlmostEqual(limiter_coefficient(), 0.4)

    def test_does_not_depend_on_the_levels(self):
        declare_simulation(refinement_boxes={"L0": {"B0": [(5, 5), (14, 14)]}})
        self.assertAlmostEqual(limiter_coefficient(), 0.4)

    def test_is_off_by_default(self):
        declare_simulation()
        paths = dict(ph.ElectronModel(closure="isothermal").dict_path())
        self.assertEqual(paths["electrons/hall_limiter_coefficient"], 0.0)

    def test_is_off_if_the_run_makes_no_step(self):
        declare_simulation(time_step_nbr=0)
        self.assertEqual(limiter_coefficient(), 0.0)

    @data(1, 0.4, None, "on")
    def test_the_option_is_a_boolean(self, hall_limiter):
        declare_simulation()
        with self.assertRaises(ValueError):
            ph.ElectronModel(closure="isothermal", hall_limiter=hall_limiter)

    def test_refuses_an_adaptive_time_step(self):
        declare_simulation(
            time_step={"mode": "adaptive", "cfl_wave": 0.5},
            time_step_nbr=None,
            final_time=1.0,
        )
        with self.assertRaises(ValueError):
            limiter_coefficient()


@ddt
class DissipationTest(unittest.TestCase):
    """The number is dt (eta S + nu f S^2), S = sum 4/dx^2."""

    S = 800.0  # 2 x 4 / 0.1^2

    def tearDown(self):
        global_vars.sim = None

    def declare_run(
        self, b=(1.0, 0.0, 0.0), populations=None, external_field=None, **kwargs
    ):
        sim = declare_simulation(**kwargs)
        if external_field is not None:
            external_field()
        ph.MaxwellianFluidModel(*b, **(populations or {"protons": {}}))
        return sim

    @data(
        (dict(resistivity=1.0), 0.8),
        (dict(resistivity=1.0, ndim=1), 0.4),
        (dict(resistivity=1.0, ndim=3), 1.2),
        (dict(resistivity=1.0, dl=(0.1, 0.2)), 0.5),
        (dict(hyper_resistivity=0.001), 0.64),
        (dict(resistivity=1.0, hyper_resistivity=0.001), 1.44),
    )
    @unpack
    def test_number_on_level_0(self, deck, expected):
        for number in dissipation_number_range(self.declare_run(**deck)):
            self.assertAlmostEqual(number, expected)

    @data(("resistivity", 1.0, 0.8), ("hyper_resistivity", 0.0001, 0.064 * 4**2))
    @unpack
    def test_number_on_the_finest_level(self, term, value, expected):
        """dt/4 and dx/2 on each level: constant for eta, 4 times larger for nu."""
        boxes = {"L0": {"B0": [(5, 5), (14, 14)]}, "L1": {"B0": [(14, 14), (25, 25)]}}
        sim = self.declare_run(refinement_boxes=boxes, **{term: value})
        for number in dissipation_number_range(sim):
            self.assertAlmostEqual(number, expected)

    def test_spatial_hyper_resistivity_takes_the_total_field_and_the_density(self):
        def density(x, y):
            return np.where(x < 1.0, 0.7, 0.2)

        def uniform_external_field():
            ph.UserDefinedExternalField(a0z=lambda x, y: 2.0 * y)

        sim = self.declare_run(
            b=(1.0, 4.0, 12.0),  # |B| = 13 with the external field
            populations={
                "protons": {"density": density},
                "alphas": {"density": 0.1, "charge": 2.0, "mass": 4.0},
            },
            external_field=uniform_external_field,
            hyper_resistivity=1e-4,
            hyper_mode="spatial",
            refinement_boxes={"L0": {"B0": [(5, 5), (14, 14)]}},  # f/4 balances the 4
        )
        smallest, largest = dissipation_number_range(sim)
        self.assertAlmostEqual(smallest, 0.064 * (13 / 1.0 + 1))
        self.assertAlmostEqual(largest, 0.064 * (13 / 0.5 + 1))

    def test_the_mantle_of_a_planet_counts_alone_on_every_level(self):
        planet = dict(center=(1.0, 1.0), radius=0.5)
        boxes = {"L0": {"B0": [(2, 2), (17, 17)]}}
        for mantle_resistivity, expected in ((1.25, 1.0), (0.1, 0.8)):
            sim = self.declare_run(resistivity=1.0, refinement_boxes=boxes)
            ph.Planet(**planet, mantle_resistivity=mantle_resistivity)
            for number in dissipation_number_range(sim):
                self.assertAlmostEqual(number, expected)

        sim = self.declare_run(resistivity=1.0)
        ph.Planet(**planet)
        self.assertAlmostEqual(dissipation_number_range(sim)[1], 0.8)

    def test_spatial_hyper_resistivity_does_not_act_in_a_planet_with_an_interior(self):
        def strong_inside(x, y):
            return np.where(np.hypot(x - 1.0, y - 1.0) < 0.45, 50.0, 0.9)

        for interior, expected in (({"core_radius": 0.5}, 1.9), ({}, 51.0)):
            sim = self.declare_run(
                b=(strong_inside, 0.0, 0.0),
                populations={"protons": {"density": 0.9}},
                hyper_resistivity=1e-4,
                hyper_mode="spatial",
            )
            ph.Planet(center=(1.0, 1.0), radius=0.5, **interior)
            self.assertAlmostEqual(dissipation_number_range(sim)[1], 0.064 * expected)

    def test_the_initial_state_is_not_read_without_hyper_resistivity(self):
        """On a large domain it takes minutes"""

        def never_read(x, y):
            raise AssertionError

        sim = self.declare_run(b=(1.0, 0.0, 0.0), resistivity=1.0, hyper_mode="spatial")
        sim.model.model_dict["bx"] = never_read
        for number in dissipation_number_range(sim):
            self.assertAlmostEqual(number, 0.8)

    @data(
        (dict(resistivity=0.5), dict(eta_max=1.0), 0.4 + 0.8),
        (dict(hyper_resistivity=0.001), dict(nu_max=0.002), 0.64 + 1.28),
        (dict(hyper_resistivity=0.001), dict(eta_max=1.0, nu_max=0.002), 0.64 + 0.8 + 1.28),
        # November 2026: blew up in 55 steps, and held 2000 with half of this nu or none of it
        (dict(NOVEMBER, hyper_resistivity=0.01), dict(eta_max=0.5), 2.0 + 0.5),
        (dict(NOVEMBER, hyper_resistivity=0.005), dict(eta_max=0.5), 1.0 + 0.5),
        (dict(NOVEMBER), dict(eta_max=0.5), 0.5),
    )
    @unpack
    def test_a_damping_layer_adds_to_the_plasma_at_its_face(self, deck, layer, expected):
        sim = self.declare_run(**deck, domain_boundaries=damped_outflow(**layer))
        self.assertAlmostEqual(damping_layers_dissipation_number(sim), expected)

    def test_the_hyper_resistivity_of_a_damping_layer_takes_the_field_at_the_face(self):
        """In mode 'spatial'. |B| = 1 at the damped face, 3 elsewhere"""
        sim = self.declare_run(
            b=(lambda x, y: np.where(x > 1.9, 1.0, 3.0), 0.0, 0.0),
            populations={"protons": {"density": 0.9}},
            hyper_mode="spatial",
            domain_boundaries=damped_outflow(nu_max=0.001),
        )
        self.assertAlmostEqual(damping_layers_dissipation_number(sim), 0.64 * (1 / 1.0 + 1))

    def test_a_damping_layer_above_the_boundary_warns_and_is_not_refused(self):
        sim = self.declare_run(domain_boundaries=damped_outflow(eta_max=3.0))
        with self.assertWarnsRegex(UserWarning, "reaches 2.4,.*damping layer"):
            warn_if_dissipation_may_blow_up(sim)
        check_dissipation(sim)

    def test_warns_then_refuses_a_too_resistive_mantle(self):
        def run_with(number):
            sim = self.declare_run()
            mantle_resistivity = number / (dt * self.S)
            ph.Planet(center=(1.0, 1.0), radius=0.5, mantle_resistivity=mantle_resistivity)
            return sim

        with self.assertWarnsRegex(UserWarning, "1.99"):
            warn_if_dissipation_may_blow_up(run_with(1.99))
        check_dissipation(run_with(1.99))
        with self.assertRaisesRegex(ValueError, "2.01"):
            check_dissipation(run_with(2.01))

    def test_accepts_a_number_within_the_budget(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warn_if_dissipation_may_blow_up(self.declare_run(resistivity=0.99 / (dt * self.S)))

    @data(1.01, 1.99)
    def test_warns_between_the_budget_and_the_boundary(self, number):
        sim = self.declare_run(resistivity=number / (dt * self.S))
        with self.assertWarnsRegex(UserWarning, f"{number:.3g}"):
            warn_if_dissipation_may_blow_up(sim)
        check_dissipation(sim)

    def test_refuses_a_number_above_the_boundary(self):
        with self.assertRaisesRegex(ValueError, "2.01"):
            check_dissipation(self.declare_run(resistivity=2.01 / (dt * self.S)))

    def test_round_off_does_not_refuse_a_number_on_the_boundary(self):
        sim = self.declare_run(resistivity=2.0 * (1 + 1e-14) / (dt * self.S))
        self.assertGreater(dissipation_number_range(sim)[0], 2.0)
        check_dissipation(sim)

    def test_accepts_a_run_of_no_step(self):
        sim = self.declare_run(resistivity=100.0, time_step_nbr=0)
        check_dissipation(sim)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warn_if_dissipation_may_blow_up(sim)

    def test_is_done_before_the_run(self):
        """before anything compiled is loaded"""
        sim = self.declare_run(resistivity=100.0)
        ph.ElectronModel(closure="isothermal")
        with self.assertRaisesRegex(ValueError, "would blow up"):
            Simulator(sim).run()

    @data("run", "initialize", "advance", "cpp_initialize", "setup")
    def test_warns_whichever_way_the_script_drives_the_run(self, first_call):
        sim = self.declare_run(domain_boundaries=damped_outflow(eta_max=3.0))
        ph.ElectronModel(closure="isothermal")
        stop = mock.patch("pyphare.simulator.simulator.startMPI", side_effect=RuntimeError("stop"))
        with stop, warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with self.assertRaisesRegex(ValueError, "Simulator.setup"):
                getattr(Simulator(sim), first_call)()
        self.assertEqual(sum("reaches 2.4" in str(w.message) for w in caught), 1)


if __name__ == "__main__":
    unittest.main()
