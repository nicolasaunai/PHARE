#!/usr/bin/env python3
"""
The hybrid model with an external field B0: it evolves B1 = B - B0, while the ions and Ohm's
law see B0 + B1 and the current is curl B1.
"""

import shutil
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ddt import data, ddt, unpack

import pyphare.pharein as ph
from pyphare.pharesee.hierarchy import hierarchy_from
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()


def reflective_faces(directions):
    return {
        f"{direction}{side}": {"type": "reflective"}
        for direction in directions
        for side in ("lower", "upper")
    }


reflective_box = reflective_faces("xy")


def population(density, ppc=20, bulk=(0.0, 0.0, 0.0), thermal=0.3, charge=1, mass=1):
    def as_function(value):
        return value if callable(value) else lambda *x: value + 0.0 * x[0]

    return {
        "charge": charge,
        "mass": mass,
        "density": as_function(density),
        **{f"vbulk{c}": as_function(v) for c, v in zip("xyz", bulk)},
        **{f"vth{c}": as_function(thermal) for c in "xyz"},
        "nbr_part_per_cell": ppc,
        "init": {"seed": 1337},
    }


def total_of(evolved, external):
    """The functions of B0 + B1, from those of the components of each."""

    def component(b1, b0):
        return lambda *x: b1(*x) + b0(*x)

    return [component(b1, b0) for b1, b0 in zip(evolved, external)]


class HybridExternalFieldTest(SimulatorTest):
    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def declare_deck(
        self,
        name,
        populations,
        b=None,
        external_field=None,
        Te=0.1,
        diag_format="phareh5",
        **simulation,
    ):
        """b: the functions given to the model."""
        ph.global_vars.sim = None
        sim = self.simulation(
            diag_options={
                "format": diag_format,
                "options": {
                    "dir": f"phare_outputs/hybrid_external_field/{name}",
                    "mode": "overwrite",
                },
            },
            **simulation,
        )
        if external_field is not None:
            external_field()
        magnetic = {} if b is None else dict(zip(("bx", "by", "bz"), b))
        ph.MaxwellianFluidModel(**magnetic, **populations)
        ph.ElectronModel(closure="isothermal", Te=Te)
        return sim

    def run_deck(
        self,
        name,
        dumped_steps,
        em_quantities=("E", "B"),
        particles=(),
        **deck,
    ):
        """Runs to the last of dumped_steps and gives the files and their times."""
        sim = self.declare_deck(name, time_step_nbr=dumped_steps[-1], **deck)
        times = deck["time_step"] * np.array(dumped_steps)
        for quantity in em_quantities:
            ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=times)
        ph.FluidDiagnostics(quantity="bulkVelocity", write_timestamps=times)
        for pop in particles:
            ph.ParticleDiagnostics(
                quantity="domain", population_name=pop, write_timestamps=times
            )
        Simulator(sim).run().reset()
        return Run(sim.diag_options["options"]["dir"]), times

    def last_state(self, name, **deck):
        """E, B, n and V in memory after the last step, in double precision (the files are in
        single): the nodes and the values of each patch, by quantity, level and box."""
        simulator = Simulator(self.declare_deck(name, **deck)).run()
        vectors = ("EM_E", "EM_B", "bulkVelocity")
        state = {}
        for quantity in ("density", *(f"{v}_{c}" for v in vectors for c in "xyz")):
            hierarchy = hierarchy_from(simulator=simulator, qty=quantity)
            for ilvl, level in hierarchy.levels().items():
                for patch in level.patches:
                    (field,) = patch.patch_datas.values()
                    nodes = field.meshgrid() if field.box.ndim > 1 else (field.x,)
                    key = (quantity, ilvl, str(patch.box))
                    state[key] = (nodes, np.array(field.dataset[:]))
        simulator.reset()
        return state

    def assert_same_state(self, state, expected, atol, inside=(-np.inf, np.inf)):
        """inside: the coordinates between which the nodes are compared."""
        self.assertEqual(state.keys(), expected.keys())
        self.assertEqual({ilvl for _, ilvl, _ in state}, {0, 1})
        lower, upper = inside
        for key, (nodes, values) in state.items():
            kept = np.all([(x > lower) & (x < upper) for x in nodes], axis=0)
            np.testing.assert_allclose(
                values[kept],
                expected[key][1][kept],
                rtol=0,
                atol=atol,
                err_msg=str(key),
            )


@ddt
class SplitEqualsTotalTest(HybridExternalFieldTest):
    """The same total field given as B0 + B1 and as B alone."""

    @data(
        dict(resistivity=0.0),
        dict(resistivity=0.02, hyper_resistivity=1e-3),
        dict(resistivity=0.02, second_population=True),
        dict(resistivity=0.0, hyper_resistivity=1e-3, hyper_mode="spatial"),
    )
    def test_two_steps_in_a_linear_field(self, case):
        """B0 = a (y, x): curl and divergence free, on the grid as well since the differences
        of a linear field are exact. The split and the plain runs must then agree to
        round-off, away from the faces where their ghosts differ."""
        a = 0.2
        case = dict(case)
        second_population = case.pop("second_population", False)

        def b0x(x, y):
            return a * y

        def b0y(x, y):
            return a * x

        def zero(x, y):
            return 0.0 * x

        def b1x(x, y):
            return 0.1 * np.sin(1.3 * y)

        def b1y(x, y):
            return 0.2 * np.cos(0.9 * x)

        def b1z(x, y):
            return 0.3 + 0.1 * np.sin(x + 0.7 * y)

        def density(x, y):
            return 1.0 + 0.3 * np.sin(0.8 * x) * np.cos(0.6 * y)

        populations = {"protons": population(density, bulk=(0.3, -0.2, 0.1))}
        if second_population:
            populations["alphas"] = population(
                0.1, bulk=(-0.2, 0.0, 0.3), charge=2, mass=4
            )
        # a step moves information by 5 cells at most in each of its 3 field updates
        dl, nbr_cells = 0.2, 60
        deck = dict(
            populations=populations,
            cells=(nbr_cells, nbr_cells),
            dl=(dl, dl),
            time_step=0.001,
            time_step_nbr=2,
            domain_boundaries=reflective_box,
            refinement_boxes={"L0": {"B0": [(24, 24), (35, 35)]}},
            **case,
        )
        evolved, external = (b1x, b1y, b1z), (b0x, b0y, zero)
        expected = self.last_state(
            "linear_total", b=total_of(evolved, external), **deck
        )
        state = self.last_state(
            "linear_split",
            b=evolved,
            external_field=partial(
                ph.UserDefinedExternalField, a0z=lambda x, y: 0.5 * a * (y**2 - x**2)
            ),
            **deck,
        )
        margin = 20 * dl
        self.assert_same_state(
            state, expected, atol=1e-11, inside=(margin, nbr_cells * dl - margin)
        )

    @data((1, 0.0), (2, 0.0), (2, 0.02))
    @unpack
    def test_wave_in_a_uniform_field(self, ndim, resistivity):
        """100 steps in a periodic box, with a refined level. B0 along what a curl gives: y and
        z in 1D."""
        length, nbr_cells = 16.0, 40
        k = 2 * np.pi / length

        def wave(amplitude, phase):
            return lambda *x: amplitude * np.cos(k * sum(x) + phase)

        def uniform(value):
            return lambda *x: value + 0.0 * x[0]

        if ndim == 1:
            external = [uniform(0.0), uniform(0.4), uniform(-0.6)]
            evolved = [uniform(0.7), wave(0.1, 0.0), wave(0.1, 1.0)]
            potential = dict(a0y=lambda x: -0.6 * x, a0z=lambda x: -0.4 * x)
            boxes = {"L0": {"B0": [(12,), (27,)]}}
        else:
            external = [uniform(0.8), uniform(-0.5), uniform(0.6)]
            evolved = [wave(0.1, 0.0), wave(-0.1, 0.0), wave(0.1, 1.0)]
            potential = dict(
                a0y=lambda x, y: 0.6 * x, a0z=lambda x, y: 0.8 * y + 0.5 * x
            )
            boxes = {"L0": {"B0": [(12, 12), (27, 27)]}}

        deck = dict(
            populations={"protons": population(1.0)},
            cells=(nbr_cells,) * ndim,
            dl=(length / nbr_cells,) * ndim,
            time_step=0.002,
            time_step_nbr=100,
            refinement_boxes=boxes,
            resistivity=resistivity,
        )
        expected = self.last_state(
            f"uniform_total_{ndim}d", b=total_of(evolved, external), **deck
        )
        state = self.last_state(
            f"uniform_split_{ndim}d",
            b=evolved,
            external_field=partial(ph.UserDefinedExternalField, **potential),
            **deck,
        )
        self.assert_same_state(state, expected, atol=1e-10)


@ddt
class DipoleTest(HybridExternalFieldTest):
    dipole_strength = 20.0  # By = strength / r^2 on the equator (y = y_dipole)
    northward = (0.0, -2.0 * np.pi * dipole_strength)

    def cold_deck(self, **kwargs):
        return {
            **dict(
                populations={"protons": population(1.0, ppc=10, thermal=0.0)},
                Te=0.0,
                cells=(40, 40),
                dl=(0.4, 0.4),
                time_step=0.001,
                domain_boundaries=reflective_box,
                refinement_boxes={"L0": {"B0": [(10, 10), (29, 29)]}},
                external_field=partial(
                    ph.DipoleExternalField,
                    position=(8.0, 8.0),
                    moment=self.northward,
                    radius=2.0,
                ),
            ),
            **kwargs,
        }

    def cold_deck_3d(self, **kwargs):
        """Half as many cells per direction, for the same box and the same places."""
        return self.cold_deck(
            populations={"protons": population(1.0, ppc=2, thermal=0.0)},
            cells=(20, 20, 20),
            dl=(0.8, 0.8, 0.8),
            domain_boundaries=reflective_faces("xyz"),
            refinement_boxes={"L0": {"B0": [(5, 5, 5), (14, 14, 14)]}},
            external_field=partial(
                ph.DipoleExternalField,
                position=(8.0, 8.0, 8.0),
                moment=(0.0, 0.0, -4.0 * np.pi * self.dipole_strength),
                radius=2.0,
            ),
            **kwargs,
        )

    @data(2, 3)
    def test_cold_plasma_at_rest_stays_at_rest(self, ndim):
        """No motion source: E, B1 and the velocities are 0, not small, on every level. A curl
        of B0 in the current of Ohm's law or of the friction would move the ions, a B0 refined
        or averaged between the levels would make a B1."""
        cold_deck = self.cold_deck if ndim == 2 else self.cold_deck_3d
        run, times = self.run_deck(
            f"cold_dipole_{ndim}d",
            dumped_steps=(0, 10 if ndim == 2 else 4),
            em_quantities=("E", "B1"),
            **cold_deck(resistivity=0.02, hyper_resistivity=1e-3),
        )
        for time in times:
            hierarchies = [
                run.GetB1(time, all_primal=False),
                run.GetE(time, all_primal=False),
                run._master().GetVi(time),
            ]
            if ndim == 2:  # the older reader has no J in 3D
                hierarchies.append(run._master().GetJ(time, all_primal=False))
            for hierarchy in hierarchies:
                levels = hierarchy.levels(time)
                self.assertEqual(len(levels), 2)
                for level in levels.values():
                    for patch in level.patches:
                        for name, pd in patch.patch_datas.items():
                            np.testing.assert_array_equal(
                                pd.dataset[:], 0.0, err_msg=name
                            )
            J = run.GetJ(time)  # the new reader takes the curl of B1 as well
            for component in "xyz":
                self.assertEqual(float(abs(J[component]).max()), 0.0)

    def test_total_field_is_the_dipole_in_3d(self):
        """The total field in the files is north at the equator, M / r^3, and 2 M / r^3 to the south
        at the poles, within the truncation of a discrete curl: h^2 / 24 of two third derivatives of A,
        which are fourth ones of M / r, at most 4! M / r^5 within half a cell."""
        run, times = self.run_deck(
            "dipole_field_3d", dumped_steps=(0, 1), **self.cold_deck_3d()
        )
        M = self.dipole_strength
        for ilvl, level in run.GetB(times[0], all_primal=False).levels(times[0]).items():
            mesh, nbr_checked = 0.8 / 2**ilvl, 0
            for patch in level.patches:
                Bz = patch.patch_datas["Bz"]
                x, y, z = (c - 8.0 for c in Bz.meshgrid())
                r = np.sqrt(x**2 + y**2 + z**2)
                around = r > 3.0
                expected = M * (1 / r**3 - 3 * z**2 / r**5)
                truncation = 2 * mesh**2 * M / (r - mesh / 2) ** 5
                self.assertTrue(np.all((abs(Bz.dataset[:] - expected) < truncation)[around]))
                nbr_checked += np.count_nonzero(around & (truncation < 0.2 * M / r**3))
            self.assertGreater(nbr_checked, 0)

    def test_total_field_is_the_dipole(self):
        """The compiled dipole points to +y on the equator for a moment along -y, B is the
        total field in the files, and pharein's B0, used at the inflow faces, is the compiled
        one."""
        run, times = self.run_deck(
            "dipole_field", dumped_steps=(0, 1), **self.cold_deck()
        )
        dipole = ph.global_vars.sim.external_field
        levels = run.GetB(times[0], all_primal=False).levels(times[0])
        for ilvl, level in levels.items():
            dipole.mesh_size = (0.4 / 2**ilvl,) * 2
            for patch in level.patches:
                for i, name in enumerate(("Bx", "By", "Bz")):
                    pd = patch.patch_datas[name]
                    x, y = pd.meshgrid()
                    np.testing.assert_allclose(
                        pd.dataset[:].ravel(), dipole.field(x, y)[i], rtol=0, atol=1e-6
                    )
                    if name != "By":
                        continue
                    r = np.abs(x - 8.0)
                    equator = (r > 3.0) & (np.abs(y - 8.0) < 1e-10)
                    self.assertGreater(np.count_nonzero(equator), 0)
                    expected = self.dipole_strength / r[equator] ** 2
                    # dx^2 / 24 of the third derivative of A, 6 M / r^4
                    truncation = (0.4 / 2**ilvl) ** 2 / 4 / r[equator] ** 2 * expected
                    difference = np.abs(pd.dataset[:][equator] - expected)
                    self.assertTrue(np.all(difference < 1.1 * truncation))

        with self.assertRaisesRegex(ValueError, "B1"):
            run.GetJ(times[0])

    @data("phareh5", "pharevtkhdf")
    def test_files_of_the_split(self, diag_format):
        """B is the total field, and J the curl of B1 alone: with B1 = (0, 0, sin(k x)) it has
        no z component, that the curl of the total field has (the truncation of curl B0)."""
        k = 2 * np.pi / 16.0
        run, times = self.run_deck(
            f"files_{diag_format}",
            dumped_steps=(0, 1),
            b=(None, None, lambda x, y: np.sin(k * x)),
            em_quantities=("B", "B0", "B1"),
            diag_format=diag_format,
            **self.cold_deck(),
        )
        t = times[0]
        self.assertEqual(float(abs(run.GetJ(t)["z"]).max()), 0.0)
        self.assertAlmostEqual(float(abs(run.GetJ(t)["y"]).max()), k, delta=0.02 * k)

        B, B0, B1 = run.GetB(t), run.GetB0(t), run.GetB1(t)
        self.assertGreater(float(abs(B0["y"]).max()), 1.0)
        for c in "xyz":
            self.assertLess(float(abs(B[c] - B0[c] - B1[c]).max()), 1e-5)

        directory = Path(ph.global_vars.sim.diag_options["options"]["dir"])
        with TemporaryDirectory() as only_total:  # one per rank
            for path in directory.glob("EM_B.*"):
                shutil.copy(path, only_total)
            with self.assertRaisesRegex(ValueError, "B1"):
                Run(only_total).GetJ(t)

    def test_current_ignores_the_evolved_field_of_an_older_run(self):
        """Diagnostics overwrite the files they write, the others stay in the directory."""
        deck = dict(self.cold_deck(), dumped_steps=(0, 1))
        self.run_deck("reused", em_quantities=("B", "B1"), **deck)
        del deck["external_field"]
        k = 2 * np.pi / 16.0
        bz = (None, None, lambda x, y: np.sin(k * x))
        run, times = self.run_deck("reused", em_quantities=("B",), b=bz, **deck)

        directory = Path(ph.global_vars.sim.diag_options["options"]["dir"])
        self.assertTrue((directory / "EM_B1.h5").exists())
        for reader in (run, run._master()):
            Jy = reader.GetJ(times[0], all_primal=False)
            largest = max(
                np.abs(patch.patch_datas[name].dataset[:]).max()
                for patch in Jy.levels(times[0])[0].patches
                for name in patch.patch_datas
            )
            self.assertAlmostEqual(largest, k, delta=0.02 * k)

    def test_live_fields(self):
        bz = (None, None, lambda x, y: 0.5 + 0.0 * x)
        deck = self.cold_deck()
        simulator = Simulator(self.declare_deck("live", b=bz, time_step_nbr=1, **deck))
        simulator.initialize()

        def live(component):
            hierarchy = hierarchy_from(simulator=simulator, qty=f"EM_{component}")
            return [
                next(iter(patch.patch_datas.values())).dataset[:]
                for level in hierarchy.levels().values()
                for patch in level.patches
            ]

        for c in "xyz":
            for b, b0, b1 in zip(live(f"B_{c}"), live(f"B0_{c}"), live(f"B1_{c}")):
                np.testing.assert_array_equal(b1, 0.5 if c == "z" else 0.0)
                np.testing.assert_array_equal(b, b1 + b0)
        em = simulator.data_wrangler().getPatchLevel(0).getEM()
        self.assertIn("EM_B", em)
        by = np.asarray(em["EM_B"]["EM_B_y"][0].data)
        np.testing.assert_array_equal(by.reshape(live("B_y")[0].shape), live("B_y")[0])
        simulator.reset()


class IonOrbitTest(HybridExternalFieldTest):
    def test_grad_b_drift_in_a_line_dipole(self):
        """Tracers at right angles to the field on the equator, in a heavy cold plasma that
        holds E at 0. Each orbit is compared with the integration of the equation of motion in
        the analytic dipole, and its mean velocity with v^2 / (2 Omega L), L = r / 2."""
        from scipy.integrate import solve_ivp

        strength, x_dipole, y_equator = 128.0, -4.0, 4.0
        speed, nbr_cells, dl = 1.0, 40, 0.2

        def field(x, y):
            dx, dy = x - x_dipole, y - y_equator
            r4 = (dx**2 + dy**2) ** 2
            return np.array(
                [-2 * strength * dx * dy / r4, strength * (dx**2 - dy**2) / r4, 0.0]
            )

        def motion(_, state):
            v = state[2:]
            return [*v[:2], *np.cross(v, field(*state[:2]))]

        def tracer_density(x, y):
            """One value per cell: the weight identifies the particle along the run."""
            return 1e-6 * (1 + np.floor(x / dl) + nbr_cells * np.floor(y / dl))

        nbr_dumps, steps_per_dump = 256, 15
        run, times = self.run_deck(
            "tracers",
            populations={
                "heavy": population(1e3, ppc=4, thermal=0.0, mass=1e6),
                "tracers": population(
                    tracer_density, ppc=1, thermal=0.0, bulk=(speed, 0.0, 0.0)
                ),
            },
            Te=0.0,
            cells=(nbr_cells, nbr_cells),
            dl=(dl, dl),
            time_step=0.005,
            dumped_steps=tuple(steps_per_dump * np.arange(nbr_dumps + 1)),
            em_quantities=(),
            particles=("tracers",),
            domain_boundaries=reflective_box,
            external_field=partial(
                ph.DipoleExternalField,
                position=(x_dipole, y_equator),
                moment=(0.0, -2.0 * np.pi * strength),
                radius=0.0,
            ),
        )

        def tracers(time):
            """x, y, vx, vy, vz of each tracer, by its cell of origin."""
            states = {}
            for patch in run._master().GetParticles(time, "tracers").level(0).patches:
                particles = next(iter(patch.patch_datas.values())).dataset
                positions = (particles.iCells + particles.deltas) * dl
                origins = np.rint(particles.weights.ravel() * 1e6 - 1).astype(int)
                for origin, x, v in zip(origins, positions, particles.v):
                    states[int(origin)] = np.concatenate([x, v])
            return states

        histories = [tracers(time) for time in times]
        near_equator = [
            origin
            for origin, state in histories[0].items()
            if abs(state[1] - y_equator) < dl and abs(state[0] - nbr_cells * dl / 2) < 1
        ]
        self.assertGreater(len(near_equator), 10)

        for origin in near_equator:
            orbit = np.array([history[origin] for history in histories])
            exact = solve_ivp(
                motion,
                (0, times[-1]),
                orbit[0],
                t_eval=times,
                method="DOP853",
                rtol=1e-10,
                atol=1e-12,
            ).y.T
            r = orbit[0, 0] - x_dipole
            omega = strength / r**2
            # the error of the B a tracer reads, as a phase that grows along the orbit: average of
            # B to the moment nodes (dx^2/8), linear interpolation from them (dx^2/8 at most) and
            # difference of A (dx^2/24), of B'' = 6 B / r^2
            phase_error = (7 * dl**2 / 24) * (6 / r**2) * omega * times[-1]
            np.testing.assert_allclose(
                orbit[:, :2], exact[:, :2], rtol=0, atol=phase_error * speed / omega
            )
            np.testing.assert_allclose(
                orbit[:, 2:], exact[:, 2:], rtol=0, atol=phase_error * speed
            )
            window = np.blackman(len(times))
            drift = np.sum(window * orbit[:, 4]) / np.sum(window)
            larmor_over_length = (speed / omega) / (r / 2)
            self.assertAlmostEqual(
                drift / (speed**2 / (omega * r)), 1.0, delta=2 * larmor_over_length**2
            )


if __name__ == "__main__":
    import unittest

    unittest.main()
