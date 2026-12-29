#!/usr/bin/env python3
"""
Ohm's law on the nodes of an open face reads the ion density and the ion current one node beyond it,
where no particle is deposited. Their zero gradient (boundary_factory.hpp) must give there the E of
the inside of the domain.

Cold ions at rest, uniform, and Bz = sin(k y), the same for all x. J is along x and

    E = J x B / n = -(k/n) sin(k y) cos(k y)  along y

does not depend on x, the two faces included. curl E = 0: B does not change, and the ions do not
have the time to move in the two steps of the run. Without the zero gradient, the density of the
first B nodes beyond the face is half that of the plasma and E is 1.5 times too large on the face; on
a refined level it is a NaN.
"""

import numpy as np
from ddt import data, ddt

import pyphare.pharein as ph
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator
from tests.simulator import SimulatorTest

ph.NO_GUI()

cells, dx = 20, 0.2
length = cells * dx
k = 2 * np.pi / length
time_step, nbr_steps = 0.002, 2


def uniform(value):
    return lambda x, y: value + 0.0 * x


@ddt
class OhmAtOpenFacesTest(SimulatorTest):
    def tearDown(self):
        super().tearDown()
        ph.global_vars.sim = None

    def run_deck(self, name, **simulation):
        ph.global_vars.sim = None
        sim = self.simulation(
            cells=(cells, cells),
            dl=(dx, dx),
            time_step=time_step,
            time_step_nbr=nbr_steps,
            hyper_resistivity=0.0,
            domain_boundaries={"xlower": {"type": "open"}, "xupper": {"type": "open"}},
            diag_options={
                "format": "phareh5",
                "options": {
                    "dir": f"phare_outputs/ohm_at_open_faces/{name}",
                    "mode": "overwrite",
                },
            },
            **simulation,
        )
        ph.MaxwellianFluidModel(
            bx=uniform(0.0),
            by=uniform(0.0),
            bz=lambda x, y: np.sin(k * y),
            protons={
                "density": uniform(1.0),
                **{f"vbulk{c}": uniform(0.0) for c in "xyz"},
                **{f"vth{c}": uniform(0.0) for c in "xyz"},
                "nbr_part_per_cell": 400,
                "init": {"seed": 1337},
            },
        )
        ph.ElectronModel(closure="isothermal", Te=0.0)
        ph.ElectromagDiagnostics(
            quantity="E", write_timestamps=[0.0, nbr_steps * time_step]
        )
        Simulator(sim).run().reset()
        return Run(sim.diag_options["options"]["dir"])

    @staticmethod
    def amplitude_on(face, level):
        """E_y on the nodes of the face over its expected profile, by least squares."""
        measured, expected = [], []
        for patch in level.patches:
            Ey = patch.patch_datas["Ey"]
            on_face = np.isclose(Ey.x, face)
            inside = (Ey.y > 0) & (Ey.y < length)
            measured.append(Ey.dataset[:][on_face][:, inside].ravel())
            y = np.tile(Ey.y[inside], np.count_nonzero(on_face))
            expected.append(-k * np.sin(k * y) * np.cos(k * y))
        measured, expected = np.concatenate(measured), np.concatenate(expected)
        return np.sum(measured * expected) / np.sum(expected**2)

    @data(
        dict(name="root", levels=(0,)),
        dict(
            name="refined",
            levels=(0, 1),
            refinement_boxes={"L0": {"B0": [(0, 4), (9, 14)]}},
        ),
    )
    def test_E_on_the_face_is_that_of_the_inside(self, case):
        case = dict(case)
        levels = case.pop("levels")
        run = self.run_deck(**case)
        for time in (0.0, nbr_steps * time_step):
            E = run.GetE(time, all_primal=False)
            for ilvl in levels:
                faces = (0.0, length) if ilvl == 0 else (0.0,)
                for face in faces:
                    with self.subTest(time=time, level=ilvl, face=face):
                        # 1600 particles per node: 2.5 % of noise on n, 20 nodes on the face
                        self.assertAlmostEqual(
                            self.amplitude_on(face, E.level(ilvl, time)),
                            1.0,
                            delta=0.05,
                        )


if __name__ == "__main__":
    import unittest

    unittest.main()
