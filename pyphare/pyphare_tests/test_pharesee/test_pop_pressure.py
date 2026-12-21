import unittest
from types import SimpleNamespace

import numpy as np

from pyphare.pharesee.run.utils import _compute_pop_pressure


class TestPopPressure(unittest.TestCase):
    def test_pressure_is_zero_where_the_population_is_absent(self):
        """P = M - m F F / N, with N = F = M = 0 on the second node"""
        mass, density, momentum_flux, velocity = 2.0, 0.5, 3.0, 1.5
        present = np.array([1.0, 0.0], dtype=np.float32)

        moments = {
            f"p_M{ij}": momentum_flux for ij in ("xx", "xy", "xz", "yy", "yz", "zz")
        }
        moments |= {"x": density * velocity, "y": 0.0, "z": 0.0, "value": density}
        patch_datas = {
            name: SimpleNamespace(dataset=value * present)
            for name, value in moments.items()
        }

        pressure = {
            p["name"]: p["data"]
            for p in _compute_pop_pressure(patch_datas, popname="p", mass=mass)
        }

        np.testing.assert_allclose(
            pressure["p_Pxx"], [momentum_flux - mass * density * velocity**2, 0.0]
        )
        np.testing.assert_allclose(pressure["p_Pyz"], [momentum_flux, 0.0])


if __name__ == "__main__":
    unittest.main()
