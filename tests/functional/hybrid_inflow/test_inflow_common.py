#!/usr/bin/env python3
"""A NaN in the files of a run fails its test, whatever reads it: python3 test_inflow_common.py, no run."""

import unittest
from types import SimpleNamespace
from typing import NamedTuple

import numpy as np
from inflow_common import (
    field_extrema,
    largest_difference,
    max_div_b,
    profile_along,
    total_particles,
)


class Cells(NamedTuple):
    lower: tuple
    shape: tuple


class RunOfOnePatch:
    """4 x 4 cells and two ghosts, all the fields are 1, a particle of weight 1 per cell; the hierarchies too."""

    cells = Cells((0, 0), (4, 4))

    def __init__(self, value=1.0):
        """'value' is put on one node of each field, in the domain, and on a particle."""

        def ones(*shape):
            array = np.ones(shape)
            array[tuple(n // 2 for n in shape)] = value
            return array

        def on_faces(shape, *centerings):
            return SimpleNamespace(dataset=ones(*shape), centerings=centerings, ghosts_nbr=(2, 2), dl=(1.0, 1.0))

        on_nodes = {self.cells: ones(5, 5)}
        ions = SimpleNamespace(weights=ones(16), dl=np.ones((16, 2)))
        self.nodes = dict.fromkeys(("x", "y", "z", "value"), on_nodes)
        self.faces = {"Bx": on_faces((9, 8), "primal", "dual"), "By": on_faces((8, 9), "dual", "primal")}
        self.ions = {"protons": SimpleNamespace(dataset=ions)}

    def level(self, patch_datas):
        return SimpleNamespace(patches=[SimpleNamespace(box=self.cells, patch_datas=patch_datas)])

    def hierarchy(self, patch_datas):
        return SimpleNamespace(level=lambda _: self.level(patch_datas))

    def GetNi(self, _):
        return self.hierarchy(self.nodes)

    GetE = GetNi

    def GetB(self, _, all_primal=True):
        return self.hierarchy(self.nodes if all_primal else self.faces)

    def GetParticles(self, *_):
        return self.hierarchy(self.ions)


class NaNTest(unittest.TestCase):
    measures = (
        lambda run: profile_along(run.GetNi(0.0), "value")[1].max(),
        lambda run: max_div_b(run, 0.0),
        lambda run: total_particles(run, 0.0),
        lambda run: field_extrema(run, 0.0)["B"],
    )

    def test_what_is_measured_in_a_field_with_a_nan(self):
        for measure, expected in zip(self.measures, (1.0, 0.0, 16.0, 1.0), strict=True):
            self.assertEqual(measure(RunOfOnePatch()), expected)
            with self.assertRaisesRegex(AssertionError, "not finite"):
                measure(RunOfOnePatch(np.nan))

    def test_two_runs_with_a_nan_in_one_of_them_or_in_both(self):
        good, broken = np.ones(4), np.array([1.0, np.nan, 1.0, 1.0])
        self.assertEqual(largest_difference(good, good + 0.5, "n"), 0.5)
        for runs in ((good, broken), (broken, good), (broken, broken)):
            with self.assertRaisesRegex(AssertionError, "not finite"):
                largest_difference(*runs, "n")

    def test_a_lost_particle(self):
        with self.assertRaisesRegex(AssertionError, "15 against 16"):
            largest_difference(np.ones((15, 8)), np.ones((16, 8)), "protons")


if __name__ == "__main__":
    unittest.main()
