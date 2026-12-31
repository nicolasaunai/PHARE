import unittest
from unittest.mock import Mock

import numpy as np
from ddt import data, ddt

from pyphare.core.phare_utilities import is_scalar, on_step_grid, remembered


@ddt
class PhareUtilitiesTest(unittest.TestCase):
    @data(1, 1.0, np.float64(1), np.int32(1), True, None, "str")
    def test_is_scalar(self, arg):
        self.assertTrue(is_scalar(arg))

    @data([1], (1,), {"a": 1}, {1}, np.array([1]), np.array(1), range(1))
    def test_is_not_scalar(self, arg):
        self.assertFalse(is_scalar(arg))

    def test_a_remembered_field_is_computed_once_per_set_of_points(self):
        field = Mock(side_effect=lambda x, y: np.array([x + y, x - y]))
        remembered_field = remembered(field, max_point_sets=2)
        x, first, second, third = np.zeros(2), *(np.array([0.3, y]) for y in (1.0, 1.1, 1.2))

        for _ in range(3):
            for y in (first, second):
                np.testing.assert_array_equal(remembered_field(x, y), [y, -y])
        self.assertEqual(field.call_count, 2)

        remembered_field(x, third)  # as after a regrid: drops the first set, used the longest ago
        remembered_field(x, second)
        self.assertEqual(field.call_count, 3)
        np.testing.assert_array_equal(remembered_field(x, first), [first, -first])
        self.assertEqual(field.call_count, 4)

    @data(np.int64, np.float32, np.float64)
    def test_a_remembered_field_takes_coordinates_of_any_number_type(self, number_type):
        x, y = np.array([[1, 2]], dtype=number_type), np.array([[3, 5]], dtype=number_type)
        np.testing.assert_array_equal(remembered(lambda x, y: x + y)(x, y), [[4.0, 7.0]])

    def test_a_remembered_field_tells_shapes_apart_and_cannot_be_changed(self):
        remembered_field = remembered(lambda x, y: np.stack([x, y]))
        x, y = np.array([1.0, 2.0]), np.array([3.0, 5.0])

        self.assertEqual(remembered_field(x, y).shape, (2, 2))
        self.assertEqual(remembered_field(x[:, None], y[:, None]).shape, (2, 2, 1))
        with self.assertRaises(ValueError):
            remembered_field(x, y)[0] = 0.0

    def test_on_step_grid_rejects_both_sides_of_a_step(self):
        self.assertFalse(on_step_grid([0.26], 0.0, 0.1))
        self.assertFalse(on_step_grid([0.34], 0.0, 0.1))
        self.assertTrue(on_step_grid([0.0, 0.1, 0.30000000000000004], 0.0, 0.1))

    def test_on_step_grid_is_anchored_at_start(self):
        start, step = 0.300004, 0.1
        grid = start + np.arange(11) * step
        self.assertTrue(on_step_grid(grid, start, step))
        self.assertFalse(on_step_grid([0.4, 0.5], start, step))

    def test_on_step_grid_absorbs_float64_rounding(self):
        start, step, nbr = 0.30000000000000004, 1e-9, 10000
        self.assertTrue(on_step_grid([start, start + nbr * step], start, step))

    def test_on_step_grid_absorbs_the_drift_of_a_restored_start(self):
        # a restart after 1e6 steps of 0.001 starts at their sum, not at 1000
        start = np.add.accumulate(np.full(1_000_000, 0.001))[-1]
        self.assertNotEqual(start, 1000.0)
        self.assertTrue(on_step_grid([1000.5, 1001.0], start, 0.001))
        self.assertFalse(on_step_grid([1001.0005], start, 0.001))

    def test_on_step_grid_absorbs_rounding_of_a_large_start(self):
        start, step = 1048576.0, 1e-5
        self.assertTrue(on_step_grid(start + np.arange(1, 4) * step, start, step))
        self.assertFalse(on_step_grid([start + 0.5 * step], start, step))


if __name__ == "__main__":
    unittest.main()
