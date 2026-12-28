# Written for solidcorex. Apache-2.0.
"""Test admission without a device. Device tests are in check.py."""
from array import array
from concurrent.futures import CancelledError
from dataclasses import replace
import unittest
from unittest.mock import Mock

from host import Budget, Exhausted, Preview, Unsupported
from roughing import Grid, Roughing, slabs


class Admission(unittest.TestCase):
    def setUp(self):
        self.preview = Preview.__new__(Preview)
        self.preview.capacity = 2
        self.preview.work_per_point = 3
        self.preview.batch = Mock()
        self.batch = self.preview.batch.return_value
        self.batch.read.side_effect = [[1., 2.], [3.]]
        self.points = array("f", [0.] * 12)

    def test_no_allocation_if_refused(self):
        for limit, used in [(0, 3), (3, 6), (8, 9)]:
            budget = Budget(limit)
            with self.assertRaises(Exhausted):
                self.preview.sample(self.points, budget=budget)
            self.assertEqual(budget.used, used)
        self.preview.batch.assert_not_called()

    def test_exact_split_and_subsequent_call(self):
        budget = Budget(9)
        self.assertEqual(self.preview.sample(array("f"), budget=budget), array("f"))
        samples = self.preview.sample(self.points, budget=budget)
        self.assertEqual(samples.tolist(), [1., 2., 3.])
        self.assertEqual(budget.used, 9)
        with self.assertRaises(Exhausted):
            self.preview.sample(self.points, budget=budget)
        self.assertEqual(budget.used, 12)
        self.assertEqual(self.batch.dispatch.call_count, 2)

    def test_pre_cancel_precedes_exhaustion(self):
        budget = Budget(0)
        with self.assertRaises(CancelledError):
            self.preview.sample(self.points, budget=budget, cancelled=lambda: True)
        self.assertEqual(budget.used, 0)
        self.preview.batch.assert_not_called()

    def test_cancel_on_readback_keeps_reservation(self):
        budget = Budget(9)
        with self.assertRaises(CancelledError):
            self.preview.sample(self.points, budget=budget, cancelled=lambda: self.batch.read.called)
        self.assertEqual(budget.used, 9)
        self.batch.dispatch.assert_called_once()

    def test_invalid_sample_and_device_failure_keep_reservation(self):
        self.batch.read.side_effect = [[1., float("nan")], RuntimeError("device lost")]
        budget = Budget(18)
        for failure in (Unsupported, RuntimeError):
            with self.assertRaises(failure):
                self.preview.sample(self.points, budget=budget)
        self.assertEqual(budget.used, 18)
        self.assertEqual(self.batch.dispatch.call_count, 2)

    def test_unlimited_saturates(self):
        budget = Budget(2**64 - 1)
        budget.used = budget.limit - 1
        self.preview.sample(self.points, budget=budget)
        self.assertEqual(budget.used, budget.limit)

    def test_malformed_metadata_fails_before_pipeline_creation(self):
        for header in ["", "0", "-1", "2049", "3x"]:
            with self.assertRaises(Unsupported):
                Preview(None, "// scx-work-per-point: " + header)


class CutterGrid(unittest.TestCase):
    def setUp(self):
        self.grid = Grid(2, 3, 4, 1, 0, 0, 1, 0.25, 0.5, 0)

    def test_halo_and_packed_layout(self):
        self.assertEqual(self.grid.shape, (4, 5))
        self.assertEqual(self.grid.count, 80)
        self.assertEqual(len(self.grid.uniform(1)), 48)
        for invalid in [-1, 0.5, 2]:
            with self.assertRaises(ValueError):
                self.grid.uniform(invalid)

    def test_slab_coverage(self):
        for grid in [replace(self.grid, width=257, height=257, layers=3),
                     replace(self.grid, width=201, height=211, halo=32),
                     replace(self.grid, width=1, height=1, layers=65535)]:
            for sample in (False, True):
                seen = [0, 0]
                for field, start, count in slabs(grid, grid.halo, sample):
                    self.assertEqual(start, seen[field])
                    self.assertEqual(start % 64, 0)
                    self.assertTrue(1 <= count <= 65536)
                    if not field:
                        self.assertLessEqual(count * grid.square(grid.halo), 2**24)
                    seen[field] += count
                self.assertEqual(seen, [grid.width * grid.height, grid.count if sample else 0])

    def test_cancel_waits_for_only_one_slab_and_discards_residency(self):
        host = Roughing(Mock(), "// scx-work-per-point: 3", replace(self.grid, width=257, height=257))
        host._resident = True
        budget = Budget(host._grid.count * 3)
        queue = host.device.queue
        with self.assertRaises(CancelledError):
            host.run(1, refresh=True, budget=budget,
                     cancelled=lambda: queue.on_submitted_work_done_sync.called)
        queue.submit.assert_called_once()
        queue.on_submitted_work_done_sync.assert_called_once()
        self.assertFalse(host._resident)
        self.assertEqual(budget.used, budget.limit)

    def test_radius_request_owns_buffers_through_readback(self):
        grid = replace(self.grid, width=257, height=257)
        host = Roughing(Mock(), "// scx-work-per-point: 3", grid)
        host._resident = True
        host.staging.read_mapped.return_value = memoryview(bytes(host.size))
        queue = host.device.queue
        budget = Budget(0)
        calls = []

        def poll():
            calls.append(queue.submit.call_count)
            with self.assertRaisesRegex(RuntimeError, "already running"):
                host.run(0, refresh=True, budget=budget)
            return False

        host.run(1, cancelled=poll)
        self.assertEqual(calls, [0, 0, 1, 2])
        self.assertEqual(budget.used, 0)
        host.staging.unmap.assert_called_once()
        # A failed callback must release the instance as well.
        with self.assertRaises(CancelledError):
            host.run(0, cancelled=lambda: True)
        host.run(0, budget=budget)

    def test_reject_unrepresentable_inputs(self):
        for args in [dict(width=0), dict(layers=65536), dict(halo=-1), dict(pitch=0),
                     dict(band=-1), dict(x=float("nan")), dict(step_down=1e-40)]:
            with self.assertRaises(ValueError):
                replace(self.grid, **args)
        with self.assertRaises(Unsupported):
            replace(self.grid, width=2048, height=2048, layers=1)
        with self.assertRaises(Unsupported):
            replace(self.grid, width=256, height=256, layers=1, halo=32)
        with self.assertRaises(Unsupported):
            Roughing(None, "// scx-work-per-point: 0", self.grid)


if __name__ == "__main__":
    unittest.main()
