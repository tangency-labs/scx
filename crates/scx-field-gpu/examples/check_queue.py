# Written for solidcorex. Apache-2.0.
"""Compare direct and indirect WebGPU dispatch on every available adapter."""
from array import array
from concurrent.futures import CancelledError
from sys import stdin
from unittest import TestCase
from unittest.mock import patch

import wgpu

from host import Budget, Exhausted, Preview
from indirect import QueuedPreview


def check(device, shader):
    test = TestCase()
    direct = Preview(device, shader)
    queued = QueuedPreview(device, shader)
    n = 193
    points = array("f", (v for i in range(n) for v in (i / 16., 1., 2., 0.)))
    reference = direct.sample(points)
    units = direct.work_per_point
    for available in [0, units - 1, units, units * 64 - 1, units * 64,
                      units * 65, units * n - 1, units * n, 2**32 - 1]:
        chunk = queued.batch(n, available=available)
        chunk.upload(points)
        chunk.dispatch()
        prefix = min(n, available // units)
        test.assertEqual(list(chunk.read()), list(reference[:prefix]))

    for available in (-1, 2**32):
        with test.assertRaises(ValueError):
            queued.batch(n, available=available)
    stopped = queued.batch(n)
    stopped.upload(points)
    stopped.request_stop()
    stopped.dispatch()
    with test.assertRaises(CancelledError):
        stopped.read()

    for preview in [direct, queued]:
        preview.capacity = 65  # Force a partial workgroup in each of three chunks.
        exact = Budget(units * n)
        test.assertEqual(preview.sample(points, budget=exact), reference)
        test.assertEqual(exact.used, units * n)
        short = Budget(units * 65 - 1)
        with patch.object(preview, "batch", wraps=preview.batch) as allocate:
            with test.assertRaises(Exhausted):
                preview.sample(points, budget=short)
            test.assertEqual(short.used, units * 65)
            allocate.assert_not_called()
            with test.assertRaises(CancelledError):
                preview.sample(points, cancelled=lambda: True)
            allocate.assert_not_called()
            # Cancel on the first readback. No subsequent chunk is submitted.
            poll = iter([False, False, False, True])
            with test.assertRaises(CancelledError):
                preview.sample(points, cancelled=lambda: next(poll))
            allocate.assert_called_once_with(65)
        test.assertEqual(preview.sample(points), reference)
    print("Direct and indirect reservation, order and cancellation checks passed")


if __name__ == "__main__":
    source = stdin.read()
    adapters = wgpu.gpu.enumerate_adapters_sync()
    if not adapters:
        raise SystemExit("No WebGPU adapter available")
    for adapter in adapters:
        print(adapter.info)
        check(adapter.request_device_sync(), source)
