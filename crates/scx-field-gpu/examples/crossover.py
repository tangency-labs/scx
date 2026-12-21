# Written for solidcorex. Apache-2.0.
"""Same-host scalar, packed CPU and WebGPU crossover for box minus sphere."""
from argparse import ArgumentParser
from array import array
import json
from pathlib import Path
import platform
import re
from statistics import median
from subprocess import check_output
from time import perf_counter

import wgpu
from check import cpu_fixture, measure
from check_queue import check
from host import Preview
from indirect import QueuedPreview


def cpu_times(binary):
    """Median per job over five runs of the existing Rust release fixture."""
    runs = []
    pattern = re.compile(r"n=(\d+) scalar=([\d.]+) ns/point batch=([\d.]+) ns/point budgeted=([\d.]+) ns/point")
    for _ in range(5):
        run = {}
        for line in check_output([binary], text=True).splitlines():
            match = pattern.fullmatch(line)
            if not match:
                raise ValueError(f"unexpected benchmark output {line!r}")
            n = int(match[1])
            run[n] = [float(v) * n / 1000 for v in match.groups()[1:]]
        if not run or (runs and run.keys() != runs[0].keys()):
            raise ValueError("missing CPU timings")
        runs.append(run)
    names = ("scalar_us", "packed_us", "budgeted_us")
    return {n: {key: median(r[n][i] for r in runs) for i, key in enumerate(names)}
            for n in runs[0]}


def main():
    parser = ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--diagnostic", action="store_true",
                        help="allow software adapters and suppress hardware crossover claims")
    args = parser.parse_args()
    if args.report.exists():
        raise SystemExit("use a new report path")
    devices = wgpu.gpu.enumerate_adapters_sync()
    accepted = ("DiscreteGPU", "IntegratedGPU")
    adapter = next((a for kind in accepted for a in devices
                    if a.info["adapter_type"] == kind), None)
    if adapter is None:
        if not args.diagnostic or not devices:
            raise SystemExit("No physical WebGPU adapter detected. Check GPU pass-through and graphics drivers.")
        adapter = devices[0]
    print(adapter.info, flush=True)
    device = adapter.request_device_sync()
    binaries = args.binaries.resolve()
    shader = check_output([binaries / "preview", "--bench"], text=True)
    check(device, shader)
    cpu = cpu_times(binaries / "bench")
    report = dict(adapter=dict(adapter.info), system=platform.platform(),
                  wgpu=wgpu.__version__, diagnostic=args.diagnostic, paths={})
    for name, backend in [("direct", Preview), ("queued", QueuedPreview)]:
        print(name)
        start = perf_counter()
        preview = backend(device, shader)
        path = dict(warm_pipeline_ms=(perf_counter() - start) * 1000, rows=[])
        report["paths"][name] = path
        for n, times in sorted(cpu.items()):
            points, ref = cpu_fixture(n)
            packed = array("f", (v for p in points for v in (*p, 0)))
            row = measure(preview, packed, ref, 1e-5)
            row.update(times)
            path["rows"].append(row)
        if not args.diagnostic:
            path["first_faster_sample_size"] = {
                key: next((r["n"] for r in path["rows"] if r["total_us"] < r[key]), None)
                for key in ("scalar_us", "packed_us", "budgeted_us")}
            print(path["first_faster_sample_size"])
    with args.report.open("x") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
