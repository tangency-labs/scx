# Written for solidcorex. Apache-2.0.
"""Exercise SCX's preview compiler and optional wgpu-py host with the four quilt solids."""
from array import array
import argparse
from pathlib import Path
import subprocess
import sys

from verify_fields import probes, read


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preview", type=Path, help="built scx-field-gpu preview executable")
    parser.add_argument("folder", type=Path, nargs="?", default=Path("."))
    parser.add_argument("--host", type=Path, default=Path("crates/scx-field-gpu/examples"))
    args = parser.parse_args()
    sys.path.insert(0, str(args.host.resolve()))
    from host import Preview
    from wgpu.utils import get_default_device

    device = get_default_device()
    print(device.adapter.info)
    for name in ("solid", "layer", "thin", "taper"):
        path = args.folder / (name + ".scfg")
        shader = subprocess.run([str(args.preview.resolve()), "--graph"],
                                input=path.read_bytes(), stdout=subprocess.PIPE, check=True)
        sampler = Preview(device, shader.stdout.decode())
        field = read(path)
        data = list(probes(name))
        points = array("f", (v for p, _ in data for v in (*p, 0.)))
        # Match the actual binary32 input sent to the device.
        values = [field(points[i:i+3]) for i in range(0, len(points), 4)]
        samples = sampler.sample(points)
        errors = []
        for (_, inside), f, g in zip(data, values, samples, strict=True):
            if g == 0 or (g < 0) != inside or not abs(g - f) <= 1e-5:
                raise ValueError(f"{name} sample {len(errors)}: f32 {g}, f64 {f}")
            errors.append(abs(g - f))
        print(f"{name}: {len(errors)} checks, {sampler.work_per_point} units per point, "
              f"max absolute difference {max(errors):.9g}")


if __name__ == "__main__":
    main()
