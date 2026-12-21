# Written for solidcorex. Apache-2.0.
"""Produce an SCXF v2 graph and exercise a persistent Rust worker."""

from pathlib import Path
from struct import pack, unpack
from subprocess import Popen, PIPE
import sys
from tempfile import TemporaryDirectory


def reciprocal():
    """Author 1/x with a shared portable graph format."""
    header = pack("<4sBII", b"SCFG", 2, 3, 2)
    return header + pack("<BdBBII", 11, 1.0, 8, 15, 0, 1)


def query(worker, points, parameters=()):
    if len(points) > 65536:
        raise ValueError("batch too large")
    records = b"".join(pack("<ddd", *p) for p in points)
    worker.stdin.write(pack("<I" + "d" * len(parameters), len(points), *parameters) + records)
    worker.stdin.flush()
    status, = unpack("<I", worker.stdout.read(4))
    if status:
        return status, ()
    return 0, unpack(f"<{len(points)}d", worker.stdout.read(8 * len(points)))


def main(binary):
    with TemporaryDirectory() as tmp:
        graph = Path(tmp) / "reciprocal.scxf"
        graph.write_bytes(reciprocal())
        with Popen([binary, graph], stdin=PIPE, stdout=PIPE) as worker:
            try:
                cases = [
                    ([], (0, ())),
                    ([(2, 3, 4), (-4, 5, 6)], (0, (0.5, -0.25))),
                    ([(1, 0, 0), (0, 0, 0)], (3, ())),
                    ([(float("nan"), 0, 0)], (1, ())),
                    ([(8, 0, 0)] * 4096, (0, (0.125,) * 4096)),
                ]
                for points, expected in cases:
                    result = query(worker, points)
                    if result != expected:
                        raise ValueError(f"unexpected response for {len(points)} points")
            finally:
                worker.stdin.close()
            if worker.wait() != 0:
                raise RuntimeError("query worker failed")
        print(f"{len(cases)} batches checked in one worker")


if __name__ == "__main__":
    main(sys.argv[1])
