# Written for solidcorex. Apache-2.0.
"""Check a step_corpus run against the plate dimensions in step_corpus.md."""

from collections import Counter
import json
from math import hypot
from pathlib import Path
import sys


def plate_distance(name, xyz):
    """Minimum over the outside wall, end faces, bore walls and annular seats."""
    x, y, z = xyz
    stepped = name == "counterbore"
    if stepped:
        n, pitch, half, corner, h = 8, 12, 50, 5, 5
        bottom, top, seat = 2, 4, 2
    else:
        n = {"4x4": 4, "8x8": 8, "12x12": 12}[name]
        pitch, half, corner, h = 10, 5 * n, 0, 4
        bottom = top = 2.5
        seat = 0

    # Signed distance to the outer outline, flat or rounded in plan.
    a, b = abs(x) - half + corner, abs(y) - half + corner
    outline = hypot(max(a, 0), max(b, 0)) + min(max(a, b), 0) - corner
    centres = [(i - (n - 1) / 2) * pitch for i in range(n)]
    # The nearest centre is also a nearest rim, since bores are disjoint.
    r = hypot(*(min(abs(t - c) for c in centres) for t in (x, y)))
    distance = min(
        hypot(outline, max(abs(z) - h, 0)),
        hypot(z + h, max(0, outline, bottom - r)),
        hypot(z - h, max(0, outline, top - r)),
        hypot(r - bottom, max(-h - z, 0, z - seat)),
        hypot(r - top, max(seat - z, 0, z - h)),
    )
    if stepped:
        distance = min(distance, hypot(z - seat, max(bottom - r, 0, r - top)))
    inside = outline < 0 and abs(z) < h and r > (top if z > seat else bottom)
    return -distance if inside else distance


def main():
    remaining = {"4x4", "8x8", "12x12", "counterbore"}
    bad = 0
    with open(sys.argv[1], encoding="utf8") as report:
        for line in report:
            row = json.loads(line)
            name = Path(row["path"]).stem
            remaining.remove(name)
            if row["status"] != "ready" or len(row["queries"]) != 2 * row["count"]:
                sys.exit(f"Incomplete run for {name}")
            counts = Counter()
            worst = 0
            for q in row["queries"]:
                counts[q["status"]] += 1
                if q["status"] == "Unknown":
                    continue
                if q["status"] != "answer":
                    sys.exit(f"Query error for {name} {q}")
                truth = plate_distance(name, q["xyz_mm"])
                delta = abs(truth - q["mm"])
                worst = max(worst, delta)
                if delta > 1e-8 or (truth < 0) != (q["mm"] < 0):
                    print(name, q, "expected", truth)
                    bad += 1
            if not counts["answer"]:
                sys.exit(f"No signed answers for {name}")
            print(name, dict(counts), "maximum absolute difference (mm)", worst)
    if remaining or bad:
        sys.exit(f"Missing {sorted(remaining)}, discrepancies {bad}")


if __name__ == "__main__":
    main()
