# Written for solidcorex. Apache-2.0.
"""Run step_corpus on STEP paths and write one JSON object per file."""

import argparse
from collections import Counter
import json
import math
import os
from statistics import median
from pathlib import Path
import subprocess
import sys


def files(path):
    if not path.is_dir():
        # A missing explicit file is a recorded read failure.
        return [path]

    def fail(error):
        raise error

    found = sorted(
        Path(root) / name
        for root, _, names in os.walk(path, onerror=fail)
        for name in names
        if name.lower().endswith((".step", ".stp"))
    )
    if not found:
        raise ValueError(f"No STEP files under {path}")
    return found


def parse(text, count, *, partial=False):
    lines = iter(text.splitlines())
    notes, raised = [], []
    for header in lines:
        if header.startswith("note\t"):
            _, body, note = header.split("\t", 2)
            notes.append(dict(body=int(body), note=note))
        elif header.startswith("raised\t"):
            _, body, entity, gap, before, after = header.split("\t")
            raised.append(dict(body=int(body), entity=int(entity), gap=gap,
                               before_mm=float(before), after_mm=float(after)))
        else:
            break
    else:
        raise ValueError("missing worker status")
    status, ns, detail = header.split("\t", 2)
    row = dict(status=status, prepare_ns=int(ns), notes=notes, raised=raised)
    lines = list(lines)
    if status == "reject" and not lines:
        return dict(row, reason=detail)
    if status != "ready" or (not partial and len(lines) < 2 * count):
        raise ValueError(f"unexpected header or row count {header!r}, {len(lines)}")
    faces, placement = detail.split("\t")
    if placement not in ("identity", "body_local"):
        raise ValueError(f"unexpected placement {placement}")
    queries = []
    for line in lines[:2 * count]:
        group, x, y, z, result, work, elapsed = line.split("\t")
        point = [float(x), float(y), float(z)]
        if not all(map(math.isfinite, point)):
            raise ValueError("nonfinite point")
        query = dict(group=group, xyz_mm=point, work=int(work), ns=int(elapsed))
        try:
            distance = float(result)
        except ValueError:
            query["status"] = result
        else:
            if not math.isfinite(distance):
                raise ValueError("nonfinite distance")
            query.update(status="answer", mm=distance)
        queries.append(query)
    unresolved = [q for q in queries if q["status"] == "Unknown"]
    diagnoses = lines[2 * count:]
    if len(diagnoses) > len(unresolved) or (not partial and len(diagnoses) < len(unresolved)):
        raise ValueError("mismatched diagnosis count")
    for query, diagnosis in zip(unresolved, diagnoses):
        tag, why, work = diagnosis.split("\t")
        if tag != "diagnosis":
            raise ValueError(f"unexpected diagnosis {tag!r}")
        query.update(unknown_reason=why, diagnostic_work=int(work))
    return dict(row, faces=int(faces), placement=placement, queries=queries)


def interrupted(status, output, count, **details):
    # Keep only complete lines in a killed worker's pipe.
    if isinstance(output, bytes):
        output = output.decode("utf8", errors="replace")
    if output and "\n" in output:
        try:
            details.update(parse(output.rsplit("\n", 1)[0], count, partial=True))
        except ValueError as error:
            details["parse_error"] = str(error)
    details["status"] = status
    return details


def measure(path, args):
    command = [args.worker, path, str(args.count), str(args.work)]
    try:
        result = subprocess.run(command, capture_output=True, text=True,
                                encoding="utf8", timeout=args.timeout)
        if result.returncode:
            return interrupted("crash", result.stdout, args.count,
                               code=result.returncode, reason=result.stderr)
        return parse(result.stdout, args.count)
    except subprocess.TimeoutExpired as error:
        return interrupted("timeout", error.stdout, args.count)
    except (OSError, ValueError) as error:
        return dict(status="worker_error", reason=str(error))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("worker", type=Path)
    parser.add_argument("paths", nargs="+", type=Path)
    parser.add_argument("--count", type=int, default=32, help="samples per group")
    parser.add_argument("--work", type=int, default=50_000_000, help="units per query")
    parser.add_argument("--timeout", type=float, default=60, help="seconds per file")
    args = parser.parse_args()
    if not (0 < args.count < 2**32 and 0 <= args.work < 2**64
            and math.isfinite(args.timeout) and args.timeout > 0):
        parser.error("expected a positive u32 count, u64 work and positive finite timeout")
    args.worker = args.worker.resolve()
    if not args.worker.is_file():
        parser.error(f"missing worker {args.worker}")
    try:
        paths = [path for root in args.paths for path in files(root)]
    except (ValueError, OSError) as error:
        parser.error(str(error))

    statuses, queries, reasons = Counter(), Counter(), Counter()
    placements = Counter()
    groups = {}
    times = []
    for path in paths:
        row = measure(path, args)
        row.update(path=str(path), count=args.count, work_limit=args.work,
                   timeout_s=args.timeout)
        print(json.dumps(row, allow_nan=False), flush=True)
        statuses[row["status"]] += 1
        if row["status"] == "ready":
            placement = row["placement"]
            placements[placement] += 1
            groups.setdefault(placement, Counter()).update(q["status"] for q in row["queries"])
        for query in row.get("queries", []):
            queries[query["status"]] += 1
            times.append(query["ns"])
            if "unknown_reason" in query:
                reasons[query["unknown_reason"]] += 1
    print(f"{len(paths)} files {dict(statuses)}, queries {dict(queries)}", file=sys.stderr)
    for placement, total in placements.items():
        print(f"{placement} {total} ready, queries {dict(groups[placement])}", file=sys.stderr)
    if reasons:
        print(f"Unknown diagnostics {dict(reasons)}", file=sys.stderr)
    if times:
        times.sort()
        p95 = times[math.ceil(0.95 * len(times)) - 1]
        print(f"Query median {median(times) / 1000:g} us, p95 {p95 / 1000:g} us, "
              f"total {sum(times) / 1e9:.6f} s", file=sys.stderr)
    if statuses.keys() - {"ready", "reject"} or queries.keys() - {"answer", "Unknown"}:
        sys.exit(1)


if __name__ == "__main__":
    main()
