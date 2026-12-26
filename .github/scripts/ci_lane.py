#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Which CI lane a change runs, and which case-lab jobs (docs/02-testing.md 8a, "Lanes").

The case lab (crates/scx-lab) and its viewer (crates/scx-lab-view) are workspaces of their own
(root Cargo.toml `exclude`): the kernel does not depend on them. A change that touches only them
runs a light lane instead of the kernel's suites:

  lab-view  every changed path is under crates/scx-lab-view/: the viewer's workspace only.
  lab       every changed path is under crates/scx-lab/ or crates/scx-lab-view/, at least one
            under crates/scx-lab/: the lab's workspace, and the viewer's when the viewer changed
            or when the lab changed outside the files the viewer never builds in (the lab's own
            tests/ and baselines/): the viewer compiles the lab's library and its published cases.
  full      anything else (a kernel crate, root Cargo files, .github, xtask, docs, crates/scx-lab-pin,
            no change at all), and always for main and the merge gates (refs/heads/ci/gate-*) and
            for a request whose name ends in -full: exactly the run CI made before the lanes.

The three case-lab jobs (`lab`, `lab-view`, `lab-pin`) are decided here for every lane:

  main          lab and lab-view (they write main's build disks); lab-pin ran on the gate.
  merge gates   all three, always.
  a light lane  as above, and never lab-pin: it links the pin, and the gate runs it.
  a full request (a branch name ending in -full)  the rules below, and lab always: every test point.
                The suffix counts for a push only: a pull request's branch name does not ask for it.
  full lane     the jobs whose crates the changed paths can reach: crates/scx-lab/ runs lab, and
                also the viewer and the pin comparison, which compile its library and read its
                cases, unless only its tests/ or baselines/ changed; crates/scx-lab-pin/ runs
                lab-pin and the viewer, which links it; crates/scx-lab-view/ runs the viewer. What
                the three jobs are built with runs all three: .github/ (the workflow, this file,
                the pin's checkout), the root .cargo/ (its linker script too), rust-toolchain.toml
                and clippy.toml. xtask's warm_target.rs runs lab and the viewer, which keep build
                disks. All three when in doubt: no paths, an odd path, or a new crates/scx-lab*
                name. A branch name that holds `lab` also asks for all three, in this lane only.
                A kernel crate, or the root Cargo.toml it reads, does not: the gate checks those.

The lab's points test (PF8070): some test points are marked full runs only (`runs full` in a
.points file), and `points=` says which points the `lab` job builds (SCX_LAB_POINTS, read by
scx_lab::points::Runs):

  all             every point: main, the merge gates, a `-full` request, and any doubt (no paths, an
                  odd path, a ref that is no branch or pull request, a path under the lab's cases/
                  that is not one case's script or points file, published.txt among them).
  regular         a branch or pull request: every point but the marked ones.
  regular:A,B     the same, and every point of the cases A and B, whose .rhai or .points it changed.

The job is named `lab` where it is given `all`, and `lab (regular)` where it is not: its name in the
run's record says whether every point ran, and a pass of `lab (regular)` is none of `lab`.

Usage: ci_lane.py [--ref REF] [--head NAME] [-z] < paths
Reads the changed paths (one per line, or NUL-separated with -z; give a rename's old and new path
both) and prints `lane=`, `light=`, `lab=`, `view=`, `pin=` and `points=` lines for $GITHUB_OUTPUT;
`lab`, `view` and `pin` say whether `lab`, `lab-view` and `lab-pin` must run. NAME is a pull request's branch, which
its REF does not carry. Case does not matter in a gate's, a `-full` or a `lab` name, as in the
workflow's own conditions; only refs/heads/main itself is main. With no paths at all the answer is the one for doubt: full, every lab job.
The coordinator's side runs this same file from main's tree: its merge check accepts a lane PASS
only while the branch's diff stays inside the lane, and its record is a PASS only when the lab jobs
named here ran.
"""
import re
import sys

LAB = "crates/scx-lab/"
VIEW = "crates/scx-lab-view/"
PIN = "crates/scx-lab-pin/"
ANY = "crates/scx-lab"
# Lab files the viewer and the pin comparison never build in or read: the lab's own test programs
# and its pinned baselines.
LAB_ONLY = ("crates/scx-lab/tests/", "crates/scx-lab/baselines/")
# What every case-lab job is built with, whatever crate changed.
SHARED = (".github/", ".cargo/")
SHARED_FILES = ("rust-toolchain.toml", "clippy.toml")
# Marks and seals the build disks of `lab` and `lab-view`; `lab-pin` has none.
WARM = "xtask/src/warm_target.rs"
MAIN = "refs/heads/main"
GATE = "refs/heads/ci/gate-"
ALL = (True, True, True)
CASES = "crates/scx-lab/cases/"
CASE = re.compile(re.escape(CASES) + r"([A-Za-z0-9_]{1,64})\.(?:rhai|points)")


def plain(path):
    """A repository-relative path with nothing that could step out of its directory."""
    parts = path.split("/")
    return bool(path) and not path.startswith("/") and all(p not in ("", ".", "..") for p in parts)


def lab_jobs(paths):
    """(lab, view, pin): the case-lab jobs the changed paths can reach."""
    lab, view, pin = False, False, False
    for p in paths:
        if not plain(p):
            return ALL
        if p.startswith(SHARED) or p in SHARED_FILES:
            return ALL
        if p == WARM:
            lab = view = True
        elif p.startswith(LAB):
            lab = True
            if not p.startswith(LAB_ONLY):
                view = pin = True
        elif p.startswith(VIEW):
            view = True
        elif p.startswith(PIN):
            view = pin = True
        elif p.startswith(ANY):
            return ALL
    return (lab, view, pin)


def decide(paths, ref="", head=""):
    """(lane, lab, view, pin) for the changed paths of a push or pull request to `ref`."""
    if ref == MAIN:
        return ("full", True, True, False)
    ref, head = ref.lower(), head.lower()
    if ref.startswith(GATE):
        return ("full", *ALL)
    paths = [p for p in paths if p != ""]
    if not paths:
        return ("full", *ALL)
    jobs, asked = lab_jobs(paths), ref.endswith("-full")
    if not asked and all(plain(p) and p.startswith((LAB, VIEW)) for p in paths):
        return ("lab" if jobs[0] else "lab-view", jobs[0], jobs[1], False)
    if "lab" in ref or "lab" in head:
        jobs = ALL
    if asked:  # it promises every test point, which only `lab` builds
        jobs = (True, *jobs[1:])
    return ("full", *jobs)


def points(paths, ref=""):
    """Which test points the `lab` job builds: "all", "regular" or "regular:CASE,CASE"."""
    ref = ref.lower()
    if ref == MAIN or ref.startswith(GATE) or ref.endswith("-full") or not ref.startswith(("refs/heads/", "refs/pull/")):
        return "all"
    paths = [p for p in paths if p != ""]
    if not paths or not all(plain(p) for p in paths):
        return "all"
    changed = set()
    for p in paths:
        if p.startswith(CASES):
            m = CASE.fullmatch(p)
            if not m:
                return "all"
            changed.add(m[1])
    return "regular" + (":" + ",".join(sorted(changed)) if changed else "")


def output(lane, lab, view, pin, which="all"):
    b = lambda x: "true" if x else "false"
    return f"lane={lane}\nlight={b(lane != 'full')}\nlab={b(lab)}\nview={b(view)}\npin={b(pin)}\npoints={which}\n"


def main(argv):
    ref, head, sep, it = "", "", "\n", iter(argv)
    for a in it:
        if a == "--ref":
            ref = next(it, "")
        elif a == "--head":
            head = next(it, "")
        elif a == "-z":
            sep = "\0"
        else:
            sys.stderr.write(__doc__)
            return 2
    data = sys.stdin.buffer.read().decode("utf-8", "surrogateescape")
    paths = data.split(sep)
    sys.stdout.write(output(*decide(paths, ref, head), points(paths, ref)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
