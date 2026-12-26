# Written for solidcorex. Apache-2.0.
# The path rules of ci_lane.py. Run: python3 -m unittest discover -s .github/scripts -p 'test_*.py'
import io
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_lane  # noqa: E402

V = "crates/scx-lab-view/src/main.rs"
L = "crates/scx-lab/src/lib.rs"
LT = "crates/scx-lab/tests/named.rs"
LB = "crates/scx-lab/baselines/a.json"
P = "crates/scx-lab-pin/src/main.rs"
K = "crates/scx-num/src/lib.rs"


class Lanes(unittest.TestCase):
    def lane(self, paths, ref="refs/heads/ci/area-x-1"):
        return ci_lane.decide(paths, ref)

    def test_viewer_only_is_lab_view(self):
        self.assertEqual(self.lane([V, "crates/scx-lab-view/index.html", "crates/scx-lab-view/Cargo.lock"]), ("lab-view", False, True, False))
        self.assertEqual(self.lane(["crates/scx-lab-view/.cargo/config.toml"]), ("lab-view", False, True, False))

    def test_lab_tests_only_skip_the_viewer(self):
        self.assertEqual(self.lane([LT]), ("lab", True, False, False))
        self.assertEqual(self.lane([LT, LB]), ("lab", True, False, False))

    def test_lab_sources_and_cases_run_the_viewer_too(self):
        # the viewer compiles the lab's library and bundles its published cases (build.rs)
        self.assertEqual(self.lane([L]), ("lab", True, True, False))
        self.assertEqual(self.lane(["crates/scx-lab/cases/published.txt"]), ("lab", True, True, False))
        self.assertEqual(self.lane(["crates/scx-lab/Cargo.toml"]), ("lab", True, True, False))

    def test_lab_and_viewer_is_lab_with_the_viewer(self):
        self.assertEqual(self.lane([LT, V]), ("lab", True, True, False))

    def test_anything_else_is_full(self):
        for other in [
            "crates/scx-num/src/lib.rs",
            "crates/scx-lab-pin/src/main.rs",  # links the pin: never in a light lane
            "crates/scx-labx/src/lib.rs",
            "crates/scx-lab",  # the directory entry itself, not a file under it
            "Cargo.toml",
            "Cargo.lock",
            ".github/workflows/ci.yml",
            ".github/scripts/ci_lane.py",
            "xtask/src/main.rs",
            "docs/02-testing.md",
            "layers.txt",
            "rust-toolchain.toml",
        ]:
            self.assertEqual(self.lane([V, other])[0], "full", other)
            self.assertEqual(self.lane([other, LT])[0], "full", other)

    def test_full_lane_runs_the_lab_jobs_the_paths_reach(self):
        for paths, jobs in [
            ([K], (False, False, False)),
            ([K, "docs/02-testing.md", "Cargo.toml", "Cargo.lock", "xtask/src/main.rs"], (False, False, False)),
            ([K, L], (True, True, True)),
            ([K, "crates/scx-lab/cases/box.points"], (True, True, True)),
            ([K, LT, LB], (True, False, False)),
            ([K, V], (False, True, False)),
            ([P], (False, True, True)),  # the viewer links the pin comparison
            ([P, LT], (True, True, True)),
            ([K, "crates/scx-labx/src/lib.rs"], (True, True, True)),
            ([K, "crates/scx-lab"], (True, True, True)),
        ]:
            for order in (paths, paths[::-1]):
                self.assertEqual(self.lane(order), ("full", *jobs), order)

    def test_what_the_lab_jobs_are_built_with_runs_them(self):
        for shared in [
            ".github/workflows/ci.yml",
            ".github/scripts/ci_lane.py",
            ".github/scripts/pin.sh",
            ".github/actions/pin/action.yml",
            ".cargo/config.toml",
            ".cargo/link-x86_64-linux.sh",
            "rust-toolchain.toml",
            "clippy.toml",
        ]:
            for paths in ([shared], [K, shared], [shared, K], [LT, shared], [shared, V]):
                self.assertEqual(self.lane(paths), ("full", True, True, True), paths)
        # only `lab` and `lab-view` keep a build disk
        self.assertEqual(self.lane([K, "xtask/src/warm_target.rs"]), ("full", True, True, False))
        self.assertEqual(self.lane(["xtask/src/warm_target.rs", P]), ("full", True, True, True))
        # the same names elsewhere are not those files
        for other in ["crates/scx-num/.cargo/config.toml", "crates/scx-num/clippy.toml", "docs/.github/x", "rust-toolchain.toml.md"]:
            self.assertEqual(self.lane([other]), ("full", False, False, False), other)

    def test_doubt_runs_every_lab_job(self):
        for odd in ["crates/scx-lab-view/../scx-num/src/lib.rs", "/crates/scx-lab-view/x", "crates/scx-lab-view//x", "crates/scx-lab/./x"]:
            self.assertEqual(self.lane([odd]), ("full", True, True, True), odd)
            self.assertEqual(self.lane([K, odd]), ("full", True, True, True), odd)
        self.assertEqual(self.lane([]), ("full", True, True, True))
        self.assertEqual(self.lane([""]), ("full", True, True, True))

    def test_main_and_gates_whatever_changed(self):
        for paths in ([V], [LT], [K], []):
            self.assertEqual(self.lane(paths, "refs/heads/ci/gate-1105"), ("full", True, True, True))
            # main writes the lab's and the viewer's build disks; lab-pin ran on the gate
            self.assertEqual(self.lane(paths, "refs/heads/main"), ("full", True, True, False))
        # a branch merely named like main or a gate elsewhere is not one
        self.assertEqual(self.lane([V], "refs/heads/ci/area-gate-1"), ("lab-view", False, True, False))
        self.assertEqual(self.lane([K], "refs/heads/ci/area-gate-1"), ("full", False, False, False))
        self.assertEqual(self.lane([V], ""), ("lab-view", False, True, False))

    def test_a_full_request_keeps_the_path_rules_and_always_runs_the_lab(self):
        ref = "refs/heads/ci/area-x-1-full"
        self.assertEqual(self.lane([V], ref), ("full", True, True, False))
        self.assertEqual(self.lane([LT], ref), ("full", True, False, False))
        # a kernel-only change under a name without `lab`: every point is promised, so its job runs
        self.assertEqual(self.lane([K], ref), ("full", True, False, False))
        self.assertEqual(ci_lane.points([K], ref), "all")
        # the suffix is a push request's: a pull request's branch name does not ask for it
        self.assertEqual(ci_lane.decide([K], "refs/pull/7/merge", "fix-full"), ("full", False, False, False))
        self.assertEqual(ci_lane.points([K], "refs/pull/7/merge"), "regular")

    def test_a_name_only_adds_lab_jobs(self):
        every = ("full", True, True, True)
        self.assertEqual(self.lane([K], "refs/heads/ci/area-lab-x-1"), every)
        self.assertEqual(ci_lane.decide([K], "refs/pull/7/merge", "lab-fix"), every)
        self.assertEqual(ci_lane.decide([K], "refs/pull/7/merge", "fix"), ("full", False, False, False))
        self.assertEqual(ci_lane.decide([K, L], "refs/pull/7/merge", "fix"), every)
        # in any case, as the workflow's `contains` reads it
        self.assertEqual(self.lane([K], "refs/heads/ci/area-LAB-x-1"), every)
        self.assertEqual(ci_lane.decide([K], "refs/pull/7/merge", "Lab-fix"), every)
        self.assertEqual(self.lane([V], "refs/heads/ci/Gate-7"), every)
        self.assertEqual(self.lane([V], "refs/heads/ci/area-x-1-FULL"), ("full", True, True, False))
        self.assertEqual(self.lane([K], "refs/heads/Main"), ("full", False, False, False))
        # a light lane stays as its paths say
        self.assertEqual(self.lane([LT], "refs/heads/ci/area-lab-x-1"), ("lab", True, False, False))

    def test_which_points_a_run_builds(self):
        case = "crates/scx-lab/cases/"
        ref = "refs/heads/ci/area-lab-x-1"
        for paths, want in [
            ([K], "regular"),
            ([LT], "regular"),
            ([L, V], "regular"),
            # a case it changed runs whole, the old and the new name of a renamed one
            ([K, case + "ring.rhai"], "regular:ring"),
            ([case + "b.points", case + "a.rhai", case + "b.rhai"], "regular:a,b"),
            # doubt
            ([], "all"),
            ([""], "all"),
            ([K, "/etc/x"], "all"),
            ([K, "crates/x/../y"], "all"),
            ([case + "published.txt", case + "a.rhai"], "all"),
            ([case + "a,b.rhai"], "all"),
            ([case + "sub/a.rhai"], "all"),
            ([case + "a.points\n"], "all"),
        ]:
            self.assertEqual(ci_lane.points(paths, ref), want, paths)
        self.assertEqual(ci_lane.points([K], "refs/pull/7/merge"), "regular")
        for full in ["refs/heads/main", "refs/heads/ci/gate-1105", "refs/heads/ci/Gate-7", ref + "-full", ref + "-FULL", "refs/tags/v1", ""]:
            self.assertEqual(ci_lane.points([K], full), "all", full)
        # a branch only named like a gate
        self.assertEqual(ci_lane.points([K], "refs/heads/ci/area-gate-1"), "regular")

    def test_output_and_cli(self):
        self.assertEqual(ci_lane.output("lab", True, False, False, "regular"), "lane=lab\nlight=true\nlab=true\nview=false\npin=false\npoints=regular\n")
        self.assertEqual(ci_lane.output("full", True, True, True), "lane=full\nlight=false\nlab=true\nview=true\npin=true\npoints=all\n")
        for args, data, want in [
            (["-z", "--ref", "refs/heads/ci/x"], f"{V}\0{LT}\0", "lane=lab\nlight=true\nlab=true\nview=true\npin=false\npoints=regular\n"),
            ([], f"{V}\n", "lane=lab-view\nlight=true\nlab=false\nview=true\npin=false\npoints=all\n"),
            (["--ref", "refs/heads/ci/gate-7"], f"{V}\n", "lane=full\nlight=false\nlab=true\nview=true\npin=true\npoints=all\n"),
            (["--ref", "refs/pull/7/merge", "--head", "lab-x"], f"{K}\n", "lane=full\nlight=false\nlab=true\nview=true\npin=true\npoints=regular\n"),
            ([], "", "lane=full\nlight=false\nlab=true\nview=true\npin=true\npoints=all\n"),
        ]:
            stdin, stdout = sys.stdin, sys.stdout
            sys.stdin = io.TextIOWrapper(io.BytesIO(data.encode()))
            sys.stdout = io.StringIO()
            try:
                self.assertEqual(ci_lane.main(args), 0)
                self.assertEqual(sys.stdout.getvalue(), want)
            finally:
                sys.stdin, sys.stdout = stdin, stdout


if __name__ == "__main__":
    unittest.main()
