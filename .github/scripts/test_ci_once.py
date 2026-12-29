# Written for solidcorex. Apache-2.0.
# "Run once" (ci_once.py): which answers of GitHub's leave a push's suites to its pull request's run, which jobs of
# ci.yml then run for each kind of event, and that main never takes a run without suites for one that passed them.
import copy
import datetime
import json
import os
import re
import subprocess
import sys
import tempfile
import textwrap
import unittest

import ci_once

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REPO = "tangency-labs/scx"
SHA = "a" * 40
NOW = datetime.datetime(2026, 12, 27, 12, 0, tzinfo=datetime.timezone.utc)
PUSHED = "2026-12-27T11:58:58Z"
SUITES = {"tests-build", "xplat", "difftest", "rig", "lab", "lab-pin", "lab-view"}  # those that ask `once` themselves
TESTS = {"tests-shard", "tests"}  # they follow tests-build


def run(**k):
    return {
        "id": 7, "event": "pull_request", "path": ".github/workflows/ci.yml", "head_sha": SHA, "head_branch": "fix",
        "head_repository": {"full_name": REPO}, "status": "in_progress", "conclusion": None,
        "created_at": "2026-12-27T11:59:00Z", "run_started_at": "2026-12-27T11:59:00Z", "pull_requests": [pull()], **k,
    }


def pull(base="main", sha=SHA):
    return {"number": 5, "base": {"ref": base}, "head": {"sha": sha}}


def workflow():
    with open(os.path.join(ROOT, ".github/workflows/ci.yml"), encoding="utf-8") as f:
        return f.read()


def jobs():
    """{job: (its needs, its `if`)}"""
    out = {}
    for name, body in re.findall(r"(?ms)^  ([a-z-]+):\n(.*?)(?=^  [a-z-]+:\n|\Z)", workflow().split("\njobs:\n")[1]):
        needs = re.search(r"(?m)^    needs: \[?([a-z, -]+)\]?$", body)
        cond = re.search(r"(?m)^    if: (.*?)(?: #.*)?$", body)
        cond = cond[1] if cond else "true"
        out[name] = (needs[1].split(", ") if needs else [], cond.removeprefix("${{ ").removesuffix(" }}"))
    return out


def holds(cond, github, needs, switch):
    """A job's `if`, for the few forms ci.yml uses: GitHub compares text without regard to case, and a missing value is ''."""
    text = re.sub(r"!(?!=)", " not ", cond).replace("&&", " and ").replace("||", " or ").replace("true", "True")
    text = re.sub(r"'[^']*'", lambda m: m[0].replace("True", "true").lower(), text)
    text = re.sub(r"needs\.([a-z-]+)\.(outputs\.)?([a-z]+)", lambda m: f"need('{m[1]}', '{m[3]}')", text)
    text = re.sub(r"github\.([a-z_]+)", lambda m: f"github['{m[1]}']", text)
    text = text.replace("vars.RUN_ONCE", "switch")
    names = {
        "switch": switch.lower(),
        "github": {k: v.lower() for k, v in github.items()}, "need": lambda j, k: needs[j].get(k, ""), "cancelled": lambda: False, "always": lambda: True,
        "startsWith": lambda a, b: a.startswith(b), "contains": lambda a, b: b in a,
    }
    return bool(eval(text.strip(), {"__builtins__": {}}, names))  # the text is ci.yml's own


def ran(event="push", ref="refs/heads/fix", repo=REPO, twin="", lint="success", once="success", build="success", packed="true", switch="on", **gate):
    """The jobs that run. `twin`: what `once` would answer; `once` and `build`: how `once` and `tests-build` end, if they run; `switch`: RUN_ONCE."""
    github = {"event_name": event, "ref": ref, "ref_name": ref.split("/", 2)[2], "repository": repo}
    out, needs = set(), {}
    for name, (after, cond) in jobs().items():
        assert all(n in needs for n in after), name
        go = holds(cond, github, needs, switch)
        needs[name] = {"result": "success" if go else "skipped"}
        if go:
            out.add(name)
            needs[name].update({"gate": gate, "lint": {"result": lint}, "once": {"result": once, "twin": twin},
                                "tests-build": {"result": build, "packed": packed}}.get(name, {}))
    return out


class Twin(unittest.TestCase):
    def twin(self, *runs, ref="refs/heads/fix", total=None):
        return ci_once.twin({"total_count": len(runs) if total is None else total, "workflow_runs": list(runs)}, REPO, ref, SHA, PUSHED, NOW)

    def test_a_run_that_waits_or_goes_on_is_one(self):
        first = run(created_at="2026-12-27T11:58:55Z")  # made 3 s before the push's
        # a freshness filter, no more: up to 30 s before passes, and much later too (here 59 minutes after the push's)
        for made, yes in (("2026-12-27T11:58:28Z", True), ("2026-12-27T11:58:27Z", False), ("2026-12-27T12:57:58Z", True)):
            r = run(created_at=made)
            self.assertEqual(self.twin(r), 7 if yes else None, made)
        for r in (run(), run(status="queued"), first, run(path=".github/workflows/ci.yml@refs/pull/5/merge")):
            self.assertEqual(self.twin(r), 7, r)

    def test_any_other_run_is_none(self):
        table = {
            "no run yet, or no pull request": [],
            "passed long ago: an earlier push of the same commit": [
                run(status="completed", conclusion="success", created_at="2025-01-05T00:00:00Z", run_started_at="2025-01-05T00:00:00Z")],
            "passed just now": [run(status="completed", conclusion="success")],
            "goes on, but was made for an earlier push": [run(created_at="2026-12-27T11:50:00Z")],
            "an earlier push's, run again now": [run(created_at="2026-12-26T11:59:00Z")],
            "failed": [run(status="completed", conclusion="failure")],
            "cancelled (closed by hand, or replaced)": [run(status="completed", conclusion="cancelled")],
            "skipped": [run(status="completed", conclusion="skipped")],
            "waits for an approval": [run(status="waiting")],
            "waits for another run of its group": [run(status="pending")],
            "listed as going on for a day": [run(run_started_at="2026-12-26T11:00:00Z")],
            "of an older commit": [run(head_sha="b" * 40)],
            "the pull request is at another commit by now": [run(pull_requests=[pull(sha="b" * 40)])],
            "the pull request was closed (GitHub lists none)": [run(pull_requests=[])],
            "against another branch than main, so perhaps in a light lane": [run(pull_requests=[pull(base="other")])],
            "a fork's branch at the same commit": [run(head_repository={"full_name": "someone/scx"})],
            "a deleted fork's": [run(head_repository=None)],
            "of another branch at the same commit": [run(head_branch="fix-2")],
            "another workflow": [run(path=".github/workflows/fuzz.yml")],
            "a push": [run(event="push")],
        }
        for why, runs in table.items():
            self.assertIsNone(self.twin(*runs), why)

    def test_several_runs_of_one_commit(self):
        failed = run(id=8, status="completed", conclusion="failure")
        self.assertEqual(self.twin(run(), run(id=9)), 9)  # two pull requests from one branch, or one opened again
        self.assertIsNone(self.twin(run(), failed))
        self.assertEqual(self.twin(run(), run(id=8, status="completed", conclusion="success")), 7)  # the live one counts
        self.assertEqual(self.twin(run(), run(id=8, event="push", status="completed", conclusion="failure")), 7)
        self.assertIsNone(self.twin(run(), total=2))  # one is not listed

    def test_branches_that_run_for_themselves(self):
        for name in ("main", "ci/gate-1300", "ci/area-x", "ci/probe-x", "a-form-twin-1", "Fast-Mode", "x-sample-census", "x-full", "fix-FULL", "Fix-Full"):
            self.assertIsNone(self.twin(run(head_branch=name), ref=f"refs/heads/{name}"), name)
        self.assertIsNone(self.twin(run(head_branch="refs/tags/v1"), ref="refs/tags/v1"))

    def test_an_answer_that_does_not_read_is_no(self):
        good = {"total_count": 1, "workflow_runs": [run()]}
        now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        good["workflow_runs"][0].update(run_started_at=now, created_at=now)
        cases = [("", False), ("[]", False), ("{}", False), ('{"message": "Not Found"}', False), (json.dumps(good), True)]
        for key in ("head_sha", "pull_requests", "status", "head_repository", "created_at"):
            bad = copy.deepcopy(good)
            del bad["workflow_runs"][0][key]
            cases.append((json.dumps(bad), False))
        for text, yes in cases:
            r = subprocess.run([sys.executable, ci_once.__file__, REPO, "refs/heads/fix", SHA, now], input=text, capture_output=True, text=True, timeout=60)
            want = f"twin=true\nrun=https://github.com/{REPO}/actions/runs/7\n" if yes else "twin=false\n"
            self.assertEqual((r.returncode, r.stdout), (0, want), text)
        r = subprocess.run([sys.executable, ci_once.__file__, REPO, "refs/heads/fix", SHA, ""], input=json.dumps(good), capture_output=True, text=True, timeout=60)
        self.assertEqual((r.returncode, r.stdout), (0, "twin=false\n"))  # when the push was made is not known


class Jobs(unittest.TestCase):
    FULL = {"lab": "true", "view": "true", "pin": "true"}

    def test_the_suites_are_left_out_for_a_twin_alone(self):
        self.assertEqual(ran(twin="true", **self.FULL), {"gate", "lint", "once"})
        for answer in ({"twin": "false"}, {}, {"once": "failure"}, {"once": "cancelled"}):
            self.assertEqual(ran(**answer, **self.FULL), {"gate", "lint", "once"} | SUITES | TESTS, answer)

    def test_the_switch_is_off_by_default(self):
        every = {"gate", "lint"} | SUITES | TESTS
        self.assertEqual(ran(twin="true", switch="", **self.FULL), every)
        self.assertEqual(ran(twin="true", switch="off", **self.FULL), every)
        self.assertEqual(ran(twin="true", switch="ON", **self.FULL), {"gate", "lint", "once"})  # so `on` is no branch's name
        self.assertEqual(ran(twin="true", switch="another", **self.FULL), every)
        self.assertEqual(ran(twin="true", switch="fix", **self.FULL), {"gate", "lint", "once"})  # that branch alone
        self.assertEqual(workflow().count("vars.RUN_ONCE"), 2)

    def test_every_other_run_is_as_before_and_asks_nothing(self):
        # `twin` here: were it asked, the answer would be yes
        for k in ({"event": "pull_request", "ref": "refs/pull/5/merge"}, {"repo": "someone/scx"}, {"ref": "refs/heads/ci/area-x"}):
            self.assertEqual(ran(twin="true", **k, **self.FULL), {"gate", "lint"} | SUITES | TESTS, k)
        for ref in ("refs/heads/main", "refs/heads/ci/gate-1300"):
            self.assertEqual(ran(ref=ref, twin="true", **self.FULL), {"gate", "lint", "fast", "bench-compile", "pack"} | SUITES | TESTS)
        self.assertEqual(ran(lint="failure", twin="true", **self.FULL), {"gate", "lint"})
        light = {"light": "true", "lab": "false", "view": "true", "pin": "false"}
        self.assertEqual(ran(twin="true", **light), {"gate", "lint-static", "lab-view"})

    def test_the_check_tests_reports_whatever_became_of_the_build(self):
        # skipped only with the build (the light lane, a twin and a failed lint are above)
        for build in ("failure", "cancelled"):
            self.assertEqual(ran(build=build, packed="", **self.FULL) & (TESTS | {"tests-build"}), {"tests-build", "tests"}, build)
        # a failed doctest: the four machines run all the same
        self.assertLessEqual(TESTS, ran(build="failure", **self.FULL))
        # main, the same tree passed, or a fork with one machine: nothing was packed
        self.assertEqual(ran(ref="refs/heads/main", packed="", passed="true") & (TESTS | {"tests-build"}), {"tests-build", "tests"})

    def test_every_suite_waits_for_the_answer(self):
        for name, (after, cond) in jobs().items():
            asks = "needs.once.outputs.twin != 'true'" in cond
            self.assertEqual((name in SUITES, name in SUITES), ("once" in after, asks), name)


class MainsReuse(unittest.TestCase):
    """`gate`'s look on main, run as written with `gh` stubbed: a push run whose suites were left out does not count."""

    def passed(self, suites, event="push"):
        lines = workflow().split("\n")
        at = lines.index("        run: |", lines.index("      - id: look")) + 1
        end = next(i for i in range(at, len(lines)) if lines[i] and not lines[i].startswith(" " * 10))
        steps = {"tests": "Run the tests", "difftest": "Run the differential tests", "rig": "Run the rig cases"}
        listed = [
            {"name": n, "conclusion": "success" if n == "lint" else suites,
             "steps": [{"name": steps[n], "conclusion": "success"}] if n in steps and suites == "success" else []}
            for n in ("lint", "tests", "difftest", "rig", "xplat (wasm32-wasip1)", "xplat (aarch64)")
        ]
        earlier = {"path": ".github/workflows/ci.yml", "name": "ci", "head_repository": {"full_name": REPO}, "head_commit": {"tree_id": "t"}, "id": 3}
        with tempfile.TemporaryDirectory() as d:
            for name, value in (("commits", {"tree": {"sha": "t"}}), ("jobs", {"jobs": listed}), ("runs", {"workflow_runs": [earlier]})):
                with open(f"{d}/{name}", "w", encoding="utf-8") as f:
                    json.dump(value, f)
            with open(f"{d}/gh", "w", encoding="utf-8") as f:
                f.write(f'#!/bin/bash\ncase $2 in */git/commits/*) a=commits;; */jobs*) a=jobs;; *event=push*status=success*) a=runs;; *) exit 1;; esac\njq -r "$4" {d}/$a\n')
            os.chmod(f"{d}/gh", 0o755)
            env = {**os.environ, "PATH": f"{d}:{os.environ['PATH']}", "REPO": REPO, "EVENT": event, "REF": "refs/heads/main", "GITHUB_SHA": SHA,
                   "GITHUB_RUN_ID": "9", "GITHUB_OUTPUT": f"{d}/out", "GITHUB_STEP_SUMMARY": f"{d}/summary"}
            r = subprocess.run(["bash", "-e", "-c", textwrap.dedent("\n".join(lines[at:end]))], env=env, capture_output=True, text=True, timeout=60)
            self.assertEqual(r.returncode, 0, r.stderr)
            if not os.path.exists(f"{d}/out"):
                return False
            with open(f"{d}/out", encoding="utf-8") as f:
                return "passed=true" in f.read()

    def test_a_run_without_its_suites_is_not_reused(self):
        self.assertTrue(self.passed("success"))
        self.assertFalse(self.passed("skipped"))


if __name__ == "__main__":
    unittest.main()
