# Written for solidcorex. Apache-2.0.
# The job `tests` over four machines (ci_tests.py): what is packed for them, and that anything but every listed test
# running exactly once is red. The steps of ci.yml that decide are run here as they are written.
import io
import json
import os
import re
import subprocess
import tempfile
import textwrap
import unittest
from contextlib import redirect_stdout
from xml.sax.saxutils import quoteattr

import ci_tests
from test_ci_once import ROOT, workflow

LISTED = [(p, f"m::t{i}") for p in ("a", "a::all", "b") for i in range(5)]


def junit(tests, failed=(), skipped=()):
    suites = {}
    for p, t in tests:
        suites.setdefault(p, []).append(t)
    body = "".join(
        f"<testsuite name={quoteattr(p)}>" + "".join(
            f"<testcase name={quoteattr(t)} classname={quoteattr(p)}>{'<failure/>' if (p, t) in failed else ''}{'<skipped/>' if (p, t) in skipped else ''}</testcase>" for t in ts) + "</testsuite>"
        for p, ts in suites.items())
    return f'<?xml version="1.0" encoding="UTF-8"?><testsuites name="nextest-run">{body}</testsuites>'


class Case(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.dir = os.path.realpath(d.name)

    def put(self, path, text):
        path = os.path.join(self.dir, path)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path

    def machines(self, *parts):
        """The files of a run: one list a machine, None for a machine that left none."""
        self.put("tests-names/names.txt", "".join(f"{p} {t}\n" for p, t in LISTED))
        for k, part in enumerate(parts, 1):
            if part is not None:
                self.put(f"tests-ran/tests-ran-{k}/junit.xml", part if isinstance(part, str) else junit(part))


def quarters():
    return [LISTED[k::4] for k in range(4)]


class Check(Case):
    def wrong(self, *parts, build="success", shards="success"):
        self.machines(*parts)
        with redirect_stdout(io.StringIO()) as out:
            wrong = ci_tests.check(build, shards, os.path.join(self.dir, "tests-names/names.txt"), os.path.join(self.dir, "tests-ran"))
        self.assertEqual("exactly once" in out.getvalue(), not wrong)
        return wrong

    def test_each_test_once_is_right(self):
        self.assertEqual(self.wrong(*quarters()), [])

    def test_a_dropped_test_is_named(self):
        q = quarters()
        gone = q[2].pop()
        self.assertEqual(self.wrong(*q), [f"1 did not run: {gone[0]} {gone[1]}"])

    def test_a_doubled_test_is_named(self):
        for at in (0, 3):  # on the same machine, and on another
            q = quarters()
            q[at].append(q[0][0])
            self.assertEqual(self.wrong(*q), ["1 ran more than once: a m::t0"])

    def test_a_dropped_and_a_doubled_one_do_not_cancel_out(self):
        q = quarters()
        q[1][0] = q[0][0]
        self.assertEqual(self.wrong(*q), ["1 did not run: a m::t1", "1 ran more than once: a m::t0"])

    def test_an_unknown_test_is_named(self):
        q = quarters()
        q[1].append(("b", "m::new"))
        self.assertEqual(self.wrong(*q), ["1 ran and are not in the list: b m::new"])

    def test_the_program_counts_not_the_name_alone(self):
        q = quarters()
        q[0][0] = ("a::other", q[0][0][1])
        self.assertEqual(len(self.wrong(*q)), 2)

    def test_a_missing_or_broken_file_is_red(self):
        for bad in (None, "", "<testsuites>", "<testsuites><testsuite><testcase/></testsuite></testsuites>"):
            self.setUp()
            q = quarters()
            q[3] = bad
            wrong = self.wrong(*q)
            self.assertIn("machine 4 left no list", wrong[0])
            self.assertIn(f"{len(LISTED[3::4])} did not run", wrong[1])

    def test_an_empty_shard_is_red_even_if_the_others_ran_all(self):
        q = quarters()
        self.assertEqual(self.wrong(q[0], q[1], q[2] + q[3], []), ["machine 4 ran nothing"])

    def test_a_failed_test_is_red_and_named(self):
        q = quarters()
        q[1] = junit(q[1], failed=[("a", "m::t1")])
        self.assertEqual(self.wrong(*q), ["1 failed: a m::t1"])

    def test_a_skipped_test_is_red_and_named(self):
        q = quarters()
        q[0] = junit(q[0], skipped=[("a", "m::t0")])
        self.assertEqual(self.wrong(*q), ["1 were to run and were skipped: a m::t0"])
        q[1] = junit([*LISTED[1::4], ("a", "m::t0")])  # that it ran on another machine does not mend it
        self.assertEqual(len(self.wrong(*q)), 2)

    def test_a_job_that_did_not_succeed_is_red_whatever_the_files_say(self):
        for how in ("failure", "cancelled", "skipped", ""):
            self.assertEqual(len(self.wrong(*quarters(), shards=how)), 1, how)
            self.assertEqual(len(self.wrong(*quarters(), build=how)), 1, how)

    def test_a_list_that_does_not_read_is_red(self):
        for text in ("", "a m::t0\na m::t0\n", "a\n", None):
            self.machines(*quarters())
            path = self.put("other", text or "")
            with redirect_stdout(io.StringIO()):
                wrong = ci_tests.check("success", "success", path if text is not None else path + "-none", os.path.join(self.dir, "tests-ran"))
            self.assertEqual(len(wrong), 1, text)
            self.assertIn("did not read", wrong[0], text)


class Names(unittest.TestCase):
    def answer(self, **case):
        cases = {"m::a": {"ignored": False, "filter-match": {"status": "matches"}},
                 "m::b": {"ignored": True, "filter-match": {"status": "mismatch", "reason": "ignored"}}, **case}
        return {"rust-suites": {"p::all": {"status": "listed", "testcases": cases}}}

    def test_ignored_tests_are_left_out_and_nothing_else_is(self):
        self.assertEqual(ci_tests.names(self.answer()), [("p::all", "m::a")])
        out = {"ignored": False, "filter-match": {"status": "mismatch", "reason": "default-filter"}}
        with self.assertRaises(ValueError):
            ci_tests.names(self.answer(**{"m::c": out}))
        skipped = self.answer()
        skipped["rust-suites"]["p::all"]["status"] = "skipped"
        for bad in ({"rust-suites": {}}, skipped):
            with self.assertRaises(ValueError):
                ci_tests.names(bad)


class Files(Case):
    def files(self, program="target/debug/deps/a-1", other="debug/a"):
        listed = {
            "rust-build-meta": {"target-directory": f"{self.dir}/target", "non-test-binaries": {"a": [{"name": "a", "path": other}]}},
            "rust-binaries": {"a": {"binary-path": f"{self.dir}/{program}"}},
        }
        path = self.put("target/list.json", json.dumps(listed))
        here = os.getcwd()
        os.chdir(self.dir)
        try:
            return ci_tests.files(os.path.relpath(path))
        finally:
            os.chdir(here)

    def test_the_listed_programs_and_the_list_alone(self):
        for f in ("target/debug/deps/a-1", "target/debug/a", "target/debug/deps/b-2", "target/secret", "x"):
            self.put(f, "")
        self.assertEqual(self.files(), ["target/debug/a", "target/debug/deps/a-1", "target/list.json"])
        for bad in ("target/debug/deps/none", "target/debug/deps", "x", "target/../x"):
            with self.assertRaises(ValueError, msg=bad):
                self.files(program=bad)
        os.symlink("/etc/hostname", f"{self.dir}/target/link")
        with self.assertRaises(ValueError):
            self.files(program="target/link")


class Workflow(Case):
    """The last job's step, as ci.yml has it."""

    def step(self, build="success", shards="success", one=""):
        text = workflow()
        job = text[text.index("\n  tests:\n"):text.index("\n  xplat:\n")]
        body = re.search(r"(?ms)^      - name: Run the tests\n.*?^        run: \|\n(.*?)(?=^      - )", job)[1]
        if not os.path.exists(f"{self.dir}/.github"):
            os.symlink(os.path.join(ROOT, ".github"), f"{self.dir}/.github")
        env = {**os.environ, "BUILD": build, "SHARDS": shards, "ONE_MACHINE": one, "GITHUB_STEP_SUMMARY": f"{self.dir}/summary"}
        return subprocess.run(["bash", "-e", "-c", textwrap.dedent(body)], cwd=self.dir, env=env, capture_output=True, text=True, timeout=60)

    def test_it_passes_only_when_everything_ran(self):
        self.machines(*quarters())
        self.assertEqual(self.step().returncode, 0)
        self.assertNotEqual(self.step(shards="failure").returncode, 0)
        self.assertNotEqual(self.step(build="failure").returncode, 0)
        os.remove(f"{self.dir}/tests-ran/tests-ran-2/junit.xml")
        r = self.step()
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("machine 2 left no list", r.stdout)

    def test_a_fork_with_one_machine_goes_by_its_build_job(self):
        self.assertEqual(self.step(shards="skipped", one="ubuntu-24.04").returncode, 0)
        self.assertNotEqual(self.step(build="failure", shards="skipped", one="ubuntu-24.04").returncode, 0)

    def test_the_machines_are_as_many_as_the_check_expects(self):
        text = workflow()
        self.assertIn(f"shard: [{', '.join(str(k) for k in range(1, ci_tests.SHARDS + 1))}]", text)
        self.assertIn(f"--partition slice:${{{{ matrix.shard }}}}/{ci_tests.SHARDS}\n", text)
        self.assertIn(f"name: tests (${{{{ matrix.shard }}}}/{ci_tests.SHARDS})\n", text)

    def test_the_document_names_the_runners_ci_yml_asks_for(self):
        with open(os.path.join(ROOT, "docs/02-testing.md"), encoding="utf-8") as f:
            rows = dict(re.findall(r"(?m)^\| `(tests[^|]*?) \| [^|]*?([0-9]+) vCPU Blacksmith runner", f.read()))
        jobs = dict(re.findall(r"(?m)^  (tests[a-z-]*):\n(?:(?!  [a-z-]+:\n).*\n)*?    runs-on: .*?blacksmith-([0-9]+)vcpu", workflow()))
        self.assertEqual(rows["tests-build`"], jobs["tests-build"])
        self.assertEqual(rows["tests (1/4)` to `tests (4/4)`"], jobs["tests-shard"])


if __name__ == "__main__":
    unittest.main()
