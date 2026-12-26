# Written for solidcorex. Apache-2.0.
"""The probe's words (ci_probe.py). Run: python3 -m unittest discover -s .github/scripts -p 'test_*.py'"""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ci_probe import Bad, encode, inside, load, plan, run  # noqa: E402


class Words(unittest.TestCase):
    def test_a_filtered_test_mounts_the_tests_disk(self):
        env, disk, target, manifest, cmd, _ = plan(["SCX_CHECKS=1", "test", "-p", "scx-blend", "--test", "all", "still_ball"])
        self.assertEqual((env, disk, target, manifest), ({"SCX_CHECKS": "1"}, "tests", "target", "Cargo.toml"))
        self.assertEqual(cmd[:7], ["cargo", "nextest", "run", "-p", "scx-blend", "--test", "all"])
        self.assertEqual(cmd[-2:], ["--", "still_ball"])

    def test_the_differential_suite_has_its_own_disk(self):
        self.assertEqual(plan(["test", "-p", "scx-difftest", "-E", "test(=t_rig::x)"])[1], "difftest")

    def test_live_output(self):
        cmd = plan(["test", "-p", "a", "--no-capture", "b"])[4]
        self.assertIn("--no-capture", cmd)
        self.assertNotIn("--success-output", cmd)

    def test_a_lab_command(self):
        _, disk, target, _, cmd, files = plan(["lab", "points", "check", "a.rhai", "a.points"])
        self.assertEqual((disk, target), ("lab", "crates/scx-lab/target"))
        self.assertEqual(cmd[-4:], ["points", "check", "a.rhai", "a.points"])
        self.assertEqual(files, ["a.rhai", "a.points"])
        for part in ("--regular", "--marked"):  # PF8070
            _, _, _, _, cmd, files = plan(["lab", "points", "check", "a.rhai", "a.points", part])
            self.assertEqual((cmd[-1], files), (part, ["a.rhai", "a.points"]))
        plan(["lab", "run", "c/a.rhai", "w=1.5", "side=left", "--mode", "sample"])
        plan(["lab", "sweep", "a.rhai", "--sweep", "near"])

    def test_whole_suites_are_refused(self):
        for words in (["-p", "scx-blend"], ["-p", "scx-blend", "--lib"], ["-p", "scx-blend", "--test", "all"]):
            with self.assertRaises(Bad):
                plan(["test", *words])
        plan(["test", "-p", "scx-step", "--test", "one_program"])

    def test_anything_else_is_refused(self):
        for words in ([], ["bash", "-c", "true"], ["PATH=x", "test", "-p", "a", "b"], ["test", "b"], ["test", "-p"],
                      ["test", "-p", "a", "--config", "x", "b"], ["test", "-p", "a;b", "c"],
                      ["test", "-p", "a", "--run-ignored", "x", "b"], ["test", "-p", "a", "-E", "-x"],
                      ["test", "-p", "a", "-E", "--config=x"], ["test", "-p", "a", "--skip", "b"]):
            with self.assertRaises(Bad, msg=str(words)):
                plan(words)

    def test_empty_and_unprintable_words_are_refused(self):
        for w in ("", " ", "b\nc", "b\rc", "b\0", "b\tc", "\x1b[2J", "\x7f", "\x85", "\u2028", "\u202e", "\xe9"):
            for words in (["test", "-p", "a", w], ["test", "-p", "a", "-E", w], ["SCX_RIG_ONLY=" + w, "test", "-p", "a", "b"]):
                with self.assertRaises(Bad, msg=str(words)):
                    plan(words)

    def test_the_lab_commands_that_write_or_read_elsewhere_are_refused(self):
        for words in ([], ["record", "a.rhai", "--out", "x"], ["points", "adopt", "a.rhai", "a.points"], ["points"],
                      ["points", "check", "a.rhai"], ["points", "check", "a.rhai", "a.points", "--all"], ["points", "check", "a.rhai", "a.points", "--marked", "--regular"], ["compare", "a.pin"], ["compare-all"], ["notes", "rows", "x"],
                      ["gate", "../x.rhai"], ["gate", "/x.rhai"], ["gate", "a/../x.rhai"], ["gate", "a//x.rhai"],
                      ["gate", "x.txt"], ["gate", "--mode"], ["gate", "a.rhai", "--out", "x"], ["gate", "a.rhai", "--sweep", "x"],
                      ["run", "a.rhai", "k=/etc/passwd"], ["run", "a.rhai", "--mode", "x"], ["params", "a.rhai", "k=1"]):
            with self.assertRaises(Bad, msg=str(words)):
                plan(["lab", *words])

    def test_settings_are_a_fixed_list_without_paths(self):
        test = ["test", "-p", "a", "b"]
        plan(["SCX_DIFFTEST_PROOFS=sample", "SCX_RIG_ONLY=24992", "SCX_FORM_TWIN_SHARD=0/4", *test])
        for s in ("SCX_CHECK_RECORD=x", "SCX_P21_CORPUS=x", "SCX_HLR_DUMP=x", "SCX_BLESS_RIG=1", "RUSTFLAGS=x", "SCX_NEW=1",
                  "SCX_RIG_ONLY=/etc/x", "SCX_RIG_ONLY=a/../b", "SCX_RIG_ONLY=", "SCX_CHECKS=2", "SCX_DIFFTEST_PROOFS=defer"):
            with self.assertRaises(Bad, msg=s):
                plan([s, *test])
        with self.assertRaises(Bad):
            plan(["SCX_CHECKS=1", "SCX_CHECKS=1", *test])

    def test_a_request_file_hides_nothing(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "r")
            words = ["test", "-p", "a", "b"]
            for text, good in ((encode(words), True), (encode(words)[:-1], False), ('{"words": ["\\u0074est"]}\n', False),
                               ('{"words": ["test"], "x": 1}\n', False), ("[]", False), ("", False)):
                with open(f, "w", encoding="utf-8") as h:
                    h.write(text)
                if good:
                    self.assertEqual(load(f), words)
                else:
                    with self.assertRaises(Bad, msg=text):
                        load(f)

    def test_files_are_plain_files_of_the_tree(self):
        with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as out:
            os.mkdir(os.path.join(d, "c"))
            for p in (os.path.join(d, "c", "a.rhai"), os.path.join(out, "b.rhai")):
                open(p, "w", encoding="utf-8").close()
            os.symlink(os.path.join(out, "b.rhai"), os.path.join(d, "c", "link.rhai"))
            os.symlink(out, os.path.join(d, "dir"))
            os.symlink("a.rhai", os.path.join(d, "c", "near.rhai"))
            inside(["c/a.rhai"], d)
            for f in ("c/link.rhai", "dir/b.rhai", "c/near.rhai", "c/none.rhai", "c"):
                with self.assertRaises(Bad, msg=f):
                    inside([f], d)


class Running(unittest.TestCase):
    def test_the_status_is_the_commands(self):
        self.assertEqual(run([sys.executable, "-c", "raise SystemExit(3)"], {}), 3)

    def test_a_long_run_is_stopped(self):
        self.assertEqual(run([sys.executable, "-c", "import time; time.sleep(60)"], {}, limit=0.5, grace=5), 124)


if __name__ == "__main__":
    unittest.main()
