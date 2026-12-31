# Written for solidcorex. Apache-2.0.
# pack_release.py: what it refuses in a packed manifest, and when a version counts as published already.
import hashlib
import io
import subprocess
import tarfile
import tempfile
import unittest
import urllib.error
from pathlib import Path
from unittest import mock

import pack_release

ALL = {"scx-base": "0.1.1", "scx-num": "0.1.1", "scx-cadir-model": "0.1.0"}


def manifest(package=None, **tables):
    return {"package": {"name": "scx-num", "version": "0.1.1", "publish": ["crates-io"], **(package or {})}, **tables}


def crate(**files):
    out = io.BytesIO()
    with tarfile.open(fileobj=out, mode="w:gz") as t:
        for name, text in files.items():
            entry = tarfile.TarInfo("scx-num-0.1.1/" + name)
            entry.size = len(text)
            t.addfile(entry, io.BytesIO(text))
    return out.getvalue()


class Manifests(unittest.TestCase):
    def wrong(self, m):
        return list(pack_release.wrong_manifest("scx-num", "0.1.1", m, ALL))

    def test_a_right_one(self):
        needs = {"scx-base": {"version": "=0.1.1"}, "scx-cadir-model": {"version": "=0.1.0"}, "libm": {"version": "0.2"}}
        self.assertEqual(self.wrong(manifest(dependencies=needs)), [])

    def test_wrong_ones(self):
        table = {
            "another version": manifest({"version": "0.1.0"}),
            "for any registry": manifest({"publish": True}),
            "a path": manifest(dependencies={"scx-base": {"version": "=0.1.1", "path": "../scx-base"}}),
            "a git source": manifest(dependencies={"libm": {"git": "https://example.com/libm"}}),
            "a loose version": manifest(dependencies={"scx-base": {"version": "0.1.1"}}),
            "an older version": manifest(dependencies={"scx-base": "=0.1.0"}),
            "another name": manifest(dependencies={"base": {"version": "=0.1.1", "package": "scx-base"}}),
            "an unpublished crate": manifest(dependencies={"scx-testkit": {"version": "=0.1.1"}}),
            "in dev-dependencies": manifest(**{"dev-dependencies": {"scx-testkit": "=0.1.1"}}),
            "for one target": manifest(target={"cfg(unix)": {"dependencies": {"scx-base": "0.1"}}}),
        }
        for why, m in table.items():
            self.assertEqual(len(self.wrong(m)), 1, why)


class Published(unittest.TestCase):
    def contents(self, **files):
        return pack_release.contents(crate(**files), "scx-num", "0.1.1")

    def test_the_commit_and_the_comments_do_not_count(self):
        a = self.contents(**{"src/lib.rs": b"x", "Cargo.toml": b"m", "Cargo.toml.orig": b"# a", ".cargo_vcs_info.json": b"1"})
        b = self.contents(**{"src/lib.rs": b"x", "Cargo.toml": b"m", "Cargo.toml.orig": b"# b", ".cargo_vcs_info.json": b"2"})
        self.assertEqual(a, b)
        self.assertNotEqual(a, self.contents(**{"src/lib.rs": b"y", "Cargo.toml": b"m"}))

    def test_files_of_those_names_further_down_count(self):
        for name in ("src/Cargo.toml.orig", "src/.cargo_vcs_info.json"):
            self.assertNotEqual(self.contents(**{name: b"1"}), self.contents(**{name: b"2"}), name)

    def test_the_download_has_the_sum_of_the_index(self):
        there = crate(**{"src/lib.rs": b"x"})
        with tempfile.TemporaryDirectory() as d, mock.patch.object(pack_release, "fetch", return_value=there):
            (Path(d) / "package").mkdir()
            (Path(d) / "package/scx-num-0.1.1.crate").write_bytes(there)
            good = hashlib.sha256(there).hexdigest()
            self.assertTrue(pack_release.same_as_published("scx-num", "0.1.1", good, Path(d)))
            with self.assertRaisesRegex(SystemExit, "another checksum"):
                pack_release.same_as_published("scx-num", "0.1.1", "0" * 64, Path(d))

    def test_nothing_is_never_packed(self):
        with mock.patch("subprocess.run") as cargo, self.assertRaises(AssertionError):
            pack_release.pack([], None)
        cargo.assert_not_called()


class Whole(unittest.TestCase):
    """`main` with cargo and crates.io stubbed: what it packs together, and the two files it leaves."""

    EVERY = [("scx-base", "0.1.1"), ("scx-cadir-model", "0.1.0")]

    def leaves(self, there, same, release):
        """(SUMS, PUBLISHED, the crates checked). The files come together, and only after a check."""
        def pack(todo, _):
            self.assertTrue(todo)
            return {f"{n}-{v}.crate": "new" for n, v in todo}

        with tempfile.TemporaryDirectory() as d:
            files = [Path(d) / "SUMS", Path(d) / "PUBLISHED"]
            for f in files:
                f.write_text("of an earlier run")
            with (mock.patch.object(pack_release, "commit", return_value="c"),
                  mock.patch.object(pack_release, "is_release", return_value=release),
                  mock.patch.object(pack_release, "crates", return_value=(self.EVERY, None)),
                  mock.patch.object(pack_release, "published_sum", lambda n, v: "old" if n in there else None),
                  mock.patch.object(pack_release, "same_as_published", return_value=same),
                  mock.patch.object(pack_release, "pack", pack),
                  mock.patch.object(pack_release, "check") as check,
                  mock.patch("sys.argv", ["p", str(files[0])])):
                try:
                    pack_release.main()
                finally:
                    left = [f.read_text() if f.exists() else None for f in files]
                    if None in left:
                        self.assertEqual(left, [None, None])
                    else:
                        check.assert_called_once()
            return (*left, [n for n, _ in check.call_args[0][0]] if check.called else [])

    def test_a_release_commit_and_another_one(self):
        base, model = (n for n, _ in self.EVERY)
        self.assertEqual(self.leaves([], True, True),
                         ("c  commit\nnew  scx-base-0.1.1.crate\nnew  scx-cadir-model-0.1.0.crate\n", "", [base, model]))
        self.assertEqual(self.leaves([model], True, True),
                         ("c  commit\nnew  scx-base-0.1.1.crate\n", "old  scx-cadir-model-0.1.0.crate\n", [base]))
        # another commit's packages are checked too, but it leaves nothing that could be published
        self.assertEqual(self.leaves([], True, False), (None, None, [base, model]))
        self.assertEqual(self.leaves([model], True, False), (None, None, [base]))
        for release in (True, False):
            self.assertEqual(self.leaves([base, model], True, release), (None, None, []))

    def test_a_changed_crate_is_a_fault_of_a_release_commit_only(self):
        self.assertEqual(self.leaves(["scx-base"], False, False), (None, None, []))
        with self.assertRaisesRegex(pack_release.Changed, "raise the version"):
            self.leaves(["scx-base"], False, True)

    def test_the_last_commits_own_subject_decides(self):
        with tempfile.TemporaryDirectory() as d:
            def git(*args):
                who = ("-c", "user.name=t", "-c", "user.email=t@example.com", "-c", "commit.gpgsign=false")
                return subprocess.run(["git", "-C", d, *who, *args], check=True, text=True, stdout=subprocess.PIPE).stdout

            git("init", "-q")
            with mock.patch.object(pack_release, "run", lambda _, *args: git(*args)):
                for subject, release in (("Release 0.10.0", True), ("Merge a branch", False), ("docs: Release 0.10.0", False)):
                    # the body doesn't count
                    git("commit", "-q", "--allow-empty", "-m", subject, "-m", "Release 9.9.9")
                    self.assertEqual(pack_release.is_release(), release, subject)
                with self.assertRaises(subprocess.CalledProcessError):  # no commit to ask: red, not lenient
                    git("checkout", "-q", "--orphan", "empty")
                    pack_release.is_release()


class Fetch(unittest.TestCase):
    def tries(self, *answers):
        """(what fetch gave, how often it waited)"""
        def answer(*_, **__):
            a = left.pop(0)
            if isinstance(a, bytes):
                return io.BytesIO(a)
            raise a if isinstance(a, Exception) else urllib.error.HTTPError("u", a, "", {}, io.BytesIO())

        left = list(answers)
        with mock.patch("urllib.request.urlopen", answer), mock.patch("time.sleep") as sleep:
            try:
                got = pack_release.fetch("https://u")
            except OSError:
                got = "gave up"
        return got, sleep.call_count

    def test_an_outage_is_waited_for(self):
        self.assertEqual(self.tries(b"x"), (b"x", 0))
        self.assertEqual(self.tries(503, urllib.error.URLError("down"), TimeoutError(), 429, b"x"), (b"x", 4))
        self.assertEqual(self.tries(*[503] * 5), ("gave up", 4))

    def test_an_answer_is_not_asked_for_again(self):
        self.assertEqual(self.tries(404), (None, 0))
        self.assertEqual(self.tries(403), ("gave up", 0))


if __name__ == "__main__":
    unittest.main()
