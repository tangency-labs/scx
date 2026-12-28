#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""The job `tests` over four machines (docs/02-testing.md 8a, "Four machines"): what they need, and whether every test ran once.

  ci_tests.py files LIST            the files a machine needs to run the tests of LIST (`cargo xtask tests --list`): the test
                                    programs, the programs they start, and LIST itself; relative to here, NUL after each
  ci_tests.py names < ANSWER        a line `program test` for each test that is to run, from `cargo nextest list
                                    --message-format json` over LIST without a partition (ignored tests are not to run)
  ci_tests.py check BUILD SHARDS NAMES RAN
                                    BUILD and SHARDS: how those jobs ended. NAMES: the file of `names`. RAN: a directory with
                                    tests-ran-1 to tests-ran-4, each holding the junit.xml nextest wrote there. Fails unless
                                    both ended well and every test of NAMES ran exactly once, with no other
"""
import collections
import json
import os
import sys
import xml.etree.ElementTree as ET

SHARDS = 4
SHOWN = 20  # names printed of each kind


def files(path):
    """The paths to pack, relative to the working directory: what the list names under target/, and the list."""
    with open(path, encoding="utf-8") as f:
        listed = json.load(f)
    meta = listed["rust-build-meta"]
    target = meta["target-directory"]
    want = [b["binary-path"] for b in listed["rust-binaries"].values()]
    if not want:
        raise ValueError("the list names no test program")
    want += [os.path.join(target, b["path"]) for bins in meta["non-test-binaries"].values() for b in bins]
    out = set()
    for p in [*want, os.path.abspath(path)]:
        inside = os.path.relpath(p, target)
        if inside.startswith(".."):
            raise ValueError(f"not under {target}: {p}")
        if not os.path.isfile(p) or os.path.islink(p):
            raise ValueError(f"not a file: {p}")
        out.add(os.path.relpath(p))
    return sorted(out)


def names(answer):
    """The tests that are to run: [(program, test)], in nextest's own words for both."""
    out = []
    for program, suite in answer["rust-suites"].items():
        if suite["status"] != "listed":
            raise ValueError(f"{program} was not listed: {suite['status']}")
        for test, case in suite["testcases"].items():
            status = case["filter-match"]["status"]
            if status == "matches":
                out.append((program, test))
            elif not case["ignored"]:
                raise ValueError(f"{program} {test} is not ignored and would not run")
    if not out:
        raise ValueError("no test is to run")
    return sorted(out)


def ran(path):
    """What one machine's file names: [(program, test)], and of these the failed and the skipped ones."""
    tests, failed, skipped = [], [], []
    for suite in ET.parse(path).getroot().iter("testsuite"):
        for case in suite.iter("testcase"):
            key = (suite.attrib["name"], case.attrib["name"])
            tests.append(key)
            if case.find("failure") is not None or case.find("error") is not None:
                failed.append(key)
            if case.find("skipped") is not None:
                skipped.append(key)
    return tests, failed, skipped


def check(build, shards, listed, where):
    """What is wrong, a line each; nothing when every listed test ran once and passed."""
    wrong = []
    if build != "success":
        wrong.append(f"tests-build ended as {build or 'nothing'}")
    if shards != "success":
        wrong.append(f"a machine of the four failed, was cancelled or did not run ({shards or 'nothing'})")

    def tell(what, some):
        if some:
            wrong.append(f"{len(some)} {what}: " + ", ".join(" ".join(k) for k in sorted(some)[:SHOWN]) + (", ..." if len(some) > SHOWN else ""))

    try:
        with open(listed, encoding="utf-8") as f:
            lines = [tuple(line.split(" ", 1)) for line in f.read().splitlines()]
        want = set(lines)
        if not want or len(want) != len(lines) or any(len(k) != 2 for k in want):
            raise ValueError("empty, or a line twice or without a test")
    except (OSError, ValueError) as e:
        return [*wrong, f"the list of the tests did not read ({e})"]
    count, failed, skipped = collections.Counter(), [], []
    for k in range(1, SHARDS + 1):
        try:
            tests, bad, left = ran(os.path.join(where, f"tests-ran-{k}", "junit.xml"))
        except (OSError, ET.ParseError, KeyError) as e:
            wrong.append(f"machine {k} left no list of what it ran ({e!r})")
            continue
        if not tests:
            wrong.append(f"machine {k} ran nothing")
        print(f"machine {k}: {len(tests)} tests")
        count.update(tests)
        failed += bad
        skipped += left
    tell("failed", failed)
    tell("were to run and were skipped", skipped)  # an ignored test is not in the list, and not in nextest's file
    tell("did not run", want - set(count))
    tell("ran more than once", [k for k, n in count.items() if n > 1])
    tell("ran and are not in the list", set(count) - want)
    if not wrong:
        print(f"every one of the {len(want)} tests ran exactly once, and passed")
    return wrong


def main(what, *args):
    if what == "files":
        sys.stdout.write("".join(p + "\0" for p in files(*args)))
    elif what == "names":
        sys.stdout.write("".join(f"{p} {t}\n" for p, t in names(json.load(sys.stdin))))
    elif what == "check":
        wrong = check(*args)
        for w in wrong:
            print(f"tests: {w}")
        return 1 if wrong else 0
    else:
        raise SystemExit(__doc__)
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
