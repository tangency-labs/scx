#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""One probe on a CI runner: a single test program or filter, or one scx-lab command
(.github/workflows/probe.yml, docs/02-testing.md 8a, "Probes").

A probe is a question about a commit ("what does this test print?"), never a check of it. The
request is a commit on top of the one asked about which holds the words below in .ci-probe.json
and only the probe's workflow, so its tree is not the tree of any change under review.

The words, after any of the settings in SETTINGS as SCX_NAME=value:

  test -p CRATE [--lib | --test PROGRAM] [-E EXPR | NAME...] [--run-ignored all|only]
      [--no-capture]
      cargo nextest run with those selections; every test's output is printed as it ends, but not
      that of a test stopped at the limit. --no-capture prints as it is written, one test at a time.
      A crate alone, its whole library (--lib) or its one big program (--test all) needs a filter:
      whole suites belong to a full run. Only that bare form is refused: a filter that happens to
      select a whole suite is not noticed, and ends at LIMIT like any other probe.
  lab params CASE.rhai
  lab run|sweep|gate CASE.rhai [k=v ...] [--mode prove|sample|both] [--sweep NAME]
  lab points check CASE.rhai FILE.points [--regular | --marked]
      the scx-lab commands that only read. Files are named from the repository's root and must be
      plain files in it, reached through no symbolic link.

EVERY WORD IS PUBLIC: names, filters, settings and values are committed to a public repository and
printed in a public log. The words are data to this script, never to a shell; they do not make the
code asked about trustworthy: the probe builds and runs that commit, its build scripts and xtask
included, with a read-only token and no secrets.

Usage: ci_probe.py check WORDS...   prints the request's JSON, or says what is wrong (exit 2)
       ci_probe.py verify FILE      the same for a request already written (its files not looked at)
       ci_probe.py outputs FILE     the build disk's name and paths, for $GITHUB_OUTPUT
       ci_probe.py run FILE         runs it, at most LIMIT seconds; exits with its status
"""
import json
import os
import re
import signal
import subprocess
import sys

LIMIT = 15 * 60  # seconds for the build and the run; the job's own limit is a little longer
GRACE = 30  # after an interrupt, for the names of the tests it stopped
CASE_NAME = r"[A-Za-z0-9_.,:=+@#-]{1,200}"
FLAG, COUNT = "1", "[0-9]{1,12}"
# What a probe may set: switches, counts and case names the tests read. None is a path.
SETTINGS = {
    "SCX_DIFFTEST_PROOFS": "sample|prove",
    **dict.fromkeys(
        ("SCX_BLEND_REPLAY_ONLY", "SCX_BOOLEANS_ONLY", "SCX_CADIR_REPLAY_ONLY", "SCX_DEFEATURE_REPLAY_ONLY",
         "SCX_FILLETS_ONLY", "SCX_FORM_TWIN_KEYS", "SCX_HLR_BODIES", "SCX_HLR_ONLY", "SCX_HLR_VIEWS",
         "SCX_RIG_ONLY", "SCX_SC_CALLS_ONLY", "SCX_SSI_CASES", "SCX_STEP_REPLAY_ONLY"), CASE_NAME),
    **dict.fromkeys(
        ("SCX_BOUNDARIES", "SCX_CHECKS", "SCX_CHECKS_SLOW", "SCX_OFFSET_ONLY", "SCX_RIG_SLOW", "SCX_SSI_SAMPLED",
         "SCX_SSI_TIMES"), FLAG),
    "SCX_HLR_BUDGET": COUNT,
    "SCX_HLR_EVERY": COUNT,
    "SCX_FORM_TWIN_SHARD": "[0-9]{1,3}/[0-9]{1,3}",
    "SCX_ALGEBRA_SAMPLE": "[12]",
}


class Bad(Exception):
    pass


def name(s, what):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_-]*", s):
        raise Bad(f"{what}: letters, digits, _ and - only: {s!r}")
    return s


def case_file(w, suffix):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_./-]*", w) or os.path.normpath(w) != w or ".." in w.split("/"):
        raise Bad(f"lab: a plain path from the repository's root: {w!r}")
    if not w.endswith(suffix):
        raise Bad(f"lab: a {suffix} file: {w!r}")
    return w


def lab(words):
    """The files a lab command reads, or Bad."""
    sub = words[0] if words else ""
    if sub == "points":
        if len(words) not in (4, 5) or words[1] != "check" or words[4:] not in ([], ["--regular"], ["--marked"]):
            raise Bad("lab points check CASE.rhai FILE.points [--regular | --marked], nothing else of points")
        return [case_file(words[2], ".rhai"), case_file(words[3], ".points")]
    if sub not in ("params", "run", "sweep", "gate"):
        raise Bad(f"lab: params, run, sweep, gate or points check, not {sub!r}")
    if len(words) < 2:
        raise Bad(f"lab {sub}: CASE.rhai is needed")
    files, it = [case_file(words[1], ".rhai")], iter(words[2:])
    for w in it:
        if sub != "params" and w == "--mode":
            if next(it, None) not in ("prove", "sample", "both"):
                raise Bad("--mode prove, sample or both")
        elif sub == "sweep" and w == "--sweep":
            name(next(it, ""), "--sweep")
        elif sub == "params" or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*=[A-Za-z0-9_.+-]+", w):
            raise Bad(f"lab {sub}: unknown word {w!r}")
    return files


def inside(files, root="."):
    """Every file is a plain file of the tree at root, with no symbolic link on the way."""
    base = os.path.realpath(root)
    for f in files:
        full = os.path.join(base, f)
        if os.path.realpath(full) != full or not os.path.isfile(full):
            raise Bad(f"not a plain file of the repository: {f!r}")


def plan(words):
    """(settings, disk, target directory, manifest with the profile, command, files read) for the words."""
    if not isinstance(words, list) or not words or not all(isinstance(w, str) for w in words):
        raise Bad("no command: test ... or lab ...")
    if len(words) > 64 or sum(map(len, words)) > 2000:
        raise Bad("at most 64 words and 2000 characters")
    if not all(re.fullmatch(r"[ -~]*", w) for w in words):
        raise Bad("printable ASCII only: a word holds a control or other character")
    if not all(w.strip() for w in words):
        raise Bad("an empty word")
    words, env = list(words), {}
    while words and (m := re.fullmatch(r"([A-Z][A-Z0-9_]*)=(.*)", words[0])):
        key, val = m.groups()
        if key not in SETTINGS or key in env:
            raise Bad(f"{key}: not a setting a probe may give, or given twice")
        if not re.fullmatch(SETTINGS[key], val):
            raise Bad(f"{key}: {val!r} is not {SETTINGS[key]}")
        env[key] = val
        words.pop(0)
    kind = words.pop(0) if words else ""
    if kind == "lab":
        files = lab(words)
        manifest = "crates/scx-lab/Cargo.toml"
        return env, "lab", "crates/scx-lab/target", manifest, ["cargo", "run", "--manifest-path", manifest, "--", *words], files
    if kind != "test":
        raise Bad(f"test or lab, not {kind!r}")
    crate = program = expr = ignored = None
    lib, live, filters, it = False, False, [], iter(words)

    def value(option):
        v = next(it, None)
        if v is None:
            raise Bad(f"{option} needs a value")
        return v

    for w in it:
        if w == "-p" and crate is None:
            crate = name(value(w), "-p")
        elif w == "--test" and program is None:
            program = name(value(w), "--test")
        elif w == "--lib":
            lib = True
        elif w == "--no-capture":
            live = True
        elif w == "-E" and expr is None:
            expr = value(w)
            if expr.startswith("-"):
                raise Bad(f"-E needs an expression, not {expr!r}")
        elif w == "--run-ignored" and ignored is None:
            ignored = value(w)
            if ignored not in ("all", "only"):
                raise Bad("--run-ignored all or only")
        elif w.startswith("-"):
            raise Bad(f"test: unknown or repeated option {w!r}")
        else:
            filters.append(w)
    if crate is None:
        raise Bad("test: -p CRATE is needed")
    if lib and program:
        raise Bad("test: --lib or --test PROGRAM, not both")
    if not (expr or filters) and program in (None, "all"):
        raise Bad("test: a whole suite is a full run's work: add a test name, -E EXPR or --test PROGRAM")
    cmd = ["cargo", "nextest", "run", "-p", crate]
    cmd += ["--lib"] if lib else ["--test", program] if program else []
    cmd += ["--run-ignored", ignored] if ignored else []
    cmd += ["-E", expr] if expr else []
    cmd += ["--no-capture"] if live else ["--success-output", "immediate", "--failure-output", "immediate"]
    cmd += ["--", *filters]
    disk = "difftest" if crate == "scx-difftest" else "tests"
    return env, disk, "target", "Cargo.toml", cmd, []


def encode(words):
    return json.dumps({"words": words}) + "\n"


def load(path):
    """The words of a request, which must be written exactly as `check` writes it: nothing hidden in it."""
    try:
        with open(path, encoding="ascii", newline="") as f:
            text = f.read(20000)
        words = json.loads(text)["words"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise Bad(f"unreadable request: {type(e).__name__}") from e
    if encode(words) != text:
        raise Bad("the request is not as `check` writes it")
    return words


def run(cmd, env, limit=LIMIT, grace=GRACE):
    """The command's status; 124 if it was stopped at the limit."""
    print("probe:", " ".join([f"{k}={v}" for k, v in env.items()] + cmd), flush=True)
    p = subprocess.Popen(cmd, env={**os.environ, **env}, start_new_session=True)
    try:
        code = p.wait(limit)
        print(f"probe: exit {code}", flush=True)
        return code if code >= 0 else 128 - code
    except subprocess.TimeoutExpired:
        pass
    print(f"probe: stopped at its limit of {limit} s (a stopped test's output shows only with --no-capture)", flush=True)
    os.killpg(p.pid, signal.SIGINT)  # nextest then names the tests it stops
    try:
        p.wait(grace)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        p.wait()
    return 124


def main(argv):
    if len(argv) < 2 or argv[0] not in ("check", "verify", "outputs", "run"):
        sys.stderr.write(__doc__)
        return 2
    try:
        words = argv[1:] if argv[0] == "check" else load(argv[1])
        env, disk, target, manifest, cmd, files = plan(words)
        if argv[0] != "verify":
            inside(files)
    except Bad as e:
        sys.stderr.write(f"probe: {e}\n")
        return 2
    if argv[0] == "check":
        sys.stdout.write(encode(words))
        return 0
    if argv[0] == "verify":
        return 0
    if argv[0] == "outputs":
        print(f"disk={disk}\ntarget={target}\nmanifest={manifest}")
        return 0
    return run(cmd, env)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
