#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""Packs the crates that go to crates.io and checks the packages (docs/16-releases.md). It uploads nothing.

  pack_release.py SUMS   run in a clean checkout. Packs every published crate, checks the packages (size,
         licence files, the manifest inside) and builds a program that uses every crate from its package. Only when all
         of that is right it writes SUMS: a line "<commit>  commit", then "<sha256>  <file>" for each package, which
         cargo leaves in <target>/package. PUBLISHED, beside it, has crates.io's own sums of the crates left out.

A crate whose version is on crates.io with the same contents is not packed again: the program takes it from there. When
that is so for every crate, there is nothing to release and no SUMS. One that is there with other contents is a fault:
its version has to be raised, if the commit is a release commit, one whose subject begins with "Release ". Any other
commit still has the version of the release before it: that is no release, and the script stops there. Such a commit
never gets SUMS, also when its version is not on crates.io yet and its packages are right. Standard library only.
"""
import hashlib
import http.client
import io
import json
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
import urllib.request
from pathlib import Path

LIMIT = 10 * 1024 * 1024  # bytes, crates.io's for a package
AGENT = {"User-Agent": "scx-release (github.com/tangency-labs/scx)"}
PAUSES = (5, 15, 30, 60)  # seconds between the tries when crates.io doesn't answer


class Changed(SystemExit):
    """A crate is on crates.io in this version, with other contents."""


def fetch(url):
    """What is at `url`, or None when there is nothing."""
    for pause in (*PAUSES, None):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=AGENT), timeout=30) as r:
                return r.read()
        except (OSError, http.client.HTTPException) as e:  # urllib's own errors are OSErrors
            code = getattr(e, "code", None)
            if code in (404, 410):
                return None
            if pause is None or (code and code < 500 and code != 429):
                raise
            print(f"{url}: {e}; next try in {pause} s", flush=True)
            time.sleep(pause)


def run(*cmd):
    return subprocess.run(cmd, check=True, text=True, stdout=subprocess.PIPE).stdout


def crates():
    """The crates to publish, each after the ones it needs."""
    meta = json.loads(run("cargo", "metadata", "--no-deps", "--format-version", "1"))
    pub = {p["name"]: p for p in meta["packages"] if p["publish"] == ["crates-io"]}
    out, seen = [], set()

    def visit(name):
        if name in seen:
            return
        seen.add(name)
        for d in pub[name]["dependencies"]:
            if d["kind"] == "dev":
                continue
            if d["name"] in pub:
                visit(d["name"])
            elif d.get("path"):
                sys.exit(f"{name} needs {d['name']}, which is not published")
        out.append((name, pub[name]["version"]))

    for name in sorted(pub):
        visit(name)
    return out, Path(meta["target_directory"])


def versions(name):
    """What crates.io's index has of a crate: version to sha256."""
    low = name.lower()  # every scx name is longer than three letters
    url = f"https://index.crates.io/{low[:2]}/{low[2:4]}/{low}"
    lines = (fetch(url) or b"").decode().splitlines()
    return {v["vers"]: v["cksum"] for v in map(json.loads, lines)}


def published_sum(name, version):
    """The sha256 crates.io has for a version, or None when it is not there."""
    return versions(name).get(version)


def contents(crate, name, version):
    """The files of a package but the two cargo adds at its root: the one that names the commit it was packed from,
    and the manifest as written (the one cargo made of it is there too, without the comments)."""
    added = {f"{name}-{version}/{f}" for f in (".cargo_vcs_info.json", "Cargo.toml.orig")}
    with tarfile.open(fileobj=io.BytesIO(crate), mode="r:gz") as t:
        return {m.name: t.extractfile(m).read() for m in t if m.isfile() and m.name not in added}


def same_as_published(name, version, sha256, target):
    url = f"https://static.crates.io/crates/{name}/{name}-{version}.crate"
    there = fetch(url)
    if there is None:
        sys.exit(f"{name} {version} is in crates.io's index, but its package is not there")
    if hashlib.sha256(there).hexdigest() != sha256:
        sys.exit(f"{name} {version}: the package on crates.io has another checksum than its index")
    here = (target / "package" / f"{name}-{version}.crate").read_bytes()
    return contents(there, name, version) == contents(here, name, version)


def commit():
    """The commit this checkout is at, with nothing changed."""
    if run("git", "status", "--porcelain").strip():
        sys.exit("the checkout has changes")
    return run("git", "rev-parse", "HEAD").strip()


def is_release():
    """Whether the commit of this checkout is a release commit: `cargo xtask release` and then "Release X.Y.Z"."""
    return run("git", "log", "-1", "--format=%s").startswith("Release ")


def wrong_manifest(name, version, manifest, all_versions):
    """What is wrong with the manifest inside a package."""
    package = manifest["package"]
    if (package["name"], package["version"]) != (name, version):
        yield f"is {package['name']} {package['version']}"
    if package.get("publish") != ["crates-io"]:
        yield "is not for crates.io alone"
    tables = [manifest, *manifest.get("target", {}).values()]
    for dep, how in ((d, h) for t in tables for k in ("dependencies", "build-dependencies", "dev-dependencies")
                     for d, h in t.get(k, {}).items()):
        how = how if isinstance(how, dict) else {"version": how}
        real = how.get("package", dep)
        if any(k in how for k in ("path", "git", "registry", "registry-index", "workspace")):
            yield f"takes {dep} from elsewhere than crates.io"
        if real in all_versions and (real != dep or how.get("version") != "=" + all_versions[real]):
            yield f"takes {dep} at {how.get('version')}"
        elif real.startswith("scx-") and real not in all_versions:
            yield f"needs {real}, which is not published"


def missing(todo, target):
    """The crates of `todo` that still have to be uploaded, and the sums of the others, by file. One that is on
    crates.io with the same contents is left out, so that the rest is packed against the published one."""
    out, there = [], {}
    for n, v in todo:
        sha256 = published_sum(n, v)
        if sha256 is None:
            out.append((n, v))
            continue
        pack([(n, v)], target)
        if not same_as_published(n, v, sha256, target):
            raise Changed(f"{n} {v} is on crates.io with other contents: raise the version")
        print(f"{n} {v} is there already", flush=True)
        there[f"{n}-{v}.crate"] = sha256
    return out, there


def check(todo, every, target):
    bad = []
    for n, v in todo:
        packed = target / "package" / f"{n}-{v}.crate"
        if packed.stat().st_size > LIMIT:
            bad.append(f"{n}: is larger than the 10 MB crates.io takes")
        with tarfile.open(packed) as t:
            bad += [f"{n}: has no {f}" for f in ("LICENSE", "NOTICE") if f"{n}-{v}/{f}" not in t.getnames()]
            manifest = tomllib.loads(t.extractfile(f"{n}-{v}/Cargo.toml").read().decode())
        bad += [f"{n}: {w}" for w in wrong_manifest(n, v, manifest, dict(every))]
    if bad:
        sys.exit("\n".join(bad))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for n, v in todo:
            with tarfile.open(target / "package" / f"{n}-{v}.crate") as t:
                t.extractall(tmp, filter="data")
        (tmp / "user/src").mkdir(parents=True)
        needs = "".join(f'{n} = "={v}"\n' for n, v in every)
        patch = "".join(f'{n} = {{ path = "../{n}-{v}" }}\n' for n, v in todo)
        (tmp / "user/Cargo.toml").write_text(
            '[package]\nname = "user"\nversion = "0.0.0"\nedition = "2024"\n[workspace]\n'
            f"[dependencies]\n{needs}[patch.crates-io]\n{patch}")
        uses = "".join(f"use {n.replace('-', '_')} as _;\n" for n, _ in every)
        (tmp / "user/src/main.rs").write_text(uses + 'fn main() {}\n')
        run("cargo", "run", "-q", "--manifest-path", str(tmp / "user/Cargo.toml"))
    print(f"{len(todo)} packages build, with {len(every) - len(todo)} from crates.io")


def lines(sums):
    return "".join(f"{s}  {f}\n" for f, s in sums.items())


def pack(todo, target):
    assert todo, "cargo would pack the whole workspace"
    args = [a for n, _ in todo for a in ("-p", n)]
    subprocess.run(["cargo", "package", "--no-verify", "--locked", *args], check=True)
    return {
        f"{n}-{v}.crate": hashlib.sha256((target / "package" / f"{n}-{v}.crate").read_bytes()).hexdigest()
        for n, v in todo
    }


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sums_file = Path(sys.argv[1])
    there_file = sums_file.with_name("PUBLISHED")
    for f in (sums_file, there_file):
        f.unlink(missing_ok=True)
    sha = commit()
    every, target = crates()
    try:
        todo, there = missing(every, target)
    except Changed as e:
        if is_release():
            raise
        print(f"no release: {e}")
        return
    if not todo:
        print("no release: every crate is on crates.io in this version already")
        return
    sums = pack(todo, target)
    check(todo, every, target)
    if not is_release():
        print("no release: the packages are right, but this is no release commit")
        return
    there_file.write_text(lines(there))
    sums_file.write_text(f"{sha}  commit\n" + lines(sums))


if __name__ == "__main__":
    main()
