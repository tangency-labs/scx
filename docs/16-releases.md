# Releases on crates.io

How scx's crates are published, and how a fix in scx reaches SolidCraft.

`scx-cadir-model` is on crates.io. The 46 other crates that SolidCraft needs are being prepared; until their first release, take them from the repository, as [11-api.md](11-api.md#depending-on-the-kernel) describes. Whether SolidCraft takes them from crates.io is for its maintainers to decide, on [solidcraft#42580](https://github.com/tangency-labs/solidcraft/issues/42580#issuecomment-8164346431).

## What gets published

| Crates | Version | Status |
|---|---|---|
| `scx-cadir-model` | Its own number; a new one comes out together with a kernel release | Published: 0.1.0, 2026-12-28 |
| The 46 other crates that SolidCraft needs | One line of numbers for all of them, see [below](#version-numbers) | In preparation |
| `scx-import-sc`, which opens bodies saved by solidcore | Not published: it moves to SolidCraft, as a package of its own there | |
| `scx-epoch`, the key for a cache of bodies in a checkout | Not published: a released version names its sources by itself | |
| Everything that serves tests, benchmarks, fuzzing, the case lab or the comparison with the pinned solidcore; prototypes; `xtask` | Never published | |

## Rules for every release

- **One commit on main.** A version is published from one exact commit on this repository's `main`, from a clean checkout. There is no separate stable branch, so a release holds everything that landed before its commit.
- **Three confirmations, for that exact commit.** Any of the three can stop the release. After the first kernel release, the first two are commit statuses on that commit, and `release/hold`, from any of the three, stops it.
  1. The scx maintainers: it passed the gate, no known fault in it holds it up (see below), and its API breaks are named: `release/scx`.
  2. The SolidCraft side of the scx work: SolidCraft builds and works with it: `release/solidcraft` after the short tests, `release/solidcraft-full` after the full ones.
  3. The publisher: the packages are right. The publisher then publishes them.
- **A published version is permanent.** It can be yanked, not changed or deleted. A mistake is normally fixed by a newer version, because SolidCraft's dependency check refuses yanked crates.
- **What holds a release up:** anything that is worse than in the last published version, and any fault, old or new, that one of the three calls critical. Fix or revert it on `main` first. Other faults that the last version has too don't hold it up; the release notes list the known ones.

### Checks on the packages

CI's `pack` job makes most of these checks on every merge gate and on `main` ([02 §8a](02-testing.md)), and keeps the packages with their checksums for 7 days, as the run's artifact `packages`. A green run without that artifact is no release: every version is on crates.io already, or, on `main`, a crate changed without a new version. The publisher needs the artifact of the exact commit, packs that commit again and uploads only when the checksums are the same.

- `cargo package --list` holds only what belongs in the crate, with `LICENSE` and `NOTICE`.
- `cargo publish --dry-run` passes, no path into the workspace is left in the packed manifest, and the crate is under crates.io's 10 MB limit.
- The unpacked crate builds. Its tests pass, in the package where it holds them and otherwise in the repository at the same commit.
- After publishing, an empty project downloads and builds the version.

## The kernel crates

### Version numbers

- The 46 crates share the workspace's version, and every release publishes all of them. They require each other, and `scx-cadir-model`, at exactly one version. Take all of them from one release. Cargo doesn't always refuse a mix: two release lines can stand side by side in one application, and a local patch of only some crates can build.
- A change to `scx-cadir-model` needs a new number for it and a kernel release in the same run, with the model uploaded before the crates that need it. An application that asks for another model than its kernel release requires gets an error from cargo when both are of one compatible line (0.N), and otherwise two copies of the model, whose types don't fit together.
- **No API break since the last release:** 0.N.P becomes 0.N.P+1. **An API break:** 0.N becomes 0.N+1.0, and the release notes list it. `cargo semver-checks` against the last published version helps to decide; it doesn't see every break, so one that is known counts whatever the tool says. The commit of a published version is in its package, in `.cargo_vcs_info.json`.
- Before 1.0, public fields and enums that can't grow without a break are allowed ([01 §7.4](01-architecture.md#74-platforms-semver-and-features) asks for more at 1.0).

### When

- About every 8 hours, at 00:00, 08:00 and 16:00 UTC: the newest join on `main` that passed its gate, once it has its confirmations. When it isn't confirmed, that release is left out; an older join is not taken instead.
- Sooner when a SolidCraft pull request needs a newer scx. Say so in the scx pull request.
- Every join is prepared as a release, so most version numbers never go out, and gaps are normal.

### Preparing one

- `cargo xtask publish-manifests` writes what the manifests have to say, and the licence copies. `cargo xtask lint` fails where a new crate or dependency doesn't follow it. The list of published crates is in `xtask/src/publish.rs`.
- `cargo xtask release VERSION` prepares the release commit: the version, the manifests and every lock file. With a new model: `cargo xtask release VERSION scx-cadir-model=VERSION`. Don't edit the model's version by hand: cargo then can't start the command. Commit only when it says `ready`. Without the pin checkout it lists the lock files it wrote but couldn't verify. It is the last commit of a join, made before the join's full run and its gate. That commit is the one that is tested and published.
- The 46 packages leave out the crates' `tests/`, `examples/` and `benches/`. The unit tests under `src/` are in them, but many need `scx-testkit`, which isn't published. So all tests run in the repository, on the same commit. The release check builds a program that uses every crate from its package.
- An application that keeps bodies between runs has to know which scx made them. The version alone isn't enough: with scx patched to a local folder, the code changes and the version doesn't. The application's `Cargo.lock` has the checksum of a crate from crates.io and the commit of one from git; for a crate from a folder, use a digest of the folder.

### Tests against SolidCraft

- Before every release: a short SolidCraft test run that also compares times and opens a set of saved designs. SolidCraft runs its full tests on a version before it ships with it. A release without an API break can still change shapes, because it holds everything that landed on `main`.
- With an API break: SolidCraft's full tests and a comparison of all the saved designs as well.

### From a fix in scx to SolidCraft

1. Make the fix on current `main` here. In your SolidCraft checkout, point `[patch.crates-io]` at your local scx. Patch **all** the scx crates SolidCraft uses: with only some of them, the build fails on types that exist twice, or passes with mixed sources. If `main` has moved to a new 0.N, raise SolidCraft's requirement too, or cargo ignores the patch with only a warning.
2. Send the scx pull request as [AGENTS.md](../AGENTS.md#sending-a-pull-request-for-review) describes, and say that SolidCraft waits for it.
3. When it has landed and is released, move your SolidCraft pull request to the published version and take the patch out.

### Still to do

- The regular releases start after the first one, when the short SolidCraft tests are ready.
- `scx-blend` grows quickly. Without its tests its package is about 5.5 MB; it has to be split before it reaches 10 MB, with every public path kept.

The first release of the 46 takes about seven hours, once: crates.io takes 5 new names at once from one account, then one every 10 minutes. New versions of existing crates go 30 at once, then one a minute.
