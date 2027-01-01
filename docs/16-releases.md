# Releases on crates.io

How scx's crates are published, and how a fix in scx reaches SolidCraft.

49 crates are released on crates.io: `scx-cadir-model` and the 48 kernel crates that SolidCraft needs. [11-api.md](11-api.md#depending-on-the-kernel) says how to depend on them. Whether SolidCraft takes them from crates.io is for its maintainers to decide, on [solidcraft#42580](https://github.com/tangency-labs/solidcraft/issues/42580#issuecomment-8164346431).

## What gets published

| Crates | Version | Status |
|---|---|---|
| `scx-cadir-model`, the neutral model | The same as the kernel crates; until 0.3.0 its own | Published: 0.1.0, 2026-12-28 |
| The 48 kernel crates that SolidCraft needs | One line of numbers for all of them, see [below](#version-numbers) | Published since 0.1.0; `scx-forms-clearance` since 0.8.0, `scx-fmath` from the first release that has it |
| `scx-import-sc`, which opens bodies saved by solidcore | Not published: it moves to SolidCraft, as a package of its own there | |
| `scx-epoch`, the key for a cache of bodies in a checkout | Not published: a released version names its sources by itself | |
| Everything that serves tests, benchmarks, fuzzing, the case lab or the comparison with the pinned solidcore; prototypes; `xtask` | Never published | |

## Rules for every release

- **One commit on main.** A version is published from one exact commit on this repository's `main`, from a clean checkout; only a [patch release](#patch-releases) comes from a branch. There is no separate stable branch, so a release holds everything that landed before its commit.
- **Three confirmations, for that exact commit.** Any of the three can stop the release. The first two are commit statuses on that commit, and `release/hold`, from any of the three, stops it.
  1. The scx maintainers: it passed the gate, no known fault in it holds it up (see below), and its API breaks are named: `release/scx`.
  2. The SolidCraft side of the scx work: SolidCraft builds and works with it, by its short tests: `release/solidcraft`. `release/solidcraft-full` says how the full tests went, for information only.
  3. The publisher: the packages are right. The publisher then publishes them.
- **A published version is permanent.** It can be yanked, not changed or deleted. A mistake is normally fixed by a newer version, because SolidCraft's dependency check refuses yanked crates.
- **What holds a release up:** only a critical fault, one that a user would meet in common parts, above all a wrong shape without a message that the last published version didn't give. Fix or revert it on `main` first. Any of the three can call a fault critical. Other faults don't hold a release up: the release notes name those that are worse than in the last version, and each has an open issue whose text says which version has it, and a way round if there is one.
- **A regression that only SolidCraft finds** doesn't hold a release up either. SolidCraft stays on its older version until a newer one has the fix.

### Checks on the packages

CI's `pack` job makes most of these checks on every merge gate and on `main` ([02 §8a](02-testing.md)), and keeps a release commit's packages with their checksums for 7 days, as the run's artifact `packages`. A release commit is one whose subject begins with "Release "; the packages of any other commit are checked but never kept, even when its version is not on crates.io yet. A green run without that artifact is no release: every version is on crates.io already, or the commit is no release commit. Between releases `main` carries the last release's version, and the next release commit ("Release X.Y.Z") raises it by the breaks since. The publisher needs the artifact of the exact commit, packs that commit again and uploads only when the checksums are the same.

- `cargo package --list` holds only what belongs in the crate, with `LICENSE` and `NOTICE`.
- `cargo publish --dry-run` passes, no path into the workspace is left in the packed manifest, and the crate is under crates.io's 10 MB limit.
- The unpacked crate builds. Its tests pass, in the package where it holds them and otherwise in the repository at the same commit.
- After publishing, an empty project downloads and builds the version.

## The kernel crates

### Version numbers

- The 49 published crates share the workspace's version, and every release publishes all of them. They require each other at exactly that version. Take all of them from one release. Cargo doesn't always refuse a mix: two release lines can stand side by side in one application, and a local patch of only some crates can build.
- `scx-cadir-model` has the same version and comes out with every release, also when it didn't change. An application that names the model moves its requirement together with the kernel's. Whether a program can read a text is told by the text's `format`, not by the crate's version.
- **No API break since the last release:** 0.N.P becomes 0.N.P+1. **An API break:** 0.N becomes 0.N+1.0, and the release notes list it. `cargo semver-checks` against the last published version helps to decide; it doesn't see every break, so one that is known counts whatever the tool says. The commit of a published version is in its package, in `.cargo_vcs_info.json`.
- Before 1.0, public fields and enums that can't grow without a break are allowed ([01 §7.4](01-architecture.md#74-platforms-semver-and-features) asks for more at 1.0).

### Saved bodies

Every later scx release will read scx's own binary and text records written by published releases from format 37 onward, preserving their recorded meaning. If a documented safety limit prevents reading, or the meaning cannot be preserved, scx will refuse the record and name the reason. Dropping support for an old format is not such an exception.

- Format 37 is what 0.1.0 wrote. The other way round there is no promise: an older version refuses a newer format.
- Ids are part of the recorded meaning: a body reads back with the ids its regions, shells, faces, edges and vertices had, deleted slots included, whichever of these formats it was saved in. An id is only valid within that one body's record; it is not a name across edits ([01 §2.2](01-architecture.md#22-ids)).
- One limit already applies: 0.1.0 could write surfaces nested 33 deep. Since 0.2.0 at most 32 are written and read, and such a record is refused as `TooDeep`.
- A join that changes `FORMAT_VERSION` keeps a record of the new format in both encodings, with a test of the values and the ids it restores (`crates/scx-record/tests`), and says so in the release notes.

### When

- About every 8 hours, at 00:00, 08:00 and 16:00 UTC: the newest join on `main` that passed its gate, once it has its confirmations. When it isn't confirmed, that release is left out; an older join is not taken instead.
- Sooner when a fix has to go out, as the maintainers decide, for example because a SolidCraft pull request needs it. Say so in the scx pull request.
- Every join is prepared as a release, so most version numbers never go out, and gaps are normal.

### Patch releases

SolidCraft can need one fix without everything else that has landed on `main` since its version. Then that version goes out again with only the fix: 0.4.0 becomes 0.4.1.

- A short-lived branch starts at the tag of the published version. It holds the fix and the release commit, nothing else. This is the one case where a release isn't a commit on `main`.
- The fix is on `main` too, with its own test, and it changes no API: `cargo semver-checks` finds nothing.
- All 49 crates get the new number. The next version on `main` is above it.
- The branch passes the same gate and needs the same confirmations, for its exact commit.
- SolidCraft runs its full tests before it moves to it.

### Preparing one

- `cargo xtask publish-manifests` writes what the manifests have to say, and the licence copies. `cargo xtask lint` fails where a new crate or dependency doesn't follow it. The list of published crates is in `xtask/src/publish.rs`.
- `cargo xtask release VERSION` prepares the release commit: the version, the manifests and every lock file. Commit only when it says `ready`. Without the pin checkout it lists the lock files it wrote but couldn't verify. It is the last commit of a join, made before the join's full run and its gate. That commit is the one that is tested and published.
- The packages leave out the crates' `tests/`, `examples/` and `benches/`. The unit tests under `src/` are in them, but many need `scx-testkit`, which isn't published. So all tests run in the repository, on the same commit. The release check builds a program that uses every crate from its package.
- An application that keeps bodies between runs has to know which scx made them. The version alone isn't enough: with scx patched to a local folder, the code changes and the version doesn't. The application's `Cargo.lock` has the checksum of a crate from crates.io and the commit of one from git; for a crate from a folder, use a digest of the folder.

### Tests against SolidCraft

- Before every release: a short SolidCraft test run that also compares times and opens a set of saved designs. SolidCraft runs its full tests when it moves to a version. A release without an API break can still change shapes, because it holds everything that landed on `main`.
- When SolidCraft moves over an API break, it also compares all the saved designs.

### From a fix in scx to SolidCraft

1. Make the fix on current `main` here. In your SolidCraft checkout, point `[patch.crates-io]` at your local scx. Patch **all** the scx crates SolidCraft uses: with only some of them, the build fails on types that exist twice, or passes with mixed sources. If `main` has moved to a new 0.N, raise SolidCraft's requirement too, or cargo ignores the patch with only a warning.
2. Send the scx pull request as [AGENTS.md](../AGENTS.md#sending-a-pull-request-for-review) describes, and say that SolidCraft waits for it.
3. When it has landed and is released, move your SolidCraft pull request to the published version and take the patch out.

### Still to do

- `scx-blend` grows quickly. Without its tests its package is about 5.5 MB; it has to be split before it reaches 10 MB, with every public path kept.

The first release of the 46 took about seven hours: crates.io takes 5 new names at once from one account, then one every 10 minutes. New versions of existing crates go 30 at once, then one a minute.
