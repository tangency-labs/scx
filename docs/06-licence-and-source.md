# Licence and source

## Licence (decided by Brett, 2026-11-26)

"This Library will be MIT or Apache 2, so we should only publish things allowed under that license."

What that allows, from reading solidcore's own notices (pinned commit, `solidcore/NOTICE`,
`solidcore/LICENSE`, `solidcore/ATTRIBUTION.md`). This is a reading of the files, not legal advice.

- **solidcore is licensed Apache-2.0** (`solidcore/Cargo.toml`). Its NOTICE states it is a derivative
  work: a Rust port of the SMLib and SM_API components of NVIDIA's USD BRep (usd-brep v1.0.1, commit
  3fd5b95), which is Apache-2.0. Each ported Rust file names the upstream file it derives from.
  An earlier statement in these documents that solidcore is "a port of a commercial library" was
  imprecise: the upstream is NVIDIA's, and it is published under Apache-2.0.
- **Code moved from solidcore can be published under Apache-2.0**, keeping: the Apache-2.0 licence text,
  the NVIDIA copyright and notice, solidcore's NOTICE, a statement of changes, and the per-file record
  of what each file derives from.
- **Code moved from solidcore cannot be offered under MIT by us.** A dual "MIT OR Apache-2.0" grant can
  be made only by whoever holds the rights. For the ported parts that includes NVIDIA, whose grant is
  Apache-2.0 only.
- **Code written here from scratch can be MIT OR Apache-2.0.**

**Decided by Brett, 2026-11-26: "Apache 2 throughout".** Shape 1 below. The library is Apache-2.0 and
code may be moved from solidcore, keeping the notices. `LICENSE` and `NOTICE` at the repository root
carry them.

The two shapes that were on the table:

1. **The library is Apache-2.0.** Everything may be moved from solidcore. This matches solidcore today.
2. **The library is MIT OR Apache-2.0, and only original code goes in.** Nothing derived from solidcore
   or SMLib may be copied; algorithms would have to be reimplemented from public descriptions, not
   translated. That is a different and much larger project than moving code "bits at a time".

A mixture is possible (original crates dual-licensed, derived crates Apache-2.0 only) if every crate
states which it is. SolidCraft itself is MIT OR Apache-2.0 at its root and vendors solidcore as
Apache-2.0, which is that mixture.

Rules that follow, until Brett says otherwise:

- Every file brought from solidcore keeps its derivation header and goes in a crate marked Apache-2.0.
- Every crate's manifest states its licence, and a check fails the build if a file with a derivation
  header sits in a crate offering MIT.
- Test data: permissive sources only, each with a recorded origin (standing rule).
- Dependencies: MIT, Apache-2.0 or compatible; nothing copyleft. Each is reviewed first (01 §1.6).
- `scx-qif` uses `quick-xml` 0.43 (MIT, Copyright (c) 2016 Johann Tuffe) and through it `memchr` 2.8 (Unlicense
  OR MIT, taken as MIT, Copyright (c) 2015 Andrew Gallant). Neither is copied into this repository. A product
  that ships `scx-qif` carries both notices (sources read 2026-12-25). `quick-xml` has its default features
  off; `memchr` comes with its own on (`default`, `std`, `alloc`).
- The fast path of `exp` in `crates/scx-fmath/src/fmath/exp.rs`, from `fast_exp` to `exp_edge`, comes from
  Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `src/dyadic/exp.rs` and
  `src/dyadic/fast.rs`), which is MIT. Mattias Grönlund wrote the Fushimi code that this repository uses,
  with Claude, and offers it to SCX under the Apache License, Version 2.0 (statement of 2026-12-26). The
  statement also covers their other code in Fushimi. It does not cover code of inari, from which Fushimi
  is a fork (Copyright (c) 2020 Masashi Mizuno), and none of that is here.
- The fast path of `ln`, `log2` and `log10` has parts of Rattle (<https://github.com/anthropics/rattle>, commit
  `3237c149`), Apache-2.0, Copyright 2026 Anthropic PBC (read 2026-12-26). In `crates/scx-fmath/src/fmath/`,
  the numbers `c` of `ln_table.rs` are those of Rattle's `tables/log.rt`, and `fast_ln` in `log.rs` follows
  its `log.rt`, both in `rattle/library/core/src/num/elementary/`. Those two files follow Arm's optimized
  routines and CORE-MATH (both MIT). `NOTICE` has all these notices. The logarithms `-ln(c)` of the table were
  calculated here, and nothing in these functions is from Fushimi.
- The fast path of `exp2` in `crates/scx-fmath/src/fmath/exp.rs`, from `by_ln2` to `exp2_edge`, comes from
  Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `src/dyadic/exp.rs`), which
  is MIT. Mattias Grönlund is the only author of that file. Their statement of 2026-12-26 covers all
  their code in Fushimi: they wrote it with Claude, and offer it to SCX under the Apache License,
  Version 2.0. None of it is code of inari, from which Fushimi is a fork.
- The fast paths of `sin`, `cos` and `sin_cos` (`crates/scx-fmath/src/fmath/wave.rs` and `wave_table.rs`) were
  written for this repository. No code, constant or table is copied from Fushimi, Rattle or CORE-MATH. The
  method, a table of sines and short series of the rest, is well known, and these three also use it. The
  table and the parts of `pi/128` were computed with exact rational numbers.
- The fast path of `hypot` in `crates/scx-fmath/src/fmath/root.rs`, `diagonal` and the first part of `hypot`, has
  two sources. The squares, their sum and the remainder of the root come from Fushimi
  (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `hypot_dd` in `src/dyadic/root.rs` and
  `dd_sqrt` in `src/dyadic/fast.rs`), which is MIT. Mattias Grönlund wrote that code, with Claude, and offers
  it to SCX under the Apache License, Version 2.0 (statement of 2026-12-26). The last step of `diagonal` and
  the form of the rounding test come from Rattle (<https://github.com/anthropics/rattle>, commit `3237c149`,
  `hypot` and `is_clear` in
  `rattle/library/third_party/llvm-libc/core/src/num/elementary/nearest/estimate.rt`), Apache-2.0, Copyright
  2026 Anthropic PBC (read 2026-12-26). Rattle's `NOTICE` says that this step follows CORE-MATH, which is MIT,
  and Fushimi says that its sum of the squares does too. `NOTICE` carries the notices of Rattle and CORE-MATH.
- `crates/scx-fmath/src/fmath/exact_root.rs`, the exact search of `hypot` and `cbrt`, comes from Rattle
  (<https://github.com/anthropics/rattle>, commit `3237c149`, `roots` and `marks` in
  `rattle/library/core/src/num/elementary/nearest/`), Apache-2.0, Copyright 2026 Anthropic PBC (read
  2026-12-26). The file's header lists the changes. `NOTICE` carries the notice of Rattle.
- The functions `power` and `inverse` in `crates/scx-fmath/src/fmath/whole_power.rs`, the fast path of `powi`,
  come from Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `pown_small` in
  `src/dyadic/pow.rs` and `dd_div` in `src/dyadic/fast.rs`), which is MIT. Mattias Grönlund wrote this code,
  with Claude, and offers it to SCX under the Apache License, Version 2.0 (statement of 2026-12-26). None of
  it is from inari, from which Fushimi is a fork.
- The fast path of `cbrt` in `crates/scx-fmath/src/fmath/root.rs`, `cube_start`, `cube_root` and `cbrt`, has three
  sources. The fit for the start is that of the function before, and the series is like its series. The split
  of the exponent, the reciprocal, the cube of the start with its error, and the test of the start come from
  Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `fast_cbrt` and `cbrt_step` in
  `src/dyadic/root.rs`), which is MIT. Mattias Grönlund wrote that code, with Claude, and offers it to SCX
  under the Apache License, Version 2.0 (statement of 2026-12-26). Fushimi says that this code follows
  CORE-MATH's `src/binary64/cbrt/cbrt.c`, which is MIT, Copyright (c) 2021-2022 Alexei Sibidanov (read
  2026-12-26 in its Rust port in `compiler-builtins`). The rounding test has the form of `is_clear` in
  Rattle's `estimate.rt`, as in `hypot`. `NOTICE` carries the notices of CORE-MATH and Rattle.
- The fast paths of `asinh`, `acosh` and `atanh` in `crates/scx-fmath/src/fmath/hyper_inverse.rs`, from `of_root` to
  `atanh`, have two sources. The formulas, the squares in two parts, the correction of the root and the
  logarithm of a pair are those of Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`,
  `fast_ln_dd`, `fast_asinh_pos`, `fast_acosh` and `fast_atanh_pos` in `src/dyadic/log.rs`, and `dd_sqrt` and
  `dd_div` in `src/dyadic/fast.rs`), which is MIT. Mattias Grönlund wrote that code, with Claude, and offers it to
  SCX under the Apache License, Version 2.0 (statement of 2026-12-26). The steps of `atanh` are also those of
  `ln_of_quotient` in Rattle (<https://github.com/anthropics/rattle>, commit `3237c149`,
  `rattle/library/core/src/num/elementary/log.rt`), Apache-2.0, Copyright 2026 Anthropic PBC (read 2026-12-26).
  That file follows Arm's optimized routines and CORE-MATH (both MIT). `NOTICE` has all these notices. The
  logarithm itself is `fast_ln`, from the entry of `ln`.
- The function `fast_power` in `crates/scx-fmath/src/fmath/pow.rs`, the fast path of `powf`, has the form of
  `pow_t` and `fast_pow_near` in Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`,
  `src/dyadic/pow.rs`), which is MIT. Mattias Grönlund wrote this code, with Claude, and offers it to SCX under
  the Apache License, Version 2.0 (statement of 2026-12-26). None of it is from inari, from which Fushimi is a
  fork. The upper limit and the rounding test were written here. Its logarithm is `fast_ln`, with the sources
  of the entry of `ln`, and its exponential is `fast_exp`, from the entry of `exp`.
- Nothing is published until the notices are in place.
- `prototypes/body-structure/` was written from scratch with nothing copied.
- `prototypes/field-device/` (#483) is the one prototype with outside crates: wgpu and what it pulls in, 101
  crates in a lock file of its own, all permissive by their manifests (listed in its README, read
  2026-12-25). No SCX crate depends on it, it is not published, and CI does not build it.

### Other kernels read for technique (research 60, 66)

Other kernels are read for ideas, never copied. Only permissively licensed code is read; copyleft kernels
(OCCT, CGAL, SISL) are studied through their documents and papers only.

- **OpenNURBS** (checked 2026-11-27, research 66 L1): the repository's `LICENSE` at 2bd2e66 has no grant
  ("All Rights Reserved", a warranty disclaimer and zlib's text; GitHub reports NOASSERTION). Each source
  header points to opennurbs.org, whose "Legal Stuff" section grants "to any person ... to deal in the
  Software without restriction", MIT-style without a notice condition. The grant lives on a web page
  that can change, so it is quoted with its date in research 66 and checked again before any reliance.
  Treated as readable for technique.

## The pinned source (decided by Brett, 2026-11-26)

"We should also pin the solid core right now, we can iteratively increase that pin later."

| | |
|---|---|
| Repository | tangency-labs/solidcraft, kernel under `solidcore/` |
| Pinned commit | `03e16c9ee766de5b9b1ced845e5149d62ff493b8` (main, 2026-11-26T08:27:17Z) |
| Read-only checkout | `../sc-wt/scx-pin` (detached; never edit it) |

All porting reads from the pin. Moving the pin is a recorded event: the new commit, the date, and the
list of upstream changes that touch code already moved, each either carried across or declined with a
reason.

Research made before the pin used other commits, and says which:

| Report | Commit |
|---|---|
| 49 (dependency map) | 53a7f14856, a local branch about a day behind the pin |
| 50 (coverage, in progress) | e3b1b2dbb6, main a few hours before the pin |
| 51 (body structure) | e3b1b2dbb6 |

Their counts will have drifted slightly. Anything that drives a decision is re-measured at the pin
before the code it concerns is moved.
