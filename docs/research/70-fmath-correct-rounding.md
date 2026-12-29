# 70 - Correct rounding in `fmath`: the design and the error bounds

Written for solidcorex, 2026-11-27. **Status: done, for review.** This note covers the branch that
makes every `scx_num::fmath` function correctly rounded (round to nearest, ties to even). Before
it, `tests/fmath_worst.rs` (research 69, N1) found 3,174 misrounded results among CORE-MATH's
worst cases, and `powf` misrounded exact halfway points. After it, every count is 0, and the test
pins them there.

The proofs live in the code, on the constant each one justifies. This note gives the design, the
table of bounds with what was observed against them, and the arguments that are not about error
bounds: exactness and halfway points.

## 1. Sources

- A. Ziv, "Fast evaluation of elementary mathematical functions with correctly rounded last bit",
  ACM TOMS 17(3), 1991. The strategy: evaluate, test, evaluate more precisely.
- F. de Dinechin, C. Lauter, J.-M. Muller, "Fast and correctly rounded logarithms in
  double-precision", RAIRO-ITA 41, 2007, and the CRlibm documentation. The test
  `hi + fl(lo e) == hi` and its constant. `dd::rounds_to_hi` derives the constant afresh.
- J.-M. Muller et al., *Handbook of Floating-Point Arithmetic*, 2nd ed., 2018. Double-double
  error bounds, and Lindemann's theorem as used for exactness (§5).
- A. Sibidanov, P. Zimmermann, S. Glondu, "The CORE-MATH Project", ARITH 2022, and the project's
  code and `.wc` files (MIT). The overall shape: a fast double-double phase with a proven bound,
  then an accurate phase. The worst cases come from there too. No CORE-MATH code was copied: the
  polynomials, tables and reductions are `fmath`'s own, from before this branch.

## 2. Design

Each function takes up to three phases. Each phase ends in a rounding test with a proven radius.

1. **Fast.** This is the existing double-double evaluation, unchanged except that its low word is
   now kept. `cos`, `sin`, `tan`, `acos` and `cbrt` first run a plain-double kernel and test it.
2. **Precise** (trigonometric, inverse trigonometric, `cbrt`). A tighter double-double: a longer
   series, or the series tail carried in double-double. It runs at under 2% of calls.
3. **Accurate** (`accurate.rs`, on `big.rs`). The value recomputed in `Big`, a binary float with
   1 to 8 limbs of 64 bits, using integer arithmetic only. Each operation truncates toward zero,
   so its relative error is under `2^(1 - 64p)`. `ziv` runs a ladder of precisions (128, then 512
   bits; `pow` starts at 192, §4.6). It rounds at the first precision whose ball
   (`2^(C - 1 - 64p)`, `C = 48`) rounds to one double. Exact and halfway results are decided
   apart from the ladder (§5).

The tests, in `dd.rs`:

- `rounds_to_hi(hi, lo, e)`: Ziv's test, three operations, for a relative radius. It is proved
  for `eps < 2^-54 (1 - (1 + 2^-53)/e)`.
- `round_or(hi, lo, r, acc)`: `rounds_to_hi` with `e = 1 + 2^54 r`, for `r <= 2^-56`. When that
  fails it tries `round_ball`: whether both ends of `hi + lo ± r|hi|` round to the same double.
  The ball is a little sharper. Only after both fail does it call `acc`. `round_if(hi, lo, r)` is the same
  test. It gives no value where `round_or` calls `acc`.
- `round_ball(hi, lo, err)`: the ball test alone, for an absolute radius.
- `round_scaled_if(hi, lo, r, k)`: tests the unscaled pair, then rounds `(hi + lo) 2^k` once.
  That covers subnormal and overflowing results. When the unscaled test fails, or the scaled
  result is subnormal, it tries the ball of the scaled ends (`#[cold]`). It is
  `#[inline(always)]`, which saved 7 instructions on `powf`.

Every radius is larger than the proven bound by more than the tests' own roundings (under `2^-107`
relative). Most radii are about twice the bound; §4 names those with a smaller margin. The proof
(§4.0) has each margin. A passing test keeps the double the phase computed. Where the old
code was already correct, the bits are the same; no pinned hash changed (§7).

## 3. Determinism

The branch adds only `+ - * /`, `sqrt`, the `eft` transformations and integer arithmetic, so it
gives the same bits on every IEEE target. `big.rs` uses `u64`/`u128` limbs and an `i64` exponent,
so nothing overflows on the way. Which phase decides an input depends only on the input. The
golden hashes (`fmath_pin`, `xplat_pin`) pass unchanged on x86_64, and under wasmtime on
`wasm32-wasip1`.

## 4. Bounds

"Bound" is the proven error of the phase against the true value. "Radius" is what the test
receives (about twice the bound, if the text does not say otherwise). "Seen" is the largest error a probe measured against
`scx_testkit::mp` on random and worst-case inputs, where one was run. All values are relative
unless marked absolute.

### 4.0 The proof of the slow paths

**12-27: the last phase has a proof.** `big.rs`, `accurate.rs` and `dd.rs` now have the text of a version that is
proved in Rattle (<https://github.com/anthropics/rattle>). The proof is in
<https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`: `proofs/fmath_big` and `proofs/fmath_base` for the
numbers, `proofs/fmath_dd` for the rounding tests, and one folder `proofs/fmath_*_last` for each family of functions.
The results have the same bits as before.

- **What is proved of a last phase.** For each argument in its domain, it ends, without a panic and without an
  overflow. The result is the rounding of a number within one part in `2^465` of the true value. So it is the nearest
  double, but for a value that is so near a midpoint. A power that is a double or a midpoint is found exactly.
- **The product without an FMA.** wasm32 has no fused multiply-add (FMA), so `two_prod` and `two_prod_err` of `eft.rs`
  use Dekker's product there, `two_prod_split`. The tag `slow-2` of the same repository has the proof, in the folders
  `proofs/fmath_split` and `proofs/fmath_links`.
  - `two_prod` gives the pair of the FMA, bit for bit, for all doubles. It tests the range itself.
  - `two_prod_err` has no such test. It gives the error of the FMA, bit for bit, in this range: each factor is a zero,
    or a normal number below `2^996` in size. The product is 0, or its size is from `2^-966` to `3 2^1020`.
  - Below that range, for a first factor of at most `2^-900` and a second one of at most 1 in size, the error can be
    inexact. It is then at most `2^-800`, and the pair is within `2^-800` of the product. Only `exp2` needs this case.
  - The proof shows that each call in `fmath` is in one of these cases, or that the function does not use the result. So
    all promises of section 4 also hold on wasm32. For `erfc` and `ln_gamma`, the tags `erfc-1` and `gamma-1` show it.
- **`erfc`.** Its proof came later, with the tag `erfc-1` (§4.2b). Its limit is `2^441`, not `2^465`.
- **`ln_gamma`.** Its proof came later, with the tag `gamma-1` (§4.2b). Its limit is absolute: `2^-467 (1 + |y|)`.
- **What is not proved.** `unit2` has no proof.
- **By hand.** The proof was not run by us. Our own check of the text: `recip` and `sqrt` start within `2^-51.4`, and
  each step doubles that. The steps they take (2 at 128 and 192 bits, 3 at 256, 4 at 512) end below `2^-203`,
  `2^-407` and `2^-812`, so the roundings alone are left, a few units of `2^(1-64p)`. `reduce` leaves out less than
  `2^-(64p+80)` of a quarter turn. No double in the range of the reduction is nearer than `2^-62` to a multiple of
  `pi/2` other than 0, and below 0.78 there is no reduction. The table has 1,792 bits of `2/pi`, where 1,616 are the
  most that a double needs. A quotient word of `quotient_and_rest` is right or
  one too small before its correction, and no product there passes 64 bits. Every series stops, as its terms shrink.
  After 512 bits, `undecided` rounds the last value, as before. So each call ends, but this is no proof that 512 bits
  decide every argument.
- **The errors, measured.** Against MPFR at 1,400 bits, on 21,000 arguments of each function with the vendored
  worst cases, the values at 128, 192 and 512 bits are within `2^15` units of `2^(1-64p)` (`powf` has the
  most of those with this allowance). `C` allows `2^47`, and `erfc`, with its own constant, needs `2^63` of the `2^71` allowed.
  Every result was the nearest double.
- **Compared with the text before,** bit for bit: 7 million arguments of each last phase, and 2 million of each with 512 bits
- **The double-double phases, by hand and measured** (§4.1, §4.2, §4.2a, §4.2b, §4.6). We did not run the proofs of these
  phases. Our own check of their text: every loop and every special value gives what the text before gave, and each radius
  covers the bound that the text states. In `pow_wide`, a radius `d (1 + 4/3 2^54 d)` accepts an error `d` exactly as long
  as `d <= 2^-56`, which is its limit. MEASURED 2026-12-27 against MPFR at 400 bits, on 300,000 to 1 million arguments
  each, on x86-64 and x86-64-v3, the largest error and the stated bound:

  | Phase | Largest error seen | Bound |
  |---|---|---|
  | `ln_dd`, absolute | `2^-73.9` | `2^-72.76` |
  | `ln_dd`, relative | `2^-66.8` | `2^-65.78` |
  | `ln_1p_dd`, relative | `2^-67.1` | `2^-65.25` |
  | `exp_core`, relative | `2^-69.2` | `2^-68.41` |
  | `G` of `erfc`, relative | `2^-71.6` | `2^-70` |
  | `ln_gamma` below 16 | 1/4 of the radius | 7/8 of the radius |
  | `ln_gamma` from 16 on, relative | `2^-73.8` | `2^-72.19` |

  The results of the slow paths alone were compared with MPFR at 1,400 bits: about 61,000 arguments of each function
  with the vendored worst cases, 31,000 of `erfc` and `ln_gamma`, and 151,000 of `powf` with `|y|` from `2^13` to
  `2^18`, where its test changed. Every result was the nearest double.
- **`sin`, `cos`, `tan`, the functions of degrees and the inverse functions, by hand and measured** (§4.3, §4.4). We
  did not run the proofs of these phases either. Our own check of the text: each radius is larger than the bounds that
  the text states, added up. Every constant is right when it is computed again with integers. The rest of `2^s` mod 360
  has the period 12 from `s = 3` for every `s` that a double has. `pi/2 - t` and `pi - t` round to the results that
  `atan2` and `acos` give at once for each `t` below `2^-60`. MEASURED 2026-12-28 against MPFR, on 230,000 to 400,000
  arguments each, on x86-64 and x86-64-v3, the largest relative error and the stated bound:

  | Phase | Largest error seen | Bound |
  |---|---|---|
  | fast kernel, sine and cosine | `2^-65.5` and `2^-66.0` | `2^-61.3` and `2^-62.2` |
  | `precise`, sine and cosine | `2^-83.4` and `2^-84.3` | `2^-82.4` and `2^-83.5` |
  | `r pi/180` in degrees | `2^-105.7` | `2^-103` |
  | `atan`, `asin`, `atan2`, fast | `2^-66.5` | `2^-65.3` |
  | the same and `acos`, precise | `2^-81.2` | `2^-79.2` |

  The reduced argument was within 0.79 of its bound `2^-102 |y| + 2^-127`. That includes the three doubles nearest to
  a multiple of `pi/2` for each exponent, which we searched for again with integers. The nearest one is
  `6381956970095103 2^797`, at `2^-60.89`. The results of the slow paths alone were compared with MPFR at 1,400 bits:
  about 61,000 arguments of each function, with the vendored worst cases, and these nearest doubles for `sin`, `cos` and
  `tan`. Every result was the nearest double.
- **The product without an FMA, by hand and measured.** We did not run its proof. Our own check: a factor below
  `2^996` does not overflow in the split. A product from `2^-966` up has factors whose last places multiply to
  `2^-1071` or more, so no partial product loses a digit. Up to `3 2^1020`, none overflows. Then Dekker's theorem
  gives the exact error. Of 760,000 products in that range, 500,000 of them near its ends, all were exact against
  fractions. Each function of `fmath` was also run with the split forced on x86-64: 100 million arguments of each
  (`ln_gamma` 10 million) gave the bits of the FMA. In 20 million arguments of each, of every size, the split left the
  range only in two functions. `exp2` reached the case below it, for `|x|` below `2^-965`. `powi` left it where the
  power is outside `2^-900` to `2^900`, and there it does not use the pair. This is a check of the callers in `fmath`.
  All other code calls `two_prod`, which tests the range itself.
- **What changed.** Each closure of `ziv` is a function with a name, so that a promise can speak about it. The
  reduction by the bits of `2/pi` (`reduce`) uses whole words. The division, the root and the multiplication of `Big`
  have fewer steps. No constant of the last phases changed: `C`, the ladder and the series are those of before.
- **Time.** MEASURED 2026-12-27 on a Ryzen 9 3900X, one core pinned. On the vendored worst cases, a call takes 14 to
  27% less time than before on x86-64 and 15 to 41% less on wasm32, for each function that has these paths. The
  slowest set is `acos`: 18.8 to 14.3 µs on x86-64 and 69.6 to 55.0 µs on wasm32.
- **How to run it again.** In a checkout of that tag, `python3 proofs/compare.py --part slow-last --scx SCX` compares
  the two texts; it needs only Python. The parts `slow-log`, `slow-exp`, `slow-trig` and `slow-inverse` compare the
  other slow paths. In a checkout of the tag `gamma-1`, `python3 proofs/compare.py --scx SCX` with no part compares all
  functions that have a proof, the fast paths and the product without an FMA also. `proofs/check.sh RATTLE` checks the
  proofs.

### 4.1 `exp`, `exp2`, `sinh`, `cosh`, `tanh`

| path | bound | radius |
|---|---|---|
| `exp_core`, `exp_reduced` | `2^-68` | `2^-67` (`EXP_ERR`) |
| `sinh`/`tanh` series, `|a|` small | `2^-68`, `2^-67` | `2^-67`, `2^-66` |
| `cosh` through `e^a` | `2^-68` | `2^-67` |
| `sinh`, `tanh` through `e^a` | `2^-68` of `e^a`, absolute | ball, times the cancellation (`coth a < 8.1`, `2q/tanh a < 7.1`), plus `2^-99` |

`sinh` and `tanh` state their error absolutely. The cost of cancellation then shows up as a
fallback only where it happens.

**12-26: `exp` has a fast path of its own.** It is that of `exp_rn` in Fushimi
(<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`): the reduction
`x = k ln(2)/4096 + r`, two tables of 64 entries (the second is every other entry of `EXP2_J`),
a polynomial of degree 4, and a direct test of `lo` against half a gap less `2^-68`. `exp_core` stays
for `powf` and the rare paths of the hyperbolic functions and `exp_m1`. `docs/06-licence-and-source.md` records the source.

- **The last phase.** `accurate::exp` takes the arguments that the rounding test leaves, 3 in 100,000: 128 bits,
  and then 512. Its proof is in §4.0.
- **The end of the ladder is not reached.** V. Lefèvre and J.-M. Muller ("Worst Cases for Correct
  Rounding of the Elementary Functions in Double Precision", ARITH-15, 2001, table 2 and property 1)
  searched all doubles whose exponential does not underflow or overflow. An error below `2^-112` is
  sufficient to round `e^x` correctly for `|x| >= 2^-30`, and `2^-157` for a smaller `|x|`. The 512-bit
  phase resolves `2^-464`. If it did not decide, `ziv` would return its 512-bit value rounded, as for
  every function; `an_undecided_value_ends_beside_its_halfway_point` in `big.rs` forces that.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits, and their
  cost is almost the same for each `x`. MEASURED 2026-12-26 on a Ryzen 9 3900X, off the repository, for
  2,508 inputs over the domain and for the vendored worst cases, with both evaluations forced: at most
  9.5 us on x86-64 and 33 us on `wasm32-wasip1`, with the last phase of that day. Of the 1,000 worst
  cases, 995 are in `(-745, 709.78)`; 128 bits decide 551 of them and 512 bits the other 444. The
  function before had the same limit.
- **The bound, by hand.** `h + l` is within `2^-70.2` of `e^z 2^-e`, and the test allows `2^-68`. With `|r| < 2^-13.53`
  and `k C2` below `2^-21.1`: the reduction is off by `2^-73.4` (the rest of `ln(2)/4096` after `C1 + C2`, `2^-98.2`,
  times `k`, and two roundings), the series by `2^-74.5`, the sum of the low parts by `2^-74.0`, all times a
  table value below 2; the products by `2^-71.2`, most of it the product of the two low parts, which is left out. The
  tables' own rest is below `2^-106`. All 192 table entries and the constants were computed again in 90 digits, with
  the same bits. The largest error seen in 400,000 pairs is `2^-71.09`.
- **What is proved.** `fast_exp_near_correct` in Fushimi's `rocq/theories/FastExp.v`: a value that the
  path returns for a finite `x` is `e^x` rounded to nearest. That proof is about a copy of Fushimi's
  Rust in Rocq. A second proof, in Rattle (<https://github.com/anthropics/rattle>), is about the text
  here: <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`, folders `proofs/fmath_exp` and, for the last
  phase, `proofs/fmath_exp_last`. It covers all of `exp`, for each argument, with the promise of §4.0, on wasm32 too
  (tag `slow-2`). With the search above, the result is always the nearest double.
- **How to run it again.** As in §4.0. `proofs/check.sh RATTLE` needs a built Rattle, and `proofs/README.md`
  says how to build it.
- **What differs from Fushimi.** `fast_exp` counts its steps from `FROM`, because the Rattle proof needs a
  count that is never negative. `exp` returns infinity at once above 709.7827.., the last `x` with a
  finite result; Fushimi leaves `(709.7827.., 710)` to its slow phase.
- **Seen.** The function before and this one agree bit for bit on 400 million random inputs on x86-64,
  401 million on `x86-64-v3` and 202 million on `wasm32-wasip1`, and on the vendored worst cases.
  The `exp` row of §6 is of the function before.

**12-26: `exp2` uses the same fast path.** `by_ln2` gives `x ln(2)` in two parts, within `2^-90`, and
`fast_exp` takes both. The proved bound of `fast_exp` is `3 2^-70`, so the test for `2^-68` has room for that
error. Outside `[-1019, 1022]`, `fast_exp_edge` gives the results that are subnormal or near the overflow.
In Fushimi the product is in `fast_exp_by`, and `exp2_rn` uses it.

- **The bound, by hand.** `by_ln2` is within `2^-95`, and its low part is below `2^-43`, which is small beside
  `k C2`. So the bound of `fast_exp` above holds, `2^-70.2` against the `2^-68` that the test allows. The largest
  error seen is `2^-72.5`.
- **The last phase.** `accurate::exp2` takes the arguments that the rounding test leaves, 3 to 4 in 100,000:
  128 bits, and then 512. Its proof is in §4.0.
- **Whole numbers are exact.** The fast path or `accurate::exp2` gives them. The second makes the power of two
  directly, with no evaluation. `2^-1075` is the one tie of the function: it is halfway from 0 to the least
  subnormal, and the result is 0.
- **The end of the ladder is not reached.** For the other arguments, the same paper of Lefèvre and Muller (table 4
  and property 3) gives the worst cases "in the full range", `[-1074, 0)` and `(0, 1024]`. An error below `2^-112`,
  for a result scaled to `[1, 2)`, is sufficient for all four rounding modes. The 512-bit phase resolves
  `2^-464`.
- **Subnormal results.** The paper assumes a normalized result, so its property does not name these. It
  covers them all the same, by an argument of this note. The midpoint of two adjacent subnormals has at most 53
  bits, so it is a double when scaled. The property is also for the directed rounding modes, so it keeps
  `2^x` away from such numbers too. A whole number added to `x` changes only the scale, so this is also true
  for `x` in `(-1076, -1074)`.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits, as before.
  The slowest call seen, MEASURED 2026-12-26 on the vendored worst cases: 9 µs on x86-64 and 32 µs on
  wasm32, with the last phase of that day. Of these 1,000 cases, 995 are in `[-1076, 1024)`, and 437 go to the last phase.
- **What is proved.** `fast_exp2_near_correct` in Fushimi's `rocq/theories/FastExp.v`: a value that the path
  returns for a finite `x` with `|x| >= 2^-54` is `2^x` rounded to nearest. That proof is about a copy of
  Fushimi's Rust in Rocq. The proof in Rattle is about the text here, for each `x`. It is in the same tag and the
  same folders as that of `exp`. It covers all of `exp2`, with the last phase and the promise of §4.0. For a whole
  number, the result is the nearest double without a limit. This holds on wasm32 too (§4.0).
- **How to run it again.** As for `exp`.
- **What differs from Fushimi.** `exp2` tests the range of `x` before the product. Fushimi returns 1 at once
  for `|x| < 2^-54`, and tests the range of the product. Here `fast_exp` also takes the tiny arguments.
- **Seen.** The function before and this one agree bit for bit on 100 million random inputs on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases.
  The `exp2` row of §6 is of the function before.

**12-26: `sinh`, `cosh`, `sinh_cosh`, `tanh` and `exp_m1` have a fast path of their own**, in `hyper_fast.rs`,
from `fast_exp`. The last three rows of the table above and the first two of §4.2a now hold for `sinh_rare`,
`cosh_rare`, `sinh_cosh_rare`, `tanh_rare` and `exp_m1_rare` in `hyper.rs`. They take the arguments that the fast
paths leave.

- **The range.** `|x|` is from `1/32` to 40. For `cosh` it is from 0, and for `tanh` it is to 20. Below `1/32` the
  differences lose too many digits.
- **A tiny argument.** Below `2^-27` in size, also for 0, `cosh` is 1, and `sinh` and `tanh` are `x`. For
  `exp_m1` the limit is `2^-54`. These return at once, as the functions from before do. The proof covers this.
- **`sinh`, `cosh`.** `fast_exp` gives `e^a = (h + l) 2^e` for `a = |x|`. `halves` gives `e^a/2` and `e^-a/2`, each
  as a pair. The second one is a reciprocal with one correction. `joined` adds the two pairs.
- **`tanh`** is `(e^2a - 1)/(e^2a + 1)`, with both parts times `2^-e`. The division is `quotient`, that of `tan`
  (§4.3).
- **`exp_m1`** joins `e^x` and -1. The larger one comes first.
- **The bound** is `127 2^-68` of the result for each function, which is what the rounding test allows.
- **The bound, by hand.** `e^a` is within `2^-70.2` (see `exp`). A difference loses the most at `1/32`: `sinh` has
  `2^-65.2`, `tanh` `2^-66.1`, `exp_m1` `2^-65.2`. `cosh` loses nothing. The test allows `2^-61.0`. The reciprocal,
  the sums and the division add less than `2^-97`. It takes only that `two_prod_err` is exact, and for these factors
  it is, on wasm32 too. The largest error seen is `2^-69.9`, in 2,000 million inputs of each function.
- **What the fast path leaves.** The rounding test failed for about 1 in 130 random arguments in the range: 13,790
  of 1,767,839 for `sinh`, 14,305 of 1,799,696 for `cosh`, 10,600 of 1,368,388 for `tanh` and 13,607 of 1,767,839
  for `exp_m1`. `sinh_cosh` leaves an argument when one of its two tests fails. Of the 1,000 vendored worst cases
  of each function, the fast path leaves 160 of `sinh`, 569 of `cosh`, 865 of `tanh` and 922 of `exp_m1`. Of
  these, 29, 452, 160 and 101 are in its range.
- **12-27: the slow paths.** `hyper.rs` has the text that is proved. The results have the same bits as before.
  - Each `*_rare` function is now two steps. A function `*_dd` has the special values and the double-double phase.
    It gives no value where its rounding test fails, and then `accurate` decides.
  - `sinh`, `cosh` and `sinh_cosh` share `half_sum`, `half_difference`, `sinh_low` and `half_exp`. `tanh` and
    `exp_m1` have one function for each range.
  - `exp_core` takes its number of steps from the bits of a double, as `fast_exp` does. From `|xh| < 1400` that
    number is at most 258,531 in size, 18 bits, so it stays above the bias of `128 * 4096` taken off it. Its bound needs a low part
    of at most `2^-40`, which all its callers have. No series and no radius changed.
  - The proof has these bounds: `3 2^-70` for `exp_core`, `2^-69.2` for the series of `sinh`, and `2^-67` for the
    quotient of the two series. For `exp_m1` below `1/8`, all errors are together below 9/16 of the radius.

  MEASURED 2026-12-27, before and after the changes of 12-27, with the new last phase (§4.0), on a Ryzen 9 3900X, one
  core pinned. On the vendored worst cases of the functions of §4.1 and §4.2a, a call takes 17 to 23% less time on
  x86-64 and 18 to 23% less on wasm32. `asinh` has the slowest set: 12.4 to 9.7 µs on x86-64, and 43 to 33 µs on
  wasm32. Where only the double-double phase is necessary, the times are the same within 2% on x86-64.
- **The last phase.** `accurate::sinh`, `accurate::cosh`, `accurate::tanh` and `accurate::exp_m1` take what the
  double-double phase leaves: 128 bits, and then 512. Its proof is in §4.0.
- **What decides at the end of the ladder.** No result is a midpoint of two doubles (§5; for `exp_m1`, §4.2a), so
  some precision decides each argument. The paper of Lefèvre and Muller (section 7) has a search for two of the
  functions. For `sinh`, an error below `2^-126` is sufficient for each double from `2^-25` to the overflow. For
  `cosh`, `2^-111` is sufficient from `1/64` to 32. The 512-bit phase resolves `2^-464`. That paper has no search
  for `tanh` and `exp_m1`, and we did not find another one. For these two, and outside the two ranges, it is not
  proved that 512 bits are sufficient. The nearest of the vendored cases are `2^-106.9` (`sinh`), `2^-107.7`
  (`cosh`), `2^-132.4` (`tanh`) and `2^-107.1` (`exp_m1`) of the result from a midpoint. If 512 bits did not
  decide, `ziv` would return its 512-bit value rounded, as for every function.
- **The time has a limit.** A call makes at most two evaluations for each result, at 128 and at 512 bits, as
  before. Thus `sinh_cosh` makes at most four. Of the 1,000 vendored worst cases, 512 bits are necessary for 86
  of `sinh`, 504 of `cosh`, 544 of `tanh` and 512 of `exp_m1`. For the others, 128 bits or less are sufficient.
  The slowest call seen, MEASURED 2026-12-26 on these cases: 22 µs for `sinh_cosh` and 11 µs for the others on
  x86-64, and 77 µs and 39 µs on wasm32, with the slow paths of that day. Where the fast path gives no result, a
  call took longer than without a fast path: 1 to 5 ns outside its range, and 20 ns where the rounding test of
  `tanh` fails.
- **What is proved.** All of the five functions, for each argument, with the promise of §4.0. A value that the fast
  path or the double-double phase returns is the double nearest to the true value. The proof is in the tag `slow-1`
  of the same repository: the folder `proofs/fmath_exp` has the fast paths, `proofs/fmath_exp_rare` the
  double-double phases and `proofs/fmath_exp_last` the last phases. A script compares the two texts. This holds on
  wasm32 too (§4.0, tag `slow-2`).
- **How to run it again.** As for `exp`.
- **The source.** The code of `hyper_fast.rs` was written for this repository. The formulas are well known, and
  Fushimi and Rattle also use them. Fushimi divides two pairs for `e^-a`, uses a series below `1/4`, and has
  `tanh` as `(1 - w)/(1 + w)` with `w = e^-2a`. Rattle calculates `e^a` and `e^-a` each from its table, and has
  `tanh` from `e^2a - 1`. The estimate `fast_exp` is Fushimi's, as recorded for `exp`.
- **Seen.** The functions before and these agree bit for bit, each on 100 million inputs on x86-64, 101 million on
  `x86-64-v3` and 52 million on `wasm32-wasip1`, with the vendored worst cases. The `sinh`, `cosh` and `tanh`
  rows of §6 are of the functions before.

### 4.2 `ln`, `log2`, `log10`

`split`'s reduced logarithm is within `9.4 2^-76` (`2^-72.7`) absolute everywhere. In the two
intervals next to 1 (`c = 1`, `|r| <= 2^-7`) it is also within `2^-65.7` relative: the error there
is below `2.3 2^-53 |r|^3 + 2^-76 |r|`. These are the bounds of the proof. The probe saw `2^-74.7`
and `2^-66.95`. The old docs claimed `2^-70` relative; that is untrue next to 1 and is corrected.

- For `e != 0`, `|h| >= 0.139`, so the error is below `2^-71.1 |h|`. The relative test at `2^-70.75`
  covers it: the error is less than 7/8 of that radius.
- For `e = 0`, `|h| < 2^-9` gets a relative ball at `2^-65.5`. Elsewhere the ball is
  `abs + 2^-98 |h|`, with `abs` = `2^-72.5`, `2^-71.94` or `2^-73.68` in each function's units. The
  error is at most 8/9 of the ball.

**12-26: `ln`, `log2` and `log10` have a fast path of their own**, `fast_ln`, for every normal `x` above 0.
It is within `2^-65` relative. The text above now holds for `ln_rare`, `log2_rare` and `log10_rare`.
These take over where the rounding test of the fast path fails, 1 call in
2,000 (seen on 10 million random inputs), and for the arguments that are not normal or not above 0.

- **The reduction.** `x = 2^k m` with `m` in `[0.708, 1.418)` and `k` from -1022 to 1024 (1024 for an `x` from
  `1.41796875 2^1023` up), and `ln(x) = k ln(2) - ln(c) + ln(1 + r)`, with
  `r = m c - 1` and `|r| < 0.0053`. The table has 128 rows. Its numbers `c` have at most 9 significant bits, so
  no step of `fast_ln` needs a fused multiply-add: `m` splits into 24 places and a rest, and both products
  with `c` are exact.
- **The series** goes to `r^9`. The half square is exact for the 24 places, and a short product adds the rest.
- **`log2` and `log10`** multiply the pair of `fast_ln` by `1/ln(2)` or `1/ln(10)` in two parts. The product adds
  less than `2^-98`, so the same test holds. An exact result, such as `log2(8)`, passes the test.
- **The bound, by hand,** for each row and in pieces of a row. `fast_ln` is within `2^-67.5` of the logarithm, relative,
  and the test allows `2^-64.99`. The worst place is just below `x = 1.0039`, the end of the row with `c = 1`: there
  the roundings of the cubic part make `2^-68.3` and those of the last sums `2^-69.6`. The next row has `2^-67.8`, all
  others `2^-69.3` or less, and any `k` but 0 `2^-73.8` or less. The largest error seen is `2^-69.4`. All 128
  rows were computed again with integers of 400 bits, with the same bits; `m c - 1` is a double for every `m` of
  every row.
- **Next to 1** the test fails more frequently: `1 + d` with a small `d` has a logarithm near a tie, because `d`
  has few bits.
- **The other functions.** `ln_gamma` and the slow paths of `ln_1p`, `log` to any base, `powf` and the inverse
  hyperbolic functions still use `split`, through `ln_dd` and its relatives. The fast paths of these functions,
  but not `ln_gamma`, use `fast_ln` (§4.2a, §4.6).
- **12-27: the slow paths.** `log.rs` has the text that is proved. The results have the same bits as before.
  - `ln_rare`, `log2_rare` and `log10_rare` first do the relative test for `e != 0` (`is_clear`). Then
    `round_log` does the two tests above. It gives no value where they fail, and then `accurate` decides.
  - `split` takes its exponent with one subtraction, and `near_one` has named constants. No series, no table and
    no radius changed.
  - The bounds above are those of the proof. The bounds that this note had before were smaller, and the radii are
    not twice the new ones. The rounding tests need only 8/9 of the radius, and the proof covers this.

  MEASURED 2026-12-27, before and after the changes of 12-27, with the new last phase (§4.0), on a Ryzen 9 3900X, one
  core pinned. On the vendored worst cases, `ln`, `log2`, `log10` and `ln_1p` take 23 to 24% less time on x86-64
  and on wasm32, and `powf` 14 and 20% less. `log10` has the slowest set: 11.7 to 8.9 µs on x86-64, and 39 to 30 µs on
  wasm32. In the last phase, `log` takes 11.1 to 8.9 µs and 34 to 27 µs, and `powi` 301 to 255 ns and 894 to 764 ns.
  Where the double-double phase decides, `ln`, `log2` and `log10` take 4 to 9% less.
- **The last phase.** `accurate::ln`, `accurate::log2` and `accurate::log10` take what the double-double phase
  leaves: 128 bits, and then 512. Its proof is in §4.0.
- **What decides at the end of the ladder.** For `ln` and `log2`, V. Lefèvre and J.-M. Muller (the paper of §4.1,
  tables 5 and 7, properties 2 and 4) searched all doubles. An error below `2^-118` is sufficient to round
  `ln x` correctly, and below `2^-109` for `log2 x`. The 512-bit phase resolves `2^-464`. That paper has no
  search for `log10`. There, no result is a midpoint (§5), but that 512 bits always decide has no published
  search that we know. The nearest of the vendored cases is `2^-115.3` from a midpoint. If 512 bits did not
  decide, `ziv` would return its 512-bit value rounded, as for every function.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits. The function before
  had the same limit. The slowest call seen, MEASURED 2026-12-26 on the vendored worst cases: 29 µs on x86-64
  and 99 µs on wasm32, with the slow paths of that day (without the fast path: 28 µs and 95 µs). Of the 1,000
  vendored worst cases, 128 bits decide 513 of `ln`, 520 of `log2` and 480 of `log10`, and 512 bits
  decide 487, 450 and 519. The other 30 and 1 are exact.
- **The speed** before and after is in the docs of `log.rs`. The rows of the three functions in §6 are of the
  functions before.
- **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`. It covers all of `ln`, `log2` and `log10`, for each
  argument, with the promise of §4.0. The folder `proofs/fmath_log` has the fast paths, `proofs/fmath_log_rare` the
  double-double phases and `proofs/fmath_log_last` the last phases. With the search above, a result of `ln` or
  `log2` is always the nearest double. A script compares the two texts and the table. This holds on wasm32 too (§4.0,
  tag `slow-2`).
- **How to run it again.** As in §4.0.
- **The source.** The numbers `c` are those of Rattle (commit `3237c149`), and `fast_ln` follows its logarithm.
  Rattle has fused multiply-adds in the reduction and the series, and `fast_ln` has none. Our `log2` and
  `log10` differ from Rattle's. `docs/06-licence-and-source.md` and `NOTICE` record the source.
- **Seen.** The functions before and these agree bit for bit, each on 100 million random inputs on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases.

### 4.2a `exp_m1`, `ln_1p`, `log`, `asinh`, `acosh`, `atanh` (12-22, PF5073)

| path | bound | radius |
|---|---|---|
| `exp_m1`, `|x| < 1/8`: `sinh x + (cosh x - 1)` | 9/16 of the radius | ball, `2^-67 |h| + 2^-54 x^4` |
| `exp_m1` through `e^x` | `2^-68` of `e^x`, absolute | ball, `2^-67 e^x + 2^-99 (1 + e^x)` |
| `ln_1p_dd` | `2^-65.2` | `2^-65` |
| `asinh`, `acosh` below `2^28` | `ln_1p_dd` of an argument within `2^-97` | `2^-65` |
| `asinh`, `acosh` from `2^28` | `ln(2a) +- 1/(4a^2)`, the next term below `2^-114` | `2^-65` |
| `atanh`: `(ln(1 + a) - ln(1 - a)) / 2` | `2^-65.2` | `2^-65` |
| `log` | `2^-64.7` (two logarithms) | `2^-64` |

`ln_1p_dd(t)` is `split`'s series on `t` itself below `2^-7`, and `ln s + d/s` with `1 + t = s + d`
above, where `|d/s| <= 2^-52`. No sum cancels: `asinh` and `acosh` take `ln(1 + t)` of a `t` whose
terms are positive.

The accurate phase takes `ln(1 + t)` in `Big`, by `2 atanh(t/(t + 2))` below 1/4. None of the six has
a halfway value: five are transcendental, and `log`'s quotient could be `m / 2^q` with `m` odd above
`2^53` only if `x` were the `m`-th power of a rational other than 1.

Checked: 0 misrounded on the CORE-MATH subsets, on every 40th line of the full `expm1`, `log1p`,
`asinh`, `acosh` and `atanh` files (69,970 inputs), and on random inputs (`tests/fmath.rs`).

**12-26: `ln_1p` and `log` have a fast path of their own**, in `log.rs`, from `fast_ln` of §4.2. The text above on
these two now holds for `ln_1p_rare` and `log_rare`. They take the arguments that the fast paths leave.

- **`ln_1p`** is `ln(s) + e/s`, with `1 + x = s + e` exactly. The next term is below `2^-106`, and the size of
  `ln(s)` is above `1/600`. So the rounding test of `ln` holds, which allows `2^-65` of the result. The fast path takes
  `|x|` from `2^-7` to `2^1000`, above -1. Below `2^-7`, the series of `ln_1p_dd` is faster.
- **`log`** divides the pair of `fast_ln` for `x` by that for the base, with the `quotient` of `tan` (§4.3). Each
  logarithm is within `2^-66` and the quotient within `2^-64.6`. The factor in the rounding test is `1 + 129 2^-17`, which
  allows `2^-64`. The fast path takes normal arguments above 0 that are not 1. An exact result, such as
  `log(8, 4)`, passes the test.
- **The bound, by hand.** `ln_1p` has that of `fast_ln`, `2^-67.5`, and the test allows `2^-64.99`: the correction
  `e/s` and what it leaves out add less than `2^-97`. `log` has twice that, `2^-66.5`, and the test allows
  `2^-63.99`. It takes only that `two_prod_err` is exact, and for these factors it is, on wasm32 too. The largest
  error seen is `2^-71.2`, in 2,000 million inputs of each function.
- **What the fast paths leave.** The rounding test of `ln_1p` failed for 4,950 of 10 million random arguments from `2^-7`
  to `2^10`, 1 in 2,000. That of `log` failed for 9,843 of 10 million random pairs, 1 in 1,000. It fails more
  frequently when both arguments of `log` are near 1.
- **12-27: the slow paths of `ln_1p` and `log`.** `log.rs` has the text that is proved, with the same bits as before.
  `ln_1p_phase` and `log_phase` have the special values and the double-double phase. They give no value where their
  rounding test fails, and then `accurate` decides. For a logarithm that is 0, infinite or NaN, `log_phase` divides
  two numbers with the correct signs (`like_ln`). It does not call `ln` for them. §4.2 has the times.
  - The bounds in the table are those of the proof. The error of `ln_1p_dd` is less than 7/8 of its radius, and the
    rounding test accepts this error.
- **The last phase.** `accurate::ln_1p` and `accurate::log` take what the double-double phase leaves: 128 bits, and
  then 512. Its proof is in §4.0.
- **What decides at the end of the ladder.** No result is a midpoint, as said above. So some precision decides each
  argument, but we have no proof that 512 bits are always sufficient, and know no published search to refer to. The
  512-bit phase resolves `2^-464`. For `ln_1p`, the nearest of the vendored cases is `2^-112.9` from a midpoint. If
  512 bits did not decide, `ziv` would return its 512-bit value rounded, as for every function.
- **Hard cases of `log`.** CORE-MATH has no file for a logarithm to any base. A search for this change found cases that
  need the 512 bits, and 20 of them are in the tests. Ten are from random windows of `x`. The others have both
  arguments next to 1: there `ln(1 + a u)/ln(1 + c u)` is near `(a/c) (1 + (c - a) u/2)`, which can be a midpoint. For
  `c = -4a`, the next term is 0 too. The nearest case found is `log(1 - 2^-52, 1 + 2^-50)`, at `2^-154.5` of its
  value from a midpoint. That search took all pairs of doubles within `2^-45` of 1.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits. For `log`, each has two
  logarithms. The functions before had the same limit. The slowest call seen, MEASURED 2026-12-26: 30 µs for
  `ln_1p` and 54 µs for `log` on x86-64, and 100 µs and 186 µs on wasm32, with the slow paths of that day.
- **The vendored worst cases of `ln_1p`.** Of the 1,000 cases, the fast path leaves 718, and 239 of these are in its range.
  512 bits are necessary for 389, and 128 bits or less are sufficient for the others.
- **The speed** before and after is in the docs of `log.rs`.
- **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`, in the same folders as that of `ln`. It covers all of
  `ln_1p` and `log`, for each argument, with the promise of §4.0. A script compares the two texts and the table. This
  holds on wasm32 too (§4.0, tag `slow-2`).
- **How to run it again.** As in §4.0.
- **The source.** The fast paths were written for this repository, on `fast_ln` (its source is in §4.2) and
  `quotient` (§4.3). The sum `ln(s) + e/s` is that of `ln_1p_dd`, which was here before. `fast_ln_dd` of Fushimi
  (`src/dyadic/log.rs`) has the same known form. Rattle's `ln_1p` puts `e` into the reduction of its logarithm. Fushimi
  has no logarithm to any base. That of Rattle divides two rounded logarithms, so it is not correctly rounded.
- **Seen.** The functions before and these agree bit for bit, each on 100 million inputs on x86-64, 101 million on
  `x86-64-v3` and 52 million on `wasm32-wasip1`. For `ln_1p`, these include the vendored worst cases.

**12-26: `asinh`, `acosh` and `atanh` have a fast path of their own** (`hyper_inverse.rs`), from `fast_ln` of §4.2.
The rows of the three functions in the table above now hold for `asinh_rare`, `acosh_rare` and `atanh_rare`. These
take over where the rounding test of the fast path fails, 1 call in 2,000
(seen on 10 million random inputs each: `asinh` up to 10, `acosh` up to 20, `atanh` up to 1), and for the arguments
outside the range of the fast path.

- **The range.** `asinh` takes `|x|` from `2^-12` to `2^400`, and `acosh` takes `x` from `1 + 2^-10` to `2^400`.
  `atanh` takes `|x|` from `2^-7` to below 1. Nearer to 1, `x^2 - 1` loses too much for `acosh`. Up to `2^400`, no
  square overflows.
- **The method.** The argument of the logarithm is a pair `s + e`, and its logarithm is `ln(s) + e/s`. The next
  term is below `2^-99`. The rounding test is that of `ln`.
- **`asinh` and `acosh`** are `ln(a + sqrt(W))`, with `W = a^2 + 1` or `a^2 - 1`. The root is `r + c`, where `c` is
  the rest `W - r^2` divided by `2r`. The proof has these bounds: the error of the root is below `2^-86`,
  `|c| <= 2^-43 r`, and the result is above `2^-14`.
- **`atanh`** is half of `ln((1 + a)/(1 - a))`. The two sums are exact pairs. The error of the quotient and of the
  next term is below `2^-94` together.
- **The bound, by hand,** is that of `fast_ln`, `2^-67.5`, for the three, and the test allows `2^-64.99`. The pair
  adds less than `2^-89` of the result; most of that is the next term of the root of `acosh`, at its least argument.
  It takes only that `two_prod_err` is exact, and for these factors it is, on wasm32 too. The largest error seen is
  `2^-69.5`, in 2,000 million inputs of each function.
- **12-27: the slow paths of the three functions.** `hyper.rs` has the text that is proved, with the same bits as
  before. A function `*_phase` has the special values and the double-double phase. It gives no value where its
  rounding test fails, and then `accurate` decides. No formula and no radius changed. §4.1 has the times.
  - The proof has these bounds, relative: `2^-97` for the argument of the logarithm in `asinh` and `acosh`, and
    `2^-65.25` for each of the three results. The radius is `2^-65`, and the rounding test accepts this error.
- **The last phase.** `accurate::asinh`, `accurate::acosh` and `accurate::atanh` take what the double-double phase
  leaves: 128 bits, and then 512. Its proof is in §4.0.
- **What decides at the end of the ladder.** No result is a midpoint: the three functions are transcendental at
  each double except 0, and 1 for `acosh`. For `asinh`, V. Lefèvre and J.-M. Muller (the paper of §4.1, section 7)
  searched the arguments from `sinh(2^-25)` to `2^1024`: an error below `2^-126` is sufficient. The 512-bit phase
  resolves `2^-464`. For `acosh`, table 15 of that paper has the worst cases from `cosh(1/64)` to `cosh(32)`,
  about `3.9 10^13`: at most 61 bits after the round bit are identical. We know no published search for the other
  arguments of `acosh`. The paper has no search for `atanh`. The header of CORE-MATH's `atanh.wc` names one with
  BaCSeL: at most 72 such bits, so 512 bits are sufficient. We have not checked that search. The nearest of the vendored cases are
  `2^-105.1` (`asinh`), `2^-107.0` (`acosh`) and `2^-106.7` (`atanh`) from a midpoint. If 512 bits did not decide,
  `ziv` would return its 512-bit value rounded, as for every function.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits. The function before had
  the same limit. The slowest call seen, MEASURED 2026-12-26 on the vendored worst cases: 34 µs on x86-64
  and 118 µs on wasm32, with the slow paths of that day. Of these 1,000 cases, 512 bits are necessary for 468
  of `asinh`, 450 of `acosh` and 441 of `atanh`. For the others, 128 bits or less are sufficient.
- **The worst cases and the fast path.** Of the same 1,000 cases, the fast path leaves 766 of `asinh`, 737 of
  `acosh` and 754 of `atanh`. Of these, 570, 556 and 653 are outside its range.
- **The speed** before and after is in the docs of `hyper_inverse.rs`.
- **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`. It covers all of the three functions, for each
  argument, with the promise of §4.0. The folder `proofs/fmath_log` has the fast paths, `proofs/fmath_log_rare` the
  double-double phases and `proofs/fmath_log_last` the last phases. A script compares the two texts and the table. This
  holds on wasm32 too (§4.0, tag `slow-2`).
- **How to run it again.** As in §4.0.
- **The source.** The formulas are those of Fushimi (commit `2a14f1be`). Fushimi has more: series near 0 and near
  1, and `ln(2a)` from `2^26`. Here, the rare paths have these arguments, and a square is possible up to `2^400`.
  `atanh` has the steps of Rattle's `ln_of_quotient` (commit `3237c149`) in products without an FMA. Rattle's
  `asinh` and `acosh` correct the root in another way. `docs/06-licence-and-source.md` and `NOTICE` record the
  source.
- **Seen.** The functions before and these agree bit for bit, each on 100 million random inputs on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases.

### 4.2b `erfc`, `ln_gamma` (issue 522)

| path | bound | radius |
|---|---|---|
| `erfc`, `|x| < 1/2`: `1 - erf x` | `2^-72 |x|` absolute for `erf`'s series | `2^-70` |
| `erfc a`, `1/2 <= a <= 27.3`: `e^(-a^2) G(a)` | `2^-70` for `G`, `3 2^-70` for the exponential, `4 2^-70 + 2^-90` together | `2^-66` |
| `erfc(-a)`, `1/2 <= a <= 6`: `2 - erfc a` | the same, of a part below 0.81 in a value above 1.19 | `2^-67` |
| `ln_gamma` next to 2: `z B(z)`, `x = 2 + z` | `2^-70.5` | `2^-69` |
| `ln_gamma`, `-1/2 < x < 16` | `2^-70.5` of the series, the logarithms' own (§4.2, §4.2a) and `2^-97` of the parts, absolute | ball, twice each |
| `ln_gamma` from 16: Stirling | below 14 units of `2^-76`: 5.3 from `ln x`, 1.7 left out, 5.5 at most from the terms in doubles | `2^-72`, 16 units |

- `G(a) = e^(a^2) erfc a` is a Taylor series at the centre of each of 23 quarters of a binade, and
  `e^(-a^2)` is taken at the exact `a^2`. From about `x = 26.543` the result is subnormal: `round_scaled_if`
  rounds it once. The bounds of `erfc` in the table are those of the proof. By hand, the first estimates were
  `2^-68.93` for `G` and `2^-67.39` for the product.
- **12-27: the slow paths.** `erf.rs` has the text that is proved.
  - `erfc_phases` has the special values and the double-double phase. It gives no value where its rounding test
    fails, and then `accurate::erfc` decides. The sums are loops with an index. No table and no radius changed.
  - The last phase has the same precisions as before, 192 and then 512 bits, and the same error constant. The
    proof gives an error of the series below 30000 units, where the first estimate was `2^13`. The constant still
    covers it.
- **What is proved of `erfc`.** For each argument, it ends without a panic and without an overflow. A value of the
  double-double phase is the double nearest to the true value. A value of the last phase is the rounding of a number
  within one part in `2^441` of the true value. So it is the nearest double, but for a value that is so near a
  midpoint. A NaN gives a NaN, `+inf` gives 0 and `-inf` gives 2. All this also holds on wasm32, without an FMA.
- **Why `2^441` and not `2^465`.** Below 6, the last phase takes `1 - erf x` at 512 bits. `erfc 6` is only about
  `2^-55.4`, so near 6 the subtraction takes about 55 bits. The error constant of `erfc` is thus `2^24` times that
  of the other functions.
- **Where the proof is.** <https://github.com/mattiasgronlund/scx-profs>, tag `erfc-1`: `proofs/fmath_erf` and
  `proofs/fmath_erf_last`. It uses the exponential `exp_core` in the text of the change to the slow paths of `exp`.
- **What is not proved.** That no value of `erfc` is within that limit of a midpoint (§5).
- **How to run it again.** In a checkout of that tag, `python3 proofs/compare.py --part erfc --scx SCX` compares the
  two texts. It needs the change to the slow paths of `exp` in SCX. `proofs/check.sh RATTLE` checks the proofs.
- **Time of `erfc`.** MEASURED 2026-12-27 on a Ryzen 9 3900X, one core pinned. An argument from -5 to 10 takes the same
  time as before on x86-64, 115 ns. The slowest call found takes 21 µs on x86-64 and 48 µs on wasm32. Before the new
  last phase (§4.0), these were 22 µs and 58 µs.
- `ln Gamma(x)` has zeros at 1 and 2 and, between the poles, two in each unit interval below -2.
  `z B(z)` and `ln(1 + z)` keep their relative accuracy at the first two. For `x <= -1/2` there is no
  double-double path: the accurate phase takes `ln(pi / (a sin(pi f))) - ln Gamma(a)` with `a = -x` and
  `f` the distance from `a` to an integer, which is a double.
- The accurate phase starts at 192 bits, as `pow`'s. `erfc` there is `1 - erf` below 6 and Laplace's
  continued fraction from 6; `ln_gamma` is the Stirling series after the recurrence has brought `x` to
  where it serves. `ln_gamma`'s error is stated against `1 + |v|`, and the test takes a ball of
  `max(|v|, 1)` (`ziv_abs`), so next to a zero the test fails rather than trusting cancelled digits.
- **12-27: `ln_gamma` has the text that is proved,** in `gamma.rs`, `accurate.rs` and `tables.rs`. The results have
  the same bits as before.
  - `near_2`, `lowered`, `joined`, `stirling_phase` and `stirling_large` are functions with names, so that a promise
    can speak about each. The sums are loops with an index. The coefficients of the Stirling series are constants
    with the same values, and `LN_GAMMA_2_TAIL` holds the bits of the same doubles.
  - In the last phase, `raised`, `stirling_term`, `tangent_numbers` and `tangent_pass` are functions too. The
    precisions (192 and then 512 bits), the number of terms and the error constant did not change.
- **The radius from 16 on.** The comment of `STIRLING_ERR` said that the error is `2^-73.2`, so less than half of the
  radius. That was too small: `ln x` is within `2^-72.76`, not `2^-73.5`, and the terms in doubles have a larger
  bound. The proof gives an error below 7/8 of the radius. The rounding test is safe up to that part, so the
  constant stays.
- **What is proved of `ln_gamma`.** For each argument, it ends without a panic and without an overflow. A value of a
  double-double phase is the double nearest to the true value `y`. In these phases, the error is at most 7/8 of the
  radius. A value of the last phase is the nearest double, or the rounding of a number within the absolute distance
  `2^-467 (1 + |y|)` of `y`. The special values below are proved too, and a NaN gives a NaN. All this also holds on
  wasm32, without an FMA.
- **Next to the zeros of `ln_gamma`.** It is not proved that the result is always the nearest double there. The result
  is the nearest double, or it is the rounding of a number within the absolute distance `2^-467 (1 + |y|)` of `y`. The
  second case occurs only if the tests at 192 and at 512 bits both refuse. A relative limit needs a proved lower bound
  of `|y|`, which is only tested (least size `5.6e-17`).
- **Where the proof of `ln_gamma` is.** <https://github.com/mattiasgronlund/scx-profs>, tag `gamma-1`:
  `proofs/fmath_gamma_near` (all of the function, and the phase below 16), `proofs/fmath_gamma` (the phase from 16 on),
  `proofs/fmath_gamma_last` (the last phase), and `proofs/fmath_gamma_series` and `proofs/fmath_analysis` (the
  mathematics). The definition of `ln_gamma` there is the limit of Gauss.
- **What is not proved of `ln_gamma`.** The lower bound of `|y|` next to the zeros, and that no value is so near a
  midpoint that both tests refuse it (§5).
- **How to compare `ln_gamma` again.** In a checkout of that tag, `python3 proofs/compare.py --part gamma --scx SCX`
  compares the two texts. The part also has the slow paths of `ln`, because `ln_gamma` calls `ln_dd` and `ln_1p_dd`. So
  it needs the change to these slow paths in SCX. `proofs/check.sh RATTLE` checks the proofs.
- **Time of `ln_gamma`.** MEASURED 2026-12-27 on a Ryzen 9 3900X, one core pinned. An argument from 0 to 20 takes the
  same time as before, 196 ns on x86-64. Below -1/2, each argument takes the last phase. The mean from -20 to 0 is
  40 µs on x86-64 (43 µs before the new last phase of §4.0) and 94 µs on wasm32 (111 µs before).

Special values: `erfc` is 1 up to `2^-55` in size, 2 below -6 and 0 above 27.3. `ln_gamma` is `+inf` at
zero, at the negative integers and at both infinities, `+0` at 1 and 2, and `+inf` from `2^1015`.

The tables come from `mpmath` at 160 digits; tests in `erf.rs` and `gamma.rs` compute every entry
again from its definition at 512 bits and compare the bits. CORE-MATH's code was not used; its worst cases are
(`tests/data/core-math/erfc.wc` and `lgamma.wc`).

### 4.3 `sin`, `cos`, `sin_cos`, `tan`

The reduction: the reduced argument is within `2^-102` relative plus `2^-127` absolute. No double lies within
`2^-60.89` of a multiple of `pi/2`. The proof uses only that the reduced argument is at least `2^-63` in size. So its
relative error is at most `2^-63.9` for the fast kernel. The largest seen is `2^-68.2`.

| path | bound | radius / test | seen |
|---|---|---|---|
| fast kernel (doubles) | `2^-61` with the reduction | `e = 1 + 2^-6`, good for `2^-60.02` | `2^-65.4` |
| precise double-double | `2^-82.4` | ball `2^-81.5 |h| + 2^-126` | |

These are the bounds of the proof. By hand, the first estimates were `2^-61.93` and `2^-82.6`. For `tan`, the proof
takes `2^-60.09` for the fast kernel, with the same test.

The old `2^-63` middle kernel was replaced. As a middle stage its `2^-64.5` radius sent 0.2-0.5%
of calls to the fallback. `sin` now takes the fast path, which only `cos` had before. `tan`
divides the fast pair and runs the same test.

**12-27: the slow paths of `sin`, `cos`, `sin_cos`, `tan`, `sind`, `cosd` and `sincosd` have a proof too.** The
code in `trig.rs` and `degrees.rs` now has the text that is proved. The results have the same bits as before.

- **The form.** Each slow path of `trig.rs` is in two parts. `sin_if`, `cos_if`, `sin_cos_if` and `tan_if` have the
  two double-double phases, and give a value or none. Where they give none, `*_rare` calls the last phase.
- **The reduction from `2^20` up** has the same bits of `2/pi`. It cuts the fraction into three parts of 43, 43 and
  42 bits, which are exact doubles. Before, it changed a signed number of 128 bits to a double two times.
- **`sin_cos_rare`** reduces each argument. Before, it did not reduce an argument below `pi/4`.
- **The reduction in degrees from `2^52` up** uses that `2^s` mod 360 repeats with the period 12 from `s = 3`. So one
  shift takes the place of a loop.
- **A tiny rest in degrees.** Below `2^-45`, `sind` takes the angle in radians as its sine. Before, this limit was
  `2^-900`, and the kernels took the arguments between the two.
- **What is proved.** For each argument, each function ends without a panic. A value of a double-double phase is the
  double nearest to the true value. A value of the last phase has the promise of §4.0. A NaN, an infinity and an exact
  zero have their special results.
- **Where the proof is.** <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`: `proofs/fmath_trig_rare`,
  `proofs/fmath_degrees_rare` and `proofs/fmath_trig_last`. `proofs/fmath_trig` has the fast paths. It joins them with
  the slow paths in one promise for each function. This holds on wasm32 too (§4.0, tag `slow-2`).
- **What is not proved.** Of `sin_cos_terms`, the proof covers the three doubles of `accurate::sin_quadrant_terms`,
  whose sum is within `2^-159` of the true value, but not the function itself. Tests cover it.
- **How to run it again.** As in §4.0.

- **Time.** MEASURED 2026-12-27, before and after the changes of 12-27, with the new last phase (§4.0), on a Ryzen 9
  3900X, one core pinned. On the vendored worst cases, `sin`, `cos`, `sin_cos` and `tan` take 21% less time on x86-64
  and 24% less on wasm32. `tan` has the slowest set: 11.9 to 9.4 µs on x86-64, and 39 to 30 µs on wasm32. In the last
  phase, the functions of degrees take 20 to 21% less on x86-64 and 24% less on wasm32. Where the double-double phases
  decide, the times are the same within 4%.

**12-26: `sin`, `cos` and `sin_cos` have a fast path of their own**, in `wave.rs`, for `|x| <= 2048`. The
bounds in the table above are of `sin_rare`, `cos_rare`, `sin_cos_rare` and `tan_rare` in `trig.rs`. These four
take the arguments that the fast paths leave.

- **The reduction** is `x = k pi/128 + y + yl`, with `pi/128` in three parts. The first two products with `k`
  are exact, and so is the first difference. The size of `y + yl` is about `pi/256` at most.
- **The table** has the sine of each multiple of `pi/128` for a full turn. The cosine is 64 entries further.
  So the quadrant needs no branch.
- **The sum** is `s + c y`, exact in two parts, and small terms: `c (sin(y) - y) - s (1 - cos(y))`. Doubles are
  enough for them.
- **The bound** is `80 2^-68` of the result. The rounding test allows `127 2^-68`.
  By hand it is `2^-62.1`, with the largest size of every rounding added up. That is reached beside a
  multiple of `pi`, at an odd multiple of `pi/256`, where the result is half the table's sine: the roundings of
  the products and sums make most of it, the end of the cosine's series 1 part in 8, and the reduction next to
  nothing (`pi/128` is held to `2^-133`). The largest error seen is `2^-63.7`, in 1,700 million inputs. All 256
  entries and the constants were computed again with integers of 400 bits, with the same bits.
- **A tiny argument.** Below `2^-27` in size, also for 0, the sine is the argument and the cosine is 1. The
  functions return them at once, as the functions from before do. The proof covers this.
- **What the fast path leaves.** The rounding test fails for less than 1 in 100 arguments in `[-4, 4]`. A
  result below `2^-27` of another argument also goes to the slow path, and so does an argument above 2048.
- **The last phase.** `accurate::sin_quadrant` takes what the two double-double phases leave: 128 bits, and then
  512.
- **What decides at the limit.** No result is a midpoint of two doubles (§5), so some precision decides each
  argument. It is not proved that 512 bits are sufficient for each double. Of the 1,000 vendored worst
  cases of each function, 128 bits decide 487 (`sin`) and 488 (`cos`), and 512 bits decide all others. If
  512 bits did not decide, `ziv` would return its 512-bit value rounded, as for every function.
- **The time has a limit.** A call of `sin` or `cos` makes at most two evaluations, at 128 and at 512 bits. A
  call of `sin_cos` makes at most two for each of its results. The functions before had the same limit.
  The slowest call seen, MEASURED 2026-12-26 on the vendored worst cases: 13 µs on x86-64 and 42 µs on
  wasm32, for each of the three functions, before and after. This is of the slow paths before 12-27.
- **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `trig-2`. A value that the fast path returns is the
  double nearest to the true value. The proof covers the three functions, all that they call in `wave.rs`,
  and the table. A script compares the two texts. The tag `slow-1` has the proof of the three `*_rare` functions and of
  `accurate::sin_quadrant` (see above), and the tag `slow-2` that for wasm32 (§4.0).
- **How to run it again.** In a checkout of the tag `trig-2`, `python3 proofs/compare.py --part trig --scx SCX`
  compares the texts of the fast paths; it needs only Python. `proofs/check.sh RATTLE` checks the proof; it needs a
  built Rattle, and its `README.md` says how to build it.
- **The source.** The fast path was written for this repository. `docs/06-licence-and-source.md` has an entry.
- **Seen.** The functions before and these agree bit for bit on 100 million inputs for each function on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`. These include the vendored worst cases.
  The `sin`, `cos` and `sin_cos` rows of §6 are of the functions before.

**12-26: `tan` has a fast path of its own**, also in `wave.rs` and for `|x| <= 2048`. It divides the pair of
the sine by the pair of the cosine. `tan_rare` in `trig.rs` takes the arguments that it leaves.

- **The division** (`quotient`) takes `q`, near the quotient of the two high parts. It then adds what `q` times
  the cosine leaves of the sine, divided by the cosine. One reciprocal serves for both divisions.
- **The bound** is `127 2^-68` of the result, which is what the rounding test allows.
- **The bound, by hand,** is `2^-61.7`, and the test allows `2^-61.0`. The largest sizes of the errors of the sine
  and of the cosine are added up for each half step of the table. The worst place is half a step from a multiple of
  `pi/2`: there one of the two has its own worst place, `2^-62.1`, and the other is near 1. The division adds less
  than `2^-100`. It takes only that `two_prod_err` is exact, and for these factors it is, on wasm32 too. The largest
  error seen is `2^-64.6`, in 2,000 million inputs.
- **What the fast path leaves.** The rounding test failed for 5,915 of 750,000 random arguments in `[-4, 4]`, about
  1 in 127. `tan_rare` also takes an argument above 2048, and one whose sine or cosine is below `2^-27`. Of the
  1,000 vendored worst cases, it takes 984.
- **A tiny argument.** Below `2^-27` in size, also for 0, the tangent is the argument, and `tan` returns it at
  once, as the function from before does. The proof covers this.
- **The last phase.** `accurate::tan` takes what the two double-double phases leave: 128 bits, and then 512.
- **What decides at the limit.** No result is a midpoint of two doubles (§5), so some precision decides each
  argument. It is not proved that 512 bits are sufficient for each double. Of the 1,000 vendored worst cases,
  128 bits decide 504, and 512 bits decide the other 496. If 512 bits did not decide, `ziv` would return its
  512-bit value rounded.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits, as before. The slowest
  call seen, MEASURED 2026-12-26 on the vendored worst cases: 27 µs on x86-64 and 88 µs on wasm32 (before:
  27 µs and 87 µs). This is of the slow path before 12-27.
- **What is proved.** The same proof repository, tag `tan-2`. A value that the fast path returns is the double
  nearest to the true value. The tag `slow-1` has the proof of `tan_rare` and of `accurate::tan` (see above), and the
  tag `slow-2` that for wasm32 (§4.0).
- **How to run it again.** As for `sin`, in a checkout of the tag `tan-2`, with `--part tan`. This part also
  covers `sin`, `cos` and `sin_cos`.
- **The source.** The fast path was written for this repository. The division has the form of `dd::div`, which
  was here before. It differs in the reciprocal, and in the order of the sum of the small terms. `fast_div` of
  Fushimi (`src/dyadic/trig.rs`) has the same known form, with two divisions. The `quotient` of Rattle differs
  more: it divides by the sum of the two parts, and its last sum is one `mul_add`.
- **Seen.** `tan_rare` and `tan` agree bit for bit on 100 million inputs on x86-64, 101 million on `x86-64-v3` and
  52 million on `wasm32-wasip1`, with the vendored worst cases. The `tan` row of §6 is of the function before.

**12-26: `sind`, `cosd` and `sincosd` use the same table and the same sum**, in `wave.rs`, for `|x| <= 2^17`
degrees. `sind_rare`, `cosd_rare` and `sincosd_rare` in `degrees.rs` take the arguments that the fast path leaves.
The module docs there give their bounds.

- **The reduction** is `x = k 45/32 + r`, because 45/32 degrees are `pi/128`. The product and the difference
  are exact. So only `r pi/180` has an error, and it is a pair within `2^-103` of its value.
- **The rounding test** is the test of `sin`, and it allows the same error.
- **Exact results.** 0 has its results at once. Any other multiple of 90 degrees takes its result from a table of four entries. These are the only
  arguments with a result of 0. A zero of `sind` has the sign of `x`, and a zero of `cosd` is `+0`. The results
  of one half, such as `sind(30)`, pass the rounding test.
- **The bound, by hand,** is that of `sin`, `2^-62.1`, and the test allows `2^-61.0`: the sum is the same, and here
  the reduction adds nothing, since `r` is exact and its product is held to `2^-105` of itself. It takes only that
  `two_prod_err` is exact, and for these factors it is, on wasm32 too. The largest error seen is `2^-63.7`, in 2,000
  million inputs of each function. The constants and the four entries were computed again with integers of 400 bits,
  with the same bits.
- **What the fast path leaves.** The rounding test of `sind` fails for 7,813 of 1,000,000 random arguments in
  `[-360, 360]`. A result below `2^-27` that is not at a multiple of 90 also goes to the slow path.
  An argument above `2^17` in size, or below `2^-27` and not 0, goes there at once.
- **The last phase.** `accurate::sin_quadrant_deg` takes what the two double-double phases leave: 128 bits, and
  then 512.
- **What decides at the limit.** No result is a midpoint of two doubles: the sine of a rational number of
  degrees is irrational, or 0, `±1/2` or `±1` (Niven). So some precision decides each argument. It is not
  proved that 512 bits are sufficient for each double, and CORE-MATH's vendored files have no cases for these
  functions. A search for this change found 27 arguments for the tests, each so near to a midpoint that 128
  bits do not decide. 512 bits decide all of them. If 512 bits did not decide, `ziv` would return its 512-bit
  value rounded, as for every function.
- **The time has a limit.** A call of `sind` or `cosd` makes at most two evaluations, at 128 and at 512 bits. A
  call of `sincosd` makes at most two for each of its results. The functions before had the same limit.
  The slowest call seen, MEASURED 2026-12-26 on 514 arguments that reach the last phase or come near it:
  13 µs on x86-64 and 42 µs on wasm32 (before: 14 µs and 46 µs). This is of the slow paths before 12-27.
- **What is proved.** The proof of `sin` covers these fast paths too: a value that the fast path returns is
  the double nearest to the true value, and a zero has the correct sign. It is at the tag `degrees-3` of the
  same repository. The tag `slow-1` has the proof of `sind_rare`, `cosd_rare`, `sincosd_rare` and
  `accurate::sin_quadrant_deg` (see above), and the tag `slow-2` that for wasm32 (§4.0).
- **How to run it again.** As for `sin`, in a checkout of the tag `degrees-3`, with `--part degrees`. That part
  also covers `sin`, `cos` and `sin_cos`.
- **The source.** The fast path was written for this repository. No code, constant or table of it is from
  Fushimi, Rattle or CORE-MATH. Fushimi and Rattle have no function of an angle in degrees.
- **Seen.** The functions before and these agree bit for bit on 100 million inputs for each function on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`.

### 4.4 `asin`, `acos`, `atan`, `atan2`

| path | bound | radius | seen |
|---|---|---|---|
| fast (`atan_dd` etc.) | `2^-65.3` | `2^-64.3` | `2^-67.28`, `2^-66.98`, `2^-67.24` (`atan`, `asin`, `atan2`) |
| precise (`finish_precise`) | `2^-79` | `2^-78` | `2^-81.62` to `2^-81.99` |

The fast bound covers four terms: the series with its truncation (`d^11/11`, under `2^-73.5 |d|`), the
ratio `d` (one corrected division of double-double sums, within `2^-91`), the table, and the
`pi/2 -` and `pi -` steps. The series makes almost all of it. The proof has these two bounds: `2^-65.3` and
`2^-79.2`.

`atan2`'s branch for a tiny ratio returned `y/x`, and that misrounds when the quotient is
subnormal: a midpoint is possible there, and a quotient just below `2^-1022` can round up to it.
Now only a quotient strictly above `2^-1022` is returned directly, and the rest go to the
fallback. On that branch `t^2/3 < 2^-121`. A normal `y/x` is not a midpoint, and it lies no
closer to one than `2^-108` of itself: a midpoint has 54 significant bits, so `y - m x` is a
nonzero multiple of a fixed unit. So `atan(y/x)` rounds as `y/x` does. The comment at the
branch in `inverse.rs` gives the proof. The worst-case counter-example was `y =
5.13067100162297e-290`, `x = 2.305843009213694e18`.

**12-26: the fallback had an error for the same quotients.** `accurate::atan2` rounded
`t (1 - 2^-100)` for a tiny ratio `t`. A subnormal quotient can be above a midpoint by only a part in
`2^105` of itself, and then the result was one unit too low: `y = 0x0353a0aae43eab44`,
`x = 0x4333c5fd414c343d` (as bits) is an example. The factor is now `1 - 2^-115`. It is between the
least distance from a midpoint (`2^-107`) and `t^2/3` (`2^-123`). A test in `accurate.rs` has 12
such ratios.

**12-27: the slow paths of `atan`, `atan2`, `asin` and `acos` have a proof too.** The code in `inverse.rs` now has the
text that is proved. The results have the same bits as before.

- **The form.** Each slow path is in two parts. `atan_phases`, `atan2_phases`, `asin_phases` and `acos_phases` have
  the special values and the double-double phases, and give a value or none. Where they give none, `*_rare` calls the
  last phase.
- **`atan2` far from the diagonal.** Where the size of `x/y` is below `2^-60`, the result is `pi/2` at once. Where the
  size of `y/x` is below `2^-60` and `x` is negative, it is `pi` at once. The sign is that of `y`. Before, the
  double-double phases decided these. So a change of scale is now exact, because the shorter side is at least `2^-62`
  of the longer one.
- **`acos` near 0.** Below `2^-60` in size, `acos_rare` gives `pi/2` at once.
- **What is proved.** For each argument, each function ends without a panic. A value of a double-double phase is the
  double nearest to the true value. A value of the last phase has the promise of §4.0. A NaN, an infinity and a zero
  have their special results. The proof also covers the quotient `y/x` that `atan2` returns for a tiny ratio, and that no
  midpoint is just below such a quotient in the last phase.
- **Where the proof is.** <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`: `proofs/fmath_angle_rare` and
  `proofs/fmath_angle_last`. `proofs/fmath_angle` has the fast paths. It joins them with the slow paths in one promise
  for each function. This holds on wasm32 too (§4.0, tag `slow-2`).
- **How to run it again.** As in §4.0.

- **Time.** MEASURED 2026-12-27, before and after the changes of 12-27, with the new last phase (§4.0), on a Ryzen 9
  3900X, one core pinned. On the vendored worst cases, a call takes 19 to 23% less time on x86-64 and 18 to 22% less
  on wasm32. `acos` has the slowest set: 12.5 to 9.7 µs on x86-64, and 46 to 36 µs on wasm32. Where the double-double
  phases decide, the times are the same within 1% on x86-64 and 4% on wasm32.

**12-26: `atan` and `atan2` have a fast path of their own**, in `angle.rs`, within `127 2^-68` relative.
The bounds in the table above are of the functions in `inverse.rs`. `atan_rare` and `atan2_rare` there take over
where the rounding test fails, which is about 1 call in 130 for random arguments.

- **One division.** With `t = n/d` and `c` the nearest multiple of 1/64, `u = (t - c)/(1 + t c)` needs a
  second division. The code takes `y = (t - c)/(1 + c^2)`, with `1/(1 + c^2)` from the table. For
  `s = c y`, `(1 - s)(1 + s^2)(1 + s^4)` is `(1 - s^8)/(1 + s)`, and `u = y - y s/(1 + s)`.
- **The bound, by hand.** The pair is within `2^-61.2` of the angle, relative, and the test allows `2^-61.0`: it
  passes only where `l` is more than 127 parts in 16384 short of half a gap, and half a gap is at least `2^-54` of `h`.
  The bound adds the largest size of every rounding, so it is far above what happens. It is reached for a
  ratio next to `1/128`, on the side of the entry `1/64`, where `1 - s` and the divisions of `y` count for
  about 1 part in 3 each, and the series for as much. The series itself is cut below `2^-73`. The largest error
  seen is `2^-64.4`, in 1,800 million inputs. All 65 rows and the constants were computed again with
  integers of 400 bits, with the same bits.
- **The limits.** `atan` takes the fast path for `2^-27 <= |x| <= 2^60`. In `atan2` the shorter side is at
  least `2^-500`, the longer side is at most `2^500`, and their ratio is at least `2^-60`. All other
  arguments go to the slow paths.
- **The last phase.** `accurate::atan` and `accurate::atan2` evaluate at 128 bits, and then at 512.
- **The end of the ladder.** No result of the fast path's domain is a midpoint (§5). How near one can be
  is not proved, and no complete search is known to us. Of the vendored worst cases, the nearest for
  `atan` is at `2^-106.4` of the value (`0x1.cfcfec31de1f1p-10`). The nearest for `atan2`, without the tiny
  ratios, is at `2^-150.3` (`y = 0x1.2d3d9a4b9aefap+70`, `x = 0x1.4534432011dc4p+51`). The 512-bit phase
  resolves `2^-464`. If it did not decide, `ziv` would return its 512-bit value rounded, as for every
  function.
- **The time has a limit.** After the fast path, a call makes at most two evaluations in double-double and
  two in `Big`, at 128 and at 512 bits. The function before had the same four. The slowest call
  seen, MEASURED 2026-12-26 on the vendored worst cases: 31 µs on x86-64 and 116 µs on wasm32 (before:
  32 µs and 118 µs). This is of the slow paths before 12-27.
- **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `atan-1`. It covers `turned` to `atan2` in `angle.rs` and
  the table. A value that the fast path returns is the double nearest to the angle. A script compares the two texts.
  The tag `slow-1` has the proof of `atan_rare`, `atan2_rare` and their last phases (see above), and the tag `slow-2`
  that for wasm32 (§4.0).
- **How to run it again.** In a checkout of the tag `atan-1`, `python3 proofs/compare.py --part atan --scx SCX`
  compares the texts of the fast paths; it needs only Python. `proofs/check.sh RATTLE` checks the proof; it needs a built
  Rattle, and its `README.md` says how to build it.
- **The source.** The code and the table were written for SCX. The points `i/64` and the values
  `atan(i/64)` are those of `ATAN_TAB`; a test compares the two tables and computes `1/(1 + c^2)` again.
- **Seen.** The functions before and these agree bit for bit on 100 million random inputs each on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. The
  fast path leaves 486 of the worst cases of `atan` and 387 of `atan2`. All of these are within `2^-80`
  of a midpoint, so they need the 512 bits. The docs of `angle.rs` give the time
  of a call. The `atan` and `atan2` rows of §6 are of the functions before.

**12-26: `asin` and `acos` have a fast path in the same way**, also in `angle.rs` and within `127 2^-68`
relative. It uses the arctangent, the table and the rounding test of `atan`. Where the test fails, about 1
call in 130 for random arguments in `[-1, 1]`, `asin_rare` and `acos_rare` in `inverse.rs` take over.
The older fast path of `acos`, `fast_acos`, is not in `acos_rare`. That path had the same limit for its error
(`2^-61.01`), so it would seldom decide what the new one leaves.

- **The ratio.** For `a = |x|` and `c = sqrt(1 - a^2)`, both functions use the arctangent of `a/c` for `a` below
  `sqrt(1/2)`, and of `c/a` above it. The code takes the root as `s (1 + m)`, with `s` a double and `m`
  below `2^-51`. It divides with `s`, and `m` then corrects the low part of the ratio.
- **Near 1.** `1 - a^2` loses digits there. For `v = 1 - a`, which is exact from 1/2, it is `2 v - v^2`.
- **`acos` near 0.** Below `2^-27` the fast path takes `pi/2 - x`, within `2^-82` of the result.
- **The bound, by hand,** is `2^-61.12`, and the test allows `2^-61.00`. This is the smallest margin of all fast
  paths here, a twelfth, and it is on paper only. The arctangent is that of `atan`, whose bound is `2^-61.29`. But
  the low part of the ratio is larger: up to 3.6 units of `2^-53` of the ratio, with two roundings of the division
  and `m`, where `atan` has 2.5. A part of it that the series leaves out grows with it. The worst place is a ratio
  `c/a` just above `1/128`; for `a/c` it is `2^-61.24`. The bound adds the largest size of every rounding. It takes
  only that `two_prod_err` is exact, and for these factors it is, on wasm32 too. The largest error seen is
  `2^-64.4`, in 2,000 million inputs of each function.
- **The limits.** `asin` takes the fast path for `2^-27 <= |x| < 1`, and `acos` for `|x| < 1`.
- **The last phase.** `accurate::asin` and `accurate::acos` evaluate at 128 bits, and then at 512.
- **The end of the ladder.** Only `acos(1) = 0` and `asin(0) = 0` are rational (§5), and the fast path takes
  neither. So no result there is a midpoint. How near one can be is not proved, and this text relies on no
  complete search. Of the vendored worst cases, the nearest for `asin` is at `2^-105.1` of the value
  (`0x1.71b8724f3322ap-9`), and the nearest for `acos` is at `2^-107.2` (`0x1.4182199998587p-1`). The
  512-bit phase resolves `2^-464`. If it did not decide, `ziv` would return its 512-bit value rounded.
- **The time has a limit.** After the fast path, a call makes at most two evaluations in double-double for
  `asin` and one for `acos`, and then two in `Big`, at 128 and at 512 bits. These are the evaluations of the
  functions before. The slowest call seen, MEASURED 2026-12-26 on the vendored worst cases: 34 µs
  on x86-64 and 127 µs on wasm32, before and after. This is of the slow paths before 12-27.
- **What is proved.** Tag `asin-1` of the same repository covers all functions of `angle.rs` and the table. A value
  that the fast path returns is the double nearest to the true value. The tag `slow-1` has the proof of `asin_rare`,
  `acos_rare` and their last phases (see above), and the tag `slow-2` that for wasm32 (§4.0).
- **How to run it again.** As for `atan`, in a checkout of the tag `asin-1`, with `--part asin`.
- **The source.** The code was written for SCX. The two ratios are those of `asin_rare` and `acos_rare`.
- **Seen.** The functions before and these agree bit for bit on 100 million random inputs each on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. The fast
  path leaves 83 of the 999 worst cases of `asin` that it takes, and 357 of 999 of `acos`. All of these but
  two of `acos` are within `2^-80` of a midpoint, so they need the 512 bits. The docs of `angle.rs` give the
  time of a call. The `asin` and `acos` rows of §6 are of the functions before.

### 4.5 `hypot`, `cbrt`

| path | bound | rounding test |
|---|---|---|
| `hypot`, `diagonal` | `2^-65` | `h + l (1 + 129 2^-18) == h`, then the exact search |
| `cbrt`, `cube_root` | `2^-65` | the same, then the exact search |

**12-27: the slow paths have a proof, and the double-double roots are gone.** `hypot_rare` and `cbrt_rare`
take what the fast paths leave. Before, they had one more root in double-double, and then a search with exact
numbers of `Big` (`accurate::hypot_exact` and `accurate::cbrt_exact`, which are now the references of the tests).
Now they do this:

- **At once.** An infinity, a NaN or a zero gives its result. In `hypot`, a shorter side of at most `2^-60` of
  the longer one gives the longer one.
- **Scale.** A size outside the range of the fast path is multiplied by a power of two, exactly. The root of the
  fast path and its test follow. When the test passes, the result is that root, scaled back exactly.
- **Search.** For the rest, `exact_root` decides in integers of 128 bits. It starts at the root of the fast path
  and compares the exact argument with the midpoints beside the candidate. It always decides, and a tie of
  `hypot` goes to the even double. It comes from Rattle (`docs/06-licence-and-source.md`).

**What is proved.** For each argument, `hypot(x, y)` and `cbrt(x)` are the double nearest to the root, ties to
even. The proof is in Rattle (<https://github.com/anthropics/rattle>), about the text here:
<https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`, folder `proofs/fmath_root`. It covers all of `cbrt`,
`hypot` and `exact_root`, and it holds on wasm32 too (§4.0, tag `slow-2`). In a checkout of one of these tags,
`python3 proofs/compare.py --part slow-roots --scx SCX` compares the two texts.

**The search, by hand.** The text above is a claim of the author's proof, which we did not run. This is our own check.

- **The numbers.** A size is `digits 2^twos` in units of `2^-1075`, with `digits` below `2^54`; a subnormal number has
  `twos = 0`. The tie after a float has an odd last digit in the same form.
- **`hypot`.** Where the tie's `twos` is below that of the longer side, the tie is below that side. Where it is two
  or more above, the tie is at least twice the longer side, and so above the root. Else both sides of the comparison
  are counted in the unit of the longer side: the squares are below `2^110` and `2^108`, so 128 bits hold them. The
  square of the shorter side is divided by `2^(2 gap)` and rounded up. An integer is below a number exactly if it is
  below that number rounded up, so this loses nothing at any gap, and the gap here is at most 62 (a subnormal side
  included). The slack of 1 makes "above" into "above or equal", for a tie whose lower float is odd.
- **`cbrt`.** The cube is below `2^162`. `high_cube` takes it in two parts, each below `2^118`, and gives its floor
  over `2^104`, below `2^58`. An integer is above a number exactly if it is above its floor, so this loses nothing.
  Where the shift would be negative, the cube is above `2^159` and the size below `2^54`.
- **The end.** The ties grow with the float, so one of the two loops moves and stops at the first float that is
  right. At the top it stops at infinity, at the bottom at 0. The guess is a root of the fast path and is within two
  doubles, also for a subnormal result.
- **At once.** `2^-60` of the longer side adds less than `2^-121` of it to the root, and half a gap is at least
  `2^-54`. The product may round for a longer side below `2^-962`; the ratio is then still below `2^-59`.
- **Checked** with exact integers of our own on 7 million pairs of `hypot`, about 1,000 of them exact ties, and 6 million arguments of `cbrt`: all are the nearest double. Compared with the functions
  before, bit for bit: 1,000 million inputs of each function and 7 million of each slow path alone, no difference.

**Time.** MEASURED 2026-12-27 on a Ryzen 9 3900X, one core pinned, in ns for a call, before and after. The time
before is of `hypot` with its fast path and of `cbrt` without one:

| arguments | x86-64 | wasm32 |
|---|---|---|
| `hypot`, random bits | 10.9 to 9.3 | 21.6 to 20.2 |
| `hypot`, very small sides | 24.8 to 19.6 | 36.7 to 28.8 |
| `hypot`, very large sides | 19.5 to 13.0 | 32.9 to 22.9 |
| `hypot`, the test fails (1 pair in 2,000) | 29.4 to 37.3 | 36.7 to 82.9 |
| `hypot`, the vendored worst cases | 148 to 35 | 417 to 62 |
| `cbrt`, random bits | 17.1 to 20.0 | 26.1 to 23.8 |
| `cbrt`, subnormal numbers | 33.9 to 43.3 | 41.1 to 48.5 |
| `cbrt`, the test fails (1 argument in 2,000) | 37.9 to 43.6 | 57.2 to 81.4 |
| `cbrt`, the vendored worst cases | 23.0 to 14.6 | 46.3 to 19.8 |

**12-26: `hypot` has a fast path of its own.** The fast path is `hypot_dd` of
Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`) without its scaling: the two
squares with their errors, the square root of their sum, and one step of Newton's method on the exact
remainder. A longer side in `[2^-90, 2^300]` needs no scaling, because its square and the error of the
square are normal numbers. A shorter side whose square underflows loses less than the bound.
`docs/06-licence-and-source.md` records the source.

- **The bound and the test.** The root `h + l` is within `2^-65`. The test is `h + l (1 + 129 2^-18) == h`.
  It fails for about 1 pair in 2,000. A root that is a double passes it.
- **The bound, by hand.** The step's own error is far smaller, `2^-101.8`: the rest of the root and of the squares is at
  most `2^-50.6` of the sum, its square over 8 is `2^-104.3`, and five roundings of the step make the remainder. So an
  exact midpoint always fails the test. The largest error seen is `2^-104.8`.
- **A side of 0.** The other side is the result at once, when it is in the range. The proof covers this.
- **The time has a limit.** A call makes at most two roots and one exact search. The search starts within one or
  two units in the last place, and each step of it is a few products of 128 bits.
- **What differs from Fushimi.** `hypot_dd` scales each pair, and it adds the errors to the sum before it takes
  the root. Its step of Newton's method is `rest / (2 root)`. Here the step is `rest (0.5 / root)`, as in
  Rattle and CORE-MATH, so that the division does not wait for the rest.
- **Seen.** The function before and this one agree bit for bit on 100 million random pairs on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. Of these
  1,000 worst cases, 573 leave the fast path.
- **Time.** Sides from -10 to 10 take 11 ns (before: 19 ns), and a side of 0 takes 2 ns (before: 3 ns). The
  `hypot` row of §6 is of the function before.

**12-26: `cbrt` has a fast path of its own also.** The new path takes a start `y` for the root
of `a = |x|` from the bits of `a`: a fit to the significand, times `2^(i/3)`. With `y^3 = a (1 + g)`, the root is
`y (1 + g)^(-1/3)`, and four terms of the series give it. The function before rounds its start to 17 bits, so
that the cube is exact. Here the start keeps all its bits, and the cube comes with its rounding error. Sizes in
`[2^-290, 2^800]` need no scaling. The parts come from the function before, from Fushimi (commit `2a14f1be`)
and through it from CORE-MATH; `docs/06-licence-and-source.md` records the source.

- **The bound and the tests.** The start is within `2^-16.2`. The code measures it: a start with
  `|y^3 - a| > 3 2^-16 a` is not used, and the proof needs nothing else about the start. Then `h + l` is within
  `2^-65`. The rounding test is that of `hypot`, `h + l (1 + 129 2^-18) == h`. It fails for about 1 argument in
  2,000. A root that is a double passes it. No argument was seen where the start is not good.
- **The bound, by hand,** is `2^-66.3`, and the test allows `2^-64.99`. The code compares `fl(fl(y y) y) - a`,
  without the errors of the two products, with `fl(a 3 2^-16)`; the difference itself is exact, as the two are
  close. The corrected `g` is made after that. So a start that the code takes has a true `|g|` below
  `3 2^-16 + 4 2^-53`, a hair over the limit in the code. The correction is then at most `1.001 2^-16` of the root
  and has fewer than 7 roundings, `2^-66.3`. The end of
  the series is `2^-75`. It takes only that `two_prod_err` is exact, and for these factors it is, on wasm32 too. The
  largest error seen is `2^-67.7`, in 2,000 million inputs. The four constants of the series were computed again,
  with the same bits.
- **The time has a limit.** A call makes at most two roots and one exact search, as `hypot`. The search compares
  `x` with the cube of a midpoint. The two are never equal (§5), so no argument is left and no published search is
  necessary.
- **What is not proved.** That the start is within `2^-16.2` is a measured value of the function before. A start
  that is not good only costs time.
- **What differs from Fushimi.** `fast_cbrt` scales `a` to `[1, 8)`. It improves its start with one more step, and
  then it takes two terms of the series, where the cube is within `2^-32`. Here there is no scaling and no
  second step, and four terms are necessary.
- **Seen.** The function before and this one agree bit for bit on 100 million random arguments on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. Of these
  1,000 worst cases, 954 are exact cubes and 26 have a root beside a midpoint. 29 leave the fast path.
- **Time.** Arguments from -10 to 10 take 13 ns (before: 15 ns). The `cbrt` row of §6 is of the function before.

### 4.6 `powi`, `powf`

- **`powi`.** The radius is `(|n| + 1) 2^-102`. Each `dd::mul` of normalised pairs is within one unit
  of `2^-103 + 2^-143`. Squaring doubles a relative error, so the `j`-th square is within `2^j - 1`
  units. The products for the set bits of `|n|` sum to at most `|n|` units, and the reciprocal adds
  one more. The proof has the bound `(|n| + 1) (2^-103 + 2^-142)`.
- **`powf`.** The radius is `2^-66.9 + 2^-72.5 |y|`. The first term is for `exp_core`, which is
  within `3 2^-70` (`2^-68.4`), and for the roundings of `z`. The second is for `ln_dd`, whose
  absolute bound is `9.4 2^-76` (`2^-72.76`), times `|y|`: an absolute error in `z` is a relative
  error in `e^z`. When this radius would pass `2^-57` (`|y|` above about `2^15.5`), a cold function,
  `pow_wide`, has two other tests:
  - Near 1, for `|ln x| < 2^-9`, the error of `ln_dd` is below `2^-69.69 |ln x|`. The radius is
    `2^-66.9 + 2^-69.4 |z|`.
  - Elsewhere, the error is `d = 3.25 2^-70 + 9.5 2^-76 |y|`, and the radius is `d (1 + 4/3 2^54 d)`.
    That radius can reach `(4/3) 2^-56`: the cutoff at `2^-56` is on `d`, not on the radius. So the text in `dd.rs` for
    a radius of at most `2^-56` does not cover this use; the check of `d` in section 4.0 does.
    For `d` above `2^-56` (`|y|` above about `2^16.7`), it goes straight to `accurate::pow`.

  The test of `powf` before 12-27 was checked against `mp::pow` on 4,000 inputs with `x` within
  `2^-20` of 1 and `|y|` up to `2^56`: 0 mismatches (a scratch test, not committed).
- **12-27: the slow paths.** `pow.rs` has the text that is proved. The results have the same bits as before.
  - `powi_rare` and `powf_rare` have the special values and the sign. `powi_phase` and `powf_phase` have the
    double-double phase. They give no value where their rounding test fails, and then `accurate` decides.
  - **One test of `powf` changed**, for `|y|` from about `2^15.5` to `2^16.7`. The bound of `ln_dd` before was
    `2^-73.5`, and the proof has `2^-72.76`. With that, the test before had no proof for a radius from about
    `2^-56.3` to `2^-56`. The second test of `pow_wide` is in its place. No wrong result of the test before is known.
  - `is_whole` and `is_odd` find the parity of `y` with doubles, without an integer.
- **12-26: `powf` has a fast path of its own**, `fast_power` in `pow.rs`. The slow path is `powf_rare`, and the text
  above on `powf` is about that.
  - **The method** is `e^(y ln x)` from the fast paths of `ln` and `exp`. `fast_ln` gives `ln x` as `h + l`,
    within `2^-66` relative. The exponent is the double `z = y h`, with a low part from the error of that
    product and `y l`. So its error is at most `|z| (2^-66 + 2^-90)`. `fast_exp` takes both parts.
  - **The test grows with `|z|`.** The error of the result is below `3 2^-69 + 129 2^-73 |z|` relative. So the
    factor of the low part in the test is `1 + 2^-12 + 1.25 2^-12 |z|`, and not a constant as for `ln`.
  - **The bound, by hand,** is `|z| 2^-67.5 + 2^-70.2`. It is below 35 % of what the test allows, for every
    `|z|`: at 700 it is `2^-58.1`, and the test allows `2^-56.5`. It takes only that `two_prod_err` is exact, and
    for these factors it is, on wasm32 too. The largest error seen is `2^-60.8`, in 2,000 million inputs, near the
    largest `|z|`. An exact midpoint always fails the test.
  - **The limits.** `x` is a normal number above 0, and `|z|` is from `2^-60` to 700. There the result is a
    normal number, so the product with `2^e` is exact. The fast path reads no sign: each negative `x` goes to
    `powf_rare`.
  - **1 at once.** For `y = 0` and for `x = 1`, `powf` returns 1 before the fast path. The proof covers this.
  - **The test leaves** about `2^-12 + 1.25 2^-12 |z|` of the calls. For `x` in `[0, 10]` and `y` in `[-10, 10]`
    that is 1 call in 390 (seen: 10,287 of 4 million). By the formula, it is 1 in 6 for `|z|` near 700.
  - **The slow path.** `powf_rare` has the special values, the double-double phase with its tests, and then
    `accurate::pow`: the check for exact powers, 192 bits, and then 512.
  - **What decides at the limit of the ladder.** The check of §5 finds each power that is a double or a
    midpoint before the ladder starts, and rounds it exactly. Any other power is not a midpoint, so a
    sufficient precision decides it. But no published search that we know covers all pairs of doubles, so we
    have no proof that 512 bits are always sufficient. The 512-bit phase resolves `2^-453`. If it did not
    decide, `ziv_on` would return its 512-bit value rounded. That is one of the two doubles beside the true
    value, the same on every platform. No input known ends there. The function before had the same limit.
  - **The time has a limit.** A call makes at most the fast path, the double-double of `powf_rare`, the check
    for exact powers, and two evaluations, at 192 and at 512 bits. The function before had the same limit,
    without the fast path. The slowest call seen on the vendored worst cases, MEASURED
    2026-12-26: 32 µs on x86-64 and 107 µs on wasm32, with the slow path of that day. §4.2 has the times of 12-27.
  - **The vendored worst cases.** Of the 1,000 cases, 370 are in the range of the fast path, and its test leaves
    157 of those. 570 others have `|y ln x|` above 746, so the result is infinite or 0. With the `powf_rare` of
    12-26, 175 cases go to `accurate::pow`. The exact check decides 10 of them, all midpoints. 192 bits decide 153,
    and 512 bits decide 12.
  - **Cost.** The docs of `pow.rs` give the time of a call before and after the fast path. Where the fast path gives
    nothing, a call takes both paths. MEASURED 2026-12-26 with the slow path of that day, with the fast path and
    without: 64 ns and 61 ns for a negative `x` with a whole `y`, 35 ns and 24 ns for an overflow or an underflow.
    The `powf` row of §6 is of the function without the fast path.
  - **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
    <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`. It covers all of `powf`, for each pair of
    arguments, with the promise of §4.0. The folder `proofs/fmath_power` has the fast path,
    `proofs/fmath_power_rare` the special values and the double-double phase, and `proofs/fmath_power_last` the
    last phase. The last one also proves that the check for exact powers finds each double and each midpoint.
    A script compares the two texts. This holds on wasm32 too (§4.0, tag `slow-2`).
  - **How to run it again.** As in §4.0. `proofs/check.sh RATTLE` needs a built Rattle, and `proofs/README.md`
    says how to build it.
  - **The source.** The estimate has the form of `pow_t` and `fast_pow_near` in Fushimi
    (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`, `src/dyadic/pow.rs`). Fushimi has another
    logarithm there, `ln_acc`, a test with a constant bound of `2^-67`, and a path for results near the ends
    of the exponent range, where we use `powf_rare`. `docs/06-licence-and-source.md` records the source.
  - **Seen.** The function before and this one agree bit for bit on 100 million random inputs on x86-64, 101 million
    on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. The tests also compare
    them, and `accurate::pow`, at the limits and for exact powers and midpoints.
- **The accurate ladder for `pow`.** It starts at 192 bits (`big::ziv_on(&[3, 8], C + 12, ...)`).
  At 128 bits the ball of `C + 12` is `2^-69`, wider than the fast radius, so it could never
  decide a case the fast test had failed, and every fallback paid for both levels. Starting at
  192 bits cut the fallback from 172k to 62.6k instructions.

**12-26: `powi` has a fast path of its own**, in `whole_power.rs`. The slow path is `powi_rare` in `pow.rs`, and
the bullet on `powi` above is about that.

- **The method** is repeated squaring from the top bit of `|n|`, on a pair `(h, l)`. A negative `n` ends
  with a reciprocal that has one correction. The loop is that of `pown_small` in Fushimi
  (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`), and the reciprocal is its `dd_div`.
  `docs/06-licence-and-source.md` records the source.
- **The bound.** After the power `k`, `|l|` is at most `(k 2^-51 - 2^-52) |h|`. The error of the pair is
  within the square of that factor, times `|h|`: below `2^-78` for `k` up to 4,096.
- **The test** is that of §2, `h + l e == h`, with `e = 1 + 129 2^-18`. It leaves about 1 power in 2,000
  (seen: 1,490 of 3 million).
- **The bound, by hand.** The pair is not made tidy between the steps, so its low part grows with `|n|`, to `2^-41` of the
  high part, and its square is left out at each squaring: `2^-82.9` for the largest `|n|`, and `2^-81.4` with the
  reciprocal. The test allows `2^-64.99`, so an exact midpoint always fails it. The largest error seen is
  `2^-85.0`.
- **The limits.** `|n|` is at most 4,096, and `|h|`, the rounded high part of `x^|n|`, is from `2^-900` to
  `2^900`. The exact power can be just outside: for `x = 0x1.428a2f98d728bp+33` and `n = 27`, `h` is `2^900` and
  the power is larger by `5.6e-16` of it. This costs no accuracy. Every step moves `|h|` away from 1 or leaves it. So
  a last `|h|` in this range shows that no step before it lost bits or overflowed. An `x` outside the range,
  also 0 and the infinities, goes to the slow path at once.
- **The slow path.** `powi_rare` takes the arguments that the limits or the test leave. It has the
  double-double phase, its test, and then `accurate::powi`: the check for exact powers, 128 bits, and then
  512.
- **What decides at the limit of the ladder.** The check of §5 finds each power that is a double or a
  midpoint before the ladder starts, and rounds it exactly. Any other power is not a midpoint (§5), so a
  sufficient precision decides it. But this note has no proof or search that 512 bits are always
  sufficient. The 512-bit phase resolves `2^-464`. If it did not decide, `ziv` would return its 512-bit
  value rounded, which is one of the two doubles beside the true value, the same on every platform. No
  input known ends there. The function before had the same limit.
- **The time has a limit.** A call makes at most the fast path, the double-double of `powi_rare`, the check
  for exact powers, and two evaluations, at 128 and at 512 bits. An evaluation has at most 62 products and
  a reciprocal. The slowest call seen, MEASURED 2026-12-26 on the vendored worst cases of
  `pow` that have a whole `y`: 3 µs on x86-64 and 13 µs on wasm32, with the slow path of that day. The function
  before had the same limit, without the fast path.
- **Cost.** The docs of `whole_power.rs` give the time of a call before and after the fast path. Where only the
  power is outside `2^-900` to `2^900`, a call takes both paths. MEASURED 2026-12-26 with the slow path of that
  day, with the fast path and without: 6 ns and 4 ns for an `x` of 0, 178 ns and 160 ns for `x` and `n` of random
  bits. The `powi` row of §6 is of the function without the fast path.
- **What is proved.** A proof in Rattle (<https://github.com/anthropics/rattle>) is about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `slow-1`. It covers all of `powi`, for each `x` and `n`, with
  the promise of §4.0. The folder `proofs/fmath_powi` has the fast path, `proofs/fmath_power_rare` the special
  values and the double-double phase, and `proofs/fmath_power_last` the last phase. A script compares the two
  texts. This holds on wasm32 too (§4.0, tag `slow-2`).
- **How to run it again.** As for `powf`.
- **What differs from Fushimi.** `pown_small` takes `|n|` up to 8 and scales `x` to `[1/2, 1)` first. Here
  `|n|` is up to 4,096 and nothing is scaled, so the size of the last power is tested. The reciprocal
  multiplies its correction by `q` in place of a division by `h`. The rounding test is another one.
- **Seen.** The function before and this one agree bit for bit on 100 million inputs on x86-64, 101 million
  on `x86-64-v3` and 52 million on `wasm32-wasip1`. The tests also compare them, and `accurate::powi`, on
  the vendored worst cases of `pow` that have a whole `y`.

## 5. Exact results and halfway points

A Ziv loop never ends on an input whose true result is a midpoint between two doubles, because no
precision separates it from the midpoint. A result that is itself a double is no problem: the
test passes once the ball is under half an ulp. So each function needs one of two things: an
argument that midpoints cannot occur, or an exact decision.

- **`exp`, `exp2`, `sinh`, `cosh`, `tanh`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, and
  `atan2` off its tiny branch.** By Lindemann's theorem, `e^x` is transcendental for algebraic
  `x != 0`, and so are the trigonometric and inverse trigonometric values at nonzero algebraic
  arguments. A double is rational, so none of these results is a midpoint (a dyadic rational).
  The exceptions are the arguments with rational results (`0` for all of them, and `acos(1) =
  0`), which come out exact. `exp2(x)` is rational only for integer `x`, where it is an exact power
  of two. `atan2(y, x)` with `y/x` rational is `atan` of a rational, which is transcendental
  unless the rational is 0.
- **`ln`, `log2`, `log10`.** `ln x` for a rational `x != 1` is transcendental. `log2 x` is
  rational only for a power of two, and is then an integer. `log10 x` is rational only for an
  integer power of 10, and is then an integer. Integers are doubles, never midpoints.
- **`hypot`.** `sqrt(a^2 + b^2)` can be a midpoint: `(3k, 4k)` with `5k` needing 54 bits. When
  the rounding test fails, `exact_root::diagonal` compares the sum of the squares with the squares of the
  midpoints next to the candidate, in 128 bits. The shorter square is rounded up to a whole number of the
  longer one's units, which changes no comparison. An equal case is a tie to even.
- **`cbrt`.** A midpoint is `m 2^k` with `m` odd and 54 bits wide. Its cube is `m^3 2^(3k)`,
  where `m^3` is odd and over 159 bits wide, so it is never a double. No tie arises. When the
  rounding test fails, `exact_root::cube` compares the cube of the midpoint with `x` in integers.
- **`powf`, `powi`.** `accurate::exact_pow` first checks whether `|x|^y` is a dyadic rational.
  Write `|x| = M 2^E` with `M` odd.
  - For `M = 1`, the result is `2^(Ey)`, dyadic only for an integer `Ey`.
  - Otherwise `y` must be `N/2^K` (`N` odd, `K <= 5`), `M` must be a perfect `2^K`-th power
    `R^(2^K)`, and `2^K` must divide `E`. The result is `R^N 2^(EN/2^K)`, computed exactly in
    `Big` and rounded once. Ties come out to even: `powf(1781, 5)` and `powf(194701.5625, 2.5)`
    are now right and are asserted in `tests/fmath.rs`.

  Any other `x^y` is irrational (Gelfond-Schneider for irrational algebraic `y`; a rational
  `y = N/D` in lowest terms with `D` not a power of two would need `x` to be a perfect `D`-th
  power of a rational whose root has a denominator other than a power of two). So it is not a
  midpoint. `powi` uses the same check before squaring in `Big`.
- **`erfc`, `ln_gamma`.** Here no theorem known to us excludes a midpoint: Lindemann's says nothing
  about either. What is known comes from search. CORE-MATH's files hold, by their headers, the doubles
  whose `erfc` agrees with a midpoint in at least 43 bits past the round bit and those whose
  `ln Gamma` does in at least 44 (commit `441f0ee772d5`, found with BaCSeL). The nearest of the
  `erfc` file is `0x1.32cf39dceda5ap-16`, at `2^-113` of the value (measured over the file with
  `mpmath`). The nearest for `ln Gamma` agrees in 64 bits, at `0x1.129b17eed6bebp+579`, so at
  `2^-118.05`, and in 61 below zero. The 192-bit rung resolves `2^-119` for `erfc` and `2^-143` for
  `ln_gamma` (of `max(|v|, 1)`), the last rung `2^-439` and `2^-463`. So each value is proved by its
  own rounding test, and that the ladder always ends in one rests on that search. If no rung decided,
  the 512-bit value would be rounded as it is (`big::undecided`): the ladder has two rungs and never
  goes on, and the result is one of the two doubles beside the true value, the same on every
  platform. For `ln_gamma`, whose last radius is `2^-464` absolute below 1, this holds as no result
  but the zeros at 1 and 2 is below `2^-54` in size (the argument is at `accurate::ln_gamma`; the
  least, `5.6e-17`, is found by a test). The proof of `ln_gamma` does not contain this argument
  (§4.2b). No input known ends there.

## 6. Cost

All figures were measured 2026-11-27 off the repository. Instructions per call are from callgrind
over the inputs of the `fmath` docs' speed table, fallbacks included. "Fallback" is the share of
calls that reached the accurate phase, out of 10^6. "Precise" is the share that reached the
middle double-double.

| function | before | after | fallback | precise |
|---|---|---|---|---|
| `exp` | 165.0 | 169.9 | 2.7e-4 | |
| `exp2` | 158.0 | 162.0 | 2.9e-4 | |
| `sinh` | 214.5 | 237.6 | 3.4e-4 | |
| `cosh` | 199.0 | 215.6 | 3.6e-4 | |
| `tanh` | 223.8 | 244.1 | 3.6e-5 | |
| `ln` | 189.5 | 194.8 | 2.4e-5 | |
| `log2` | 207.5 | 215.7 | 6e-6 | |
| `log10` | 213.5 | 225.7 | 3.2e-5 | |
| `sin` | 298.0 | 237.3 | 0 | 1.6e-2 |
| `cos` | 237.7 | 238.5 | 0 | 1.6e-2 |
| `tan` | 427.4 | 337.3 | 0 | 1.6e-2 |
| `sin_cos` | 397.4 | 356.3 | 0 | 1.6e-2 |
| `atan` | 195.8 | 206.0 | 0 | 5.6e-4 |
| `atan2` | 294.1 | 305.4 | 0 | 5.8e-4 |
| `asin` | 308.7 | 317.0 | 0 | 5.2e-4 |
| `acos` | 278.4 | 270.0 | 0 | 7.7e-3 |
| `hypot` | 188.0 | 179.0 | 0 | |
| `cbrt` | 123.3 | 114.4 | 0 | 2.0e-3 |
| `powf` | 443.5 | 466.2 | 1.4e-4 | |
| `powi` | 351.3 | 367.7 | 0 | |

- **Where the added instructions go.** The test itself costs 3 to 6 operations. Most of the rest
  is the low word, which the old `.0` results let the compiler drop.
- **Fallback costs.** About 4.7k instructions for `ln`, and 62.6k for `powf` (8.7 per call
  amortised).
- **Rewrites.** `sin`, `tan`, `sin_cos`, `acos`, `cbrt` and `hypot` got faster from the
  restructuring around the tests: the fast paths, and cold code moved out of line.

## 7. Pins

`tests/fmath_pin.rs` (24 hashes then) and `crates/scx-algo/tests/xplat_pin.rs` (6 hashes) are
unchanged. None of their inputs was misrounded before, and every correct result keeps its bits.
`tests/fmath_worst.rs` pins 0 for every function.

## 8. Open

- The full CORE-MATH `.wc` files (millions of inputs, the ignored test) were not run on this
  branch. Only the vendored subsets were. `erfc.wc` and `lgamma.wc` were run whole with the two
  functions of issue 522 (118,638 and 1,618,159 inputs, none misrounded).
- The accurate phase's `C = 48` is a single constant with room to spare (the largest budget is
  under `2^16`). Per-function constants would shorten the 512-bit runs, which no measured input
  reaches.
