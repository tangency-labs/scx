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
  The ball is a little sharper. Only after both fail does it call `acc`.
- `round_ball_or(hi, lo, err, acc)`: the ball test alone, for an absolute radius.
- `round_scaled_or(hi, lo, r, k, acc)`: tests the unscaled pair, then rounds `(hi + lo) 2^k` once.
  That covers subnormal and overflowing results. When the unscaled test fails, or the scaled
  result is subnormal, it tries the ball of the scaled ends (`#[cold]`). It is
  `#[inline(always)]`, which saved 7 instructions on `powf`.

Every radius is at least twice the proven bound, so the tests' own roundings (under `2^-107`
relative) sit inside the margin. A passing test keeps the double the phase computed. Where the old
code was already correct, the bits are the same; no pinned hash changed (§7).

## 3. Determinism

The branch adds only `+ - * /`, `sqrt`, the `eft` transformations and integer arithmetic, so it
gives the same bits on every IEEE target. `big.rs` uses `u64`/`u128` limbs and an `i64` exponent,
so nothing overflows on the way. Which phase decides an input depends only on the input. The
golden hashes (`fmath_pin`, `xplat_pin`) pass unchanged on x86_64, and under wasmtime on
`wasm32-wasip1`.

## 4. Bounds

"Bound" is the proven error of the phase against the true value. "Radius" is what the test
receives (twice the bound, or more). "Seen" is the largest error a probe measured against
`scx_testkit::mp` on random and worst-case inputs, where one was run. All values are relative
unless marked absolute.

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
for the hyperbolic functions, `exp_m1` and `powf`. `docs/06-licence-and-source.md` records the source.

- **The last phase does not change.** `accurate::exp` takes the arguments that the rounding test
  leaves, 3 in 100,000: 128 bits, and then 512. It is the same code as before.
- **The end of the ladder is not reached.** V. Lefèvre and J.-M. Muller ("Worst Cases for Correct
  Rounding of the Elementary Functions in Double Precision", ARITH-15, 2001, table 2 and property 1)
  searched all doubles whose exponential does not underflow or overflow. An error below `2^-112` is
  sufficient to round `e^x` correctly for `|x| >= 2^-30`, and `2^-157` for a smaller `|x|`. The 512-bit
  phase resolves `2^-464`. If it did not decide, `ziv` would return its 512-bit value rounded, as for
  every function; `an_undecided_value_ends_beside_its_halfway_point` in `big.rs` forces that.
- **The time has a limit.** A call makes at most two evaluations, at 128 and at 512 bits, and their
  cost is almost the same for each `x`. MEASURED 2026-12-26 on a Ryzen 9 3900X, off the repository, for
  2,508 inputs over the domain and for the vendored worst cases, with both evaluations forced: at most
  9.5 us on x86-64 and 33 us on `wasm32-wasip1`. Of the 1,000 worst cases, 995 are in `(-745, 709.78)`;
  128 bits decide 551 of them and 512 bits the other 444. The function before had the same limit.
- **What is proved.** `fast_exp_near_correct` in Fushimi's `rocq/theories/FastExp.v`: a value that the
  path returns for a finite `x` is `e^x` rounded to nearest. That proof is about a copy of Fushimi's
  Rust in Rocq. A second proof, in Rattle (<https://github.com/anthropics/rattle>), is about the text
  here: <https://github.com/mattiasgronlund/scx-profs>, tag `exp-1`. It covers all functions of `exp.rs`
  from `fast_exp` to `exp_edge`, on the targets where `two_prod_err` is a `mul_add` (x86-64, aarch64).
  A script compares the two texts.
- **What is not proved.** `accurate::exp` as it is here (the repository has a proof of a later text of
  it), and the product without an FMA, `two_prod_split`, which wasm32 uses. Tests cover these parts.
- **How to run it again.** In a checkout of that tag, `python3 proofs/compare.py --part exp --scx SCX`
  compares the texts; it needs only Python. `proofs/check.sh RATTLE` checks the proof; it needs a built
  Rattle, and its `README.md` says how to build it.
- **What differs from Fushimi.** `fast_exp` counts its steps from `FROM`, because the Rattle proof needs a
  count that is never negative. `exp` returns infinity at once above 709.7827.., the last `x` with a
  finite result; Fushimi leaves `(709.7827.., 710)` to its slow phase.
- **Seen.** The function before and this one agree bit for bit on 400 million random inputs on x86-64,
  401 million on `x86-64-v3` and 202 million on `wasm32-wasip1`, and on the vendored worst cases.
  The `exp` row of §6 is of the function before.

### 4.2 `ln`, `log2`, `log10`

`split`'s reduced logarithm is within `2^-73.5` absolute plus `2^-100` relative everywhere. In the
two intervals next to 1 (`c = 1`, `|r| < 2^-7`) it is also within `2^-66.5` relative: the series
tail is evaluated to `2^-52.5 |r|^3`. The probe saw `2^-74.7` and `2^-66.95`. The old docs claimed
`2^-70` relative; that is untrue next to 1 and is corrected.

- For `e != 0`, `|h| >= 0.149`, so a relative test at `2^-70.75` covers the absolute bound.
- For `e = 0`, `|h| < 2^-9` gets a relative ball at `2^-65.5`. Elsewhere the ball is
  `abs + 2^-98 |h|`, with `abs` = `2^-72.5`, `2^-71.94` or `2^-73.68` in each function's units.

### 4.2a `exp_m1`, `ln_1p`, `log`, `asinh`, `acosh`, `atanh` (12-22, PF5073)

| path | bound | radius |
|---|---|---|
| `exp_m1`, `|x| < 1/8`: `sinh x + (cosh x - 1)` | `2^-68 |h| + 2^-55.5 x^4` | ball, `2^-67 |h| + 2^-54 x^4` |
| `exp_m1` through `e^x` | `2^-68` of `e^x`, absolute | ball, `2^-67 e^x + 2^-99 (1 + e^x)` |
| `ln_1p_dd` | `2^-66.4` | `2^-65` |
| `asinh`, `acosh` below `2^28` | `ln_1p_dd` of an argument within `2^-98` | `2^-65` |
| `asinh`, `acosh` from `2^28` | `ln(2a) +- 1/(4a^2)`, the next term below `2^-114` | `2^-65` |
| `atanh`: `(ln(1 + a) - ln(1 - a)) / 2` | `2^-66.4` | `2^-65` |
| `log` | `2^-65.4` (two logarithms) | `2^-64` |

`ln_1p_dd(t)` is `split`'s series on `t` itself below `2^-7`, and `ln s + d/s` with `1 + t = s + d`
above, where `|d/s| <= 2^-52`. No sum cancels: `asinh` and `acosh` take `ln(1 + t)` of a `t` whose
terms are positive.

The accurate phase takes `ln(1 + t)` in `Big`, by `2 atanh(t/(t + 2))` below 1/4. None of the six has
a halfway value: five are transcendental, and `log`'s quotient could be `m / 2^q` with `m` odd above
`2^53` only if `x` were the `m`-th power of a rational other than 1.

Checked: 0 misrounded on the CORE-MATH subsets, on every 40th line of the full `expm1`, `log1p`,
`asinh`, `acosh` and `atanh` files (69,970 inputs), and on random inputs (`tests/fmath.rs`).

### 4.2b `erfc`, `ln_gamma` (issue 522)

| path | bound | radius |
|---|---|---|
| `erfc`, `|x| < 1/2`: `1 - erf x` | `2^-71.9` of `erf`'s series | `2^-70` |
| `erfc a`, `1/2 <= a <= 27.3`: `e^(-a^2) G(a)` | `2^-68.93` for `G` (`2^-69.48` left out, `2^-70.59` from the terms in doubles), `2^-68` for the exponential, `2^-67.39` together | `2^-66` |
| `erfc(-a)`, `1/2 <= a <= 6`: `2 - erfc a` | the same, of a part below a third of the value | `2^-67` |
| `ln_gamma` next to 2: `z B(z)`, `x = 2 + z` | `2^-70.5` | `2^-69` |
| `ln_gamma`, `-1/2 < x < 16` | `2^-70.5` of the series, the logarithms' own (§4.2, §4.2a) and `2^-97` of the parts, absolute | ball, twice each |
| `ln_gamma` from 16: Stirling | `2^-73.2`: `2^-74.3` from `ln x`, `2^-75.2` left out, `2^-75.1` from the terms in doubles | `2^-72` |

- `G(a) = e^(a^2) erfc a` is a Taylor series at the centre of each of 23 quarters of a binade, and
  `e^(-a^2)` is taken at the exact `a^2`. From about `x = 26.543` the result is subnormal: `round_scaled_or`
  rounds it once.
- `ln Gamma(x)` has zeros at 1 and 2 and, between the poles, two in each unit interval below -2.
  `z B(z)` and `ln(1 + z)` keep their relative accuracy at the first two. For `x <= -1/2` there is no
  double-double path: the accurate phase takes `ln(pi / (a sin(pi f))) - ln Gamma(a)` with `a = -x` and
  `f` the distance from `a` to an integer, which is a double.
- The accurate phase starts at 192 bits, as `pow`'s. `erfc` there is `1 - erf` below 6 and Laplace's
  continued fraction from 6; `ln_gamma` is the Stirling series after the recurrence has brought `x` to
  where it serves. `ln_gamma`'s error is stated against `max(|v|, 1)` and tested so (`ziv_abs`), so
  next to a zero the test fails rather than trusting cancelled digits.

Special values: `erfc` is 1 up to `2^-55` in size, 2 below -6 and 0 above 27.3. `ln_gamma` is `+inf` at
zero, at the negative integers and at both infinities, `+0` at 1 and 2, and `+inf` from `2^1015`.

The tables come from `mpmath` at 160 digits; tests in `erf.rs` and `gamma.rs` compute every entry
again from its definition at 512 bits and compare the bits. CORE-MATH's code was not used; its worst cases are
(`tests/data/core-math/erfc.wc` and `lgamma.wc`).

### 4.3 `sin`, `cos`, `sin_cos`, `tan`

The reduction: no double lies within `2^-60.89` of a multiple of `pi/2`. So the reduced argument's
relative error is at most `2^-66.4` for the fast kernel. For the precise kernel it is `2^-104`
relative plus `2^-127.3` absolute. The old module doc claimed `2^-120` absolute, which was untrue.

| path | bound | radius / test | seen |
|---|---|---|---|
| fast kernel (doubles) | `2^-61.93` with the reduction | `e = 1 + 2^-6`, good for `2^-60.02` | `2^-65.4` |
| precise double-double | `2^-82.6` | ball `2^-81.5 |h| + 2^-126` | |

The old `2^-63` middle kernel was replaced. As a middle stage its `2^-64.5` radius sent 0.2-0.5%
of calls to the fallback. `sin` now takes the fast path, which only `cos` had before. `tan`
divides the fast pair and runs the same test.

### 4.4 `asin`, `acos`, `atan`, `atan2`

| path | bound | radius | seen |
|---|---|---|---|
| fast (`atan_dd` etc.) | `2^-65.3` | `2^-64.3` | `2^-67.28`, `2^-66.98`, `2^-67.24` (`atan`, `asin`, `atan2`) |
| `fast_acos` (cubic) | `2^-64` (`2^-65.8` by the budget) | `e = 1 + 2^-7`, good for `2^-61.01` | `2^-66.01` |
| precise (`finish_precise`) | `2^-79` | `2^-78` | `2^-81.62` to `2^-81.99` |

The fast bound covers four terms: the series truncation (`d^11/11`, under `2^-73.5 |d|`), the
ratio `d` (one corrected division of double-double sums), the table (within `2^-100`), and the
`pi/2 -` and `pi -` steps (`2^-104`).

`atan2`'s branch for a tiny ratio returned `y/x`, and that misrounds when the quotient is
subnormal: a midpoint is possible there, and a quotient just below `2^-1022` can round up to it.
Now only a quotient strictly above `2^-1022` is returned directly, and the rest go to the
fallback. On that branch `t^2/3 < 2^-121`. A normal `y/x` is not a midpoint, and it lies no
closer to one than `2^-108` of itself: a midpoint has 54 significant bits, so `y - m x` is a
nonzero multiple of a fixed unit. So `atan(y/x)` rounds as `y/x` does. The comment at the
branch in `inverse.rs` gives the proof. The worst-case counter-example was `y =
5.13067100162297e-290`, `x = 2.305843009213694e18`.

### 4.5 `hypot`, `cbrt`

| path | bound | radius |
|---|---|---|
| `hypot` double-double root | `2^-99` | `2^-98`, then the exact search |
| `cbrt` fast | `2^-65` | `e = 1 + 2^-9`, good for `2^-63.01` |
| `cbrt_dd` | `2^-96` | `2^-95`, then the exact search |

Unscaled `hypot` roots, the common case, return `hi` straight after `rounds_to_hi`. Scaled roots
and roots that fail the test go out of line. So `hypot` got cheaper.

**12-26: `hypot` has a fast path of its own.** The table and the paragraph above are now about
`hypot_rare`, the function before, which takes what the fast path leaves. The fast path is `hypot_dd` of
Fushimi (<https://github.com/mattiasgronlund/fushimi>, commit `2a14f1be`) without its scaling: the two
squares with their errors, the square root of their sum, and one step of Newton's method on the exact
remainder. A longer side in `[2^-90, 2^300]` needs no scaling, because its square and the error of the
square are normal numbers. A shorter side whose square underflows loses less than the bound.
`docs/06-licence-and-source.md` records the source.

- **The bound and the test.** The root `h + l` is within `2^-65`. The test is `h + l (1 + 129 2^-18) == h`.
  It fails for about 1 pair in 2,000. A root that is a double passes it.
- **A side of 0.** The other side is the result at once, when it is in the range. The proof covers this.
- **The last phase does not change.** `hypot_rare` has the text of the function before. It takes the pairs
  that fail the test, the longer sides outside the range, the infinities and the NaNs. It also takes a shorter
  side of at most `2^-60` of the longer one, because the test would fail there. First it makes the
  double-double root of the table, and then it calls `accurate::hypot_exact`.
- **The search always decides.** `accurate::hypot_exact` compares exact numbers (§5), so no pair is left,
  and a midpoint goes to the even double.
- **The time has a limit.** A call makes at most two double-double roots and one exact search in numbers of
  320 bits. The search starts within one unit in the last place, and it makes at most four steps. The
  slowest call seen, MEASURED 2026-12-26 on the vendored worst cases, takes 0.7 µs on x86-64 and 2.1 µs on
  wasm32 (before: 0.7 µs and 2.2 µs). The function before had the same phases without the first root.
- **What is proved.** A value that the fast path returns is the root rounded to nearest, ties to even. The
  proof is in Rattle (<https://github.com/anthropics/rattle>), about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `hypot-2`, folder `proofs/fmath_root`. It covers
  `diagonal` and the fast path in `hypot`, on the targets where `two_prod_err` is a `mul_add` (x86-64,
  aarch64). A script compares the two texts.
- **What is not proved.** `hypot_rare` as it is here, with `accurate::hypot_exact` (the repository has a proof
  of another exact search in its place), and the product without an FMA, `two_prod_split`, which wasm32
  uses. Tests cover these parts.
- **How to run it again.** In a checkout of that tag, `python3 proofs/compare.py --part hypot --scx SCX`
  compares the texts; it needs only Python. `proofs/check.sh RATTLE` checks the proof; it needs a built
  Rattle, and its `README.md` says how to build it.
- **What differs from Fushimi.** `hypot_dd` scales each pair, and it adds the errors to the sum before it takes
  the root. Its step of Newton's method is `rest / (2 root)`. Here the step is `rest (0.5 / root)`, as in
  Rattle and CORE-MATH, so that the division does not wait for the rest.
- **Seen.** The function before and this one agree bit for bit on 100 million random pairs on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. Of these
  1,000 worst cases, 573 leave the fast path.
- **Time.** Sides from -10 to 10 take 11 ns (before: 19 ns), and a side of 0 takes 2 ns (before: 3 ns). A pair
  that the test leaves pays for both roots: 29 ns (before: 19 ns). A longer side outside the range costs up to
  3 ns more than before, and a NaN or an infinity 1 to 2 ns more. For pairs of random bits, a call takes 9 ns
  (before: 5 ns). The `hypot` row of §6 is of the function before.

**12-26: `cbrt` has a fast path of its own also.** The two `cbrt` rows of the table are now about `cbrt_rare`,
the function before, which takes what the new fast path leaves. The new path takes a start `y` for the root
of `a = |x|` from the bits of `a`: a fit to the significand, times `2^(i/3)`. With `y^3 = a (1 + g)`, the root is
`y (1 + g)^(-1/3)`, and four terms of the series give it. The function before rounds its start to 17 bits, so
that the cube is exact. Here the start keeps all its bits, and the cube comes with its rounding error. Sizes in
`[2^-290, 2^800]` need no scaling. The parts come from the function before, from Fushimi (commit `2a14f1be`)
and through it from CORE-MATH; `docs/06-licence-and-source.md` records the source.

- **The bound and the tests.** The start is within `2^-16.2`. The code measures it: a start with
  `|y^3 - a| > 3 2^-16 a` is not used, and the proof needs nothing else about the start. Then `h + l` is within
  `2^-65`. The rounding test is that of `hypot`, `h + l (1 + 129 2^-18) == h`. It fails for about 1 argument in
  2,000. A root that is a double passes it. No argument was seen where the start is not good.
- **The last phase does not change.** `cbrt_rare` has the text of the function before. It takes the arguments
  that fail the test, the sizes outside the range with the subnormal numbers, the zeros, the infinities and
  the NaNs. It uses the two rows of the table, and then it calls `accurate::cbrt_exact`.
- **The search always decides.** `accurate::cbrt_exact` compares `x` with the exact cube of a midpoint. That cube
  has at most 162 bits, and the numbers have 256. The two are never equal (§5), so no argument is left and no
  published search is necessary.
- **The time has a limit.** A call makes at most the fast path, the two roots of the table, and one exact
  search. The search starts within one unit in the last place, and it makes at most four steps. The function
  before had the same phases without the first one. The slowest call seen, MEASURED
  2026-12-26 on the vendored worst cases: 0.4 µs on x86-64 and 1.1 µs on wasm32 (before: 0.4 µs and 1.0 µs).
- **What is proved.** A value that the fast path returns is the root rounded to nearest. The proof is in Rattle
  (<https://github.com/anthropics/rattle>), about the text here:
  <https://github.com/mattiasgronlund/scx-profs>, tag `cbrt-2`, folder `proofs/fmath_root`. It covers
  `cube_start`, `cube_root` and the fast path in `cbrt`, on the targets where `two_prod_err` is a `mul_add`
  (x86-64, aarch64). A script compares the two texts.
- **What is not proved.** `cbrt_rare` as it is here, with `accurate::cbrt_exact` (the repository has a proof of
  another exact search in its place), and the product without an FMA, `two_prod_split`, which wasm32 uses.
  Tests cover these parts. That the start is within `2^-16.2` is a measured value of the function before.
- **How to run it again.** In a checkout of that tag, `python3 proofs/compare.py --part cbrt --scx SCX`
  compares the texts of `cbrt` and `hypot`; it needs only Python. `proofs/check.sh RATTLE` checks the proof, as
  for `hypot`.
- **What differs from Fushimi.** `fast_cbrt` scales `a` to `[1, 8)`. It improves its start with one more step, and
  then it takes two terms of the series, where the cube is within `2^-32`. Here there is no scaling and no
  second step, and four terms are necessary.
- **Seen.** The function before and this one agree bit for bit on 100 million random arguments on x86-64,
  101 million on `x86-64-v3` and 52 million on `wasm32-wasip1`, and on the vendored worst cases. Of these
  1,000 worst cases, 954 are exact cubes and 26 have a root beside a midpoint. 29 leave the fast path, and
  the 26 reach the exact search.
- **Time.** Arguments in `[-10, 10]` take 13 ns (before: 15 ns). An argument that the test leaves pays for the
  roots of both paths: 48 ns (before: 36 ns). A size outside the range pays for one more test and a call. For
  random bits, a call takes 19 ns (before: 17 ns). The `cbrt` row of §6 is of the function before.

### 4.6 `powi`, `powf`

- **`powi`.** The radius is `(|n| + 1) 2^-102`. Each `dd::mul` of normalised pairs is within
  `2^-103`. Squaring doubles a relative error, so the `j`-th square is within `(2^j - 1) 2^-103`.
  The products for the set bits of `|n|` sum to at most `|n| 2^-103`, and the reciprocal adds one
  more.
- **`powf`.** The radius is `2^-66.9 + 2^-72.5 |y|`. The first term is `exp_core`'s `2^-68`
  twice, plus `z`'s own roundings at `|z| <= 746`. The second is `ln_dd`'s global `2^-73.5`
  absolute bound, twice, times `|y|`: an absolute error in `z` is a relative error in `e^z`. The
  fast path has no branch. When the radius would pass `2^-56` (`|y|` above about `2^16.5`), a
  cold path uses the relative bound near 1. There, `|ln x| < 2^-9`, the error is at most `2^-52.5
  |r|^3 < 2^-70.4 |ln x|`, and the radius is `2^-66.9 + 2^-69.4 |z|`. Otherwise it goes straight
  to `accurate::pow`.

  Checked against `mp::pow` on 4,000 inputs with `x` within `2^-20` of 1 and `|y|` up to
  `2^56`: 0 mismatches (a scratch test, not committed).
- **The accurate ladder for `pow`.** It starts at 192 bits (`big::ziv_on(&[3, 8], C + 12, ...)`).
  At 128 bits the ball of `C + 12` is `2^-69`, wider than the fast radius, so it could never
  decide a case the fast test had failed, and every fallback paid for both levels. Starting at
  192 bits cut the fallback from 172k to 62.6k instructions.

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
  the double-double test fails, `accurate::hypot_exact` compares the exact sum of squares (under
  240 bits) with the squares of the midpoints next to the candidate (108 bits). The integer
  comparison is exact, and an equal case is a tie to even.
- **`cbrt`.** A midpoint is `m 2^k` with `m` odd and 54 bits wide. Its cube is `m^3 2^(3k)`,
  where `m^3` is odd and over 159 bits wide, so it is never a double. No tie arises. `accurate::cbrt_exact` decides by the exact cube of the midpoint against `x`.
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
  least, `5.6e-17`, is found by a test). No input known ends there.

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
