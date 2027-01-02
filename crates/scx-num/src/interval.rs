// Moved from solidcore `solidcore/crates/solidcore/src/blend/fillet_section/interval.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Fork: `sm_Ivl` and its helpers in
// `source/SMLib/src/SmFilletSection.cpp` (tangency-labs/smlib@11ea2d9); see [`super`] for the
// table. Deviations: the widening and the products whose result is subnormal are computed in
// integers where the floating operation would be subnormal, bit for bit the same values (an
// Intel core's microcode assist on every subnormal result made them 17 to 25 times slower;
// [`round_up`], `product`).
// Changes: `cmin` and `cmax` public (callers above use them); `next_up` from `crate::certified`
// and `sqrt` from `crate::vector3d`; paths. Results unchanged bit for bit.
//! Rounded interval arithmetic for the G^n section's certificate: every result widened
//! outward past its rounding error, so it holds the exact result of the operation on any
//! numbers in the operands. An empty or undefined result (a division by an interval holding
//! 0, a NaN) is the whole line, which no test passes. A result past the largest double has
//! that double as its near end, `[f64::MAX, inf]` or `[-inf, f64::MIN]`.
//!
//! Fork: `sm_Ivl` and its helpers in `source/SMLib/src/SmFilletSection.cpp`
//! (tangency-labs/smlib@11ea2d9); see [`super`] for the table.
//!
//! Deviations: the widening and the products whose result is subnormal are computed
//! without a subnormal operation (both in floating point scaled into the normal
//! range), bit for bit the same values (an Intel core's microcode
//! assist on every subnormal result made them 17 to 25 times slower; [`round_up`],
//! `product`). A lower end that overflows to `inf` is `f64::MAX`, and an upper one to `-inf` is
//! `f64::MIN`, where the fork's widening gives `inf - inf`, a NaN ([`Ivl::checked`]).

use core::ops::{Add, Div, Mul, Sub};

use crate::eft::two_prod;

/// `std::min(a, b)`: `(b < a) ? b : a` (a NaN `a` is kept).
#[inline]
pub fn cmin(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

/// `std::max(a, b)`: `(a < b) ? b : a` (a NaN `a` is kept).
#[inline]
pub fn cmax(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

/// `sm_Dn`: moved down by twice the rounding error of an operation that gave `x`
/// (`|x| 2^-53`, or `2^-1075` below the normal range).
#[inline]
#[must_use]
pub fn round_down(x: f64) -> f64 {
    x - widening(x)
}

/// `sm_Up`: moved up by twice the rounding error of an operation that gave `x`.
#[inline]
#[must_use]
pub fn round_up(x: f64) -> f64 {
    x + widening(x)
}

/// The relative part of [`widening`].
const WIDEN_REL: f64 = 2.3e-16;
/// The absolute part of [`widening`].
const WIDEN_ABS: f64 = 1.0e-300;
/// Below this, `|x| WIDEN_REL` is under the normal range (`9e-293 * 2.3e-16 = 2.07e-308`,
/// less than `f64::MIN_POSITIVE`, 2.2250738585072014e-308).
const WIDEN_TINY: f64 = 9.0e-293;

/// `|x| * 2.3e-16 + 1.0e-300`, bit for bit, the amount [`round_down`] and [`round_up`]
/// move `x` by (not the fork's, which writes the expression; the value is the same).
///
/// For `0 < |x| <` [`WIDEN_TINY`] (every end of an interval that holds 0 is about 1e-300
/// from it) the product `|x| * 2.3e-16` is subnormal, and an Intel core takes a microcode
/// assist for every subnormal result: 28 ns against 1.6 ns for a normal one, which was
/// most of a G^n certificate's time. There it is computed as the floating
/// operations round it: the product rounded once to the subnormal grid (`2^-1074`, ties
/// to even), then the sum with 1e-300 rounded to 1e-300's grid (ties to an even
/// significand). Every other `x` (0, a normal product, infinities, NaN) takes the
/// expression itself.
///
/// Those two roundings are done in floating point scaled into the normal range
/// ([`widening_scaled`]), which inlines to a few operations.
#[inline]
fn widening(x: f64) -> f64 {
    let a = x.abs();
    if a > 0.0 && a < WIDEN_TINY {
        widening_scaled(a)
    } else {
        direct_widening(a)
    }
}

/// Widen an absolute value where no scaling is needed.
#[inline]
fn direct_widening(a: f64) -> f64 {
    a * WIDEN_REL + WIDEN_ABS
}

/// `2^n` for a normal power, exactly.
const fn pow2(n: i64) -> f64 {
    #[allow(clippy::cast_sign_loss)] // 1023 + n is a biased exponent, above 0
    f64::from_bits(((1023 + n) as u64) << 52)
}

/// `2^600`, exact.
const TWO_600: f64 = pow2(600);
/// [`WIDEN_REL`] `2^474`, exact (a power-of-two scaling of a normal number).
const WIDEN_REL_S: f64 = WIDEN_REL * pow2(474);
/// [`WIDEN_ABS`] `2^600`, exact.
const WIDEN_ABS_S: f64 = WIDEN_ABS * TWO_600;
/// `2^52`: adding it rounds a number in `[0, 2^52)` to an integer, ties to even.
const TWO_52: f64 = pow2(52);

/// The exact `x y` rounded to an integer, ties to even, where `p` is its rounded product scaled
/// by a power of two to under `2^52` and `x y` the product before that scaling. Every
/// half-integer under `2^52` is a double, so rounding the exact product to `p` never passes one:
/// the two round alike unless `p` is itself a half-integer, and the sign of the product's error
/// ([`two_prod`]) then says which side of it the exact one lies.
#[inline]
fn integer_of(p: f64, x: f64, y: f64) -> f64 {
    let n = (p + TWO_52) - TWO_52;
    if (p - n).abs() == 0.5 {
        tie_of(p, n, x, y)
    } else {
        n
    }
}

/// [`integer_of`] for a half-integer `p`, `n` its even neighbour.
#[cold]
#[inline(never)]
fn tie_of(p: f64, n: f64, x: f64, y: f64) -> f64 {
    let (_, e) = two_prod(x, y);
    if e > 0.0 {
        p + 0.5
    } else if e < 0.0 {
        p - 0.5
    } else {
        n
    }
}

/// [`widening`] for a positive `a` under [`WIDEN_TINY`], in floating point scaled by
/// `2^1074` and `2^600` so that nothing is subnormal.
///
/// Bit for bit the expression:
/// - `p = (a 2^600) (WIDEN_REL 2^474)` is `a WIDEN_REL` in units of `2^-1074`, rounded to 53
///   bits: both scalings are exact (`a 2^600 >= 2^-474`, normal), and the product is normal
///   and under `WIDEN_TINY WIDEN_REL 2^1074 = 4.2e15 < 2^52`.
/// - [`integer_of`] it is then the subnormal product `a * WIDEN_REL` in units of `2^-1074`.
/// - `(WIDEN_ABS 2^600 + n 2^-474) 2^-600` is that product plus `WIDEN_ABS`, rounded once:
///   the sum scaled by `2^600` with both terms normal or 0 (rounding commutes with a power-
///   of-two scaling while nothing is subnormal), scaled back exactly (the sum is normal).
#[inline]
fn widening_scaled(a: f64) -> f64 {
    let x = a * TWO_600;
    let n = integer_of(x * WIDEN_REL_S, x, WIDEN_REL_S);
    (WIDEN_ABS_S + n * pow2(-474)) * pow2(-600)
}

/// `a * b`, bit for bit (not the fork's, which writes the product). Where the product is
/// subnormal, an Intel core takes a microcode assist (41 ns against 2 ns; a G^n
/// certificate meets one wherever an end about 1e-300 from 0 meets a number under about
/// 2e-8): there it is the product of the factors scaled into the normal range, rounded once
/// to the subnormal grid `2^-1074` (ties to even). Every other product is the floating one.
#[inline]
fn product(a: f64, b: f64) -> f64 {
    let (ba, bb) = (a.to_bits(), b.to_bits());
    let (ea, eb) = ((ba >> 52) & 0x7ff, (bb >> 52) & 0x7ff);
    // |a b| < 2^(ea + eb - 2044): under 2^-1075 (rounds to 0, no assist) for ea + eb <= 969;
    // at least 2^-1022 (normal) for ea + eb >= 1024, which takes in every infinity or NaN
    // (e = 0x7ff); one range test lets nearly every product through, and subnormal inputs
    // (e = 0) inside the range take the floating product too
    if !(970..1024).contains(&(ea + eb)) || ea == 0 || eb == 0 {
        return a * b;
    }
    product_subnormal(a, b).unwrap_or(a * b)
}

/// [`product`] where it may be subnormal, for normal `a`, `b` with `969 < ea + eb < 1024`;
/// `None` where it is not under the normal range after all. Both factors are under 1 and at
/// least `2^-1022`: scaled by `2^300` their product is at least `2^-476`, so it, its error and
/// the grid (now `2^-474`) are normal numbers.
#[cold]
#[inline(never)]
fn product_subnormal(a: f64, b: f64) -> Option<f64> {
    let (x, y) = (a.abs() * pow2(300), b.abs() * pow2(300));
    let units = (x * y) * pow2(474);
    if units >= TWO_52 {
        return None; // normal
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    // an integer from 0 to 2^52, the last the least normal number's own bits
    let n = integer_of(units, x, y) as u64;
    let sign = (a.to_bits() ^ b.to_bits()) & (1 << 63);
    Some(f64::from_bits(sign | n))
}

/// `sm_Ivl`: the closed interval `[lo, hi]`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Ivl {
    /// The lower end.
    pub lo: f64,
    /// The upper end.
    pub hi: f64,
}

impl From<f64> for Ivl {
    /// `sm_Ivl(double d)`: the point interval `[d, d]`.
    #[inline]
    fn from(d: f64) -> Self {
        Self { lo: d, hi: d }
    }
}

impl Ivl {
    /// `sm_Ivl(double a, double b)`: the ends as given. The caller gives them in order,
    /// `lo <= hi`; that is neither checked nor put right, and ends out of order enclose nothing.
    #[must_use]
    pub const fn new(lo: f64, hi: f64) -> Self {
        Self { lo, hi }
    }

    /// `sm_Whole`: the whole line.
    #[must_use]
    pub const fn whole() -> Self {
        Self::new(f64::NEG_INFINITY, f64::INFINITY)
    }

    /// `sm_Checked`: `[a, b]` rounded outward, or the whole line if either is NaN. As for
    /// [`Self::new`], `a <= b` is the caller's: ends out of order come out so.
    ///
    /// A lower end of `inf` is a result past the largest double, and that end becomes `f64::MAX`;
    /// an upper end of `-inf` becomes `f64::MIN` ([`crate::ring::wide`] does the same). The other
    /// end is rounded as always. Of an operand that is infinite itself this is right too: with
    /// `x = [inf, inf]`, `1 - x` is `-inf`, in `[-inf, f64::MIN]`.
    #[must_use]
    #[inline]
    pub fn checked(a: f64, b: f64) -> Self {
        // The comparisons also reject NaNs. Keep the common case together so that
        // sums and products need no calls to the scaled rounding code on this path.
        // perf: a pair with an end at 0, or under WIDEN_TINY, pays about 10 instructions for the
        // test and the call; an ordinary pair saves about 22.
        if a.abs() >= WIDEN_TINY && b.abs() >= WIDEN_TINY {
            let (lo, hi) = (a - direct_widening(a.abs()), b + direct_widening(b.abs()));
            // perf: one comparison of the two; a test of `a` and `b` before it took longer.
            if lo.is_nan() || hi.is_nan() {
                return Self::past_largest(lo, hi);
            }
            return Self::new(lo, hi);
        }
        Self::checked_slow(a, b)
    }

    /// At least one end is tiny, zero or NaN. Widen the two ends independently.
    #[inline(never)]
    fn checked_slow(a: f64, b: f64) -> Self {
        if a.is_nan() || b.is_nan() {
            return Self::whole();
        }
        let (lo, hi) = (round_down(a), round_up(b));
        if lo.is_nan() || hi.is_nan() {
            return Self::past_largest(lo, hi);
        }
        Self::new(lo, hi)
    }

    /// `[lo, hi]`, the widened ends of numbers or infinities: a NaN is `inf - inf`, the end of a
    /// result past the largest double. Out of line, as it is rare.
    #[cold]
    #[inline(never)]
    fn past_largest(lo: f64, hi: f64) -> Self {
        Self::new(
            if lo.is_nan() { f64::MAX } else { lo },
            if hi.is_nan() { f64::MIN } else { hi },
        )
    }

    /// `sm_Positive(const sm_Ivl &)`: every number in it is positive.
    #[must_use]
    pub fn is_positive(self) -> bool {
        self.lo > 0.0
    }

    /// `sm_Sqrt(const sm_Ivl &)`: the square roots of its non-negative part (the whole line
    /// if it has none).
    #[must_use]
    pub fn sqrt(self) -> Self {
        // !(x.hi >= 0.0): a NaN end fails it too
        let has_non_negative = self.hi >= 0.0;
        if !has_non_negative {
            return Self::whole();
        }
        Self::checked(
            crate::vector3d::sqrt(cmax(self.lo, 0.0)),
            crate::vector3d::sqrt(self.hi),
        )
    }

    /// The squares of its numbers, none below 0: where it holds 0 the least is 0 itself, which
    /// `self * self`, blind to the two factors being one, would put below. An infinite end bounds
    /// nothing on its side and the other end still does: `[3, inf]` gives about `[9, inf]`, and the
    /// whole line `[0, inf]`. A NaN end, or ends out of order: the whole line.
    ///
    /// Rounded as `*` is; [`Ivl::square_ulp`] goes with the `*_ulp` operations.
    #[must_use]
    #[inline]
    pub fn square(self) -> Self {
        // a NaN end fails it too
        let in_order = self.lo <= self.hi;
        if !in_order {
            return Self::whole();
        }
        let (least, most) = (self.mig(), self.mag());
        let s = Self::checked(product(least, least), product(most, most));
        // (the widening takes the square of 0 or of a tiny end below 0, and 0 bounds it)
        Self::new(s.lo.max(0.0), s.hi)
    }

    /// `sm_Mag`: the largest magnitude in it.
    #[must_use]
    pub fn mag(self) -> f64 {
        cmax(self.lo.abs(), self.hi.abs())
    }

    /// `sm_Mig`: the least magnitude in it, 0 where it holds 0.
    #[must_use]
    pub fn mig(self) -> f64 {
        if self.lo > 0.0 {
            self.lo
        } else if self.hi < 0.0 {
            -self.hi
        } else {
            0.0
        }
    }

    /// `sm_Mid`: its middle.
    #[must_use]
    pub fn mid(self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    /// `sm_Hull`: the smallest interval holding both.
    #[must_use]
    pub fn hull(self, b: Self) -> Self {
        Self::new(cmin(self.lo, b.lo), cmax(self.hi, b.hi))
    }

    /// The part common to both, or `None` where they do not meet. An end that is NaN sets no
    /// bound: the other's stands. Where both lower or both upper ends are NaN there is `None`.
    #[must_use]
    #[inline]
    pub fn meet(self, b: Self) -> Option<Self> {
        let (lo, hi) = (self.lo.max(b.lo), self.hi.min(b.hi));
        (lo <= hi).then(|| Self::new(lo, hi))
    }

    /// `self` cut down to `b`, a second enclosure of the same quantity: two such meet, and
    /// where rounding alone puts them apart `self` stands.
    #[must_use]
    #[inline]
    pub fn narrowed(self, b: Self) -> Self {
        self.meet(b).unwrap_or(self)
    }

    /// Enclose the exact difference of two binary64 inputs. Keep exact results
    /// as point intervals and widen only toward the residual otherwise.
    /// Nonfinite input or overflow returns the whole line.
    #[must_use]
    pub fn difference(x: f64, y: f64) -> Self {
        let (v, r) = crate::eft::two_sum(x, -y);
        if !v.is_finite() || !r.is_finite() {
            Self::whole()
        } else if r == 0. {
            Self::from(v)
        } else if r < 0. {
            Self::new(v.next_down(), v)
        } else {
            Self::new(v, v.next_up())
        }
    }

    /// Enclose the smaller of a value in each interval. Selecting endpoints
    /// involves no rounding. This is distinct from intersecting the intervals.
    #[must_use]
    pub fn pointwise_min(self, b: Self) -> Self {
        Self::new(cmin(self.lo, b.lo), cmin(self.hi, b.hi))
    }

    /// Both ends are finite and in order.
    #[must_use]
    pub fn is_finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }

    /// `[lo, hi]` moved outward by one ulp at each end, or the whole line unless both
    /// ends are finite and in order.
    ///
    /// Soundness: one ulp outward covers round-to-nearest for + - * /. A correctly
    /// rounded operation returns the double nearest its exact result, so the exact
    /// result lies between that double's neighbours (an overflow past the largest
    /// double moves the end to infinity, and the result is the whole line).
    ///
    /// This is the tighter sibling of [`Ivl::checked`], whose relative `2.3e-16 |x|`
    /// step can reach two ulps and widens exact zeros by `1e-300`. Proofs that must
    /// close at an exactly attained bound use the `*_ulp` operations built on it.
    #[must_use]
    pub fn outward_ulp(lo: f64, hi: f64) -> Self {
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Self::new(-(-lo).next_up(), hi.next_up())
        } else {
            Self::whole()
        }
    }

    /// `self + b` rounded one ulp outward ([`Ivl::outward_ulp`]). Adding an exact 0 is
    /// exact in IEEE arithmetic and is returned unwidened. Not finite: the whole line.
    #[must_use]
    pub fn add_ulp(self, b: Self) -> Self {
        if !self.is_finite() || !b.is_finite() {
            Self::whole()
        } else if self == Self::from(0.0) {
            b
        } else if b == Self::from(0.0) {
            self
        } else {
            Self::outward_ulp(self.lo + b.lo, self.hi + b.hi)
        }
    }

    /// `self - b` rounded one ulp outward. Subtracting an exact 0 is exact, and a point
    /// interval `[x, x]` holds only the double `x`, so `[x, x] - [x, x]` is exactly 0
    /// (IEEE `x - x == 0` for finite `x`). Not finite: the whole line.
    #[must_use]
    pub fn sub_ulp(self, b: Self) -> Self {
        if !self.is_finite() || !b.is_finite() {
            Self::whole()
        } else if self.lo == self.hi && self == b {
            Self::from(0.0)
        } else if b == Self::from(0.0) {
            self
        } else {
            Self::outward_ulp(self.lo - b.hi, self.hi - b.lo)
        }
    }

    /// `self * b` rounded one ulp outward. A product with an exact 0 or 1 is exact and
    /// is returned unwidened. Not finite: the whole line.
    #[must_use]
    pub fn mul_ulp(self, b: Self) -> Self {
        if !self.is_finite() || !b.is_finite() {
            return Self::whole();
        }
        if self == Self::from(0.0) || b == Self::from(0.0) {
            return Self::from(0.0);
        }
        if self == Self::from(1.0) {
            return b;
        }
        if b == Self::from(1.0) {
            return self;
        }
        // Finite operands: a product overflows to infinity but is never NaN.
        let products = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self::outward_ulp(
            products.into_iter().fold(f64::INFINITY, f64::min),
            products.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }

    /// `self / b` rounded one ulp outward, for a divisor that excludes 0 (otherwise the
    /// whole line). Dividing by an exact 1, dividing an exact 0, and `[x, x] / [x, x]`
    /// are exact and are returned unwidened. Not finite: the whole line.
    #[must_use]
    pub fn div_ulp(self, b: Self) -> Self {
        let excludes_zero = b.lo > 0.0 || b.hi < 0.0;
        if !self.is_finite() || !b.is_finite() || !excludes_zero {
            return Self::whole();
        }
        if self == Self::from(0.0) || b == Self::from(1.0) {
            return self;
        }
        if self.lo == self.hi && self == b {
            return Self::from(1.0);
        }
        let quotients = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        Self::outward_ulp(
            quotients.into_iter().fold(f64::INFINITY, f64::min),
            quotients.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }

    /// The square roots of its non-negative part, rounded one ulp outward and kept at or
    /// above 0 (cad-geom `Ivl::sqrt_ulp`). An exact 0 upper end is the exact root 0. Not
    /// finite, or wholly negative: the whole line.
    #[must_use]
    pub fn sqrt_ulp(self) -> Self {
        if !self.is_finite() || self.hi < 0.0 {
            return Self::whole();
        }
        if self.hi == 0.0 {
            return Self::from(0.0);
        }
        let root = Self::outward_ulp(
            crate::vector3d::sqrt(self.lo),
            crate::vector3d::sqrt(self.hi),
        );
        Self::new(root.lo.max(0.0), root.hi)
    }

    /// The squares of its numbers, none below 0 ([`Ivl::square`]), each end rounded one ulp
    /// outward. The square of an end at 0 or ±1 is exact and is not widened. An infinite end
    /// bounds nothing on its side and the other end still does, also where only the larger square
    /// passes the largest double. A NaN end, or ends out of order: the whole line.
    #[must_use]
    #[inline]
    pub fn square_ulp(self) -> Self {
        // a NaN end fails it too
        let in_order = self.lo <= self.hi;
        if !in_order {
            return Self::whole();
        }
        let exact = |m: f64| m == 0.0 || m == 1.0;
        let (least, most) = (self.mig(), self.mag());
        let lo = if exact(least) {
            least
        } else {
            // (the square of a tiny end rounds to 0, and its neighbour is below)
            (least * least).next_down().max(0.0)
        };
        let hi = if exact(most) {
            most
        } else {
            (most * most).next_up()
        };
        Self::new(lo, hi)
    }
}

/// An upper bound on the Euclidean length of `v`, or infinity where no finite bound is
/// found (cad-geom `interval::rounded::norm3_upper`). The components are scaled by the
/// largest magnitude before squaring, so extreme lengths stay in range, and every step
/// rounds one ulp outward, so positive results that round to 0 are still enclosed.
#[must_use]
pub fn norm3_upper(v: [f64; 3]) -> f64 {
    if !v.iter().all(|x| x.is_finite()) {
        return f64::INFINITY;
    }
    let m = v[0].abs().max(v[1].abs()).max(v[2].abs());
    if m == 0.0 {
        return 0.0;
    }
    let scale = Ivl::from(m);
    let squared = |x: f64| {
        let t = Ivl::from(x.abs()).div_ulp(scale);
        t.mul_ulp(t)
    };
    squared(v[0])
        .add_ulp(squared(v[1]))
        .add_ulp(squared(v[2]))
        .sqrt_ulp()
        .mul_ulp(scale)
        .hi
}

impl Add for Ivl {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        Self::checked(self.lo + b.lo, self.hi + b.hi)
    }
}

impl Sub for Ivl {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        Self::checked(self.lo - b.hi, self.hi - b.lo)
    }
}

/// Whether products of `x` and another such number, and what widens them, are normal numbers.
#[inline]
fn ordinary(x: f64) -> bool {
    const ORDINARY: core::ops::Range<u64> = pow2(-480).to_bits()..pow2(480).to_bits();
    ORDINARY.contains(&x.abs().to_bits())
}

impl Mul for Ivl {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        // In this range every endpoint product is normal and its
        // relative widening is normal as well. Evaluate all four
        // products without branching on signs, preserving ties as in
        // four_products. There are no NaNs or infinities to handle.
        // perf: outside the range (an end at 0, or about 1e-300 from it) the test costs some 16
        // instructions a product: a quarter of them or fewer on nets, against some 40 saved in the rest.
        if ordinary(self.lo) & ordinary(self.hi) & ordinary(b.lo) & ordinary(b.hi) {
            let (p, q) = (self.lo * b.lo, self.lo * b.hi);
            let (r, s) = (self.hi * b.lo, self.hi * b.hi);
            let lo = cmin(cmin(p, q), cmin(r, s));
            let hi = cmax(cmax(p, q), cmax(r, s));
            return Self::new(
                lo - (lo.abs() * WIDEN_REL + WIDEN_ABS),
                hi + (hi.abs() * WIDEN_REL + WIDEN_ABS),
            );
        }
        // A point factor (an exact net coordinate, a weight): the four products are two,
        // each twice. The min and max, the NaN test and the signed zeros come out as the four
        // give them, bit for bit (`point_times` the order argument).
        if b.lo == b.hi {
            return point_times(self, b.lo);
        }
        if self.lo == self.hi {
            return point_times(b, self.lo);
        }
        self.general_product(b)
    }
}

impl Ivl {
    /// `self * Ivl::from(c)`, bit for bit, for every `c`: a number takes the product's own
    /// point case, and a NaN `c` gives NaN end products and the whole line either way.
    #[must_use]
    #[inline]
    pub fn times_point(self, c: f64) -> Self {
        point_times(self, c)
    }

    /// `sums[i] + n * terms[i]` into each `sums[i]`, bit for bit: one row of a sum over a net,
    /// its coordinates by one basis function.
    ///
    /// The steps are those of the two operations on ordinary numbers, in the same order, each
    /// taken for all lanes before the next, so that a compiler can take two lanes in one
    /// instruction; the tests the lanes share are made once. Where a number of any lane is not
    /// ordinary every lane takes the operations themselves.
    #[inline]
    pub fn add_products<const L: usize>(sums: &mut [Self; L], n: Self, terms: &[Self; L]) {
        let all = terms
            .iter()
            .fold(ordinary(n.lo) & ordinary(n.hi), |all, t| {
                all & ordinary(t.lo) & ordinary(t.hi)
            });
        let ends = |t: &Self| {
            let (p, q) = (n.lo * t.lo, n.lo * t.hi);
            let (r, s) = (n.hi * t.lo, n.hi * t.hi);
            (cmin(cmin(p, q), cmin(r, s)), cmax(cmax(p, q), cmax(r, s)))
        };
        if !(all && Self::add_widened(sums, &terms.each_ref().map(ends))) {
            for (sum, &t) in sums.iter_mut().zip(terms) {
                *sum = *sum + n * t;
            }
        }
    }

    /// [`Ivl::add_products`] with exact numbers for the terms: `sums[i] + n.times_point(terms[i])`.
    #[inline]
    pub fn add_times_points<const L: usize>(sums: &mut [Self; L], n: Self, terms: &[f64; L]) {
        let all = (terms.iter()).fold(ordinary(n.lo) & ordinary(n.hi), |all, &t| all & ordinary(t));
        let ends = |t: f64| {
            let (p, q) = (n.lo * t, n.hi * t);
            (cmin(p, q), cmax(p, q))
        };
        if !(all && Self::add_widened(sums, &terms.map(ends))) {
            for (sum, &t) in sums.iter_mut().zip(terms) {
                *sum = *sum + n.times_point(t);
            }
        }
    }

    /// Adds to each of `sums` the product whose least and greatest end products are `ends`, all
    /// of them normal, both rounded outward; `false`, and nothing added, where a sum's end is tiny,
    /// zero, infinite or NaN.
    #[inline]
    fn add_widened<const L: usize>(sums: &mut [Self; L], ends: &[(f64, f64); L]) -> bool {
        let mut to = *sums;
        let mut direct = true;
        for (to, &(lo, hi)) in to.iter_mut().zip(ends) {
            let lo = to.lo + (lo - direct_widening(lo.abs()));
            let hi = to.hi + (hi + direct_widening(hi.abs()));
            // An infinite end, of a sum that held one, is [`Ivl::checked`]'s to put right. (A NaN
            // end fails each comparison.)
            let plain = |x: f64| (x.abs() >= WIDEN_TINY) & (x.abs() <= f64::MAX);
            direct &= plain(lo) & plain(hi);
            *to = Self::new(
                lo - direct_widening(lo.abs()),
                hi + direct_widening(hi.abs()),
            );
        }
        if direct {
            *sums = to;
        }
        direct
    }

    /// The product by the factors' signs where both are finite and in order, else by the four
    /// end products: the same bits either way.
    #[inline]
    fn general_product(self, b: Self) -> Self {
        self.signed_product(b)
            .unwrap_or_else(|| self.four_products(b))
    }

    /// The running minimum and maximum of the four end products, any NaN among them the
    /// whole line.
    #[cold]
    #[inline(never)]
    fn four_products(self, b: Self) -> Self {
        let p0 = product(self.lo, b.lo);
        let rest = [
            product(self.lo, b.hi),
            product(self.hi, b.lo),
            product(self.hi, b.hi),
        ];
        let mut lo = p0;
        let mut hi = p0;
        for pi in rest {
            if pi.is_nan() {
                return Self::whole();
            }
            lo = cmin(lo, pi);
            hi = cmax(hi, pi);
        }
        Self::checked(lo, hi)
    }

    /// [`Self::four_products`] by the factors' signs, two end products where neither factor
    /// holds 0 inside it and four where both do; `None` unless both are finite and in order.
    ///
    /// The same bits. The product rounded to nearest is monotone in each factor, so for
    /// ordered factors the end products these cases pick are the least and the greatest of
    /// the four as values: `a.lo >= 0` gives every `x` of `a` non-negative, and so on. Two
    /// doubles of one value differ only as `0` and `-0`, which [`Self::checked`] takes to the
    /// same ends (`-1e-300` and `1e-300`). Finite factors give no NaN product, so the four's
    /// NaN test never passes either.
    #[inline]
    fn signed_product(self, b: Self) -> Option<Self> {
        let a = self;
        // Each comparison fails for a NaN; with the order, these make all four ends finite.
        let finite = a.lo > f64::NEG_INFINITY
            && a.hi < f64::INFINITY
            && b.lo > f64::NEG_INFINITY
            && b.hi < f64::INFINITY;
        if !(finite && a.lo <= a.hi && b.lo <= b.hi) {
            return None;
        }
        let (lo, hi) = if a.lo >= 0.0 {
            if b.lo >= 0.0 {
                (product(a.lo, b.lo), product(a.hi, b.hi))
            } else if b.hi <= 0.0 {
                (product(a.hi, b.lo), product(a.lo, b.hi))
            } else {
                (product(a.hi, b.lo), product(a.hi, b.hi))
            }
        } else if a.hi <= 0.0 {
            if b.lo >= 0.0 {
                (product(a.lo, b.hi), product(a.hi, b.lo))
            } else if b.hi <= 0.0 {
                (product(a.hi, b.hi), product(a.lo, b.lo))
            } else {
                (product(a.lo, b.hi), product(a.lo, b.lo))
            }
        } else if b.lo >= 0.0 {
            (product(a.lo, b.hi), product(a.hi, b.hi))
        } else if b.hi <= 0.0 {
            (product(a.hi, b.lo), product(a.lo, b.lo))
        } else {
            (
                cmin(product(a.lo, b.hi), product(a.hi, b.lo)),
                cmax(product(a.lo, b.lo), product(a.hi, b.hi)),
            )
        };
        Some(Self::checked(lo, hi))
    }
}

/// `x * [c, c]`, the bits of the general product: its four products are `x.lo c, x.lo c,
/// x.hi c, x.hi c` (or `c x.lo, c x.lo, ...`, the same values: IEEE multiplication
/// commutes), so the running minimum and maximum over them is the one over `x.lo c, x.hi c`
/// (`cmin` and `cmax` keep the first of equal values, and a repeated value changes neither),
/// and any NaN among them is a NaN among these (a NaN `c` makes every one NaN).
#[inline]
fn point_times(x: Ivl, c: f64) -> Ivl {
    let (p0, p1) = (product(x.lo, c), product(x.hi, c));
    // Each keeps a NaN that comes first: `cmin` that of `p0`, `cmax` that of `p1`, and `checked`
    // makes either the whole line. Equal values in the other order differ at most as 0 and -0,
    // which `checked` takes to the same ends.
    Ivl::checked(cmin(p0, p1), cmax(p1, p0))
}

impl Div for Ivl {
    type Output = Self;
    #[inline]
    fn div(self, b: Self) -> Self {
        let excludes_zero = b.lo > 0.0 || b.hi < 0.0;
        if !excludes_zero {
            return Self::whole();
        }
        self * Self::checked(1.0 / b.hi, 1.0 / b.lo)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The joint fast path must agree with widening each end separately, including
    /// reversed ends, a NaN on either side and pairs straddling the cutoff.
    #[test]
    fn checked_matches_separate_rounding_at_the_widening_cutoff() {
        let mut ends = vec![0.0, -0.0, f64::NAN];
        for x in [
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            WIDEN_TINY.next_down(),
            WIDEN_TINY,
            WIDEN_TINY.next_up(),
            1.0,
            f64::MAX,
            f64::INFINITY,
        ] {
            ends.extend([x, -x]);
        }
        for &a in &ends {
            for &b in &ends {
                let expected = if a.is_nan() || b.is_nan() {
                    Ivl::whole()
                } else {
                    let past = [a == f64::INFINITY, b == f64::NEG_INFINITY];
                    Ivl::new(
                        if past[0] { f64::MAX } else { round_down(a) },
                        if past[1] { f64::MIN } else { round_up(b) },
                    )
                };
                let actual = Ivl::checked(a, b);
                assert_eq!(actual.lo.to_bits(), expected.lo.to_bits(), "{a:?}, {b:?}");
                assert_eq!(actual.hi.to_bits(), expected.hi.to_bits(), "{a:?}, {b:?}");
            }
        }
    }

    /// A result past the largest double has that double as its near end, on either side and by
    /// every operation that rounds outward.
    #[test]
    fn a_result_past_the_largest_double_starts_at_it() {
        let (big, wide) = (Ivl::from(1.0e200), Ivl::new(1.0e200, 2.0e200));
        let (most, least) = (Ivl::from(f64::MAX), Ivl::from(1.0e-310));
        for (what, above, below) in [
            ("sum", most + most, -most + -most),
            ("difference", most - -most, -most - most),
            ("point product", big * wide, wide * -big),
            (
                "times_point",
                wide.times_point(1.0e200),
                wide.times_point(-1.0e200),
            ),
            ("product", wide * wide, -wide * wide),
            ("quotient", wide / least, wide / -least),
            ("square", wide.square(), -((-wide).square())),
            ("square_ulp", wide.square_ulp(), -((-wide).square_ulp())),
        ] {
            assert_eq!(above, Ivl::new(f64::MAX, f64::INFINITY), "{what}");
            assert_eq!(below, Ivl::new(f64::NEG_INFINITY, f64::MIN), "{what}");
        }
    }

    /// An operand that is infinite itself: a result with one value is `[f64::MAX, inf]`, its
    /// mirror, or holds 0, and one with none (`inf - inf`, `0 inf`, `inf / inf`) is the whole line.
    #[test]
    fn an_infinite_operand_gives_its_limit_or_the_whole_line() {
        let (inf, two) = (Ivl::from(f64::INFINITY), Ivl::new(2.0, 3.0));
        let above = Ivl::new(f64::MAX, f64::INFINITY);
        for (what, x) in [
            ("sum", two + inf),
            ("difference", inf - two),
            ("product", two * inf),
            ("product of two", -inf * -inf),
            ("times_point", inf.times_point(2.0)),
            ("quotient", inf / two),
            ("root", inf.sqrt()),
            ("square", (-inf).square()),
            ("square_ulp", (-inf).square_ulp()),
        ] {
            assert_eq!(x, above, "{what}");
        }
        for (what, x) in [
            ("sum", -inf + two),
            ("difference", two - inf),
            ("product", -two * inf),
            ("times_point", two.times_point(f64::NEG_INFINITY)),
            ("quotient", inf / -two),
        ] {
            assert_eq!(x, -above, "{what} below");
        }
        for d in [inf, -inf] {
            let x = two / d;
            assert!(x.lo <= 0.0 && x.hi >= 0.0 && x.mag() < 1e-299, "{x:?}");
        }
        let (zero, unit) = (Ivl::from(0.0), Ivl::new(0.0, 1.0));
        for (what, x) in [
            ("inf - inf", inf - inf),
            ("inf + -inf", inf + -inf),
            ("inf 0", inf * zero),
            ("0 inf", zero.times_point(f64::INFINITY)),
            ("inf times what holds 0", inf * unit),
            ("half a line times 0", Ivl::new(1.0, f64::INFINITY) * zero),
            ("inf / inf", inf / inf),
            ("inf / 0", inf / zero),
            ("root of -inf", (-inf).sqrt()),
        ] {
            assert_eq!(x, Ivl::whole(), "{what}");
        }
    }

    /// Only the end that overflowed is infinite where the other is a double: it still bounds.
    #[test]
    fn an_end_short_of_the_largest_double_still_bounds() {
        let x = Ivl::new(2.0, 1.0e200);
        for (y, least) in [(x * x, 4.0), (x.times_point(1.0e200), 2.0e200)] {
            assert!(y.lo <= least && y.lo > least * (1.0 - 1e-15), "{y:?}");
            assert_eq!(y.hi, f64::INFINITY);
        }
        let y = Ivl::new(2.0, f64::MAX) + Ivl::from(f64::MAX);
        assert!(y.lo > 0.9 * f64::MAX && y.lo < f64::MAX && y.hi == f64::INFINITY);
        // an infinite end of an operand stays one, and the other end its bound
        let y = Ivl::new(1.0, f64::INFINITY) + Ivl::from(1.0);
        assert!(y.lo < 2.0 && y.lo > 2.0 - 1e-15 && y.hi == f64::INFINITY);
    }

    /// The pin's `tight_root_and_norm_keep_extreme_magnitudes` (cad-geom interval/rounded.rs).
    #[test]
    fn tight_root_and_norm_keep_extreme_magnitudes() {
        assert_eq!(Ivl::from(0.0).sqrt_ulp(), Ivl::from(0.0));
        assert_eq!(Ivl::new(-2.0, -1.0).sqrt_ulp(), Ivl::whole());
        let min = f64::from_bits(1);
        let root = Ivl::from(min).sqrt_ulp();
        let exact = f64::from_bits(486_u64 << 52); // 2^-537
        assert!(root.lo <= exact && exact <= root.hi);
        for e in [423_u64, 1023, 1623] {
            let x = f64::from_bits(e << 52);
            let len = norm3_upper([3.0 * x, 4.0 * x, 0.0]);
            assert!(5.0 * x <= len && len < (5.0 + 1.0e-13) * x);
        }
        assert!(norm3_upper([min, 0.0, 0.0]) >= min);
        assert_eq!(norm3_upper([0.0; 3]), 0.0);
        assert_eq!(norm3_upper([f64::NAN, 1.0, 1.0]), f64::INFINITY);
    }

    /// A row of sums has the bits of its lanes' own operations: on ordinary numbers of every sign
    /// and order, and with zeros, tiny, huge and infinite numbers and NaN in a sum, a factor or a
    /// term, in any lane.
    #[test]
    fn a_row_of_products_added_has_the_bits_of_each() {
        let ends = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            0.3,
            -7.5e3,
            1.0e-16,
            1.0e-300,
            -1.0e-292,
            1.0e-160,
            1.0e160,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        let bits = |x: Ivl| [x.lo.to_bits(), x.hi.to_bits()];
        let mut rng = scx_base::hash::Rng::new(1855);
        let mut pick = |odd: bool| {
            let at = rng.next_u64() as usize;
            if odd {
                ends[at % ends.len()]
            } else {
                // an ordinary number, one in four a neighbour of another
                [0.75, -0.75, 1.5, -3.0e-4][at % 4] * (1.0 + rng.next_f64())
            }
        };
        for round in 0..40_000_u32 {
            // which of the seven intervals hold odd numbers: none in half of the rounds
            let odd = if round % 2 == 0 { 0 } else { round / 2 % 128 };
            let mut next = |k: u32| {
                let (a, b) = (pick(odd >> k & 1 == 1), pick(odd >> k & 1 == 1));
                // mostly in order, or a point
                match round / 2 % 5 {
                    0 => Ivl::new(a, b),
                    1 => Ivl::from(a),
                    _ => Ivl::new(a.min(b), a.max(b)),
                }
            };
            let sums = [next(0), next(1), next(2)];
            let (n, terms) = (next(3), [next(4), next(5), next(6)]);
            let mut row = sums;
            Ivl::add_products(&mut row, n, &terms);
            let mut points = sums;
            Ivl::add_times_points(&mut points, n, &terms.map(|t| t.lo));
            for i in 0..3 {
                let (sum, t) = (sums[i], terms[i]);
                assert_eq!(bits(row[i]), bits(sum + n * t), "{sum:?} + {n:?} * {t:?}");
                assert_eq!(bits(row[i]), bits(sum + t * n), "{sum:?} + {t:?} * {n:?}");
                let one = sum + n.times_point(t.lo);
                assert_eq!(bits(points[i]), bits(one), "{sum:?} + {n:?} * {}", t.lo);
            }
        }
    }

    /// A sum that is infinite of either sign, or next to it, gets what the operations give it,
    /// alone in its row or in any lane beside finite ones, in both forms.
    #[test]
    fn a_row_with_an_infinite_sum_has_the_bits_of_each() {
        fn check<const L: usize>(sums: [Ivl; L], n: Ivl, terms: [Ivl; L]) {
            let bits = |x: Ivl| [x.lo.to_bits(), x.hi.to_bits()];
            let (mut row, mut points) = (sums, sums);
            Ivl::add_products(&mut row, n, &terms);
            Ivl::add_times_points(&mut points, n, &terms.map(|t| t.lo));
            for i in 0..L {
                let (sum, t) = (sums[i], terms[i]);
                let (each, one) = (sum + n * t, sum + n.times_point(t.lo));
                assert_eq!(
                    bits(row[i]),
                    bits(each),
                    "{sum:?} + {n:?} * {t:?}, lane {i}"
                );
                assert_eq!(
                    bits(points[i]),
                    bits(one),
                    "{sum:?} + {n:?} * {}, lane {i}",
                    t.lo
                );
                assert!(!row[i].lo.is_nan() && !row[i].hi.is_nan(), "{:?}", row[i]);
                assert!(
                    !points[i].lo.is_nan() && !points[i].hi.is_nan(),
                    "{:?}",
                    points[i]
                );
            }
        }
        let (inf, max) = (f64::INFINITY, f64::MAX);
        let one = Ivl::from(1.0);
        let wide = [
            Ivl::from(inf),
            Ivl::from(-inf),
            Ivl::whole(),
            Ivl::new(1.0, inf),
            Ivl::new(-inf, 1.0),
            Ivl::from(max),
            Ivl::from(-max),
        ];
        for sum in wide {
            for n in [
                one,
                -one,
                Ivl::new(1.049e-16, 1.493e-16),
                Ivl::new(-0.5, 2.0),
            ] {
                check([sum], n, [one]);
                for lane in 0..3 {
                    let mut sums = [Ivl::from(0.5), Ivl::new(-3.0, -2.0), Ivl::new(7.0, 8.0)];
                    sums[lane] = sum;
                    check(sums, n, [one, Ivl::new(1.5, 1.75), Ivl::new(-2.0, 3.0)]);
                }
                check([sum; 3], n, [one; 3]);
            }
        }
    }

    // Include both signs and both neighbours of each cutoff. Exercise
    // points, reversed ends and products spanning zero as well.
    #[test]
    fn interval_products_match_four_products_across_the_normal_shortcut() {
        let mut ends = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        for p in [pow2(-480), pow2(480)] {
            for x in [p.next_down(), p, p.next_up()] {
                ends.extend([x, -x]);
            }
        }
        for &lo in &ends {
            for &hi in &ends {
                let a = Ivl::new(lo, hi);
                for &l in &ends {
                    for &h in &ends {
                        let b = Ivl::new(l, h);
                        let actual = a * b;
                        let expected = a.four_products(b);
                        assert_eq!(actual.lo.to_bits(), expected.lo.to_bits(), "{a:?} * {b:?}");
                        assert_eq!(actual.hi.to_bits(), expected.hi.to_bits(), "{a:?} * {b:?}");
                    }
                }
            }
        }
    }

    /// The product by the factors' signs is the four-product one bit for bit, on random and
    /// special ends (signed zeros, infinities, NaN, subnormals, overflow), ordered or not.
    #[test]
    fn the_sign_cases_give_the_four_products_bit_for_bit() {
        let mut pool = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE / 4.0,
            1e-300,
            -1e-300,
            1e-8,
            1e300,
            -1e300,
            f64::MAX,
            5e-324,
        ];
        let mut state = 0x2545_F491_4F6C_DD1D_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..24 {
            let m = (next() >> 11) as f64 / (1_u64 << 53) as f64 - 0.5;
            let e = (next() % 80) as i32 - 40;
            pool.push(m * crate::fmath::powi(2.0, e * 8));
        }
        let ivls: Vec<Ivl> = pool
            .iter()
            .flat_map(|&l| pool.iter().map(move |&h| Ivl { lo: l, hi: h }))
            .collect();
        let mut taken = 0_usize;
        for &a in &ivls {
            for &b in &ivls {
                let y = a.four_products(b);
                let x = a.general_product(b);
                assert!(
                    x.lo.to_bits() == y.lo.to_bits() && x.hi.to_bits() == y.hi.to_bits(),
                    "{a:?} * {b:?}: {x:?} against {y:?}"
                );
                taken += usize::from(a.signed_product(b).is_some());
            }
        }
        // Most pairs of this pool are finite and in order; the sign cases were met.
        assert!(taken > ivls.len() * ivls.len() / 8, "{taken}");
    }

    /// A product with a point factor is the four-product one bit for bit, on random and
    /// special ends (signed zeros, infinities, NaN, subnormals), the point on either side,
    /// and so is [`Ivl::times_point`] (a NaN point among them).
    #[test]
    fn a_point_factor_gives_the_general_product_bit_for_bit() {
        let specials = [
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE / 4.0,
            1e-300,
            -1e-300,
            1e300,
            -1e300,
            5e-324,
        ];
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut pool: Vec<f64> = specials.to_vec();
        for _ in 0..60 {
            let m = (next() >> 11) as f64 / (1_u64 << 53) as f64 - 0.5;
            let e = (next() % 80) as i32 - 40;
            pool.push(m * crate::fmath::powi(2.0, e * 8));
        }
        let same = |a: Ivl, b: Ivl| {
            let (x, y) = (a * b, a.four_products(b));
            assert!(
                x.lo.to_bits() == y.lo.to_bits() && x.hi.to_bits() == y.hi.to_bits(),
                "{a:?} * {b:?}: {x:?} against {y:?}"
            );
        };
        for &c in &pool {
            for &l in &pool {
                for &h in &pool {
                    let x = Ivl { lo: l, hi: h };
                    let pt = Ivl { lo: c, hi: c };
                    same(x, pt);
                    same(pt, x);
                    let (t, y) = (x.times_point(c), x.four_products(pt));
                    assert!(
                        t.lo.to_bits() == y.lo.to_bits() && t.hi.to_bits() == y.hi.to_bits(),
                        "{x:?} times {c:?}: {t:?} against {y:?}"
                    );
                }
            }
        }
    }

    /// The integer product is the floating one bit for bit, over every pair of binades
    /// whose product can be subnormal (random significands and signs, a fixed seed), on
    /// both sides of that window, and on the special values.
    #[test]
    fn the_product_is_the_floating_one_bit_for_bit() {
        let same = |a: f64, b: f64| {
            let (p, e) = (product(a, b), a * b);
            assert!(
                p.to_bits() == e.to_bits() || (p.is_nan() && e.is_nan()),
                "{a:e} * {b:e}: {p:e} against {e:e}"
            );
        };
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for ea in (1_u64..1030).step_by(7) {
            for d in 960_u64..1030 {
                let Some(eb) = d.checked_sub(ea).filter(|&e| (1..0x7ff).contains(&e)) else {
                    continue;
                };
                for _ in 0..40 {
                    let a = f64::from_bits((next() & (1 << 63)) | (ea << 52) | (next() >> 12));
                    let b = f64::from_bits((next() & (1 << 63)) | (eb << 52) | (next() >> 12));
                    same(a, b);
                }
                // exact powers of two and all-ones significands: the ties and the edges
                same(f64::from_bits(ea << 52), f64::from_bits(eb << 52));
                same(
                    f64::from_bits((ea << 52) | ((1 << 52) - 1)),
                    f64::from_bits((eb << 52) | ((1 << 52) - 1)),
                );
                same(
                    f64::from_bits((ea << 52) | (1 << 51)),
                    f64::from_bits((eb << 52) | 1),
                );
            }
        }
        for (a, b) in [
            (0.0, 1.0e-300),
            (-0.0, 3.0),
            (f64::MIN_POSITIVE, 0.5),
            (f64::MIN_POSITIVE / 8.0, 3.0),
            (1.0e-300, 1.0e-10),
            (-1.0e-300, 1.0e-300),
            (f64::INFINITY, 1.0e-300),
            (f64::NAN, 1.0),
            (1.0e-160, 1.0e-160),
        ] {
            same(a, b);
            same(b, a);
        }
    }

    /// The integer widening is the floating expression bit for bit: over every binade
    /// from the least normal number to past the threshold (random significands, a fixed
    /// seed), at the ends, and on the special values.
    #[test]
    fn the_widening_is_the_expression_bit_for_bit() {
        let expr = |x: f64| x.abs() * WIDEN_REL + WIDEN_ABS;
        let same = |x: f64| {
            let (w, e) = (widening(x), expr(x));
            assert!(
                w.to_bits() == e.to_bits() || (w.is_nan() && e.is_nan()),
                "{x:e}: {w:e} against {e:e}"
            );
        };
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        // biased exponents 1 (the least normal binade) to 60 (about 1e-290)
        for e in 1_u64..=60 {
            for _ in 0..20_000 {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                let x = f64::from_bits((e << 52) | (seed & ((1 << 52) - 1)));
                same(x);
                same(-x);
            }
            same(f64::from_bits(e << 52));
            same(f64::from_bits((e << 52) | ((1 << 52) - 1)));
        }
        for x in [
            0.0,
            -0.0,
            f64::MIN_POSITIVE,
            f64::MIN_POSITIVE / 4.0,
            f64::from_bits(1),
            f64::from_bits((1 << 52) - 1),
            1.0e-310,
            -3.0e-320,
            WIDEN_TINY,
            f64::from_bits(WIDEN_TINY.to_bits() - 1),
            1.0e-300,
            -1.0e-300,
            1.0,
            f64::INFINITY,
            f64::NAN,
        ] {
            same(x);
        }
    }

    /// The scaled widening is the integer one and the expression bit for bit where it
    /// answers, and refuses only a product on a half-integer of the subnormal grid: on
    /// every subnormal binade and every binade under the threshold (random significands, a
    /// fixed seed), and densely at both roundings' boundaries, where a double rounding would
    /// show: the doubles nearest each product `m + 1/2` (the first rounding's ties) and each
    /// product `(2k + 1) 2^24` (the second's, a half of 1e-300's grid), eight either side.
    #[test]
    fn the_scaled_widening_is_the_expression_bit_for_bit() {
        let expr = |x: f64| x * WIDEN_REL + WIDEN_ABS;
        let mut ties = 0_usize;
        let mut check = |a: f64| {
            if !(a > 0.0 && a < WIDEN_TINY) {
                return;
            }
            let e = expr(a);
            let s = widening_scaled(a);
            assert_eq!(s.to_bits(), e.to_bits(), "{a:e}: {s:e} against {e:e}");
            assert_eq!(widening(a).to_bits(), e.to_bits(), "{a:e}");
            // a half-integer product, as rounded to 53 bits
            if ((a * TWO_600) * WIDEN_REL_S).fract() == 0.5 {
                ties += 1;
            }
        };
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        // biased exponents 0 (subnormal) to the threshold's (about 9e-293: 52)
        let top = WIDEN_TINY.to_bits() >> 52;
        for e in 0..=top {
            for _ in 0..20_000 {
                check(f64::from_bits((e << 52) | (next() & ((1 << 52) - 1))));
            }
            check(f64::from_bits(e << 52));
            check(f64::from_bits((e << 52) | ((1 << 52) - 1)));
        }
        for bits in 1..4096 {
            check(f64::from_bits(bits));
        }
        // the doubles nearest a product `target` (in units of 2^-1074), eight either side
        let around = |target: f64, check: &mut dyn FnMut(f64)| {
            let a = (target / WIDEN_REL_S) * pow2(-600);
            let b = a.to_bits();
            for d in 0..=16 {
                check(f64::from_bits((b + d).saturating_sub(8)));
            }
        };
        let limit = (WIDEN_TINY * TWO_600) * WIDEN_REL_S;
        // products from 2^-2 to the threshold's, 64 targets in each binade, plus the
        // ends near the hot 1e-300 to 1e-290
        let mut targets = Vec::new();
        let mut lo = 0.25_f64;
        while lo < limit {
            for _ in 0..64 {
                let m = (lo + (next() >> 11) as f64 * lo / (1_u64 << 53) as f64).floor();
                targets.push(m + 0.5);
                let k = (m / f64::from(1_u32 << 25)).floor();
                targets.push((2.0 * k + 1.0) * f64::from(1_u32 << 24));
            }
            lo *= 2.0;
        }
        for x in [1.0e-300, 2.0e-300, 3.0e-300, 1.0e-299, 1.0e-295, 1.0e-290] {
            let m = ((x * TWO_600) * WIDEN_REL_S).floor();
            for j in 0..256 {
                targets.push(m + f64::from(j) + 0.5);
            }
        }
        for t in targets {
            if t < limit {
                around(t, &mut check);
            }
        }
        assert!(ties > 0, "no product met a tie");
    }

    #[test]
    fn operations_enclose_their_exact_results() {
        let a = Ivl::new(1.0, 2.0);
        let b = Ivl::new(-3.0, 0.5);
        let s = a + b;
        assert!(s.lo < -2.0 && s.hi > 2.5);
        let d = a - b;
        assert!(d.lo < 0.5 && d.hi > 5.0);
        let m = a * b;
        assert!(m.lo < -6.0 && m.hi > 1.0);
        assert!(m.lo > -6.0 - 1e-14 && m.hi < 1.0 + 1e-14);
        // 1 / 3 is not a double: the quotient's interval straddles it
        let q = Ivl::from(1.0) / Ivl::from(3.0);
        assert!(q.lo < 1.0 / 3.0 && q.hi > 1.0 / 3.0);
        assert!(q.is_positive());
    }

    #[test]
    fn undefined_results_are_the_whole_line() {
        assert_eq!(Ivl::from(1.0) / Ivl::new(-1.0, 1.0), Ivl::whole());
        assert_eq!(Ivl::new(-2.0, -1.0).sqrt(), Ivl::whole());
        assert_eq!(Ivl::whole() * Ivl::from(0.0), Ivl::whole());
        assert_eq!(Ivl::from(f64::NAN) + Ivl::from(1.0), Ivl::whole());
        // a NaN in the first product is kept by std::min and caught by sm_Checked
        assert_eq!(Ivl::new(f64::NAN, 1.0) * Ivl::from(2.0), Ivl::whole());
    }

    #[test]
    fn ulp_operations_enclose_one_ulp_outward_and_keep_exact_identities() {
        // 0.1 + 0.2 rounds to 0.30000000000000004; the exact sum of the two doubles is
        // within one ulp of it
        let s = Ivl::from(0.1).add_ulp(Ivl::from(0.2));
        let r: f64 = 0.1 + 0.2;
        assert_eq!(s.hi, f64::from_bits(r.to_bits() + 1));
        assert_eq!(s.lo, f64::from_bits(r.to_bits() - 1));
        let q = Ivl::from(1.0).div_ulp(Ivl::from(3.0));
        assert!(q.lo < 1.0 / 3.0 && q.hi > 1.0 / 3.0);
        assert_eq!(Ivl::from(1.0).div_ulp(Ivl::new(-1.0, 1.0)), Ivl::whole());
        let m = Ivl::new(1.0, 2.0).mul_ulp(Ivl::new(-3.0, 0.5));
        assert!(m.lo < -6.0 && m.hi > 1.0 && m.lo > -6.0 - 1e-14 && m.hi < 1.0 + 1e-14);
        // exact identities stay exact
        let x = Ivl::new(0.3, 0.7);
        assert_eq!(x.add_ulp(Ivl::from(0.0)), x);
        assert_eq!(x.mul_ulp(Ivl::from(1.0)), x);
        assert_eq!(x.mul_ulp(Ivl::from(0.0)), Ivl::from(0.0));
        assert_eq!(x.div_ulp(Ivl::from(1.0)), x);
        assert_eq!(Ivl::from(0.3).sub_ulp(Ivl::from(0.3)), Ivl::from(0.0));
        assert_eq!(Ivl::from(0.3).div_ulp(Ivl::from(0.3)), Ivl::from(1.0));
        // a wide interval minus itself holds every difference of its numbers
        let d = x.sub_ulp(x);
        assert!(d.lo < 0.3 - 0.7 && d.hi > 0.7 - 0.3);
        // not finite: the whole line, even times an exact 0
        assert_eq!(Ivl::whole().mul_ulp(Ivl::from(0.0)), Ivl::whole());
        assert_eq!(
            Ivl::from(f64::MAX).add_ulp(Ivl::from(f64::MAX)),
            Ivl::whole()
        );
        assert_eq!((-0.0_f64).next_up(), f64::from_bits(1));
        assert_eq!((-f64::from_bits(1)).next_up(), -0.0);
        assert_eq!(f64::MAX.next_up(), f64::INFINITY);
    }

    /// A square is tight across 0, where the product of an interval with itself is not, and
    /// encloses its ends' squares; what is undefined stays unbounded.
    #[test]
    fn a_square_is_never_below_zero() {
        let s = Ivl::new(-4.0, 2.0).square();
        assert!(s.lo == 0.0 && s.hi >= 16.0 && s.hi < 16.0 + 1e-14);
        for x in [Ivl::new(2.0, 3.0), Ivl::new(-3.0, -2.0)] {
            let s = x.square();
            assert!(s.lo <= 4.0 && s.lo > 4.0 - 1e-14 && s.hi >= 9.0 && s.hi < 9.0 + 1e-14);
        }
        // past the largest double there is no upper end, and the lower one still bounds it
        let far = Ivl::new(1.4e154, 1.0e200).square();
        assert_eq!(far, Ivl::new(f64::MAX, f64::INFINITY));
        for x in [
            Ivl::new(1.0, f64::NAN),
            Ivl::new(f64::NAN, 1.0),
            Ivl::new(2.0, 1.0),
        ] {
            assert_eq!(x.square(), Ivl::whole());
            assert_eq!(x.square_ulp(), Ivl::whole());
        }
    }

    /// An infinite end leaves the other end's bound standing, in both roundings.
    #[test]
    fn a_square_keeps_the_end_it_knows() {
        let inf = f64::INFINITY;
        for square in [Ivl::square, Ivl::square_ulp] {
            assert_eq!(square(Ivl::whole()), Ivl::new(0.0, inf));
            assert_eq!(square(Ivl::new(-2.0, inf)), Ivl::new(0.0, inf));
            for x in [Ivl::new(3.0, inf), Ivl::new(-inf, -3.0)] {
                let s = square(x);
                assert!(s.lo <= 9.0 && s.lo > 9.0 - 1e-14 && s.hi == inf, "{s:?}");
            }
        }
        // only the larger square passes the largest double
        let s = Ivl::new(3.0, 1.0e200).square_ulp();
        assert_eq!(s, Ivl::new(9.0_f64.next_down(), inf));
    }

    /// One ulp each way, but at ends whose square is exact without a look at its error.
    #[test]
    fn a_square_by_the_ulp_is_one_ulp_out_and_exact_at_0_and_1() {
        let (least, most) = (0.3_f64 * 0.3, 0.7_f64 * 0.7);
        let want = Ivl::new(least.next_down(), most.next_up());
        assert_eq!(Ivl::new(0.3, 0.7).square_ulp(), want);
        assert_eq!(Ivl::new(-0.7, -0.3).square_ulp(), want);
        assert_eq!(
            Ivl::new(-0.3, 0.7).square_ulp(),
            Ivl::new(0.0, most.next_up())
        );
        assert_eq!(Ivl::from(0.0).square_ulp(), Ivl::from(0.0));
        assert_eq!(Ivl::from(-0.0).square_ulp(), Ivl::from(0.0));
        assert_eq!(Ivl::from(-1.0).square_ulp(), Ivl::from(1.0));
        assert_eq!(Ivl::new(-1.0, 0.5).square_ulp(), Ivl::new(0.0, 1.0));
        // 2^-600 squared is 2^-1200, which rounds to 0: still inside
        let tiny = Ivl::from(crate::fmath::powi(2.0, -600)).square_ulp();
        assert_eq!(tiny, Ivl::new(0.0, f64::from_bits(1)));
    }

    /// Both squares hold the exact squares of both ends (in integers, no rounding), and the one
    /// by the ulp lies inside the other.
    #[test]
    fn squares_hold_the_exact_ones() {
        use core::cmp::Ordering::{Greater, Less};
        let mut seed = 0x2545_F491_4F6C_DD1D_u64;
        for i in 0..60_000_u64 {
            let mut end = || {
                let (bits, k) = (xorshift(&mut seed), xorshift(&mut seed) >> 20);
                // exponents over a wide range, and near 1 with few bits
                let (e, f) = if i % 2 == 0 {
                    (k % 900, bits >> 12)
                } else {
                    (449 + k % 3, (bits & 7) << 49)
                };
                f64::from_bits((bits & (1 << 63)) | ((1023 - 450 + e) << 52) | f)
            };
            let (a, b) = (end(), end());
            let x = if i % 5 == 0 {
                Ivl::from(a)
            } else {
                Ivl::new(a.min(b), a.max(b))
            };
            let (wide, ulp) = (x.square(), x.square_ulp());
            assert!(wide.lo <= ulp.lo && ulp.hi <= wide.hi, "{x:?}");
            let (least, most) = (x.mig(), x.mag());
            for s in [wide, ulp] {
                if least == 0.0 {
                    assert_eq!(s.lo, 0.0, "{x:?}");
                } else {
                    assert_ne!(against_exact_product(s.lo, least, least), Greater, "{x:?}");
                }
                assert_ne!(against_exact_product(s.hi, most, most), Less, "{x:?}");
            }
        }
    }

    #[test]
    fn a_difference_includes_its_low_bits() {
        let big = crate::fmath::powi(2., 54);
        assert_eq!(Ivl::difference(big, 1.), Ivl::new(big.next_down(), big));
        assert_eq!(Ivl::difference(1., big), Ivl::new(-big, (-big).next_up()));
        assert_eq!(Ivl::difference(big, 0.), Ivl::from(big));
        assert_eq!(Ivl::difference(f64::MAX, -f64::MAX), Ivl::whole());
        assert_eq!(
            Ivl::difference(f64::MAX, -1.),
            Ivl::new(f64::MAX, f64::INFINITY)
        );
        // Just below a power of two the neighbour is half as far away.
        let small = crate::fmath::powi(2., -54);
        assert_eq!(Ivl::difference(1., small), Ivl::new(1_f64.next_down(), 1.));
        // Differences of subnormals are exact.
        let min = f64::from_bits(1);
        assert_eq!(Ivl::difference(3. * min, min), Ivl::from(2. * min));
        assert_eq!(Ivl::difference(f64::INFINITY, 1.), Ivl::whole());
        assert_eq!(Ivl::difference(f64::NAN, 1.), Ivl::whole());
    }

    #[test]
    fn minimum_selects_endpoints_independently() {
        let a = Ivl::new(-1., 4.);
        assert_eq!(a.pointwise_min(Ivl::new(1., 2.)), Ivl::new(-1., 2.));
        assert_eq!(a.pointwise_min(Ivl::from(f64::INFINITY)), a);
        assert_eq!(a.pointwise_min(Ivl::new(8., 9.)), a);
    }

    #[test]
    fn sqrt_mag_mid_hull() {
        let r = Ivl::new(-1.0, 4.0).sqrt();
        assert!(r.lo < 0.0 && r.lo > -1e-299 && r.hi > 2.0 && r.hi < 2.0 + 1e-15);
        assert_eq!(Ivl::new(-3.0, 2.0).mag(), 3.0);
        assert_eq!(Ivl::new(-3.0, 2.0).mid(), -0.5);
        assert_eq!(
            Ivl::new(0.0, 1.0).hull(Ivl::new(-1.0, 0.5)),
            Ivl::new(-1.0, 1.0)
        );
    }

    /// Row PF2067: the one-ulp outward operations enclose a true value that rounds away. A
    /// product or quotient that underflows to 0 keeps the true value (2^-1200, its sign
    /// either way) strictly inside a widened interval about 0; a sum or product that
    /// overflows is the whole line, which holds the true value past `f64::MAX`.
    #[test]
    fn the_ulp_operations_enclose_what_rounds_to_zero_or_overflows() {
        let tiny = Ivl::from(crate::fmath::powi(2.0, -600));
        let huge = Ivl::from(crate::fmath::powi(2.0, 600));
        let holds_zero_side = |x: Ivl, positive: bool| {
            if positive {
                x.lo <= 0.0 && x.hi > 0.0
            } else {
                x.lo < 0.0 && x.hi >= 0.0
            }
        };
        let neg_tiny = Ivl::from(-crate::fmath::powi(2.0, -600));
        // 2^-600 * 2^-600 = 2^-1200, below the least subnormal: the product rounds to 0
        assert!(
            holds_zero_side(tiny.mul_ulp(tiny), true),
            "{:?}",
            tiny.mul_ulp(tiny)
        );
        assert!(holds_zero_side(neg_tiny.mul_ulp(tiny), false));
        assert!(holds_zero_side(tiny.mul_ulp(neg_tiny), false));
        assert!(holds_zero_side(neg_tiny.mul_ulp(neg_tiny), true));
        // 2^-600 / 2^600 = 2^-1200 too
        assert!(
            holds_zero_side(tiny.div_ulp(huge), true),
            "{:?}",
            tiny.div_ulp(huge)
        );
        assert!(holds_zero_side(neg_tiny.div_ulp(huge), false));
        let max = Ivl::from(f64::MAX);
        let whole = Ivl::whole();
        // f64::MAX + f64::MAX, -f64::MAX * 2 and f64::MAX / 0.5 overflow
        assert_eq!(max.add_ulp(max), whole);
        assert_eq!(Ivl::from(-f64::MAX).add_ulp(Ivl::from(-f64::MAX)), whole);
        assert_eq!(Ivl::from(-f64::MAX).mul_ulp(Ivl::from(2.0)), whole);
        assert_eq!(max.mul_ulp(max), whole);
        assert_eq!(max.div_ulp(Ivl::from(0.5)), whole);
        // an interval reaching f64::MAX overflows only at that end, and is still the whole
        // line, never a bound that excludes the true sum
        let reach = Ivl::new(1.0, f64::MAX);
        assert_eq!(reach.add_ulp(reach), whole);
    }

    /// The integer significand and the exponent of a positive finite `x`:
    /// `x = m 2^(e - 1075)` (a subnormal `x` has no hidden bit and `e = 1`).
    fn significand_exponent(x: f64) -> (u64, u64) {
        let bits = x.to_bits();
        let e = (bits >> 52) & 0x7ff;
        let f = bits & ((1 << 52) - 1);
        if e == 0 { (f, 1) } else { (f | (1 << 52), e) }
    }

    /// Whether `|v|` is over the exact `|x y|` (`Greater`), all three normal.
    fn against_exact_product(v: f64, x: f64, y: f64) -> core::cmp::Ordering {
        let ((mv, ev), (mx, ex), (my, ey)) = (
            significand_exponent(v),
            significand_exponent(x),
            significand_exponent(y),
        );
        // `m 2^e` with the leading bit of `m` moved to bit 127; an exponent of a double is
        // its field less 1075, twice for the product
        let top = |m: u128, e: i64| {
            let z = m.leading_zeros();
            (e - i64::from(z), m << z)
        };
        let field = |e: u64| i64::try_from(e).unwrap();
        top(u128::from(mv), field(ev) + 1075)
            .cmp(&top(u128::from(mx) * u128::from(my), field(ex) + field(ey)))
    }

    /// Random products of the range formed directly: the bits of the four products, and both
    /// ends strictly outside all four exact ones (in integers, no rounding), for intervals in
    /// order and reversed, points, and ends of one magnitude (ties).
    #[test]
    fn direct_products_hold_the_exact_ones() {
        use core::cmp::Ordering::{Greater, Less};
        let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
        for i in 0..60_000_u64 {
            // Exponents over the whole range, at its two ends, and near 1 with few bits.
            let mut end = || {
                let (bits, k) = (xorshift(&mut seed), xorshift(&mut seed) >> 20);
                let e = match i % 4 {
                    0 => k % 960,
                    1 => k % 2,
                    2 => 958 + k % 2,
                    _ => 479 + k % 3,
                };
                let f = if i % 4 == 3 {
                    (bits & 7) << 49
                } else {
                    bits >> 12
                };
                f64::from_bits((bits & (1 << 63)) | ((1023 - 480 + e) << 52) | f)
            };
            let (a, mut b) = (Ivl::new(end(), end()), Ivl::new(end(), end()));
            match i / 4 % 8 {
                0 => b.hi = b.lo,
                1 => b = a,
                2 => b = Ivl::new(-a.hi, -a.lo),
                _ => {}
            }
            let (x, y) = (a * b, a.four_products(b));
            assert_eq!(x.lo.to_bits(), y.lo.to_bits(), "{a:?} * {b:?}");
            assert_eq!(x.hi.to_bits(), y.hi.to_bits(), "{a:?} * {b:?}");
            for (p, q) in [(a.lo, b.lo), (a.lo, b.hi), (a.hi, b.lo), (a.hi, b.hi)] {
                // The end on the product's own side of 0 decides; the other has the other
                // sign or is nearer 0.
                let (far, near) = if (p < 0.0) == (q < 0.0) {
                    (x.hi, x.lo)
                } else {
                    (-x.lo, -x.hi)
                };
                assert!(far > 0.0, "{a:?} * {b:?}: {x:?}");
                assert_eq!(against_exact_product(far, p, q), Greater, "{a:?} * {b:?}");
                assert!(
                    near < 0.0 || against_exact_product(near, p, q) == Less,
                    "{a:?} * {b:?}: {x:?}"
                );
            }
        }
    }

    // The two tests below are SolidCraft's `solidcore/crates/solidcore/src/rounded.rs`
    // tests of the same names (batch D5 of the test delta, PF5057).

    /// The inverse of an odd `m` modulo `2^64` (Newton's iteration, each step doubling the
    /// bits that are right, from 3).
    fn inverse_odd(m: u64) -> u64 {
        let mut x = m;
        for _ in 0..6 {
            x = x.wrapping_mul(2_u64.wrapping_sub(m.wrapping_mul(x)));
        }
        x
    }

    fn xorshift(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    /// The widening is the expression bit for bit where its rounding is hardest: products
    /// `a WIDEN_REL` that lie on a half unit of the subnormal grid, or a few units of their
    /// last place beside one, and subnormal products whose sum with `WIDEN_ABS` lies on a
    /// half unit of its last place, or beside one.
    #[test]
    fn the_widening_rounds_its_ties_as_the_expression_does() {
        let expr = |x: f64| x * WIDEN_REL + WIDEN_ABS;
        let mut seed = 0x51f1_5eed_0bad_cafe_u64;
        let (mc, ec) = significand_exponent(WIDEN_REL);
        let twos = mc.trailing_zeros();
        let inv = inverse_odd(mc >> twos);
        let mut met = 0;
        // first rounding: a ma mc 2^(ea + ec - 1076) units, a tie where the last
        // sh = 1076 - ea - ec bits of ma mc are 1 then 0s (ma below 2^53 reaches sh <= 52)
        for ea in 1_u64..60 {
            let Some(sh) = 1076_u64
                .checked_sub(ea + ec)
                .filter(|&s| s > u64::from(twos) + 1 && s <= 52)
            else {
                continue;
            };
            let sh_odd = sh - u64::from(twos);
            for delta in [-2_i64, -1, 0, 1, 2] {
                for _ in 0..200 {
                    let half = 1_u64 << (sh - 1);
                    let want = half.wrapping_add_signed(delta << twos) >> twos;
                    let low = want.wrapping_mul(inv) & ((1 << sh_odd) - 1);
                    let high = xorshift(&mut seed) & ((1 << 52) - 1) & !((1 << sh_odd) - 1);
                    let ma = (1 << 52) | high | low;
                    let a = f64::from_bits((ea << 52) | (ma & ((1 << 52) - 1)));
                    if (u128::from(ma) * u128::from(mc)) & ((1 << sh) - 1) == u128::from(half) {
                        met += 1;
                    }
                    let (w, e) = (widening(a), expr(a));
                    assert_eq!(w.to_bits(), e.to_bits(), "{a:e}: {w:e} against {e:e}");
                }
            }
        }
        assert!(met > 0, "no product met a tie of the first rounding");
        // second rounding: n units of 2^-1074 against WIDEN_ABS's last place, 2^(ef - 1075),
        // a tie where the last ef - 1 bits of n are 1 then 0s
        let (_, ef) = significand_exponent(WIDEN_ABS);
        let sh2 = ef - 1;
        let mut met = 0;
        for delta in [-1_i64, 0, 1] {
            for _ in 0..2_000 {
                let above = xorshift(&mut seed) % (1 << (51 - sh2));
                let n = ((above << sh2) | (1 << (sh2 - 1))).wrapping_add_signed(delta);
                // a with a WIDEN_REL closest to n units, worked out on scaled numbers
                #[allow(clippy::cast_precision_loss)]
                let a = (n as f64 * pow2(-474) / WIDEN_REL) * pow2(-600);
                for a in [
                    a,
                    f64::from_bits(a.to_bits() + 1),
                    f64::from_bits(a.to_bits() - 1),
                ] {
                    if (a * WIDEN_REL).to_bits() & ((1 << sh2) - 1) == 1 << (sh2 - 1) {
                        met += 1;
                    }
                    let (w, e) = (widening(a), expr(a));
                    assert_eq!(w.to_bits(), e.to_bits(), "{a:e}: {w:e} against {e:e}");
                }
            }
        }
        assert!(met > 0, "no product met a tie of the second rounding");
    }

    /// The product is the floating one bit for bit where its rounding to the subnormal grid
    /// is hardest: exact products on a half unit of the grid, and the nearest products on
    /// either side of one that the factors' significands can make, with every sign.
    #[test]
    fn the_product_rounds_its_ties_as_the_floating_one_does() {
        let mut seed = 0x7e57_ab1e_d00d_f00d_u64;
        let mut met = 0;
        // ma mb 2^(ea + eb - 1076) units of 2^-1074: sh = 1076 - ea - eb from 53 (ea + eb =
        // 1023) up; ma = 2^v oa with v = sh - 50 so that mb's last 50 bits are solved for
        for sh in 53_u64..=101 {
            let v = sh - 50;
            for delta in [-1_i64, 0, 1] {
                for _ in 0..100 {
                    let above_v = xorshift(&mut seed) & ((1 << 52) - 1) & !((1 << (v + 1)) - 1);
                    let ma = (1 << 52) | above_v | (1 << v);
                    let oa = ma >> v;
                    let half = 1_u128 << (sh - 1);
                    let want = (half as i128 + i128::from(delta) * (1_i128 << v)) as u128;
                    let want = u64::try_from((want >> v) & ((1 << 50) - 1)).unwrap_or(0);
                    let low = want.wrapping_mul(inverse_odd(oa)) & ((1 << 50) - 1);
                    let high = xorshift(&mut seed) & ((1 << 52) - 1) & !((1 << 50) - 1);
                    let mb = (1 << 52) | high | low;
                    if (u128::from(ma) * u128::from(mb)) & ((1 << sh) - 1) == half {
                        met += 1;
                    }
                    let sum = 1076 - sh;
                    let ea = 1 + xorshift(&mut seed) % (sum - 1);
                    let eb = sum - ea;
                    for signs in 0..4_u64 {
                        let a = f64::from_bits(
                            ((signs & 1) << 63) | (ea << 52) | (ma & ((1 << 52) - 1)),
                        );
                        let b = f64::from_bits(
                            ((signs >> 1) << 63) | (eb << 52) | (mb & ((1 << 52) - 1)),
                        );
                        let (p, e) = (product(a, b), a * b);
                        assert_eq!(
                            p.to_bits(),
                            e.to_bits(),
                            "{a:e} * {b:e}: {p:e} against {e:e}"
                        );
                    }
                }
            }
        }
        assert!(met > 0, "no product met a tie");
    }

    #[test]
    fn two_intervals_meet_in_their_common_part_or_not_at_all() {
        let a = Ivl::new(0.0, 2.0);
        for (b, common) in [
            (Ivl::new(1.0, 3.0), Some(Ivl::new(1.0, 2.0))),
            (Ivl::new(2.0, 3.0), Some(Ivl::new(2.0, 2.0))),
            (Ivl::new(-1.0, 5.0), Some(a)),
            (Ivl::new(2.5, 3.0), None),
            (Ivl::new(f64::NAN, f64::NAN), Some(a)),
        ] {
            assert_eq!(a.meet(b), common, "{b:?}");
            assert_eq!(a.narrowed(b), common.unwrap_or(a), "{b:?}");
        }
    }
}
