// Written for solidcorex. Apache-2.0.
//! Exact sums and products of doubles held as expansions (Shewchuk, "Adaptive Precision
//! Floating-Point Arithmetic and Fast Robust Geometric Predicates", 1997): a value is the
//! exact sum of nonoverlapping terms, smallest first, with zeros dropped (zero is the empty
//! expansion).
//!
//! A term is a double's significand with an exponent of its own (`m * 2^e`, `1 <= |m| < 2`),
//! so nothing overflows or underflows: the doubles `1e300` and `5e-324` and their products
//! of any degree are exact. The error-free transformations of [`crate::eft`] act on the
//! significands, brought to one frame where they are exact; two terms more than `2^1100`
//! apart cannot overlap and are left as they are, which is what an unbounded-exponent
//! `two_sum` returns for them.

use crate::eft;
use crate::interval::Ivl;
use crate::vector3d::{Point3, Vec3};
use scx_fmath::internal as dd;

/// `m * 2^e`, with `1 <= |m| < 2`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Term {
    m: f64,
    e: i32,
}

/// `x * 2^e` as a term, `None` for zero (`x` finite).
fn term(x: f64, e: i32) -> Option<Term> {
    if x == 0.0 {
        return None;
    }
    let ex = dd::exponent(x);
    // Scaling to [1, 2) is exact, from a normal or a subnormal x.
    Some(Term {
        m: dd::scale(x, -ex),
        e: e + ex,
    })
}

impl Term {
    /// Whether `|self| < |other|`.
    fn below(self, other: Term) -> bool {
        (self.e, self.m.abs()) < (other.e, other.m.abs())
    }
}

/// `a + b` as the rounded sum and its exact error, as `eft::two_sum` would give with an
/// unbounded exponent.
fn two_sum(a: Option<Term>, b: Option<Term>) -> (Option<Term>, Option<Term>) {
    let (Some(a), Some(b)) = (a, b) else {
        return (a.or(b), None);
    };
    let (big, small) = if a.below(b) { (b, a) } else { (a, b) };
    let gap = big.e - small.e;
    if gap > 1100 {
        return (Some(big), Some(small));
    }
    // A frame where both significands are normal doubles (big near 2^500, small at least
    // 2^-600), so the transformation is exact.
    let f = big.e - 500;
    let (s, r) = eft::two_sum(dd::scale(big.m, 500), dd::scale(small.m, 500 - gap));
    (term(s, f), term(r, f))
}

/// `a * b` as the rounded product and its exact error.
fn two_prod(a: Term, b: Term) -> (Option<Term>, Option<Term>) {
    let (p, r) = eft::two_prod(a.m, b.m);
    (term(p, a.e + b.e), term(r, a.e + b.e))
}

/// An exact value: the sum of its terms, nonoverlapping, in increasing magnitude.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Expansion(Vec<Term>);

impl Expansion {
    /// The finite double `x`, exactly.
    #[must_use]
    pub fn of(x: f64) -> Self {
        Expansion(term(x, 0).into_iter().collect())
    }

    /// `x - y` for finite doubles, exactly.
    #[must_use]
    pub fn difference(x: f64, y: f64) -> Self {
        let (s, e) = two_sum(term(x, 0), term(-y, 0));
        Expansion(e.into_iter().chain(s).collect())
    }

    /// `self + other`, exactly (Shewchuk's linear expansion sum, with zeros dropped).
    #[must_use]
    pub fn add(&self, other: &Expansion) -> Expansion {
        self.combine(other, false)
    }

    fn combine(&self, other: &Expansion, subtract: bool) -> Expansion {
        // perf: feed the sum in magnitude order without materialising the
        // merged list. As before, take the right term first at a tie.
        let mut a = self.0.iter().copied().peekable();
        // Negation leaves all magnitudes in place.
        let mut b = other
            .0
            .iter()
            .map(|&t| if subtract { Term { m: -t.m, ..t } } else { t })
            .peekable();
        let mut it = core::iter::from_fn(|| match (a.peek(), b.peek()) {
            (Some(x), Some(y)) if x.below(*y) => a.next(),
            (_, Some(_)) => b.next(),
            _ => a.next(),
        });
        let Some(g0) = it.next() else {
            return Expansion::default();
        };
        let Some(g1) = it.next() else {
            return Expansion(vec![g0]);
        };
        let mut h = Vec::with_capacity(self.0.len() + other.0.len());
        let (mut big, mut small) = two_sum(Some(g1), Some(g0));
        for gi in it {
            let (r, h0) = two_sum(Some(gi), small);
            h.extend(h0);
            (big, small) = two_sum(big, r);
        }
        h.extend(small);
        h.extend(big);
        Expansion(h)
    }

    /// `-self`, exactly.
    #[must_use]
    pub fn neg(&self) -> Expansion {
        Expansion(self.0.iter().map(|t| Term { m: -t.m, e: t.e }).collect())
    }

    /// `self - other`, exactly.
    #[must_use]
    pub fn sub(&self, other: &Expansion) -> Expansion {
        self.combine(other, true)
    }

    /// `self * 2^k`, exactly.
    pub(crate) fn pow2(&self, k: i32) -> Expansion {
        Expansion(self.0.iter().map(|t| Term { m: t.m, e: t.e + k }).collect())
    }

    /// `|self|`.
    pub(crate) fn abs(&self) -> Expansion {
        if self.sign() < 0 {
            self.neg()
        } else {
            self.clone()
        }
    }

    /// `self * b`, exactly (Shewchuk's scale expansion, with zeros dropped).
    fn scale(&self, b: Term) -> Expansion {
        let mut h = Vec::with_capacity(2 * self.0.len());
        let mut it = self.0.iter();
        let Some(&e0) = it.next() else {
            return Expansion(h);
        };
        let (mut q, h0) = two_prod(e0, b);
        h.extend(h0);
        for &e in it {
            let (p1, p0) = two_prod(e, b);
            let (sum, h1) = two_sum(q, p0);
            h.extend(h1);
            let (nq, h2) = two_sum(p1, sum);
            h.extend(h2);
            q = nq;
        }
        h.extend(q);
        Expansion(h)
    }

    /// `self * other`, exactly.
    #[must_use]
    pub fn mul(&self, other: &Expansion) -> Expansion {
        // perf: a single term needs no summation with the empty accumulator.
        // Longer products still take the full sum, including the first one.
        other.0.iter().fold(Expansion::default(), |acc, &b| {
            let part = self.scale(b);
            if acc.0.is_empty() && part.0.len() <= 1 {
                part
            } else {
                acc.add(&part)
            }
        })
    }

    /// How far the point `q` stands from the plane through `o` square to `n`, on the side `n` points
    /// to: the sum is exact and rounded once, so an origin far off along the plane adds nothing to
    /// the bounds. The whole line for a zero `n`.
    #[must_use]
    pub fn height(o: Point3, n: Vec3, q: Point3) -> Ivl {
        let n = vec3(n);
        dot3(&difference3(q, o), &n).enclosure() / dot3(&n, &n).enclosure().sqrt()
    }

    /// The sign: `-1`, `0` or `1` (the largest term's, the others being smaller than its
    /// last bit).
    #[must_use]
    pub fn sign(&self) -> i32 {
        self.0.last().map_or(0, |t| if t.m < 0.0 { -1 } else { 1 })
    }

    /// The double nearest `self / den`, to a few units in its last place (`den` not zero):
    /// the quotient of two exact values read once, with no rounding of either first.
    /// Infinite beyond the doubles' range, and zero for a zero `den`.
    #[must_use]
    pub fn quotient(&self, den: &Expansion) -> f64 {
        if den.sign() == 0 {
            return 0.0;
        }
        self.approx().div(den.approx()).round()
    }

    /// An interval holding the value: the double nearest it (read once from the double-double,
    /// [`Expansion::quotient`]'s read, within half a unit in its last place and a few units
    /// of `2^-104` of the value), moved outward one unit each way ([`Ivl::outward_ulp`]).
    /// Exactly zero for zero; the whole line beyond the doubles' range.
    #[must_use]
    pub fn enclosure(&self) -> Ivl {
        if self.sign() == 0 {
            return Ivl::from(0.0);
        }
        let v = self.approx().round();
        Ivl::outward_ulp(v, v)
    }

    /// The value as a double, where it is one exactly: the double [`Expansion::enclosure`]
    /// reads, proved equal by an exact difference (row `PF5872`); `None` where the value lies
    /// strictly between two doubles or beyond their range. Zero for zero.
    #[must_use]
    pub fn exact_double(&self) -> Option<f64> {
        let v = self.approx().round();
        (v.is_finite() && self.sub(&Expansion::of(v)).sign() == 0).then_some(v)
    }

    /// The value as a double-double with an exponent, within a few units of `2^-104` of
    /// it (the terms are nonoverlapping, so the sum does not cancel).
    pub(crate) fn approx(&self) -> Approx {
        let Some(top) = self.0.last() else {
            return Approx::ZERO;
        };
        let s = self.0.iter().fold((0.0, 0.0), |acc, t| {
            dd::add(acc, (dd::scale(t.m, t.e - top.e), 0.0))
        });
        Approx::new(s, top.e)
    }
}

/// A 3D vector of exact [`Expansion`] components.
pub type ExactVec3 = [Expansion; 3];

/// The finite vector `v`, exactly.
#[must_use]
pub fn vec3(v: Vec3) -> ExactVec3 {
    [Expansion::of(v.x), Expansion::of(v.y), Expansion::of(v.z)]
}

/// The finite point `p` as a position vector from the origin, exactly.
#[must_use]
pub fn point3(p: Point3) -> ExactVec3 {
    vec3(p.to_vec())
}

/// The exact displacement `p - q` between two finite points.
#[must_use]
pub fn difference3(p: Point3, q: Point3) -> ExactVec3 {
    [
        Expansion::difference(p.x, q.x),
        Expansion::difference(p.y, q.y),
        Expansion::difference(p.z, q.z),
    ]
}

/// `a + b`, componentwise, exactly.
#[must_use]
pub fn add3(a: &ExactVec3, b: &ExactVec3) -> ExactVec3 {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [ax.add(bx), ay.add(by), az.add(bz)]
}

/// `a - b`, componentwise, exactly.
#[must_use]
pub fn sub3(a: &ExactVec3, b: &ExactVec3) -> ExactVec3 {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [ax.sub(bx), ay.sub(by), az.sub(bz)]
}

/// `a * s`, componentwise, exactly.
#[must_use]
pub fn scale3(a: &ExactVec3, s: &Expansion) -> ExactVec3 {
    let [x, y, z] = a;
    [x.mul(s), y.mul(s), z.mul(s)]
}

/// `a · b`, exactly.
#[must_use]
pub fn dot3(a: &ExactVec3, b: &ExactVec3) -> Expansion {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    ax.mul(bx).add(&ay.mul(by)).add(&az.mul(bz))
}

/// `a × b`, exactly.
#[must_use]
pub fn cross3(a: &ExactVec3, b: &ExactVec3) -> ExactVec3 {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [
        ay.mul(bz).sub(&az.mul(by)),
        az.mul(bx).sub(&ax.mul(bz)),
        ax.mul(by).sub(&ay.mul(bx)),
    ]
}

/// `v` rounded; where a component is `2^1000` or more, by the power of two that brings the largest
/// into `[2^999, 2^1000)`, so that only components `2^-2000` of it are lost.
pub(crate) fn rounded3(v: &ExactVec3) -> Vec3 {
    let c = v.each_ref().map(Expansion::approx);
    let top = c.iter().filter(|c| c.hi != 0.0).map(|c| c.e).max();
    let down = top.map_or(0, |top| (top - 999).max(0));
    Vec3::from_array(c.map(|c| Approx { e: c.e - down, ..c }.round()))
}

/// `(hi + lo) * 2^e` for a normalised double-double with `1 <= |hi| < 2`, or zero: values
/// far beyond the doubles' range, to a relative `2^-100` or so.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Approx {
    hi: f64,
    lo: f64,
    e: i32,
}

impl Approx {
    const ZERO: Approx = Approx {
        hi: 0.0,
        lo: 0.0,
        e: 0,
    };

    /// `(v.0 + v.1) * 2^e`, renormalised (`v` normalised, near 1 in magnitude).
    fn new(v: (f64, f64), e: i32) -> Approx {
        if v.0 == 0.0 || !v.0.is_finite() {
            return Approx::ZERO;
        }
        let k = dd::exponent(v.0);
        Approx {
            hi: dd::scale(v.0, -k),
            lo: dd::scale(v.1, -k),
            e: e + k,
        }
    }

    #[must_use]
    pub fn mul(self, o: Approx) -> Approx {
        Approx::new(dd::mul((self.hi, self.lo), (o.hi, o.lo)), self.e + o.e)
    }

    /// `self / o`, for `o` nonzero.
    pub(crate) fn div(self, o: Approx) -> Approx {
        Approx::new(dd::div((self.hi, self.lo), (o.hi, o.lo)), self.e - o.e)
    }

    /// The square root, for `self` at least zero.
    pub(crate) fn sqrt(self) -> Approx {
        if self.hi == 0.0 {
            return Approx::ZERO;
        }
        let odd = self.e.rem_euclid(2);
        let v = (dd::scale(self.hi, odd), dd::scale(self.lo, odd));
        Approx::new(dd::sqrt(v), (self.e - odd) / 2)
    }

    /// The nearest double (infinite beyond the doubles' range).
    pub(crate) fn round(self) -> f64 {
        if self.hi == 0.0 {
            0.0
        } else {
            dd::round_scaled(self.hi, self.lo, self.e)
        }
    }

    /// `self` and `o` as doubles in one scale (the larger near 1, the smaller as accurate as
    /// a double at that scale holds it): for a ratio of the two, such as `atan2`'s.
    pub(crate) fn together(self, o: Approx) -> (f64, f64) {
        let top = match (self.hi == 0.0, o.hi == 0.0) {
            (true, true) => return (0.0, 0.0),
            (true, false) => o.e,
            (false, true) => self.e,
            (false, false) => self.e.max(o.e),
        };
        (dd::scale(self.hi, self.e - top), dd::scale(o.hi, o.e - top))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `2^k` for a normal power of two.
    fn p2(k: i32) -> f64 {
        f64::from_bits(((1023 + k) as u64) << 52)
    }

    fn nonoverlapping(e: &Expansion) -> bool {
        e.0.windows(2).all(|w| w[0].below(w[1]))
    }

    fn value(e: &Expansion) -> (f64, f64) {
        let a = e.approx();
        (a.round(), dd::scale(a.lo, a.e))
    }

    /// The enclosure holds the exact value where the nearest double alone would not: 1 +
    /// 2^-60 reads as 1, and its enclosure still holds it above 1; a cancelled difference
    /// (`(1 + 2^-52)^2 - 1`, `2^-51 + 2^-104`) is held to its own scale, not 1's; zero is
    /// exactly zero; a value past the doubles' range is not finite.
    #[test]
    fn the_enclosure_holds_the_exact_value() {
        let one_up = Expansion::of(1.0).add(&Expansion::of(p2(-60)));
        let e = one_up.enclosure();
        assert!(e.lo <= 1.0 && 1.0 < e.hi, "{e:?}");
        let x = Expansion::of(1.0 + p2(-52));
        let d = x.mul(&x).sub(&Expansion::of(1.0)).enclosure();
        let want = p2(-51) + p2(-104);
        assert!(d.lo <= want && want <= d.hi, "{d:?}");
        assert!(d.hi - d.lo <= 4.0 * p2(-51) * f64::EPSILON, "{d:?}");
        let z = Expansion::of(3.0).sub(&Expansion::of(3.0)).enclosure();
        assert_eq!((z.lo, z.hi), (0.0, 0.0));
        let big = Expansion::of(f64::MAX).mul(&Expansion::of(4.0)).enclosure();
        assert!(!big.is_finite(), "{big:?}");
    }

    /// A value that is a double reads as that double exactly; one between two doubles, or past
    /// their range, does not (row `PF5872`: a face plane 1e-5 from an edge line).
    #[test]
    fn a_value_that_is_a_double_is_read_exactly() {
        let gap = Expansion::difference(0.0, 1e-5);
        assert_eq!(gap.exact_double(), Some(-1e-5));
        let x = Expansion::of(1.0 + p2(-52));
        assert_eq!(x.mul(&x).sub(&Expansion::of(1.0)).exact_double(), None);
        let one_up = Expansion::of(1.0).add(&Expansion::of(p2(-60)));
        assert_eq!(one_up.exact_double(), None);
        let z = Expansion::of(3.0).sub(&Expansion::of(3.0));
        assert_eq!(z.exact_double(), Some(0.0));
        let big = Expansion::of(f64::MAX).mul(&Expansion::of(4.0));
        assert_eq!(big.exact_double(), None);
    }

    #[test]
    fn sums_and_products_are_exact() {
        let a = Expansion::difference(1.0, p2(-60));
        let b = Expansion::difference(3.0, -p2(-58));
        assert_eq!(a.0.len(), 2);
        let s = a.add(&b);
        assert_eq!(value(&s), (4.0, p2(-58) - p2(-60)));
        assert!(a.sub(&a).0.is_empty());
        // (1 - 2^-60)(3 + 2^-58) = 3 + (2^-58 - 3 * 2^-60) - 2^-118: three terms.
        let p = a.mul(&b);
        assert!(nonoverlapping(&p));
        let want = [-p2(-118), p2(-58) - 3.0 * p2(-60), 3.0];
        assert_eq!(p.0, want.map(|x| term(x, 0).unwrap()));
        assert!(Expansion::of(0.0).mul(&p).0.is_empty());
        assert_eq!(p.sign(), 1);
        assert_eq!(p.neg().sign(), -1);
    }

    /// With a common leading term on both sides, the smaller terms of
    /// either operand can be the entire remainder. Exercise the empty
    /// operand too, including a subtrahend that supplies the only term.
    #[test]
    fn subtraction_keeps_the_unpaired_terms() {
        let zero = Expansion::default();
        let tiny = Expansion::of(p2(-90));
        let one = Expansion::of(1.0);
        let sum = one.add(&tiny);
        assert_eq!(sum.sub(&one), tiny);
        assert_eq!(one.sub(&sum), tiny.neg());
        assert_eq!(zero.sub(&tiny), tiny.neg());
        assert_eq!(tiny.sub(&zero), tiny);
        assert_eq!(zero.sub(&zero), zero);
        assert_eq!(sum.sub(&sum), zero);
        assert_eq!(sum.mul(&one), sum);
    }

    /// Cancellation leaves exactly the small remainder.
    #[test]
    fn cancellation_is_exact() {
        let x = Expansion::of(1.0e20).add(&Expansion::of(1.0));
        let y = x.sub(&Expansion::of(1.0e20));
        assert_eq!(value(&y), (1.0, 0.0));
        let sq = x
            .mul(&x)
            .sub(&Expansion::of(1.0e20).mul(&Expansion::of(1.0e20)));
        // (1e20 + 1)^2 - 1e40 = 2e20 + 1, as computed from the doubles 1e20 and 1e40's parts
        assert_eq!(value(&sq), (2.0e20, 1.0));
        assert!(nonoverlapping(&sq));
    }

    /// Far beyond the doubles' range: (1e300 + 5e-324)^2 - 1e600 = 1e-23 + 2.5e-647 exactly,
    /// and its square root and ratios round once.
    #[test]
    fn range_is_unbounded() {
        let tiny = f64::from_bits(1);
        let x = Expansion::of(1.0e300).add(&Expansion::of(tiny));
        let big = Expansion::of(1.0e300).mul(&Expansion::of(1.0e300));
        let d = x.mul(&x).sub(&big);
        assert!(nonoverlapping(&d));
        assert_eq!(d.approx().round(), 2.0 * 1.0e300 * tiny);
        assert_eq!(big.approx().div(d.approx()).round(), f64::INFINITY);
        assert_eq!(big.approx().sqrt().round(), 1.0e300);
        assert_eq!(d.approx().div(big.approx()).round(), 0.0);
        assert_eq!(x.sub(&Expansion::of(1.0e300)).approx().round(), tiny);
        let (u, v) = big.approx().together(d.approx());
        assert!((1.0..2.0).contains(&u));
        assert_eq!(v, 0.0);
    }

    /// A quotient of exact values: an exact product over its factor gives the other factor,
    /// values past the doubles' range keep their ratio, and a zero denominator gives zero.
    #[test]
    fn a_quotient_rounds_once() {
        let x = 1.0 + p2(-52);
        let n = Expansion::of(x).mul(&Expansion::of(x));
        assert_eq!(n.quotient(&Expansion::of(x)), x);
        let big = Expansion::of(1.0e300).mul(&Expansion::of(1.0e300));
        assert_eq!(big.quotient(&Expansion::of(1.0e300)), 1.0e300);
        assert_eq!(big.quotient(&big.mul(&Expansion::of(2.0))), 0.5);
        assert_eq!(n.quotient(&Expansion::default()), 0.0);
    }

    /// The sign of `a1 * b1 - a2 * b2`, exactly.
    fn diff_sign(a1: f64, b1: f64, a2: f64, b2: f64) -> i32 {
        Expansion::of(a1)
            .mul(&Expansion::of(b1))
            .sub(&Expansion::of(a2).mul(&Expansion::of(b2)))
            .sign()
    }

    /// The pin's `product_difference_sign_*` tests of `diff_products_sign` (#22070), which
    /// scx's exact cross-product sign replaces: products that underflow, have subnormal
    /// factors or overflow keep their sign; cancellation keeps the low bits; negative and
    /// mixed products order; signed zeros and factor scaling don't matter. The pin's
    /// non-finite refusals are `rectangle_frame`'s, before any product (math.rs tests).
    #[test]
    fn a_product_difference_keeps_its_sign_across_the_range() {
        let tiny = f64::from_bits(1);
        let eps = f64::EPSILON;
        for (a1, b1, a2, b2, want) in [
            // Underflow, subnormals and overflow.
            (1.0, 1.0, 1.0, 1e-300, 1),
            (tiny, tiny, 0.0, 1.0, 1),
            (tiny, tiny, tiny, 2.0 * tiny, -1),
            (f64::MAX, 2.0, f64::MAX, 1.0, 1),
            (f64::MAX, f64::MAX, 2.0, f64::MAX, 1),
            (tiny, f64::MAX, tiny, f64::MAX, 0),
            // (1 + eps)(1 - eps) - 1 = -eps^2 exactly, though each product rounds to 1.
            (1.0 + eps, 1.0 - eps, 1.0, 1.0, -1),
            (1.0, 1.0, 1.0 + eps, 1.0 - eps, 1),
            (-1.0 - eps, 1.0 - eps, -1.0, 1.0, 1),
            // Negative and mixed products.
            (2.0, 3.0, -2.0, 3.0, 1),
            (-2.0, 3.0, 2.0, 3.0, -1),
            (-2.0, -3.0, 2.0, 3.0, 0),
            (-2.0, 3.0, -3.0, 3.0, 1),
            (-3.0, 3.0, -2.0, 3.0, -1),
            // Factor scaling.
            (tiny, 2.0, tiny + tiny, 1.0, 0),
            (f64::MAX, 2.0, f64::MAX * 0.5, 4.0, 0),
            (1.5, 8.0, 3.0, 4.0, 0),
        ] {
            assert_eq!(
                diff_sign(a1, b1, a2, b2),
                want,
                "{a1:e} {b1:e} {a2:e} {b2:e}"
            );
        }
        for zero in [0.0, -0.0] {
            for other_zero in [0.0, -0.0] {
                assert_eq!(diff_sign(zero, -3.0, other_zero, 5.0), 0);
                assert_eq!(diff_sign(zero, -3.0, -1.0, 5.0), 1);
                assert_eq!(diff_sign(-1.0, 5.0, zero, -3.0), -1);
            }
        }
    }

    #[test]
    fn exact_vec3_operations_preserve_identities_and_cancellation() {
        let eps = f64::EPSILON;
        let a = vec3(Vec3::new(1.0 + eps, 1.0 - eps, 2.0));
        let b = vec3(Vec3::new(1.0, 1.0, 2.0 + eps));

        // Exact orthogonality of cross product to both operands, even under cancellation.
        let c = cross3(&a, &b);
        assert_eq!(dot3(&a, &c).sign(), 0);
        assert_eq!(dot3(&b, &c).sign(), 0);

        // Anti-symmetry: a × b = -(b × a).
        let rev = cross3(&b, &a);
        let sum = add3(&c, &rev);
        assert!(sum.iter().all(|x| x.sign() == 0));

        // Lagrange's identity: |a × b|^2 + (a · b)^2 = |a|^2 |b|^2, exact.
        let lhs = dot3(&c, &c).add(&dot3(&a, &b).mul(&dot3(&a, &b)));
        let rhs = dot3(&a, &a).mul(&dot3(&b, &b));
        assert_eq!(lhs.sub(&rhs).sign(), 0);

        // Displacement, add/sub, and scaling identities at far-from-origin coordinates.
        let far = 1.0e14;
        let p = Point3::new(far, -far, 3.5);
        let q = Point3::new(far - 1.25, -far + 0.5, -1.5);
        let d = difference3(p, q);
        let d_via_sub = sub3(&point3(p), &point3(q));
        for (x, y) in d.iter().zip(&d_via_sub) {
            assert_eq!(x.sub(y).sign(), 0);
        }
        assert_eq!(d[0].exact_double(), Some(1.25));
        assert_eq!(d[1].exact_double(), Some(-0.5));
        assert_eq!(d[2].exact_double(), Some(5.0));

        // Non-representable difference (1e16 - 0.25) is preserved without rounding loss.
        let wide_p = Point3::new(1.0e16, 0.0, 0.0);
        let wide_q = Point3::new(0.25, 0.0, 0.0);
        let wide_d = difference3(wide_p, wide_q);
        assert_eq!(wide_d[0].exact_double(), None);
        let rebuilt = add3(&point3(wide_q), &wide_d);
        for (x, y) in rebuilt.iter().zip(&point3(wide_p)) {
            assert_eq!(x.sub(y).sign(), 0);
        }

        let scaled = scale3(&d, &Expansion::of(4.0));
        assert_eq!(scaled[0].exact_double(), Some(5.0));
        assert_eq!(scaled[1].exact_double(), Some(-2.0));
        assert_eq!(scaled[2].exact_double(), Some(20.0));
    }
}
