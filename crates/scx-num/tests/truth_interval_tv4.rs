// Written for solidcorex. Apache-2.0.
//! Native truth tests for intervals, Taylor models, the certificate's series and the
//! certified error bounds (research 83 TV4, family F3). Each test judges the code against
//! an exact reference computed here from `scx_testkit::rat::Rat` (every double converts
//! exactly, sums, products and quotients stay exact), against a closed form, or against
//! the IEEE bit layout. No number is copied from the pin or from the difftest.
//!
//! Soundness is the claim under test: the true value lies inside. Each test runs the
//! edge inputs the operation defines: zero-width, straddling zero, huge, tiny, subnormal
//! and infinite ends.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::expect_used,
    clippy::panic,
    clippy::unnecessary_cast,
    clippy::assertions_on_constants,
    clippy::bool_assert_comparison,
    clippy::int_plus_one,
    unused_parens
)]

use scx_num::certified::{self, gamma};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::ring::{TayScalar, acos_clamped, wide};
use scx_num::series::{MAX_E, MAX_S, STORE_E, Ser, Trunc, VSer};
use scx_num::taylor_model::{TM_DEG, TM_MAX, Tm, TmN};
use scx_num::vector3d::Vec3;
use scx_testkit::rat::Rat;

// ---- references -------------------------------------------------------------------------

struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
    fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    /// A random finite double with a binary exponent in `[lo, hi]`.
    fn double(&mut self, lo: i32, hi: i32) -> f64 {
        let e = lo + self.below((hi - lo + 1) as u64) as i32;
        let m = 1.0 + self.unit();
        let v = m * 2f64.powi(e);
        if self.below(2) == 0 { v } else { -v }
    }
}

/// Edge doubles an interval end is drawn from (all finite; infinities are added by the
/// callers that define them).
const POOL: [f64; 22] = [
    0.0,
    -0.0,
    1.0,
    -1.0,
    2.0,
    -0.5,
    3.0,
    0.1,
    -7.25,
    1e-10,
    -1e10,
    1e-300,
    -1e300,
    5e-324,
    -5e-324,
    f64::MIN_POSITIVE,
    -f64::MIN_POSITIVE,
    f64::MAX,
    -f64::MAX,
    1e154,
    -1e-160,
    4503599627370497.0,
];

fn end(rng: &mut Rng, infinite: bool) -> f64 {
    match rng.below(if infinite { 12 } else { 10 }) {
        0..=5 => POOL[rng.below(POOL.len() as u64) as usize],
        6..=9 => rng.double(-40, 40),
        10 => f64::INFINITY,
        _ => f64::NEG_INFINITY,
    }
}

/// An ordered interval: zero-width, straddling zero, tiny, huge, with infinite ends if asked.
fn ivl(rng: &mut Rng, infinite: bool) -> Ivl {
    let a = end(rng, infinite);
    if rng.below(5) == 0 {
        return Ivl::from(a);
    }
    let b = end(rng, infinite);
    Ivl::new(a.min(b), a.max(b))
}

fn rat(x: f64) -> Rat {
    Rat::from_f64(x).expect("a finite double")
}

fn add(a: &Rat, b: &Rat) -> Rat {
    a + b
}
fn sub(a: &Rat, b: &Rat) -> Rat {
    a - b
}
fn mul(a: &Rat, b: &Rat) -> Rat {
    a * b
}

/// The exact `v` lies in the interval; an infinite end holds everything on its side and a
/// NaN end or a reversed interval holds nothing.
fn holds(r: Ivl, v: &Rat) -> bool {
    r.lo <= r.hi
        && (r.lo == f64::NEG_INFINITY || rat(r.lo) <= *v)
        && (r.hi == f64::INFINITY || *v <= rat(r.hi))
}

/// `ulp(|x|)`, the gap to the next double up (finite `x` below the largest).
fn ulp(x: f64) -> f64 {
    let a = x.abs();
    a.next_up() - a
}

/// Finite doubles inside `x` worth testing: its ends, 0, its middle, tiny and unit values.
fn samples(x: Ivl) -> Vec<f64> {
    let mut v = Vec::new();
    for c in [
        x.lo,
        x.hi,
        0.0,
        1.0,
        -1.0,
        5e-324,
        -5e-324,
        1e-300,
        -1e-300,
        f64::MAX,
        -f64::MAX,
        x.lo * 0.5 + x.hi * 0.5,
        x.lo * 0.75 + x.hi * 0.25,
    ] {
        if c.is_finite() && x.lo <= c && c <= x.hi {
            v.push(c);
        }
    }
    v
}

// ---- intervals --------------------------------------------------------------------------

/// `i_rounding` ground: `round_down` and `round_up` move a result `x` out by at least one
/// ulp of `x` (twice the half-ulp rounding error), strictly, also at 0 and the subnormals.
#[test]
fn rounding_moves_a_result_out_by_more_than_its_rounding_error() {
    let mut rng = Rng(0x7704_0001);
    let mut xs: Vec<f64> = POOL.to_vec();
    for _ in 0..4000 {
        xs.push(rng.double(-1074, 1000));
    }
    for _ in 0..500 {
        xs.push(f64::from_bits(rng.next_u64() & 0x000f_ffff_ffff_ffff)); // subnormal
    }
    for x in xs {
        let (d, u) = (round_down(x), round_up(x));
        assert!(
            d < x && x < u,
            "x = {x:e}: [{d:e}, {u:e}] is not strictly around it"
        );
        if x.abs() < 1e300 {
            // every real within half an ulp of x (what a correctly rounded operation that
            // gave x can have been) lies in [d, u]
            let half = ulp(x) / 2.0;
            let lo = sub(&rat(x), &rat(half));
            let hi = add(&rat(x), &rat(half));
            assert!(
                rat(d) <= lo && hi <= rat(u),
                "x = {x:e}: [{d:e}, {u:e}] misses x +- ulp/2"
            );
            // and not by more than 3 ulps + the absolute part
            let gap = sub(&rat(u), &rat(x));
            let cap = add(&rat(ulp(x) * 3.0), &rat(2e-300));
            assert!(gap <= cap, "x = {x:e}: upper gap {u:e} is loose");
        }
    }
    // the ends of the line: moving out of an infinity gives no number below it
    assert_eq!(round_up(f64::INFINITY), f64::INFINITY);
    assert_eq!(round_down(f64::NEG_INFINITY), f64::NEG_INFINITY);
    assert!(
        round_up(f64::MAX) == f64::INFINITY,
        "past the largest double is the infinity"
    );
    assert!(round_down(f64::NAN).is_nan());
}

/// `Ivl::checked` holds `[a, b]`. A NaN end is the whole line; a lower end of `+inf` is the
/// largest double and an upper end of `-inf` the least, whatever the other end is.
#[test]
fn checked_holds_its_ends_and_a_nan_is_the_whole_line() {
    let mut rng = Rng(0x7704_0002);
    for _ in 0..4000 {
        let a = end(&mut rng, true);
        let b = end(&mut rng, true);
        let r = Ivl::checked(a, b);
        // both ends are outside or at `a` and `b`, and neither is a NaN
        assert!(r.lo <= a && r.hi >= b, "checked({a:e}, {b:e}) = {r:?}");
        if a == f64::INFINITY {
            assert_eq!(r.lo, f64::MAX, "checked({a:e}, {b:e})");
        } else {
            assert_eq!(r.lo, round_down(a), "checked({a:e}, {b:e})");
        }
        if b == f64::NEG_INFINITY {
            assert_eq!(r.hi, f64::MIN, "checked({a:e}, {b:e})");
        } else {
            assert_eq!(r.hi, round_up(b), "checked({a:e}, {b:e})");
        }
        if a.is_finite() && b.is_finite() && a.abs() < 1e300 && b.abs() < 1e300 {
            assert!(r.lo < a && b < r.hi);
        }
    }
    assert_eq!(Ivl::checked(f64::NAN, 1.0), Ivl::whole());
    assert_eq!(Ivl::checked(1.0, f64::NAN), Ivl::whole());
    assert_eq!(Ivl::from(2.5), Ivl::new(2.5, 2.5));
    assert_eq!(Ivl::whole(), Ivl::new(f64::NEG_INFINITY, f64::INFINITY));
}

/// `i_queries`: `mag`, `mig`, `is_positive`, `is_finite`, `mid` and `sqrt` against their
/// definitions, over every sampled point of the interval.
#[test]
fn queries_follow_their_definitions_over_the_points() {
    let mut rng = Rng(0x7704_0003);
    for _ in 0..6000 {
        let x = ivl(&mut rng, true);
        let pts = samples(x);
        // mag: the largest |p|, attained at an end; mig: the least, 0 when 0 is inside
        let mag = x.mag();
        assert_eq!(mag, x.lo.abs().max(x.hi.abs()), "{x:?}");
        let mig = x.mig();
        for &p in &pts {
            assert!(
                p.abs() <= mag && mig <= p.abs(),
                "{x:?} point {p:e}: mig {mig:e} mag {mag:e}"
            );
        }
        assert_eq!(mig == 0.0, x.lo <= 0.0 && 0.0 <= x.hi, "{x:?}: mig {mig:e}");
        if mig != 0.0 {
            assert!(
                mig == x.lo.abs() || mig == x.hi.abs(),
                "{x:?}: the least is at an end"
            );
        }
        // is_positive: every point positive, and false once any point is not
        assert_eq!(x.is_positive(), x.lo > 0.0);
        assert_eq!(x.is_positive(), x.lo > 0.0 && pts.iter().all(|&p| p > 0.0));
        // is_finite: a number range in order
        assert_eq!(x.is_finite(), x.lo.is_finite() && x.hi.is_finite());
        // mid, where the sum of the ends does not overflow, is inside and the exact middle
        // within one ulp
        if x.lo.is_finite() && x.hi.is_finite() && (x.lo + x.hi).is_finite() {
            let m = x.mid();
            assert!(x.lo <= m && m <= x.hi, "{x:?}: mid {m:e}");
            let exact = add(&rat(x.lo), &rat(x.hi)).scale(-1);
            let err = sub(&rat(m), &exact).abs();
            let slack = rat(ulp(m).max(5e-324));
            assert!(err <= slack, "{x:?}: mid {m:e} is off by more than an ulp");
        }
        // sqrt: holds sqrt(p) of every non-negative point (lo^2 <= p <= hi^2), whole when
        // the interval is below 0
        let s = x.sqrt();
        if x.hi < 0.0 {
            assert_eq!(s, Ivl::whole(), "{x:?}");
        } else {
            for &p in pts.iter().filter(|&&p| p >= 0.0) {
                if s.lo > 0.0 {
                    assert!(
                        mul(&rat(s.lo), &rat(s.lo)) <= rat(p),
                        "{x:?}: sqrt {s:?} above sqrt({p:e})"
                    );
                }
                if s.hi.is_finite() {
                    assert!(
                        rat(p) <= mul(&rat(s.hi), &rat(s.hi)),
                        "{x:?}: sqrt {s:?} below sqrt({p:e})"
                    );
                }
            }
            assert!(
                s.lo <= 0.0 || x.lo > 0.0,
                "{x:?}: the root of a range holding 0 reaches 0: {s:?}"
            );
        }
    }
}

/// The documented undefined cases are the whole line, which no test passes: an interval
/// that is not a number range, a quotient by a divisor holding 0, a NaN.
#[test]
fn undefined_results_are_the_whole_line_and_prove_nothing() {
    let w = Ivl::whole();
    let one = Ivl::new(1.0, 2.0);
    for d in [
        Ivl::new(-1.0, 1.0),
        Ivl::new(0.0, 1.0),
        Ivl::new(-1.0, 0.0),
        Ivl::from(0.0),
    ] {
        assert_eq!(one / d, w, "dividing by {d:?}");
    }
    assert_eq!(Ivl::new(f64::NAN, 1.0).sqrt(), w);
    assert!(!w.is_positive() && !w.is_finite());
    assert!(!Ivl::new(f64::NAN, 1.0).is_finite());
    assert!(
        !Ivl::new(2.0, 1.0).is_finite(),
        "a reversed interval is not a range"
    );
    // whole holds every exact value of every operation
    assert!(holds(w, &rat(f64::MAX)) && holds(w, &rat(-5e-324)));
}

/// `i_hull`: the hull holds both operands exactly, is the least that does, and is
/// commutative, associative, idempotent, with the whole line absorbing.
#[test]
fn the_hull_holds_both_and_is_the_least_that_does() {
    let mut rng = Rng(0x7704_0004);
    for _ in 0..6000 {
        let (a, b, c) = (
            ivl(&mut rng, true),
            ivl(&mut rng, true),
            ivl(&mut rng, true),
        );
        let h = a.hull(b);
        assert!(
            h.lo <= a.lo && h.lo <= b.lo && a.hi <= h.hi && b.hi <= h.hi,
            "{a:?} {b:?} {h:?}"
        );
        // the least: each end is an end of an operand
        assert!(h.lo == a.lo || h.lo == b.lo);
        assert!(h.hi == a.hi || h.hi == b.hi);
        for p in samples(a).into_iter().chain(samples(b)) {
            assert!(holds(h, &rat(p)));
        }
        assert_eq!(a.hull(b), b.hull(a));
        assert_eq!(a.hull(a), a);
        assert_eq!(a.hull(b).hull(c), a.hull(b.hull(c)));
        assert_eq!(a.hull(Ivl::whole()), Ivl::whole());
    }
    // a point between two intervals is in the hull but in neither
    let h = Ivl::new(0.0, 1.0).hull(Ivl::new(5.0, 6.0));
    assert_eq!(h, Ivl::new(0.0, 6.0));
}

/// The exact `p op q`, with the quotient `None` at 0.
fn exact_op(op: usize, p: f64, q: f64) -> Option<Rat> {
    let (a, b) = (rat(p), rat(q));
    match op {
        0 => Some(add(&a, &b)),
        1 => Some(sub(&a, &b)),
        2 => Some(mul(&a, &b)),
        _ => a.checked_div(&b),
    }
}

/// `i_operators` and `i_ulp`, soundness at every sampled pair of points (not only at the
/// corners), including zero-width, straddling, tiny, huge and infinite operands.
fn check_sampled_points(ulp_ops: bool, seed: u64) {
    let mut rng = Rng(seed);
    let mut pairs = 0usize;
    for _ in 0..8000 {
        let (x, y) = (ivl(&mut rng, true), ivl(&mut rng, true));
        let r = if ulp_ops {
            [x.add_ulp(y), x.sub_ulp(y), x.mul_ulp(y), x.div_ulp(y)]
        } else {
            [x + y, x - y, x * y, x / y]
        };
        for op in 0..4 {
            for p in samples(x) {
                let mut qs = samples(y);
                // a divisor near 0 on the side the interval reaches
                if op == 3 {
                    qs.extend(
                        [5e-324, -5e-324]
                            .into_iter()
                            .filter(|&q| y.lo <= q && q <= y.hi),
                    );
                }
                for q in qs {
                    let Some(v) = exact_op(op, p, q) else {
                        continue;
                    };
                    pairs += 1;
                    assert!(
                        holds(r[op], &v),
                        "{} op {op}: {x:?} {y:?} -> {:?} misses {p:e} op {q:e}",
                        if ulp_ops { "ulp" } else { "plain" },
                        r[op]
                    );
                }
            }
        }
    }
    assert!(pairs > 20_000, "{pairs} pairs checked");
}

#[test]
fn operators_hold_the_exact_result_at_sampled_points() {
    check_sampled_points(false, 0x7704_0005);
}

#[test]
fn ulp_operations_hold_the_exact_result_at_sampled_points() {
    check_sampled_points(true, 0x7704_0006);
}

/// The operations that round outward of `x` and `y`, each with its exact results at the ends of
/// finite operands (none for a quotient by a range that holds 0).
fn results(x: Ivl, y: Ivl) -> Vec<(&'static str, Ivl, Vec<Rat>)> {
    let corners = |op: usize| -> Vec<Rat> {
        let zero_divisor = op == 3 && y.lo <= 0.0 && 0.0 <= y.hi;
        if !(x.is_finite() && y.is_finite()) || zero_divisor {
            return Vec::new();
        }
        let at = |p: f64| [y.lo, y.hi].map(|q| exact_op(op, p, q));
        [x.lo, x.hi].into_iter().flat_map(at).flatten().collect()
    };
    // the least and the greatest square
    let squares = || -> Vec<Rat> {
        if !x.is_finite() {
            return Vec::new();
        }
        [x.mig(), x.mag()]
            .map(|m| mul(&rat(m), &rat(m)))
            .into_iter()
            .collect()
    };
    let point = if y.lo == y.hi { corners(2) } else { Vec::new() };
    vec![
        ("sum", x + y, corners(0)),
        ("difference", x - y, corners(1)),
        ("product", x * y, corners(2)),
        ("times_point", x.times_point(y.lo), point),
        ("quotient", x / y, corners(3)),
        ("root", x.sqrt(), Vec::new()),
        ("square", x.square(), squares()),
        ("square_ulp", x.square_ulp(), squares()),
    ]
}

/// Ends of every kind, and seeded ends over every exponent: no result has a NaN end, none is
/// empty, and each holds the exact results at its finite operands' ends. An operand with a NaN end
/// gives the whole line.
#[test]
fn no_operation_gives_a_nan_end_or_an_empty_interval() {
    let tiny = 9.0e-293_f64; // where the widening changes its way
    let mut ends = vec![f64::NEG_INFINITY, 0.0, -0.0, f64::INFINITY];
    for m in [
        5e-324,
        tiny.next_down(),
        tiny,
        tiny.next_up(),
        1.5,
        1e200,
        f64::MAX,
    ] {
        ends.extend([m, -m]);
    }
    let mut all = Vec::new();
    for &lo in &ends {
        all.extend(
            ends.iter()
                .filter(|&&hi| lo <= hi)
                .map(|&hi| Ivl::new(lo, hi)),
        );
    }
    let check = |x: Ivl, y: Ivl| {
        for (what, r, exact) in results(x, y) {
            assert!(r.lo <= r.hi, "{what} of {x:?} and {y:?}: {r:?}");
            for v in exact {
                assert!(holds(r, &v), "{what} of {x:?} and {y:?}: {r:?}");
            }
        }
    };
    for &x in &all {
        for &y in &all {
            check(x, y);
        }
    }
    let mut rng = Rng(0x7704_0021);
    let mut any = || loop {
        let x = f64::from_bits(rng.next_u64());
        if x.is_finite() {
            return x;
        }
    };
    for i in 0..40_000 {
        let (a, b, c, d) = (any(), any(), any(), any());
        let y = if i % 3 == 0 {
            Ivl::from(c)
        } else {
            Ivl::new(c.min(d), c.max(d))
        };
        check(Ivl::new(a.min(b), a.max(b)), y);
    }
    for &e in &ends {
        for x in [Ivl::new(f64::NAN, e), Ivl::new(e, f64::NAN)] {
            for &y in &all {
                for r in [x + y, y + x, x - y, y - x, x * y, y * x, x / y, y / x] {
                    assert_eq!(r, Ivl::whole(), "{x:?} and {y:?}");
                }
            }
            assert_eq!(x.times_point(1.5), Ivl::whole());
            assert_eq!((x.square(), x.square_ulp()), (Ivl::whole(), Ivl::whole()));
        }
    }
}

/// A divisor holding 0 gives the whole line (its quotients are unbounded), and a divisor
/// off 0 gives a bounded quotient where the dividend is bounded.
#[test]
fn quotients_are_bounded_only_off_zero() {
    let mut rng = Rng(0x7704_0007);
    for _ in 0..3000 {
        let (x, y) = (ivl(&mut rng, false), ivl(&mut rng, false));
        for r in [x / y, x.div_ulp(y)] {
            if y.lo <= 0.0 && 0.0 <= y.hi {
                assert_eq!(r, Ivl::whole(), "{x:?} / {y:?}");
            } else if x.is_finite() && y.lo.abs() > 1e-100 && y.hi.abs() > 1e-100 && x.mag() < 1e100
            {
                assert!(r.is_finite(), "{x:?} / {y:?} = {r:?}");
            }
        }
    }
}

/// `+ - * /` and the ulp forms of the ends of the number line.
#[test]
fn overflow_and_the_largest_doubles_stay_sound() {
    let m = Ivl::from(f64::MAX);
    assert_eq!((m + m).hi, f64::INFINITY);
    assert_eq!((m * m).hi, f64::INFINITY);
    assert!((m * Ivl::from(-1.0)).lo <= -f64::MAX);
    assert!((Ivl::from(-f64::MAX) - m).lo == f64::NEG_INFINITY);
    assert_eq!(m.add_ulp(m).hi, f64::INFINITY);
    // an end that goes past the largest double becomes infinity, never a smaller number
    let s = Ivl::new(1.0, f64::MAX) * Ivl::new(2.0, 3.0);
    assert!(s.hi == f64::INFINITY && s.lo <= 2.0);
    // tiny times tiny: the exact product 5e-324^2 is positive and below the least double
    let t = Ivl::from(5e-324) * Ivl::from(5e-324);
    assert!(t.lo <= 0.0 && t.hi > 0.0, "{t:?}");
}

/// `outward_ulp` against the IEEE bit layout: the lower end moves to the next double down,
/// the upper to the next up, read from the integer representation.
#[test]
fn outward_ulp_follows_the_bit_layout() {
    fn down(x: f64) -> f64 {
        // the next double below, by the integer ordering of the bits
        if x == 0.0 {
            return f64::from_bits((1u64 << 63) | 1);
        }
        let b = x.to_bits();
        if x > 0.0 {
            f64::from_bits(b - 1)
        } else {
            f64::from_bits(b + 1)
        }
    }
    fn up(x: f64) -> f64 {
        if x == 0.0 {
            return f64::from_bits(1);
        }
        let b = x.to_bits();
        if x > 0.0 {
            f64::from_bits(b + 1)
        } else {
            f64::from_bits(b - 1)
        }
    }
    let mut rng = Rng(0x7704_0008);
    for _ in 0..6000 {
        let (a, b) = (end(&mut rng, false), end(&mut rng, false));
        let (lo, hi) = (a.min(b), a.max(b));
        let r = Ivl::outward_ulp(lo, hi);
        assert_eq!(r.lo.to_bits(), down(lo).to_bits(), "lo {lo:e}");
        assert_eq!(r.hi.to_bits(), up(hi).to_bits(), "hi {hi:e}");
        // exactly one double of room: nothing between
        assert!(r.lo < lo && hi < r.hi);
    }
    // the boundary doubles: past MAX is infinity (still an interval holding MAX)
    assert_eq!(Ivl::outward_ulp(1.0, f64::MAX).hi, f64::INFINITY);
    assert_eq!(Ivl::outward_ulp(-f64::MAX, 1.0).lo, f64::NEG_INFINITY);
    // not a finite ordered pair: the whole line
    for (a, b) in [
        (2.0, 1.0),
        (f64::NAN, 1.0),
        (1.0, f64::INFINITY),
        (f64::NEG_INFINITY, 1.0),
    ] {
        assert_eq!(Ivl::outward_ulp(a, b), Ivl::whole(), "({a}, {b})");
    }
}

/// The ulp operations are tight: the exact corner is no more than two ulps inside the
/// result, and the documented exact identities are returned unwidened.
#[test]
fn ulp_operations_are_tight_and_keep_exact_identities() {
    let mut rng = Rng(0x7704_0009);
    for _ in 0..4000 {
        let (x, y) = (ivl(&mut rng, false), ivl(&mut rng, false));
        if !(x.is_finite() && y.is_finite()) {
            continue;
        }
        let (a, b) = (rat(x.lo), rat(y.lo));
        let (c, d) = (rat(x.hi), rat(y.hi));
        let sum = x.add_ulp(y);
        if sum.is_finite() && x != Ivl::from(0.0) && y != Ivl::from(0.0) {
            for (got, exact, up) in [(sum.lo, add(&a, &b), false), (sum.hi, add(&c, &d), true)] {
                let room = if up {
                    sub(&rat(got), &exact)
                } else {
                    sub(&exact, &rat(got))
                };
                assert!(
                    room >= Rat::zero() && room <= rat(2.0 * ulp(got).max(5e-324)),
                    "{x:?}+{y:?}: {sum:?}"
                );
            }
        }
        let prod = x.mul_ulp(y);
        if prod.is_finite()
            && x != Ivl::from(0.0)
            && y != Ivl::from(0.0)
            && x != Ivl::from(1.0)
            && y != Ivl::from(1.0)
        {
            let corners = [mul(&a, &b), mul(&a, &d), mul(&c, &b), mul(&c, &d)];
            let lo = corners.iter().min().unwrap();
            let hi = corners.iter().max().unwrap();
            assert!(rat(prod.lo) <= *lo && *hi <= rat(prod.hi), "{x:?}*{y:?}");
            assert!(
                sub(lo, &rat(prod.lo)) <= rat(2.0 * ulp(prod.lo).max(5e-324)),
                "{x:?}*{y:?}: {prod:?}"
            );
            assert!(
                sub(&rat(prod.hi), hi) <= rat(2.0 * ulp(prod.hi).max(5e-324)),
                "{x:?}*{y:?}: {prod:?}"
            );
        }
        // exact identities
        assert_eq!(x.add_ulp(Ivl::from(0.0)), x);
        assert_eq!(Ivl::from(0.0).add_ulp(x), x);
        assert_eq!(x.sub_ulp(Ivl::from(0.0)), x);
        assert_eq!(x.mul_ulp(Ivl::from(1.0)), x);
        assert_eq!(x.mul_ulp(Ivl::from(0.0)), Ivl::from(0.0));
        assert_eq!(x.div_ulp(Ivl::from(1.0)), x);
        if x.lo == x.hi {
            assert_eq!(x.sub_ulp(x), Ivl::from(0.0));
            if x.lo != 0.0 {
                assert_eq!(x.div_ulp(x), Ivl::from(1.0));
            }
        }
    }
    // a non-finite operand is the whole line
    let inf = Ivl::new(0.0, f64::INFINITY);
    let one = Ivl::new(1.0, 2.0);
    for r in [
        inf.add_ulp(one),
        one.sub_ulp(inf),
        inf.mul_ulp(one),
        one.div_ulp(inf),
    ] {
        assert_eq!(r, Ivl::whole());
    }
}

// ---- `ring::wide`, `acos_clamped` ---------------------------------------------------------

/// `r_wide`: `wide(a, b)` holds `[a, b]` with at least `1e-15` relative room, so a span a
/// few ulps wide keeps what lies in it, a NaN end is the whole line, an overflowed end is
/// the largest double.
#[test]
fn wide_holds_its_ends_with_relative_room() {
    let mut rng = Rng(0x7704_000A);
    for _ in 0..6000 {
        let (a, b) = (end(&mut rng, false), end(&mut rng, false));
        let (a, b) = (a.min(b), a.max(b));
        let w = wide(a, b);
        assert!(
            w.lo < a && b < w.hi || (a.abs() > 1e300 || b.abs() > 1e300),
            "{a:e} {b:e} {w:?}"
        );
        if a.abs() < 1e290 && b.abs() < 1e290 {
            // room at least 1e-15 relative (exact: the double of the room may round, so allow
            // a few ulps below)
            let room_lo = sub(&rat(a), &rat(w.lo));
            let want = sub(&rat(a.abs() * 1e-15), &rat(ulp(a)));
            assert!(room_lo >= want, "{a:e}: lo room");
            let room_hi = sub(&rat(w.hi), &rat(b));
            assert!(
                room_hi >= sub(&rat(b.abs() * 1e-15), &rat(ulp(b))),
                "{b:e}: hi room"
            );
            // a few ulps wide: the span of two neighbouring doubles keeps both and the
            // interior (a, b are a few ulps apart)
            let near = Ivl::new(a, a.next_up().next_up().next_up());
            let wn = wide(near.lo, near.hi);
            for p in [near.lo, near.lo.next_up(), near.hi.next_down(), near.hi] {
                assert!(holds(wn, &rat(p)));
            }
        }
    }
    assert_eq!(wide(f64::NAN, 1.0), Ivl::whole());
    assert_eq!(wide(1.0, f64::NAN), Ivl::whole());
    // a lower end of +inf is a result that overflowed: a real past MAX, so MAX
    assert_eq!(wide(f64::INFINITY, f64::INFINITY).lo, f64::MAX);
    assert_eq!(wide(f64::NEG_INFINITY, f64::NEG_INFINITY).hi, f64::MIN);
}

/// `acos_clamped` clamps to `[-1, 1]` and matches the closed forms at the special angles.
#[test]
fn acos_clamps_and_hits_the_special_angles() {
    use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};
    let close = |x: f64, want: f64| (x - want).abs() <= 2.0 * ulp(want);
    assert_eq!(acos_clamped(1.0), 0.0);
    assert_eq!(acos_clamped(1.0 + 1e-12), 0.0);
    assert_eq!(acos_clamped(f64::INFINITY), 0.0);
    assert!(close(acos_clamped(-1.0), PI));
    assert!(close(acos_clamped(-1.0 - 1e-12), PI));
    assert!(close(acos_clamped(f64::NEG_INFINITY), PI));
    assert!(close(acos_clamped(0.0), FRAC_PI_2));
    assert!(close(acos_clamped(0.5), FRAC_PI_3));
    assert!(close(acos_clamped(-0.5), PI - FRAC_PI_3));
    // acos is decreasing: no sample order is reversed
    let mut last = f64::INFINITY;
    for k in -64..=64 {
        let v = acos_clamped(f64::from(k) / 64.0 * 1.01);
        assert!(v <= last);
        last = v;
    }
    // the Ivl form is the whole line outside [-1, 1], and holds acos of every point inside
    assert_eq!(Ivl::new(-1.5, 0.0).acos_s(), Ivl::whole());
    let r = Ivl::new(-0.5, 0.5).acos_s();
    assert!(
        r.lo <= FRAC_PI_3 && PI - FRAC_PI_3 <= r.hi && r.lo > 0.0 && r.hi < PI,
        "{r:?}"
    );
}

// ---- Taylor models ----------------------------------------------------------------------

fn coeff(rng: &mut Rng, interval: bool) -> Ivl {
    let c = match rng.below(6) {
        0 => 0.0,
        1 => rng.double(-1, 1),
        2 => rng.double(-30, 30),
        _ => rng.double(-4, 4),
    };
    if interval && rng.below(2) == 0 {
        let w = rng.unit() * 0.01 * c.abs();
        Ivl::new(c - w, c + w)
    } else {
        Ivl::from(c)
    }
}

/// `sum_j c_j t^j + e` exactly.
fn horner(c: &[f64], e: f64, t: f64) -> Rat {
    let t = rat(t);
    let mut acc = Rat::zero();
    for &cj in c.iter().rev() {
        acc = add(&mul(&acc, &t), &rat(cj));
    }
    add(&acc, &rat(e))
}

/// The doubles a coefficient interval can take that are worth trying: its ends, middle and
/// two interior points.
fn choices(x: Ivl, rng: &mut Rng) -> f64 {
    match rng.below(4) {
        0 => x.lo,
        1 => x.hi,
        2 => x.lo * 0.5 + x.hi * 0.5,
        _ => x.lo + (x.hi - x.lo) * rng.unit(),
    }
}

const TS: [f64; 13] = [
    -1.0, -0.75, -0.5, -0.25, -1e-9, 0.0, 5e-324, 1e-9, 0.25, 0.5, 0.7, 1.0, -0.999,
];

/// `t_build` and `t_ranges`: a model built from coefficients and a remainder holds, at every
/// `t` in `[-1, 1]`, the exact polynomial of every choice of coefficients and remainder
/// inside them; `range` and `poly_range` hold it over the whole of `[-1, 1]`.
#[test]
fn taylor_models_hold_the_exact_polynomial_at_every_point() {
    let mut rng = Rng(0x7704_000B);
    for _ in 0..800 {
        let n = rng.below(14) as usize; // up to past TM_DEG + 1: the tail folds into the remainder
        let cs: Vec<Ivl> = (0..n).map(|_| coeff(&mut rng, true)).collect();
        let rem = if rng.below(2) == 0 {
            Ivl::from(0.0)
        } else {
            Ivl::new(-1e-3, 2e-3) * Ivl::from(rng.unit())
        };
        let tm = Tm::from_poly(&cs, rem);
        let range = tm.range();
        let prange = tm.poly_range();
        for pick in 0..6 {
            let picked: Vec<f64> = cs.iter().map(|&x| choices(x, &mut rng)).collect();
            let e = choices(rem, &mut rng);
            for &t in &TS {
                let v = horner(&picked, e, t);
                assert!(
                    holds(tm.at(t), &v),
                    "pick {pick} t {t}: {:?} misses a value",
                    tm.at(t)
                );
                assert!(holds(range, &v), "range {range:?} misses the value at {t}");
                let vp = horner(&picked, 0.0, t);
                assert!(
                    n > TM_DEG + 1 || holds(prange, &vp),
                    "poly_range {prange:?} misses the value at {t}"
                );
            }
        }
        // the middle polynomial is one of the functions enclosed (its coefficients are inside)
        let mid = tm.mid_poly();
        assert_eq!(mid.rem, Ivl::from(0.0));
        let mc: Vec<f64> = (0..TM_DEG + 1).map(|j| mid.c[j].lo).collect();
        for (j, &m) in mc.iter().enumerate() {
            assert!(mid.c[j].lo == mid.c[j].hi);
            if j < n {
                assert!(cs[j].lo <= m && m <= cs[j].hi, "mid of coefficient {j}");
            }
        }
        for &t in &TS {
            assert!(holds(tm.at(t), &horner(&mc, 0.0, t)));
        }
    }
}

/// `from_points` takes exact coefficients, the terms past the model's size bounded into the
/// remainder; `constant` and `whole` hold what they say.
#[test]
fn taylor_model_constructors_hold_what_they_say() {
    let mut rng = Rng(0x7704_000C);
    for _ in 0..400 {
        let n = 1 + rng.below(24) as usize;
        let pts: Vec<f64> = (0..n).map(|_| coeff(&mut rng, false).lo).collect();
        let tm = Tm::from_points(&pts);
        for &t in &TS {
            assert!(holds(tm.at(t), &horner(&pts, 0.0, t)), "n {n} t {t}");
        }
        assert!(holds(tm.range(), &horner(&pts, 0.0, 0.3)));
        // up to the model's size the polynomial is exact (a point remainder 0)
        if n <= TM_DEG + 1 {
            assert_eq!(tm.rem, Ivl::from(0.0));
        }
        let x = ivl(&mut rng, false);
        let c = Tm::constant(x);
        for p in samples(x) {
            for &t in &TS {
                assert!(holds(c.at(t), &rat(p)));
            }
        }
        // scale and add_ivl hold p * q and p + q for q in x
        let tm_s = tm.scale(x);
        let tm_a = tm.add_ivl(x);
        let r = Ivl::new(-1e-6, 1e-6);
        let tm_r = tm.with_rem(r);
        for p in samples(x) {
            for &t in &TS {
                let f = horner(&pts, 0.0, t);
                assert!(holds(tm_s.at(t), &mul(&f, &rat(p))), "scale {x:?} at {t}");
                assert!(holds(tm_a.at(t), &add(&f, &rat(p))), "add_ivl {x:?} at {t}");
            }
        }
        for &t in &TS {
            let f = horner(&pts, 0.0, t);
            for e in [r.lo, 0.0, r.hi] {
                assert!(holds(tm_r.at(t), &add(&f, &rat(e))));
            }
        }
    }
    let w = Tm::whole();
    for &t in &TS {
        assert_eq!(w.at(t), Ivl::whole());
    }
    assert_eq!(w.range(), Ivl::whole());
}

/// `t_consts`: the degree of a model and the most coefficients a [`TmN`] holds.
#[test]
fn taylor_model_sizes_are_the_documented_ones() {
    assert_eq!(Tm::constant(Ivl::from(1.0)).c.len(), TM_DEG + 1);
    assert!(TM_MAX >= TM_DEG + 1);
    // a model of the largest size multiplies soundly: degree TM_MAX - 1 times itself has
    // twice the terms, the excess bounded into the remainder
    let mut rng = Rng(0x7704_000D);
    for _ in 0..60 {
        let a: Vec<f64> = (0..TM_MAX).map(|_| coeff(&mut rng, false).lo).collect();
        let b: Vec<f64> = (0..TM_MAX).map(|_| coeff(&mut rng, false).lo).collect();
        let (ta, tb) = (
            TmN::<TM_MAX>::from_points(&a),
            TmN::<TM_MAX>::from_points(&b),
        );
        let p = ta * tb;
        for &t in &TS {
            let v = mul(&horner(&a, 0.0, t), &horner(&b, 0.0, t));
            assert!(holds(p.at(t), &v), "t {t}");
        }
    }
}

/// `t_positive`: reciprocal, root and quotient of models bounded away from 0 hold the exact
/// `1/f`, `sqrt f` and `f/g`; a range holding 0 gives no reciprocal.
#[test]
fn reciprocal_root_and_quotient_hold_the_exact_values() {
    let mut rng = Rng(0x7704_000E);
    for _ in 0..300 {
        let n = 1 + rng.below(8) as usize;
        let mut c: Vec<f64> = (0..n).map(|_| rng.double(-3, 1)).collect();
        let rest: f64 = c.iter().skip(1).map(|x| x.abs()).sum();
        c[0] = rest + 1.0 + c[0].abs();
        let sign = if rng.below(3) == 0 { -1.0 } else { 1.0 };
        let neg: Vec<f64> = c.iter().map(|x| sign * x).collect();
        let rem = Ivl::new(-0.05 * rng.unit(), 0.05 * rng.unit());
        let f = Tm::from_points(&neg).with_rem(rem);
        let g = Tm::from_points(&c).with_rem(rem);
        let recip = f.recip();
        let sq = g.sqrt_tm();
        let quo = f / g;
        for &t in &TS {
            for e in [rem.lo, rem.hi, 0.0] {
                let fv = horner(&neg, e, t);
                let gv = horner(&c, e, t);
                // 1/f: lo * f <= 1 <= hi * f, as the sign allows
                let r = recip.at(t);
                assert!(r.lo <= r.hi, "recip at {t}: {r:?}");
                let (a, b) = (mul(&rat(r.lo), &fv), mul(&rat(r.hi), &fv));
                let one = Rat::from(1);
                assert!(
                    a.clone().min(b.clone()) <= one && one <= a.max(b),
                    "1/f at {t}: {r:?}"
                );
                // sqrt g: lo^2 <= g <= hi^2
                let s = sq.at(t);
                assert!(
                    s.lo <= 0.0 || mul(&rat(s.lo), &rat(s.lo)) <= gv,
                    "sqrt at {t}: {s:?}"
                );
                assert!(mul(&rat(s.hi), &rat(s.hi)) >= gv, "sqrt at {t}: {s:?}");
                // f/g holds the exact quotient: lo * g <= f <= hi * g (g > 0)
                let q = quo.at(t);
                assert!(
                    mul(&rat(q.lo), &gv) <= fv && fv <= mul(&rat(q.hi), &gv),
                    "f/g at {t}: {q:?}"
                );
            }
        }
    }
    // a range that holds 0 has no reciprocal: any function is possible
    let straddles = Tm::from_points(&[0.0, 1.0]);
    assert_eq!(straddles.recip(), Tm::whole());
    assert_eq!(Tm::constant(Ivl::from(0.0)).recip(), Tm::whole());
    assert_eq!(Tm::constant(Ivl::new(-1.0, 1.0)).recip(), Tm::whole());
    // a constant's reciprocal and root hold the exact ones
    let two = Tm::constant(Ivl::from(2.0));
    for &t in &TS {
        let r = two.recip().at(t);
        assert!(
            mul(&rat(r.lo), &rat(2.0)) <= Rat::from(1)
                && Rat::from(1) <= mul(&rat(r.hi), &rat(2.0))
        );
        let s = two.sqrt_tm().at(t);
        assert!(mul(&rat(s.lo), &rat(s.lo)) <= rat(2.0) && rat(2.0) <= mul(&rat(s.hi), &rat(s.hi)));
    }
    // a model that is negative has no real root
    assert_eq!(
        Tm::constant(Ivl::from(-1.0)).sqrt_tm().range(),
        Ivl::whole()
    );
}

/// A difference of equal models cancels to a point range (no drift past rounding), and
/// huge and infinite coefficients give ranges that still hold the exact value or infinity.
#[test]
fn taylor_models_with_extreme_coefficients_stay_sound() {
    for big in [1e300, f64::MAX, 1e-300, 5e-324] {
        let tm = Tm::from_points(&[big, -big, big]);
        for &t in &TS {
            assert!(
                holds(tm.at(t), &horner(&[big, -big, big], 0.0, t)),
                "{big:e} at {t}"
            );
        }
        let p = tm * tm;
        for &t in &TS {
            let f = horner(&[big, -big, big], 0.0, t);
            assert!(holds(p.at(t), &mul(&f, &f)), "{big:e}^2 at {t}");
        }
    }
    let inf = Tm::constant(Ivl::new(0.0, f64::INFINITY));
    assert!(holds(inf.at(0.5), &rat(1e300)) && holds(inf.range(), &rat(5e-324)));
}

// ---- the certificate's series -----------------------------------------------------------

/// `s_trunc`: a truncation past the series' orders is a typed failure, and the coefficients
/// it computes are the lattice points `i <= s`, `k <= e`, `k <= eps`, `i + k <= degree`.
#[test]
fn truncation_orders_and_the_coefficients_computed() {
    for s in 0..=MAX_S + 2 {
        for e in 0..=STORE_E + 2 {
            let e_max = if s == 0 { STORE_E } else { MAX_E };
            let t = Trunc::new(s, e);
            assert_eq!(t.is_ok(), s <= MAX_S && e <= e_max, "s {s} e {e}");
            let Ok(t) = t else { continue };
            assert_eq!((t.s(), t.e()), (s, e));
            let total = (s + 1) * (e + 1);
            assert_eq!(
                t.computed_mask().count_ones() as usize,
                total,
                "s {s} e {e}"
            );
            for degree in 0..=s + e + 1 {
                for eps in 0..=e + 1 {
                    let c = t.computing(degree, eps);
                    // brute count of the lattice
                    let mut want = 0;
                    for i in 0..=s {
                        for k in 0..=e {
                            let inside = k <= eps && i + k <= degree;
                            assert_eq!(
                                c.computes(i, k),
                                inside,
                                "({i},{k}) of {s},{e} deg {degree} eps {eps}"
                            );
                            want += usize::from(inside);
                        }
                    }
                    assert_eq!(c.computed_mask().count_ones() as usize, want);
                    // nothing outside the orders is computed
                    assert!(!c.computes(s + 1, 0) && !c.computes(0, e + 1));
                    // skipping a coefficient leaves exactly it out
                    let sk = c.skipping(Trunc::bit(0, 0));
                    assert_eq!(sk.computes(0, 0), false);
                    assert_eq!(
                        sk.computed_mask().count_ones() as usize,
                        want - usize::from(c.computes(0, 0))
                    );
                }
            }
        }
    }
}

/// A series from integer coefficients, drawn small so every product and sum is exact in
/// doubles.
fn series_f64(rng: &mut Rng, tr: Trunc) -> Ser<f64> {
    let mut a = Ser::<f64>::constant(0.0);
    for i in 0..=tr.s() {
        for k in 0..=tr.e() {
            a.set(i, k, rng.below(9) as f64 - 4.0);
        }
    }
    a
}

/// The incremental evaluation computes each order once: a partial truncation, then the
/// rest with the coefficients already computed skipped, merged, gives the whole product.
#[test]
fn an_incremental_product_is_the_whole_one() {
    let mut rng = Rng(0x7704_000F);
    for _ in 0..300 {
        let (s, e) = (
            rng.below(MAX_S as u64 + 1) as usize,
            rng.below(MAX_E as u64 + 1) as usize,
        );
        let tr = Trunc::new(s, e).unwrap();
        let (a, b) = (series_f64(&mut rng, tr), series_f64(&mut rng, tr));
        let whole = a.mul(&b, tr);
        // the exact product coefficient, by the convolution definition, in integers
        for i in 0..=s {
            for k in 0..=e {
                let mut v = 0.0;
                for i1 in 0..=i {
                    for k1 in 0..=k {
                        v += a.at(i1, k1) * b.at(i - i1, k - k1);
                    }
                }
                assert_eq!(whole.at(i, k), v, "c[{i}][{k}]");
            }
        }
        let (d, p) = (
            rng.below(s as u64 + e as u64 + 1) as usize,
            rng.below(e as u64 + 1) as usize,
        );
        let part_tr = tr.computing(d, p);
        let part = a.mul(&b, part_tr);
        let rest_tr = tr.skipping(part_tr.computed_mask());
        let rest = a.mul(&b, rest_tr);
        let mut merged = rest;
        merged.merge_computed(&part, part_tr);
        for i in 0..=s {
            for k in 0..=e {
                assert_eq!(
                    merged.at(i, k),
                    whole.at(i, k),
                    "merged c[{i}][{k}] of {s},{e} part {d},{p}"
                );
                // a coefficient is computed in exactly one of the two
                assert_ne!(
                    part_tr.computes(i, k),
                    rest_tr.computes(i, k),
                    "({i},{k}) computed in both or neither"
                );
            }
        }
    }
}

fn vec_series(rng: &mut Rng, tr: Trunc) -> VSer<f64> {
    VSer {
        a: [
            series_f64(rng, tr),
            series_f64(rng, tr),
            series_f64(rng, tr),
        ],
    }
}

fn vec_series_ivl(v: &VSer<f64>) -> VSer<Ivl> {
    let conv = |s: &Ser<f64>| {
        let mut r = Ser::<Ivl>::constant(Ivl::from(0.0));
        for i in 0..=MAX_S {
            for k in 0..=STORE_E {
                r.set(i, k, Ivl::from(s.at(i, k)));
            }
        }
        r
    };
    VSer {
        a: [conv(&v.a[0]), conv(&v.a[1]), conv(&v.a[2])],
    }
}

/// `s_vector_series`: the vector identities hold coefficient by coefficient. Over doubles
/// with small integer coefficients every step is exact; over intervals the exact value lies
/// inside.
#[test]
fn vector_series_obey_the_vector_identities() {
    let mut rng = Rng(0x7704_0010);
    for _ in 0..200 {
        let (s, e) = (rng.below(4) as usize, rng.below(3) as usize);
        let tr = Trunc::new(s, e).unwrap();
        let (p, q, r) = (
            vec_series(&mut rng, tr),
            vec_series(&mut rng, tr),
            vec_series(&mut rng, tr),
        );
        let zero = Ser::<f64>::constant(0.0);
        let same = |x: &Ser<f64>, y: &Ser<f64>| {
            for i in 0..=s {
                for k in 0..=e {
                    assert_eq!(x.at(i, k), y.at(i, k), "c[{i}][{k}]");
                }
            }
        };
        // a x b is orthogonal to a and to b
        let c = p.cross(&q, tr);
        same(&c.dot(&p, tr), &zero);
        same(&c.dot(&q, tr), &zero);
        // antisymmetric: a x b = -(b x a)
        let c2 = q.cross(&p, tr);
        for j in 0..3 {
            same(&c.a[j].add(&c2.a[j], tr), &zero);
        }
        // Lagrange: |a x b|^2 = |a|^2 |b|^2 - (a . b)^2
        let lhs = c.dot(&c, tr);
        let rhs = p
            .dot(&p, tr)
            .mul(&q.dot(&q, tr), tr)
            .sub(&p.dot(&q, tr).mul(&p.dot(&q, tr), tr), tr);
        same(&lhs, &rhs);
        // the scalar triple product is cyclic
        same(&p.dot(&q.cross(&r, tr), tr), &q.dot(&r.cross(&p, tr), tr));
        // dot is bilinear in a sum, and `times` by a series is the product of each component
        let sum = q.add(&r, tr);
        same(&p.dot(&sum, tr), &p.dot(&q, tr).add(&p.dot(&r, tr), tr));
        let k = series_f64(&mut rng, tr);
        let t = p.times(&k, tr);
        for j in 0..3 {
            same(&t.a[j], &p.a[j].mul(&k, tr));
        }
        // intervals: the integer truth of each coefficient is inside
        let (pi, qi) = (vec_series_ivl(&p), vec_series_ivl(&q));
        let cross = pi.cross(&qi, tr);
        let dot = pi.dot(&qi, tr);
        let dot_f = p.dot(&q, tr);
        for i in 0..=s {
            for kk in 0..=e {
                let v = dot_f.at(i, kk);
                assert!(
                    dot.at(i, kk).lo <= v && v <= dot.at(i, kk).hi,
                    "dot c[{i}][{kk}]"
                );
                for j in 0..3 {
                    let w = c.a[j].at(i, kk);
                    assert!(
                        cross.a[j].at(i, kk).lo <= w && w <= cross.a[j].at(i, kk).hi,
                        "cross {j} c[{i}][{kk}]"
                    );
                }
            }
        }
    }
}

/// `a_series_reciprocal_inverts` ground: `inv_sqrt(a)^2 * a` is the constant series 1, exact
/// in intervals' enclosure; a non-positive constant is refused.
#[test]
fn the_inverse_square_root_series_inverts() {
    let mut rng = Rng(0x7704_0011);
    for _ in 0..200 {
        let (s, e) = (rng.below(5) as usize, rng.below(4) as usize);
        let tr = Trunc::new(s, e).unwrap();
        let mut a = Ser::<Ivl>::constant(Ivl::from(0.0));
        for i in 0..=s {
            for k in 0..=e {
                let v = if i + k == 0 {
                    1.0 + rng.unit() * 8.0
                } else {
                    (rng.unit() - 0.5) * 0.5
                };
                a.set(i, k, Ivl::from(v));
            }
        }
        let r = a.inv_sqrt(tr).expect("a positive constant term");
        let id = r.mul(&r, tr).mul(&a, tr);
        for i in 0..=s {
            for k in 0..=e {
                let want = if i + k == 0 { 1.0 } else { 0.0 };
                let c = id.at(i, k);
                assert!(
                    c.lo <= want && want <= c.hi,
                    "(r^2 a)[{i}][{k}] = {c:?}, want {want}"
                );
                // and tight: within 1e-9 of it
                assert!(c.hi - c.lo < 1e-9, "(r^2 a)[{i}][{k}] = {c:?} is loose");
            }
        }
    }
    let tr = Trunc::new(2, 1).unwrap();
    for c0 in [0.0, -1.0, f64::NAN] {
        assert!(
            Ser::<f64>::constant(c0).inv_sqrt(tr).is_err(),
            "constant term {c0}"
        );
    }
    assert!(
        Ser::<Ivl>::constant(Ivl::new(-1.0, 1.0))
            .inv_sqrt(tr)
            .is_err()
    );
}

// ---- certified error bounds -------------------------------------------------------------

/// `v` as a three-vector from doubles.
fn vec3(rng: &mut Rng, lo: i32, hi: i32) -> Vec3 {
    Vec3::new(rng.double(lo, hi), rng.double(lo, hi), rng.double(lo, hi))
}

fn dot_exact(a: [f64; 3], b: [f64; 3]) -> Rat {
    add(
        &add(&mul(&rat(a[0]), &rat(b[0])), &mul(&rat(a[1]), &rat(b[1]))),
        &mul(&rat(a[2]), &rat(b[2])),
    )
}

fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// `gamma` and `UNIT`: the unit roundoff is half the machine epsilon, `gamma(n) = n u / (1
/// - n u)` exactly, increasing; and a chain of `n` rounded operations moves a result by no
/// more than `gamma(n)` of the terms' size (Higham): the chain does not drift past it.
#[test]
fn gamma_bounds_a_chain_of_roundings() {
    assert_eq!(certified::UNIT, 2f64.powi(-53));
    assert_eq!(gamma(0), 0.0);
    let mut last = 0.0;
    for n in 1..200 {
        let nu = n as f64 * certified::UNIT;
        let g = gamma(n);
        assert!(
            g > last && (g - nu / (1.0 - nu)).abs() <= 2.0 * ulp(g),
            "gamma({n})"
        );
        last = g;
    }
    let mut rng = Rng(0x7704_0012);
    for _ in 0..3000 {
        // a running sum of n terms of random size and sign: n - 1 additions
        let n = 2 + rng.below(40) as usize;
        let xs: Vec<f64> = (0..n).map(|_| rng.double(-6, 6)).collect();
        let mut fl = xs[0];
        let mut exact = rat(xs[0]);
        let mut size = xs[0].abs();
        for &x in &xs[1..] {
            fl += x;
            exact = add(&exact, &rat(x));
            size += x.abs();
        }
        let err = sub(&rat(fl), &exact).abs();
        let bound = mul(&rat(gamma(n - 1)), &rat(size));
        // gamma is itself a double; allow its own rounding (a relative 1e-15 of the bound)
        assert!(
            err <= add(&bound, &mul(&bound, &rat(1e-15))),
            "sum of {n} terms drifted past gamma"
        );
        // a chain of n products: relative error gamma(n - 1)
        let mut fp = xs[0];
        let mut ep = rat(xs[0]);
        for &x in &xs[1..] {
            fp *= x;
            ep = mul(&ep, &rat(x));
        }
        let perr = sub(&rat(fp), &ep).abs();
        let pbound = mul(&rat(gamma(n - 1)), &ep.abs());
        assert!(
            perr <= add(&pbound, &mul(&pbound, &rat(1e-15))),
            "product of {n} drifted past gamma"
        );
    }
}

/// `dot_error`: vectors of length at most about 1 with components within `ea` and `eb` of
/// exact: the computed dot of the perturbed vectors is within the bound of the exact dot of
/// the exact ones. Monotone in both errors.
#[test]
fn dot_error_covers_the_perturbed_dot() {
    let mut rng = Rng(0x7704_0013);
    for _ in 0..4000 {
        let unit = |rng: &mut Rng| {
            let v = vec3(rng, -3, 0);
            let l = (v.x * v.x + v.y * v.y + v.z * v.z).sqrt();
            Vec3::new(v.x / l, v.y / l, v.z / l)
        };
        let ea = if rng.below(4) == 0 {
            0.0
        } else {
            2f64.powi(-(rng.below(50) as i32) - 5)
        };
        let eb = if rng.below(4) == 0 {
            0.0
        } else {
            2f64.powi(-(rng.below(50) as i32) - 5)
        };
        let (a, b) = (unit(&mut rng), unit(&mut rng));
        // a perturbation of each component by up to e (rounded: a bit inside the bound)
        let jig = |v: Vec3, e: f64, rng: &mut Rng| {
            let mut d = || (rng.unit() * 2.0 - 1.0) * e;
            Vec3::new(v.x + d(), v.y + d(), v.z + d())
        };
        let (pa, pb) = (jig(a, ea, &mut rng), jig(b, eb, &mut rng));
        let exact = dot_exact(arr(a), arr(b));
        let got = certified::dot(pa, pb, ea, eb);
        assert_eq!(got.value, pa.dot(pb));
        let err = sub(&rat(got.value), &exact).abs();
        assert!(
            err <= rat(got.bound),
            "ea {ea:e} eb {eb:e}: error exceeds the bound {:e}",
            got.bound
        );
        assert_eq!(got.bound, certified::dot_error(ea, eb));
    }
    // monotone, and at zero input error it is the rounding of three terms
    assert!(certified::dot_error(1e-10, 1e-10) > certified::dot_error(1e-12, 1e-10));
    assert!(certified::dot_error(1e-10, 1e-10) > certified::dot_error(1e-10, 1e-12));
    assert!(certified::dot_error(0.0, 0.0) >= gamma(3));
    assert!(certified::dot_error(0.0, 0.0) <= 1.01 * gamma(3));
}

/// `unit_error` and `unit_error_of`: each component of the unit vector the kernel makes is
/// within the bound of the exact `v / |v|`, from exact input and from input within `ec` of a
/// vector whose exact direction is judged.
#[test]
fn unit_vector_errors_cover_the_normalisation() {
    let mut rng = Rng(0x7704_0014);
    let k = 130;
    for _ in 0..3000 {
        let v = vec3(&mut rng, -30, 30);
        let Some(u) = certified::unit(v) else {
            continue;
        };
        // exact |v|: a lower and an upper bound at 2^-k relative to the squared length
        let l2 = dot_exact(arr(v), arr(v));
        let mag = l2.log2_approx().unwrap();
        let sh = (k - mag / 2) as i64;
        let lo = l2.sqrt_floor_at(sh).unwrap();
        let hi = add(&lo, &rat(2f64.powi(-(sh as i32))));
        // |u_i - v_i / |v|| <= unit_error, exactly: compare u_i |v| with v_i
        let bound = rat(certified::unit_error());
        for (ui, vi) in arr(u).into_iter().zip(arr(v)) {
            for len in [&lo, &hi] {
                let off = sub(&mul(&rat(ui), len), &rat(vi)).abs();
                assert!(
                    off <= mul(&bound, len),
                    "v {v:?}: component {ui:e} of {vi:e}"
                );
            }
        }
        // unit_error_of: v within ec of a vector c; the unit of v is within the bound of
        // the exact unit of c
        let ec = 2f64.powi(-(rng.below(40) as i32) - 12) * (l2.to_f64().sqrt());
        let c = Vec3::new(
            v.x + ec * (rng.unit() * 2.0 - 1.0),
            v.y + ec * (rng.unit() * 2.0 - 1.0),
            v.z + ec * (rng.unit() * 2.0 - 1.0),
        );
        let cl2 = dot_exact(arr(c), arr(c));
        let cmag = cl2.log2_approx().unwrap();
        let csh = (k - cmag / 2) as i64;
        let clo = cl2.sqrt_floor_at(csh).unwrap();
        let chi = add(&clo, &rat(2f64.powi(-(csh as i32))));
        // the bound is stated in terms of the error ec of v (the given), c's length
        let b2 = rat(certified::unit_error_of(ec, c.length()));
        for (ui, ci) in arr(u).into_iter().zip(arr(c)) {
            for len in [&clo, &chi] {
                let off = sub(&mul(&rat(ui), len), &rat(ci)).abs();
                assert!(
                    off <= mul(&b2, len),
                    "v {v:?} c {c:?}: component {ui:e} vs {ci:e}"
                );
            }
        }
    }
    // refused: not finite, too short, an overflowing square is outside this bound
    assert!(certified::unit(Vec3::new(f64::NAN, 0.0, 0.0)).is_none());
    assert!(certified::unit(Vec3::new(f64::INFINITY, 0.0, 0.0)).is_none());
    assert!(certified::unit(Vec3::new(0.0, 0.0, 0.0)).is_none());
    assert!(certified::unit(Vec3::new(1e-13, 0.0, 0.0)).is_none());
    assert!(certified::unit(Vec3::new(1e200, 0.0, 0.0)).is_none());
    // closed form: (3, 4, 12) / 13
    let u = certified::unit(Vec3::new(3.0, 4.0, 12.0)).unwrap();
    for (x, w) in arr(u).into_iter().zip([3.0, 4.0, 12.0]) {
        assert!((x - w / 13.0).abs() <= certified::unit_error());
    }
}

/// `distance`, `difference`, `one_minus_dot`: the computed value is within its bound of the
/// exact value, also for points close together (squares underflowing) and far apart.
#[test]
fn distance_and_difference_bounds_hold_the_exact_value() {
    let mut rng = Rng(0x7704_0015);
    for case in 0..3000 {
        let (lo, hi) = match case % 3 {
            0 => (-20, 20),
            1 => (-540, -500), // squares of differences underflow
            _ => (480, 500),
        };
        let a = vec3(&mut rng, lo, hi);
        let b = vec3(&mut rng, lo, hi);
        let d = certified::distance(
            scx_num::vector3d::Point3::new(a.x, a.y, a.z),
            scx_num::vector3d::Point3::new(b.x, b.y, b.z),
        );
        let diff = [a.x - b.x, a.y - b.y, a.z - b.z];
        // exact: |a - b|^2 from the exact differences
        let ex = [
            sub(&rat(a.x), &rat(b.x)),
            sub(&rat(a.y), &rat(b.y)),
            sub(&rat(a.z), &rat(b.z)),
        ];
        let l2 = add(
            &add(&mul(&ex[0], &ex[0]), &mul(&ex[1], &ex[1])),
            &mul(&ex[2], &ex[2]),
        );
        if d.value.is_finite() && d.bound.is_finite() {
            // |value - |a-b|| <= bound  <=>  (value - bound)^2 <= l2 <= (value + bound)^2, the
            // left taken as 0 when value < bound
            let hi_end = add(&rat(d.value), &rat(d.bound));
            assert!(
                l2 <= mul(&hi_end, &hi_end),
                "distance {a:?} {b:?}: value {:e}",
                d.value
            );
            if d.value > d.bound {
                let lo_end = sub(&rat(d.value), &rat(d.bound));
                assert!(
                    mul(&lo_end, &lo_end) <= l2,
                    "distance {a:?} {b:?}: value {:e}",
                    d.value
                );
            }
        }
        let _ = diff;
        let e = certified::difference(a.x, b.x);
        let exact = sub(&rat(a.x), &rat(b.x)).abs();
        assert!(
            sub(&rat(e.value), &exact).abs() <= rat(e.bound),
            "difference"
        );
    }
    // one_minus_dot of unit vectors
    for _ in 0..2000 {
        let u = |rng: &mut Rng| {
            let v = vec3(rng, -2, 1);
            let l = (v.x * v.x + v.y * v.y + v.z * v.z).sqrt();
            Vec3::new(v.x / l, v.y / l, v.z / l)
        };
        let (a, b) = (u(&mut rng), u(&mut rng));
        let r = certified::one_minus_dot(a, b, 0.0, 0.0);
        let exact = sub(&Rat::from(1), &dot_exact(arr(a), arr(b)));
        assert!(
            sub(&rat(r.value), &exact).abs() <= rat(r.bound),
            "one_minus_dot"
        );
    }
}

/// `Bounded::at_most` and `above` decide only what the bound proves: for every exact value
/// inside `value +- bound` a `Yes` is true and a `No` false.
#[test]
fn a_bound_decides_only_what_it_proves_against_every_exact_value() {
    let mut rng = Rng(0x7704_0016);
    for _ in 0..20_000 {
        let value = rng.double(-3, 3);
        let bound = if rng.below(5) == 0 {
            0.0
        } else {
            rng.double(-12, 0).abs()
        };
        let tol = if rng.below(3) == 0 {
            value
        } else {
            value + (rng.unit() - 0.5) * bound * 4.0
        };
        let b = certified::Bounded { value, bound };
        let verdict = b.at_most(tol);
        // exact values the bound allows: the ends and the value
        for ev in [
            sub(&rat(value), &rat(bound)),
            rat(value),
            add(&rat(value), &rat(bound)),
        ] {
            match verdict {
                certified::Verdict::Yes => assert!(ev <= rat(tol), "{b:?} tol {tol:e}"),
                certified::Verdict::No => assert!(ev > rat(tol), "{b:?} tol {tol:e}"),
                certified::Verdict::Undecided => {}
            }
        }
        // above is the other side
        let a = b.above(tol);
        assert_eq!(
            a,
            match verdict {
                certified::Verdict::Yes => certified::Verdict::No,
                certified::Verdict::No => certified::Verdict::Yes,
                certified::Verdict::Undecided => certified::Verdict::Undecided,
            }
        );
    }
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            certified::Bounded {
                value: 1.0,
                bound: bad
            }
            .at_most(0.0),
            certified::Verdict::Undecided
        );
    }
    assert_eq!(
        certified::Bounded {
            value: f64::NAN,
            bound: 0.0
        }
        .at_most(0.0),
        certified::Verdict::Undecided
    );
}
