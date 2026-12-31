// Written for solidcorex. Apache-2.0.
//! `Trig` over `Ivl` at the hard inputs (research 79 TE0): each enclosure holds the true
//! value. The truth is [`scx_testkit::mp`]'s correctly rounded result `r`, decided by
//! interval arithmetic at up to 4096 bits, nothing of `fmath`'s: the true value lies within
//! half an ulp of `r`, so an enclosure that reaches `r`'s neighbour on each side (or a bound
//! the function cannot pass, as `[-1, 1]` for the sine) holds it.
//!
//! The inputs are CORE-MATH's worst cases (`scx-fmath`'s `tests/data/core-math`, the ones its `fmath_worst.rs`
//! checks `fmath` on): each as a point interval and as the interval of its two neighbours,
//! which holds it. Then the critical points of the sine and cosine, an overflowing `sinh`,
//! and random intervals sampled inside.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used,
    clippy::float_cmp
)]

use scx_base::hash::Rng;
use scx_num::interval::Ivl;
use scx_num::math::HALF_PI;
use scx_num::trig::Trig;
use scx_testkit::mp;

/// The inputs of a `.wc` file: `x`, or `(x, y)` for a line `x,y`.
fn inputs(text: &str) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    for line in text.lines() {
        let d = line.split('#').next().unwrap_or("").trim();
        if d.is_empty() {
            continue;
        }
        let num = |s: &str| {
            let s = s.split_whitespace().next().unwrap_or("");
            mp::parse_f64(s).unwrap_or_else(|| panic!("bad input {line:?}"))
        };
        let mut it = d.split(',');
        let x = num(it.next().unwrap());
        let y = it.next().map_or(0.0, num);
        out.push((x, y));
    }
    assert!(out.len() >= 1000, "{} inputs", out.len());
    out
}

/// Whether `i` holds every real within half an ulp of `r`, or reaches the bounds `floor`
/// and `ceil` the function's values never pass. An infinite `r` (an overflow) is a value
/// past `f64::MAX`: `next_down(inf)` is `f64::MAX`.
fn holds(i: Ivl, r: f64, floor: f64, ceil: f64) -> bool {
    (i.lo <= r.next_down() || i.lo <= floor) && (i.hi >= r.next_up() || i.hi >= ceil)
}

/// The point interval at `x` and the interval of its two neighbours, both holding `x`.
fn around(x: f64) -> [Ivl; 2] {
    [Ivl::new(x, x), Ivl::new(x.next_down(), x.next_up())]
}

/// The sine and cosine of the intervals around each input hold the true values; returns
/// how many enclosures were narrower than `[-1, 1]`.
fn sin_cos_file(text: &str, sine: bool) -> usize {
    let mut tight = 0;
    let mut bad = Vec::new();
    for (x, _) in inputs(text) {
        let r = if sine { mp::sin(x) } else { mp::cos(x) };
        let Some(r) = r else { continue };
        for i in around(x) {
            let (s, c) = Trig::sin_cos(i);
            let e = if sine { s } else { c };
            if e.hi - e.lo < 2.0 {
                tight += 1;
            }
            if !holds(e, r, -1.0, 1.0) {
                bad.push(format!("{x:e} in {i:?}: {e:?} misses {r:e}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}:\n{}", bad.len(), bad.join("\n"));
    tight
}

#[test]
fn sine_at_the_worst_cases() {
    let tight = sin_cos_file(
        include_str!("../../scx-fmath/tests/data/core-math/sin.wc"),
        true,
    );
    // most of the file's inputs are huge, where the enclosure is [-1, 1]; the rest count
    assert!(tight > 100, "{tight}");
}

#[test]
fn cosine_at_the_worst_cases() {
    let tight = sin_cos_file(
        include_str!("../../scx-fmath/tests/data/core-math/cos.wc"),
        false,
    );
    assert!(tight > 100, "{tight}");
}

#[test]
fn arc_tangent_at_the_worst_cases() {
    // atan x is the angle of (1, x): `atan2` over the box x by [1, 1]
    let mut bad = Vec::new();
    for (x, _) in inputs(include_str!("../../scx-fmath/tests/data/core-math/atan.wc")) {
        let Some(r) = mp::atan(x) else { continue };
        for i in around(x) {
            let a = <Ivl as Trig>::atan2(i, Ivl::new(1.0, 1.0));
            if !holds(a, r, f64::NEG_INFINITY, f64::INFINITY) || a.hi - a.lo > 1e-12 {
                bad.push(format!("atan {x:e}: {a:?} misses {r:e}"));
            }
        }
    }
    for (y, x) in inputs(include_str!(
        "../../scx-fmath/tests/data/core-math/atan2.wc"
    )) {
        let Some(r) = mp::atan2(y, x) else { continue };
        for (iy, ix) in around(y).into_iter().zip(around(x)) {
            let a = <Ivl as Trig>::atan2(iy, ix);
            if !holds(a, r, f64::NEG_INFINITY, f64::INFINITY) {
                bad.push(format!("atan2 ({y:e}, {x:e}): {a:?} misses {r:e}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn hyperbolic_at_the_worst_cases() {
    let mut bad = Vec::new();
    for (x, _) in inputs(include_str!("../../scx-fmath/tests/data/core-math/sinh.wc")) {
        let Some(r) = mp::sinh(x) else { continue };
        for i in around(x) {
            let s = Trig::sinh_cosh(i).0;
            if !holds(s, r, f64::NEG_INFINITY, f64::INFINITY) {
                bad.push(format!("sinh {x:e}: {s:?} misses {r:e}"));
            }
        }
    }
    for (x, _) in inputs(include_str!("../../scx-fmath/tests/data/core-math/cosh.wc")) {
        let Some(r) = mp::cosh(x) else { continue };
        for i in around(x) {
            let c = Trig::sinh_cosh(i).1;
            if !holds(c, r, 1.0, f64::INFINITY) {
                bad.push(format!("cosh {x:e}: {c:?} misses {r:e}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn every_critical_point_reaches_its_extreme() {
    // k pi/2 lies within 1.5 ulps of the double `k * HALF_PI` (two roundings of 2^-53
    // relative), so the interval of 4 ulps either side holds it, and the enclosure must
    // reach that point's +-1
    for k in -3000i64..=3000 {
        let d = k as f64 * HALF_PI;
        let (mut lo, mut hi) = (d, d);
        for _ in 0..4 {
            lo = lo.next_down();
            hi = hi.next_up();
        }
        let (s, c) = Trig::sin_cos(Ivl::new(lo, hi));
        let reached = match k.rem_euclid(4) {
            0 => c.hi >= 1.0,
            1 => s.hi >= 1.0,
            2 => c.lo <= -1.0,
            _ => s.lo <= -1.0,
        };
        assert!(
            reached,
            "k = {k}: [{lo:e}, {hi:e}] gives sin {s:?}, cos {c:?}"
        );
        // and the other function is near zero there, so its enclosure holds zero
        let other = if k.rem_euclid(2) == 0 { s } else { c };
        assert!(other.lo <= 0.0 && 0.0 <= other.hi, "k = {k}: {other:?}");
    }
}

#[test]
fn an_overflowing_sinh_is_an_end_at_the_largest_double() {
    // sinh and cosh of 711 are past f64::MAX: the end is f64::MAX, not a NaN (`inf - inf`)
    let (s, c) = Trig::sinh_cosh(Ivl::new(711.0, 712.0));
    assert_eq!((s.lo, s.hi), (f64::MAX, f64::INFINITY));
    assert_eq!((c.lo, c.hi), (f64::MAX, f64::INFINITY));
    let (s, c) = Trig::sinh_cosh(Ivl::new(-712.0, -711.0));
    assert_eq!((s.lo, s.hi), (f64::NEG_INFINITY, f64::MIN));
    assert_eq!((c.lo, c.hi), (f64::MAX, f64::INFINITY));
    // just past the overflow (ln(2 f64::MAX) = 710.4758...), a point interval
    let s = Trig::sinh_cosh(Ivl::new(710.5, 710.5)).0;
    assert!(holds(s, f64::INFINITY, 0.0, f64::INFINITY), "{s:?}");
}

#[test]
fn random_intervals_hold_their_sampled_values() {
    let mut rng = Rng::new(0x7E0);
    let mut bad = Vec::new();
    for n in 0..600i32 {
        // centres from 1e-6 to 1e4 and widths from an ulp to several turns
        let ten = |k: i32| scx_num::fmath::powi(10.0, k);
        let centre = rng.next_signed_unit() * ten(n % 11 - 6);
        let width = ten(-((n / 11) % 16)) * rng.next_f64();
        let i = Ivl::new(centre - width, centre + width);
        let (s, c) = Trig::sin_cos(i);
        let (sh, ch) = Trig::sinh_cosh(Ivl::new(i.lo / 1e3, i.hi / 1e3));
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let x = i.lo + t * (i.hi - i.lo);
            if x < i.lo || x > i.hi {
                continue;
            }
            if let Some(r) = mp::sin(x)
                && !holds(s, r, -1.0, 1.0)
            {
                bad.push(format!("sin {x:e} in {i:?}: {s:?}"));
            }
            if let Some(r) = mp::cos(x)
                && !holds(c, r, -1.0, 1.0)
            {
                bad.push(format!("cos {x:e} in {i:?}: {c:?}"));
            }
            let xh = x / 1e3;
            if xh < i.lo / 1e3 || xh > i.hi / 1e3 {
                continue;
            }
            if let Some(r) = mp::sinh(xh)
                && !holds(sh, r, f64::NEG_INFINITY, f64::INFINITY)
            {
                bad.push(format!("sinh {xh:e}: {sh:?}"));
            }
            if let Some(r) = mp::cosh(xh)
                && !holds(ch, r, 1.0, f64::INFINITY)
            {
                bad.push(format!("cosh {xh:e}: {ch:?}"));
            }
        }
    }
    assert!(bad.is_empty(), "{}:\n{}", bad.len(), bad.join("\n"));
}
