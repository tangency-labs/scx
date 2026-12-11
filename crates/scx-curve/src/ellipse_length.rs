// Written for solidcorex. Apache-2.0.
//! An ellipse's arc length as a certified bracket from its speed's cosine series (PF2976).
//!
//! The pin bounds an ellipse's length through its B-spline, piece by piece
//! (`length_bound.rs` `spline_bound`, [`scx_nurbs::length`] here). Those brackets narrow with
//! the square of the piece length, so a long, curved ellipse runs out of pieces first: the
//! ellipse of semi-axes 15 and 8 stops at the pin's 65,536 pieces with a bracket 1.2e-7 wide,
//! its middle 1.4e-8 from the exact perimeter. Its speed has a closed form whose series
//! converges geometrically, so here the bracket is as narrow as asked down to its rounding,
//! from a few dozen evaluations, and the same for every ellipse with the same semi-axes and
//! range wherever it lies.
//!
//! **The series.** The ellipse `a cos t x + b sin t y` has speed
//! `f(t) = sqrt(a^2 sin^2 t + b^2 cos^2 t) = h(2t)`, `h(p) = sqrt(A - B cos p)`,
//! `A = (a^2 + b^2) / 2`, `B = (a^2 - b^2) / 2`. `h` is even and `2 pi` periodic,
//! `h = c_0 + sum c_k cos(k p)`, so the length over `[t1, t2]` is
//! `c_0 (t2 - t1) + sum c_k (sin 2k t2 - sin 2k t1) / 2k`.
//!
//! **The bound.** `A - B cos p` is zero only at `Im p = +-beta`, `e^-beta = q = |a - b| / (a + b)`,
//! and in the strip between, `|A - B cos p| <= A + |B| cosh(Im p) <= 2A`, so `h` is analytic
//! there and at most `M = sqrt(a^2 + b^2)`. Its coefficients are then `|c_k| <= 2 M q^k`
//! (the contour moved to `Im p = +-beta`). The trapezoid rule on `N` points gives
//! `c_k` (`k <= K = N / 2`) to within the aliased terms, `2 M (q^(N-k) + q^(N+k)) / (1 - q^N)`
//! (`2 M q^N / (1 - q^N)` for `c_0`), and the terms past `K` add at most
//! `2 M q^(K+1) / (1 - q)` times the largest `|sin 2k t2 - sin 2k t1| / 2k` past `K`, which
//! is at most `1 / k` and at most `D`, the range's length. In all, with `d = min(D, 1)` and
//! `e = min(D, 1 / (K + 1))`,
//! `E <= 2 M (D q^N / (1 - q^N) + d (q^K + q^(N+1)) / ((1 - q)(1 - q^N)) + e q^(K+1) / (1 - q))`.
//!
//! **Rounding.** Every value is an interval rounded outward ([`Ivl`]); the nodes' cosines and
//! the ends' sines are `fmath`'s, correctly rounded, widened by their arguments' rounding.
//! The bracket is the interval's ends widened by `E`.
//!
//! **Cost.** `N` doubles from 8 until `E` is within half the width asked, or within the
//! rounding of the length itself; the series takes `N K` products. Past [`MOST_PRODUCTS`]
//! (a flat ellipse, `q` near 1: 10 by 0.5 takes 1024 nodes at width 1e-9, 10 by 0.1 more),
//! [`bracket`] gives `None` and the caller takes the B-spline's bracket, as before.

use core::f64::consts::TAU;

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_up};
use scx_nurbs::length::{LengthBracket, MAX_PIECES, Short};

/// The fewest nodes tried: two per quarter turn of the series' argument.
const FIRST_NODES: usize = 8;

/// The most products the series takes (`N K`), past which the B-spline's bracket is taken
/// instead: eight per piece the pin's halving may make ([`MAX_PIECES`]), 1024 nodes.
// perf: measured 12-11 (instructions:u, debug assertions off): a series product costs 8 to
// 16 instructions and a B-spline piece about 18,000, so the series at this cap (9.5M on the
// ellipse 10 by 0.5 at width 1e-9) costs what about 530 pieces do; an ellipse's B-spline
// bracket at width 1e-9 takes 10^4 to 65,536 pieces (1.18e9 on 15 by 8, against 0.11M for
// its series). An arc of a flat ellipse asked a loose width can cost more than its few
// pieces did: 10 by 0.5 over 1.5 at 1e-3, 2.6M against 0.77M (SD355).
const MOST_PRODUCTS: usize = 8 * MAX_PIECES;

/// `[x - e, x + e]`, rounded outward.
fn around(x: f64, e: f64) -> Ivl {
    Ivl::outward_ulp(x - e, x + e)
}

/// The truncation bound `E` for `n` nodes (module docs), rounded up; infinite where it does
/// not hold (`q` not below 1).
#[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation)] // counts
fn truncation(n: usize, q: f64, one_less_q: f64, m: f64, span: f64) -> f64 {
    let k = n / 2;
    let pow = |e: usize| round_up(fmath::powi(q, e as i32));
    let qn = pow(n);
    let one_less_qn = (1.0 - qn) * (1.0 - f64::EPSILON);
    if !(one_less_q > 0.0 && one_less_qn > 0.0) {
        return f64::INFINITY;
    }
    let aliased_0 = span * qn / one_less_qn;
    // each `|sin 2k t2 - sin 2k t1| / 2k` is at most `1 / k` and at most the span
    let aliased = span.min(1.0) * (pow(k) + pow(n + 1)) / (one_less_q * one_less_qn);
    let tail = span.min(1.0 / (k as f64 + 1.0)) * pow(k + 1) / one_less_q;
    // each of the dozen operations above rounds once: `gamma_12` of the sum covers them
    2.0 * m * (aliased_0 + aliased + tail) * (1.0 + scx_num::certified::gamma(12))
}

/// The nodes the series takes for the ellipse of semi-axes `a` and `b` over `range` and the
/// width asked (module docs, **Cost**), with the truncation bound `E` it leaves and the
/// range's span; `None` where they would cost more than [`MOST_PRODUCTS`] or the bound does
/// not hold. Decided before any node is evaluated.
#[allow(clippy::cast_precision_loss)] // counts
pub(crate) fn nodes(a: f64, b: f64, range: Extent1d, width: f64) -> Option<(usize, f64, Ivl)> {
    let (t1, t2) = (range.min(), range.max());
    if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite()) {
        return None;
    }
    let span = Ivl::from(t2).sub_ulp(Ivl::from(t1));
    // `q` rounded up and `1 - q` (as `2 min / (a + b)`, exact in form) rounded down
    let sum = a + b;
    let q = round_up(round_up((a - b).abs()) / (sum - sum * f64::EPSILON));
    let one_less_q = 2.0 * a.min(b) / round_up(sum);
    let one_less_q = one_less_q - one_less_q * f64::EPSILON;
    let m = round_up(round_up(a * a + b * b).sqrt());
    let floor = f64::EPSILON * m * span.hi.max(TAU);
    let mut n = FIRST_NODES;
    let mut cut = truncation(n, q, one_less_q, m, span.hi);
    while cut > 0.5 * width && cut > floor {
        n *= 2;
        if n * (n / 2) > MOST_PRODUCTS {
            return None;
        }
        cut = truncation(n, q, one_less_q, m, span.hi);
    }
    cut.is_finite().then_some((n, cut, span))
}

/// The length of the ellipse of semi-axes `a` and `b` over `range` (its angle), as a
/// certified bracket no wider than `width` where its rounding lets it be (module docs), on
/// `n` nodes leaving the truncation bound `cut` over `span` (from [`nodes`]); `None` where
/// the sum is not finite.
pub(crate) fn bracket(
    a: f64,
    b: f64,
    range: Extent1d,
    width: f64,
    (n, cut, span): (usize, f64, Ivl),
) -> Option<LengthBracket> {
    let length = series(a, b, range.min(), range.max(), span, n)?;
    let lower = (length.lo - cut).max(0.0);
    let upper = round_up(length.hi + cut);
    let lower = (lower - lower * f64::EPSILON).max(0.0);
    Some(LengthBracket {
        lower,
        upper,
        pieces: n,
        short: (upper - lower > width).then_some(Short::Floor),
    })
}

/// About the narrowest bracket the series can give for the ellipse of semi-axes `a` and `b`
/// over `range` (ellipse-review-1 note 2): its stop test's floor, `eps M max(D, 2 pi)`, and
/// the ends' sines' rounding, `eps (2k|t| + 1)` on each of the two sines of the term `k`,
/// whose coefficient is at most `2 M q^k` over `2k`, summing to about
/// `4 eps M |t| q / (1 - q)` with `|t|` the larger end. An estimate for choosing the route
/// ([`crate::conic_length::ellipse_route`]), not a bound; infinite where `q` is not
/// below 1.
pub(crate) fn floor(a: f64, b: f64, range: Extent1d) -> f64 {
    let (t1, t2) = (range.min(), range.max());
    let (a, b) = (a.abs(), b.abs());
    let q = (a - b).abs() / (a + b);
    let m = (a * a + b * b).sqrt();
    let far = t1.abs().max(t2.abs());
    let sines = if q > 0.0 {
        4.0 * far * q / (2.0 * a.min(b) / (a + b))
    } else {
        0.0
    };
    let floor = f64::EPSILON * m * ((t2 - t1).max(TAU) + sines);
    if floor.is_nan() { f64::INFINITY } else { floor }
}

/// The series' sum on `n` nodes (`n` a power of two), as an interval holding the exact sum
/// of its terms. The nodes' speeds are intervals; each coefficient's sum over the nodes runs
/// in plain doubles, its rounding bounded a priori (`gamma_n` of the sum of the speeds, which
/// bounds the sum of the terms' sizes, the cosines being at most 1), and the coefficients
/// are combined in intervals.
#[allow(clippy::cast_precision_loss)] // counts
fn series(a: f64, b: f64, t1: f64, t2: f64, span: Ivl, n: usize) -> Option<Ivl> {
    let (aa, bb) = (
        Ivl::from(a).mul_ulp(Ivl::from(a)),
        Ivl::from(b).mul_ulp(Ivl::from(b)),
    );
    let half = Ivl::from(0.5);
    let big_a = aa.add_ulp(bb).mul_ulp(half);
    let big_b = aa.sub_ulp(bb).mul_ulp(half);
    let nf = n as f64;
    // cos(2 pi j / n): `TAU` is within 2.5e-16 of 2 pi, the product and the quotient (by a
    // power of two, exact) round once, so the argument is within `eps (x + 1)` of the exact
    // one, and the cosine, correctly rounded, within that and `eps / 2` more
    let cos_err = 2.0 * f64::EPSILON * (TAU + 1.0);
    let cosines: Vec<f64> = (0..n).map(|j| fmath::cos(TAU * j as f64 / nf)).collect();
    // each node's speed as a double and a bound on its distance from the exact speed
    let mut speeds = Vec::with_capacity(n);
    let (mut sum, mut sum_err) = (0.0_f64, 0.0_f64);
    for &c in &cosines {
        let s = big_a.sub_ulp(big_b.mul_ulp(around(c, cos_err))).sqrt();
        if !s.is_finite() {
            return None;
        }
        let mid = s.mid();
        let err = round_up((s.hi - mid).max(mid - s.lo));
        speeds.push(mid);
        sum += mid;
        sum_err += err;
    }
    // a coefficient's sum `sum_j s_j cos(k p_j)` is within this of the exact one: the
    // speeds' and the cosines' errors, and `gamma_(n+1)` of the sum of the terms' sizes
    let gn = scx_num::certified::gamma(n + 2);
    let coeff_err =
        round_up((sum * cos_err + sum_err * (1.0 + cos_err) + gn * sum) * (1.0 + gn) * 2.0 / nf);
    let c0 = around(sum / nf, round_up((sum_err + gn * sum) * (1.0 + gn) / nf));
    let mut length = c0.mul_ulp(span);
    let sine = |x: f64| around(fmath::sin(x), f64::EPSILON * (x.abs() + 1.0));
    for k in 1..=n / 2 {
        let mut c = 0.0_f64;
        let mut idx = 0;
        for s in &speeds {
            c += s * cosines.get(idx).copied()?;
            idx += k;
            if idx >= n {
                idx -= n;
            }
        }
        let c = around(c * 2.0 / nf, coeff_err);
        let kk = 2.0 * k as f64;
        let ends = sine(kk * t2).sub_ulp(sine(kk * t1));
        length = length.add_ulp(c.mul_ulp(ends).div_ulp(Ivl::from(kk)));
    }
    length.is_finite().then_some(length)
}
