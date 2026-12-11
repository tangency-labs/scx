// Written for solidcorex. Apache-2.0.
//! A conic's arc length as a certified bracket from the conic itself, piece by piece (PF2982).
//!
//! The pin brackets every conic's length on its B-spline twin (`length_bound.rs`
//! `spline_bound`, [`scx_nurbs::length`] here). That bracket is certified for the twin's
//! rounded control points and weights and its mapped parameter range, not for the conic: the
//! two differ by about `eps` times the conic's size, so a short arc's bracket can miss the
//! exact length (the ellipse 15 by 8 over `[0.1, 0.1000001]`: `8.099669259340138e-7` within
//! `3e-20`, the exact length `8.0996692567433115e-7`). Here the same halving
//! ([`scx_nurbs::length::bracket_by_halving`]) and the same chord and cone bound run on the
//! conic's own closed forms, so every rounding is the evaluation's, relative to the piece.
//!
//! **A piece `[t1, t2]`**, `h = (t2 - t1) / 2`, `m = (t1 + t2) / 2`. Each conic's chord is
//! along its tangent at `m`, exactly:
//!
//! - ellipse `(a cos t, b sin t)`: chord `2 sin h T(m)`, `T(t) = (-a sin t, b cos t)`;
//! - hyperbola `(a cosh t, b sinh t)`: chord `2 sinh h T(m)`, `T(t) = (a sinh t, b cosh t)`;
//! - parabola `(F t^2, 2 F t)`: chord `2 h T(m)`, `T(t) = (2 F t, 2 F)`.
//!
//! So the chord's length is `2 S(h) |T(m)|` with no cancellation however short the piece. The
//! three are convex, so on a piece their tangent turns one way, and every tangent lies
//! between `T(t1)` and `T(t2)`, the chord's direction `T(m)` between them too; the widest
//! angle `phi` between a tangent and the chord is at an end, where
//! `tan phi_i = |T(t_i) x T(m)| / T(t_i) . T(m)`, the cross product `ab sin h`, `ab sinh h`
//! and `4 F^2 h` (no cancellation) and the dot product
//! `a^2 sin t sin m + b^2 cos t cos m`, `a^2 sinh t sinh m + b^2 cosh t cosh m` and
//! `4 F^2 (t m + 1)`. The length is at least the chord `c` and at most `c / cos phi` (as for
//! a B-spline piece, [`scx_nurbs::length`]), and at most the largest speed times `t2 - t1`:
//! the ellipse's `max(a, b)`, the open conics' speed at the end farther from 0 (it grows
//! with `|t|`). A piece whose end tangent is not proved within a quarter turn of the chord
//! takes the speed bound until it is halved.
//!
//! **Rounding.** Every value is an interval rounded outward ([`Ivl`], its `sin_cos` and
//! `sinh_cosh` enclosures); `h` and `m` are enclosed from the piece's ends, which are exact:
//! points where the difference and the sum are exact (a halved piece's mostly are), so
//! their functions take one evaluation, not two. Halving is exact unless it rounds below the
//! normal range, which is checked.
//!
//! **Against the pin.** The pin's bracket of an ellipse, parabola or hyperbola is its
//! B-spline twin's; this one is the conic's. Both halve the piece whose bracket halving
//! narrows most, to the pin's [`scx_nurbs::length::MAX_PIECES`].

use core::f64::consts::FRAC_PI_2;

use scx_num::eft::two_sum;
use scx_num::interval::{Ivl, round_up};
use scx_num::trig::Trig;
use scx_nurbs::length::{PieceBracket, Pieces};

/// A conic in its own frame, by its sizes (their signs dropped: a length does not see
/// them).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Conic {
    /// `(a cos t, b sin t)`.
    Ellipse { a: f64, b: f64 },
    /// `(a cosh t, b sinh t)`.
    Hyperbola { a: f64, b: f64 },
    /// `(F t^2, 2 F t)`.
    Parabola { f: f64 },
}

impl Conic {
    /// The first parts of the range `[lo, hi]`: an ellipse's cut at the quarter turns
    /// `k pi / 2` (on a quarter its tangent turns at most a quarter turn), an open conic's
    /// whole.
    pub(crate) fn parts(self, lo: f64, hi: f64) -> Vec<(Self, f64, f64)> {
        let mut breaks = vec![lo];
        if let Self::Ellipse { .. } = self {
            let first = (lo / FRAC_PI_2).floor() + 1.0;
            let mut k = first;
            // an ellipse's range is at most a turn and a little: at most five quarter turns
            while k < first + 5.0 {
                let at = k * FRAC_PI_2;
                if at >= hi {
                    break;
                }
                if at > lo {
                    breaks.push(at);
                }
                k += 1.0;
            }
        }
        breaks.push(hi);
        breaks
            .windows(2)
            .filter_map(|w| match *w {
                [x, y] if x < y => Some((self, x, y)),
                _ => None,
            })
            .collect()
    }
}

/// `x * x`, rounded outward, never below 0.
fn square(x: Ivl) -> Ivl {
    let s = x.mul_ulp(x);
    if x.lo <= 0.0 && 0.0 <= x.hi {
        Ivl::new(0.0, s.hi)
    } else {
        s
    }
}

impl Pieces for Conic {
    fn piece(&self, t1: f64, t2: f64) -> Option<PieceBracket> {
        if !(t1 < t2 && t1.is_finite() && t2.is_finite()) {
            return None;
        }
        let (i1, i2) = (Ivl::from(t1), Ivl::from(t2));
        // `t2 - t1` and `t1 + t2` as points where they are exact (a halved piece's usually
        // are), else rounded outward; halved exactly where that is exact
        let exact = |(v, err): (f64, f64)| (err == 0.0).then(|| Ivl::from(v));
        let span = exact(two_sum(t2, -t1)).unwrap_or_else(|| i2.sub_ulp(i1));
        let sum = exact(two_sum(t1, t2)).unwrap_or_else(|| i1.add_ulp(i2));
        let half = |i: Ivl| {
            let (lo, hi) = (0.5 * i.lo, 0.5 * i.hi);
            if 2.0 * lo == i.lo && 2.0 * hi == i.hi {
                Ivl::new(lo, hi)
            } else {
                i.mul_ulp(Ivl::from(0.5))
            }
        };
        let (h, m) = (half(span), half(sum));
        // `S(h)`, `|T(m)|`, the cross product, the dot product at each end, the largest speed
        let (s_h, t_m, cross, dots, speed) = match *self {
            Self::Ellipse { a, b } => {
                let (a, b) = (a.abs(), b.abs());
                let (aa, bb) = (square(Ivl::from(a)), square(Ivl::from(b)));
                let (s_h, _) = h.sin_cos();
                let (sm, cm) = m.sin_cos();
                let t_m = aa
                    .mul_ulp(square(sm))
                    .add_ulp(bb.mul_ulp(square(cm)))
                    .sqrt();
                let cross = Ivl::from(a).mul_ulp(Ivl::from(b)).mul_ulp(s_h);
                let dot = |t: Ivl| {
                    let (st, ct) = t.sin_cos();
                    aa.mul_ulp(st.mul_ulp(sm))
                        .add_ulp(bb.mul_ulp(ct.mul_ulp(cm)))
                };
                (s_h, t_m, cross, [dot(i1), dot(i2)], Ivl::from(a.max(b)))
            }
            Self::Hyperbola { a, b } => {
                let (a, b) = (a.abs(), b.abs());
                let (aa, bb) = (square(Ivl::from(a)), square(Ivl::from(b)));
                let (s_h, _) = h.sinh_cosh();
                let (sm, cm) = m.sinh_cosh();
                let (e1, e2) = (i1.sinh_cosh(), i2.sinh_cosh());
                let speed = |(st, ct): (Ivl, Ivl)| {
                    aa.mul_ulp(square(st))
                        .add_ulp(bb.mul_ulp(square(ct)))
                        .sqrt()
                };
                let cross = Ivl::from(a).mul_ulp(Ivl::from(b)).mul_ulp(s_h);
                let dot = |(st, ct): (Ivl, Ivl)| {
                    aa.mul_ulp(st.mul_ulp(sm))
                        .add_ulp(bb.mul_ulp(ct.mul_ulp(cm)))
                };
                let far = if t1.abs() > t2.abs() { e1 } else { e2 };
                (s_h, speed((sm, cm)), cross, [dot(e1), dot(e2)], speed(far))
            }
            Self::Parabola { f } => {
                let two_f = Ivl::from(2.0 * f.abs());
                let one = Ivl::from(1.0);
                let speed_at = |t: Ivl| two_f.mul_ulp(square(t).add_ulp(one).sqrt());
                // `T` scaled by `1 / 2F`: the ratio of cross to dot is the same
                let dot = |t: Ivl| t.mul_ulp(m).add_ulp(one);
                let far = if t1.abs() > t2.abs() { i1 } else { i2 };
                (h, speed_at(m), h, [dot(i1), dot(i2)], speed_at(far))
            }
        };
        let chord = Ivl::from(2.0).mul_ulp(s_h).mul_ulp(t_m);
        if !(chord.is_finite() && speed.is_finite()) {
            return None;
        }
        let lower = chord.lo.max(0.0);
        let by_speed = round_up(speed.hi * span.hi);
        let [d1, d2] = dots;
        let least_dot = d1.lo.min(d2.lo);
        let cone = (least_dot > 0.0 && cross.is_finite()).then(|| {
            let tan = Ivl::from(cross.hi).div_ulp(Ivl::from(least_dot));
            let sec = Ivl::from(1.0).add_ulp(square(tan)).sqrt().hi;
            (Ivl::from(chord.hi).mul_ulp(Ivl::from(sec)).hi, sec)
        });
        let rounding = chord.hi - chord.lo;
        Some(match cone {
            Some((upper, sec)) if upper <= by_speed && upper.is_finite() => PieceBracket {
                lower,
                upper,
                geometric: lower * (sec - 1.0),
            },
            _ => PieceBracket {
                lower,
                upper: by_speed,
                geometric: (by_speed - lower - rounding).max(0.0),
            },
        })
    }
}
