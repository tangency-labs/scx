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
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, round_up};
use scx_num::trig::Trig;
use scx_nurbs::length::{LengthError, MAX_PIECES, PieceBracket, Pieces, SUM_EVERY};

use crate::proximity::MAX_QUARTER;

/// The most quarter turns cut inside an ellipse's range: a turn has at most five with its rounding,
/// which far from 0 is up to a turn more ([`Conic::parts`]).
const MOST_QUARTERS: u32 = 16;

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
    ///
    /// # Errors
    ///
    /// [`LengthError::Quarters`] for an ellipse past [`MAX_QUARTER`] quarter turns, where the next
    /// quarter's number may be the same `f64`, and where the quarters do not reach `hi`: no part is
    /// taken for a quarter that is not cut to one.
    pub(crate) fn parts(self, lo: f64, hi: f64) -> Result<Vec<(Self, f64, f64)>, LengthError> {
        let mut breaks = vec![lo];
        if let Self::Ellipse { .. } = self {
            let far = LengthError::Quarters { at: lo };
            let first = (lo / FRAC_PI_2).floor() + 1.0;
            if first.is_nan() || first.abs() > MAX_QUARTER {
                return Err(far);
            }
            // counted, not stepped: every number is exact
            let mut quarters = (0..=MOST_QUARTERS).map(|i| (first + f64::from(i)) * FRAC_PI_2);
            loop {
                let at = quarters.next().ok_or(far)?;
                if at >= hi {
                    break;
                }
                if at > lo {
                    breaks.push(at);
                }
            }
        }
        breaks.push(hi);
        Ok(breaks
            .windows(2)
            .filter_map(|w| match *w {
                [x, y] if x < y => Some((self, x, y)),
                _ => None,
            })
            .collect())
    }
}

/// What an ellipse piece costs against a product of the ellipse's series
/// (`ellipse_length`): a piece's bracket and its share of the halving's queue and sums, in
/// series products (each with its share of the nodes' speeds).
// perf: measured 12-11 (instructions:u, release, one core, the ellipse 15 by 8): a piece
// costs 14,000 to 19,000 instructions (65 pieces 1.25M, 1985 pieces 28.0M) and the series
// about 95 per product with its nodes (64 nodes, 2048 products, 0.195M); 192 is 18,000 / 95.
// An estimate for choosing the cheaper route, not a bound (PF2985).
const PIECE_PRODUCTS: usize = 192;

/// How an ellipse's arc over `range` is bracketed `width` wide (PF2985).
pub(crate) enum EllipseRoute {
    /// Its speed's series on these nodes (`ellipse_length::nodes`).
    Series((usize, f64, Ivl)),
    /// Its own pieces (`Conic::parts`).
    Pieces,
}

/// How an ellipse's arc over `range` is bracketed `width` wide, decided up front (PF2985,
/// ellipse-review-1 note 2): its own pieces where the series' floor
/// ([`crate::ellipse_length::floor`], about `eps` times the ellipse's size, and more far
/// from 0) is past the width asked and past the pieces' own floor (their rounding, about
/// `eps` times the arc's length) and the pieces reach the width, or that floor, within
/// [`MAX_PIECES`]; else the cheaper of the two where both reach the width (a piece costing
/// [`PIECE_PRODUCTS`] of the series' `N K` products); else the series where it is within
/// its cost, the pieces past it (PF2976). The pieces' count is estimated from one piece per
/// part: a part's geometric width narrows with the square of the pieces it is cut into, so
/// `sqrt(k G / w)` pieces of the part take it within `w / k`. A short arc of a large
/// ellipse is the first case (74514 by 859081 over `3.9e-6` of turn: the series stops near
/// `3e-9` wide on a length of 3.35, the pieces reach `1e-12`), a short arc of any ellipse
/// asked a narrow width the second.
pub(crate) fn ellipse_route(a: f64, b: f64, range: Extent1d, width: f64) -> EllipseRoute {
    let series = crate::ellipse_length::nodes(a, b, range, width);
    let (lo, hi) = (range.min(), range.max());
    let Ok(parts) = (Conic::Ellipse { a, b }).parts(lo, hi) else {
        return series.map_or(EllipseRoute::Pieces, EllipseRoute::Series);
    };
    let mut rounding = 0.0_f64;
    let mut geometric = Vec::with_capacity(parts.len());
    for (c, x, y) in &parts {
        let Some(p) = c.piece(*x, *y) else {
            return series.map_or(EllipseRoute::Pieces, EllipseRoute::Series);
        };
        rounding += (p.upper - p.lower - p.geometric).max(0.0);
        geometric.push(p.geometric);
    }
    // the pieces' estimated count to reach `want`
    #[allow(clippy::cast_precision_loss)] // a handful of parts
    let k = parts.len() as f64;
    // the halving sums its pieces every `SUM_EVERY` halvings, so past the first pieces it
    // makes at least that many
    #[allow(clippy::cast_precision_loss)] // a constant
    let every = SUM_EVERY as f64;
    let count = |want: f64| {
        let n = geometric
            .iter()
            .map(|g| (k * g / want).sqrt().ceil().max(1.0))
            .sum::<f64>();
        if n > k { n.max(k + every) } else { n }
    };
    #[allow(clippy::cast_precision_loss)] // counts
    let (most, piece) = (MAX_PIECES as f64, PIECE_PRODUCTS as f64);
    let floor = crate::ellipse_length::floor(a, b, range);
    let pieces_reach = |want: f64| count(want) <= most;
    if floor > 0.5 * width && rounding < floor && pieces_reach(width.max(rounding)) {
        return EllipseRoute::Pieces;
    }
    match series {
        Some(plan) => {
            #[allow(clippy::cast_precision_loss)] // counts
            let products = (plan.0 * (plan.0 / 2)) as f64;
            if rounding <= 0.5 * width && count(width) * piece < products {
                EllipseRoute::Pieces
            } else {
                EllipseRoute::Series(plan)
            }
        }
        None => EllipseRoute::Pieces,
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
        // `S(h)`, `|T(m)|`, the cross and dot products at each end (scaled alike), the largest
        // speed
        let (s_h, t_m, ends, speed) = match *self {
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
                (
                    s_h,
                    t_m,
                    [(cross, dot(i1)), (cross, dot(i2))],
                    Ivl::from(a.max(b)),
                )
            }
            Self::Hyperbola { a, b } => {
                // by `cosh t` taken out (PF2991): `|T(t)| = cosh t sqrt(a^2 tanh^2 t + b^2)`, and
                // at an end the dot product over `cosh t cosh m`,
                // `a^2 tanh t tanh m + b^2`, the cross product `ab sinh h` over the same, so
                // nothing is squared past `cosh t` (finite to `|t|` near 710, not 355)
                let (a, b) = (a.abs(), b.abs());
                let (aa, bb) = (square(Ivl::from(a)), square(Ivl::from(b)));
                let (s_h, _) = h.sinh_cosh();
                let (sm, cm) = m.sinh_cosh();
                let tanh = |(st, ct): (Ivl, Ivl)| st.div_ulp(ct);
                let speed = |(st, ct): (Ivl, Ivl)| {
                    ct.mul_ulp(aa.mul_ulp(square(tanh((st, ct)))).add_ulp(bb).sqrt())
                };
                let (e1, e2) = (i1.sinh_cosh(), i2.sinh_cosh());
                let ab_sinh_h = Ivl::from(a).mul_ulp(Ivl::from(b)).mul_ulp(s_h);
                let tanh_m = tanh((sm, cm));
                let end = |(st, ct): (Ivl, Ivl)| {
                    let cross = ab_sinh_h.div_ulp(ct).div_ulp(cm);
                    let dot = aa.mul_ulp(tanh((st, ct)).mul_ulp(tanh_m)).add_ulp(bb);
                    (cross, dot)
                };
                let far = if t1.abs() > t2.abs() { e1 } else { e2 };
                (s_h, speed((sm, cm)), [end(e1), end(e2)], speed(far))
            }
            Self::Parabola { f } => {
                let two_f = Ivl::from(2.0 * f.abs());
                let one = Ivl::from(1.0);
                let speed_at = |t: Ivl| two_f.mul_ulp(square(t).add_ulp(one).sqrt());
                // `T` scaled by `1 / 2F`: the ratio of cross to dot is the same
                let dot = |t: Ivl| t.mul_ulp(m).add_ulp(one);
                let far = if t1.abs() > t2.abs() { i1 } else { i2 };
                (h, speed_at(m), [(h, dot(i1)), (h, dot(i2))], speed_at(far))
            }
        };
        let chord = Ivl::from(2.0).mul_ulp(s_h).mul_ulp(t_m);
        if !(chord.is_finite() && speed.is_finite()) {
            return None;
        }
        let lower = chord.lo.max(0.0);
        let by_speed = round_up(speed.hi * span.hi);
        // the widest end's `tan phi`, each end's cross product over its least dot product
        let tans = ends.map(|(cross, dot)| {
            (dot.lo > 0.0 && cross.is_finite())
                .then(|| Ivl::from(cross.hi).div_ulp(Ivl::from(dot.lo)).hi)
        });
        let cone = match tans {
            [Some(x), Some(y)] => Some(x.max(y)),
            _ => None,
        }
        .map(|tan| {
            let sec = Ivl::from(1.0).add_ulp(square(Ivl::from(tan))).sqrt().hi;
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
