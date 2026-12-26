// Written for solidcorex. Apache-2.0.
//! The tight places of a curve beside an end it is left open at (row `PF9038`).
//!
//! Where an end only rounds to a straight stop, [`ShapeCheck::limit_start`] proves nothing of
//! the piece before its start, and the end stays open. That doubt is the end's alone. A bend of
//! the curve's own in that piece is a finding still, and [`ShapeCheck::bends_beside`] looks for
//! one.
//!
//! The rounding of the end's points does make the radius small beside it: from the end out,
//! until the speed it adds is outrun. So a place read tight on the stored curve, enclosed, is a
//! bend of its own in two cases. Either every curve whose control points are within their
//! rounding of the stored ones is tight there too ([`Beside::tight_however_rounded`]). Or the
//! radius is proved past the tolerance somewhere between it and the end, once the curve has left
//! the end by more than that rounding, so that the end's tight piece is over before it.

use std::collections::VecDeque;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::{
    EndJet, Run, Series, ShapeCheck, ZERO3, add, cross_ivl, distinct_inner, horner, scale,
};
use crate::cubic::dot;
use crate::straight_stop::rounding;
use crate::{Curve, PropertyError};

/// The most pieces [`ShapeCheck::bends_beside`] reads: a bound on the work, not a tolerance. The
/// end is open whatever is left unread.
const PIECES: usize = 512;

/// The most times the first span is halved to find how far the curve stays at its end.
const HALVINGS: usize = 64;

/// The first span from the end, as Taylor polynomials there ([`EndJet`]).
struct Beside {
    a0: Vec3<Ivl>,
    series: Series,
    terms: usize,
    /// How far the weighted points, and their first and second derivatives on the span, can be
    /// from the stored ones by the control points' rounding.
    off: [Ivl; 3],
}

/// `A = w P' - w' P`, its derivative, and the weight with its two, over a piece.
struct Reading {
    a: Vec3<Ivl>,
    da: Vec3<Ivl>,
    w: [Ivl; 3],
}

fn len(v: Vec3<Ivl>) -> Ivl {
    dot(v, v).sqrt()
}

impl Beside {
    fn at(&self, u: Ivl) -> Reading {
        let Series { e, f, omega, .. } = &self.series;
        let zero = Ivl::from(0.0);
        // the weight's Taylor terms, differentiated `k` times
        let weight = |k: usize| {
            let terms = omega.iter().enumerate().skip(k).rev();
            terms.fold(zero, |acc, (m, &c)| {
                let by = (0..k).fold(1.0, |by, i| by * (m - i) as f64);
                acc * u + c * Ivl::from(by)
            })
        };
        Reading {
            a: add(
                self.a0,
                scale(horner(e.get(..self.terms).unwrap_or(e), u), u),
            ),
            da: horner(f.get(..self.terms).unwrap_or(f), u),
            w: [weight(0), weight(1), weight(2)],
        }
    }

    /// Whether the radius `|A|^3 / (w^2 |A x A'|)` is proved at least `tol` over `u`.
    fn clear(&self, u: Ivl, tol: f64) -> bool {
        let Reading { a, da, w: [w, ..] } = self.at(u);
        let (least, most) = (Ivl::from(len(a).lo), Ivl::from(len(cross_ivl(a, da)).hi));
        let w = Ivl::from(w.hi);
        least.lo > 0.0
            && w.lo > 0.0
            && most.hi.is_finite()
            && (least * least * least - Ivl::from(tol) * w * w * most).lo >= 0.0
    }

    /// Whether the radius at `u` is proved below `tol` for every curve whose control points are
    /// within their rounding of the stored ones, the weights kept: `A` and `A' = w P'' - w'' P`
    /// moved by as much as that moves them.
    fn tight_however_rounded(&self, u: f64, tol: f64) -> bool {
        let Reading {
            a,
            da,
            w: [w, dw, ddw],
        } = self.at(Ivl::from(u));
        let [p0, p1, p2] = self.off;
        let up = |x: Ivl| Ivl::from(x.mag());
        let (a_off, da_off) = (up(w) * p1 + up(dw) * p0, up(w) * p2 + up(ddw) * p0);
        let (speed, rate) = (up(len(a)), up(len(da)));
        let turn = len(cross_ivl(a, da)) - speed * da_off - rate * a_off - a_off * da_off;
        let speed = speed + a_off;
        let w = Ivl::from(w.lo);
        w.lo > 0.0
            && turn.lo > 0.0
            && (speed * speed * speed - Ivl::from(tol) * w * w * Ivl::from(turn.lo)).hi < 0.0
    }

    /// How far from the end the curve is proved to stay within `r` of it.
    fn stays(&self, span: f64, r: f64) -> f64 {
        let mut u = span;
        for _ in 0..HALVINGS {
            let Reading { a, w: [w, ..], .. } = self.at(Ivl::new(0.0, u));
            let gone = Ivl::from(u) * Ivl::from(len(a).hi) / (w * w);
            if w.lo > 0.0 && gone.hi <= r {
                return u;
            }
            u *= 0.5;
        }
        0.0
    }
}

/// The length of the curve's first span from end `end`.
pub(super) fn first_span(curve: &scx_nurbs::NurbsCurve<3>, end: usize) -> f64 {
    let d = curve.domain();
    let t_end = if end == 0 { d.min() } else { d.max() };
    distinct_inner(curve.knots())
        .map(|&k| (k - t_end).abs())
        .fold(d.length(), f64::min)
}

impl ShapeCheck {
    /// A place within `from` of the end `end`, and within the first span, where the curve is
    /// proved tighter than `tol` by a bend of its own (module docs), as a parameter; `None`
    /// where none is found, which proves nothing. `local` is the curve moved to that end.
    /// `seen` is a place to read first.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn bends_beside(
        &self,
        local: &Curve,
        end: usize,
        from: f64,
        tol: f64,
        seen: Option<f64>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, PropertyError> {
        let c = &*self.curve;
        let Curve::Nurbs(n) = local else {
            return Ok(None);
        };
        let Some(jet) = EndJet::of(n, end) else {
            return Ok(None);
        };
        let d = c.domain();
        let span = first_span(c, end);
        let from = from.min(span);
        // each point's rounding, times its weight; a derivative's control points are differences
        // of theirs over knots no nearer than the span
        let weight = |k: usize| c.weights().and_then(|w| w.get(k)).copied().unwrap_or(1.0);
        let r = c.points().iter().map(|q| rounding(c, q));
        let most = r
            .enumerate()
            .map(|(k, r)| (Ivl::from(r) * Ivl::from(weight(k)) * Ivl::from(3.0).sqrt()).hi)
            .fold(0.0, f64::max);
        let (p, l) = (c.degree() as f64, Ivl::from(span));
        let p0 = Ivl::from(most);
        let p1 = p0 * Ivl::from(2.0 * p) / l;
        let p2 = p1 * Ivl::from(2.0 * (p - 1.0)) / l;
        let beside = Beside {
            a0: jet.a.first().copied().unwrap_or(ZERO3),
            series: jet.series(),
            terms: jet.terms,
            off: [p0, p1, p2],
        };
        let own = if end == 0 {
            c.points().first()
        } else {
            c.points().last()
        };
        let left = beside.stays(span, own.map_or(0.0, |q| rounding(c, q)));
        if left >= from {
            return Ok(None);
        }
        let curve = Curve::Nurbs(Arc::clone(&self.curve));
        let run = Run {
            curve: &curve,
            a: d.min(),
            b: d.max(),
            inner: [false; 2],
            edge: 0.0,
        };
        let place = |u: f64| if end == 0 { d.min() + u } else { d.max() - u };
        // the nearest place proved clear and the farthest proved tight, on the stored curve
        let (mut clear, mut tight) = (f64::INFINITY, 0.0_f64);
        let mut read = |u: f64, piece_clear: bool| {
            if piece_clear {
                clear = clear.min(u);
            } else {
                let excess = run.radius_excess(place(u), tol);
                if excess.lo > 0.0 {
                    if beside.tight_however_rounded(u, tol) {
                        return Some(u);
                    }
                    tight = tight.max(u);
                } else if excess.hi < 0.0 {
                    clear = clear.min(u);
                }
            }
            (clear < tight).then_some(tight)
        };
        let seen = seen.map(|t| (t - place(0.0)).abs());
        if let Some(u) = seen.filter(|&u| u > left && u <= from)
            && let Some(u) = read(u, false)
        {
            return Ok(Some(place(u)));
        }
        let mut pieces = VecDeque::from([(left, from)]);
        for _ in 0..PIECES {
            let Some((x, y)) = pieces.pop_front() else {
                break;
            };
            budget.charge(1).map_err(PropertyError::Exhausted)?;
            stop.check().map_err(|_| PropertyError::Stopped)?;
            let mid = 0.5 * (x + y);
            let whole = beside.clear(Ivl::new(x, y), tol);
            if let Some(u) = read(if whole { x } else { mid }, whole) {
                return Ok(Some(place(u)));
            }
            if !whole && x < mid && mid < y {
                pieces.extend([(x, mid), (mid, y)]);
            }
        }
        Ok(None)
    }
}
