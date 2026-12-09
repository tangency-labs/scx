// Written for solidcorex. Apache-2.0.
//! The spine's direction where it has no speed at an end (row `PF1246`): a NURBS spine whose
//! first two control points at an end are one point has `C'(t0) = 0`, and the station's
//! plane, square to `C'`, is read square to `D = C' / |t - t0|` (along `C'`) over that end's span
//! ([`NurbsCurve::lead`]). `C'` there is `|t - t0|` times control point differences and carries
//! their rounding in its direction; `D` does not. Decided once, from the spine's structure,
//! where the blend is made.

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_nurbs::Approach;
use scx_nurbs::proportion::CurveEnd;

/// How the spine turns at an end with no speed, from `D x D'(t0) = C''(t0) x C'''(t0) / 2`
/// enclosed from the control points, each taken within its own rounding
/// ([`NurbsCurve::end_turn`]): the curvature there is finite only where it is zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EndTurn {
    /// The enclosure holds zero: `D'(t0)` is along `D(t0)` for control points within their
    /// rounding, the curvature finite (`arc(t^2)`'s, whose `D'(t0)` is zero). That is zero to
    /// the data's own precision (the enclosure's width comes only from the one-ulp widening
    /// and the interval rounding), not proved exactly zero.
    Finite,
    /// The enclosure leaves out zero: the curvature grows without bound towards the end
    /// (a cubic whose first two points are one and whose third is off their line), so the
    /// stations' planes fold there.
    Infinite,
    /// The enclosure is not finite.
    Undecided,
}

/// A spine end with no speed: its parameter, its span, the direction `D` over the span and
/// how it turns at the end.
#[derive(Debug, Clone, PartialEq)]
pub struct Lead {
    t0: f64,
    span: [f64; 2],
    dir: Curve,
    turn: EndTurn,
}

impl Lead {
    /// The end's parameter.
    #[must_use]
    pub const fn t0(&self) -> f64 {
        self.t0
    }

    /// How the spine turns at the end.
    #[must_use]
    pub const fn turn(&self) -> EndTurn {
        self.turn
    }

    /// `|t - t0|`, the factor `C' = |t - t0| D`.
    #[must_use]
    pub fn factor(&self, t: f64) -> f64 {
        (t - self.t0).abs()
    }

    /// `1` at the spine's start, `-1` at its end: `C'`'s factor `|t - t0|` rises with `t`
    /// from the start and falls towards the end.
    #[must_use]
    pub fn sense(&self) -> f64 {
        if self.t0 <= self.span[0] { 1.0 } else { -1.0 }
    }

    /// Whether `t` is on the end's span.
    #[must_use]
    pub fn holds(&self, t: f64) -> bool {
        let [a, b] = self.span;
        a <= t && t <= b
    }

    /// `D` and its first `N` derivatives at `t` on the span (the jet's point is `D`), read
    /// from inside the span at its far end.
    #[must_use]
    pub fn jet<const N: usize>(&self, t: f64) -> CurveJet<N> {
        let side = if t < self.span[1] {
            Approach::Above
        } else {
            Approach::Below
        };
        self.dir.jet::<N>(t, side)
    }

    /// `D` and its first `N` derivatives enclosed over `ts` (a point or a run within the
    /// span).
    #[must_use]
    pub fn over<const N: usize>(&self, ts: Ivl, side: Approach) -> CurveJet<N, Ivl> {
        if ts.lo == ts.hi {
            self.dir.jet_over::<Ivl, N>(ts, side)
        } else {
            self.dir.enclose_derivs_over::<N>(ts)
        }
    }
}

/// The spine's ends with no speed (module docs): the own curve's, at an end with no piece
/// joined past it (a joined end is a joint, where the spine runs on at the joint's speed).
pub(super) fn leads(spine: &super::spine::Spine) -> [Option<Lead>; 2] {
    let [start, end] = own_leads(spine.own());
    [
        start.filter(|_| spine.before().is_empty()),
        end.filter(|_| spine.after().is_empty()),
    ]
}

/// The ends with no speed of curve `spine`.
fn own_leads(spine: &Curve) -> [Option<Lead>; 2] {
    let Curve::Nurbs(n) = spine else {
        return [None, None];
    };
    let (lo, hi) = (n.domain().min(), n.domain().max());
    [(CurveEnd::Start, lo), (CurveEnd::End, hi)].map(|(end, t0)| {
        let dir = n.lead(end)?;
        let span = [dir.domain().min(), dir.domain().max()];
        // a quadratic whose first two points are one is straight: no turn at all
        let turn = match n.end_turn(end) {
            None if n.degree() == 2 => EndTurn::Finite,
            Some(c) if c.iter().all(|x| x.is_finite()) => {
                if c.iter().any(|x| x.mig() > 0.0) {
                    EndTurn::Infinite
                } else {
                    EndTurn::Finite
                }
            }
            _ => EndTurn::Undecided,
        };
        Some(Lead {
            t0,
            span,
            dir: Curve::Nurbs(dir.into()),
            turn,
        })
    })
}
