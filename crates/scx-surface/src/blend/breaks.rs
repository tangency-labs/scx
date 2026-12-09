// Written for solidcorex. Apache-2.0.
//! Where a blend's data may not be proved across: one set of break points for the net, the
//! rails and the march that makes them.
//!
//! A span's certificate reads a Hermite remainder, so the functions it bounds have to be
//! smooth inside it. Three things end that:
//!
//! - **An interior knot of a NURBS spine** ([`spine_knots`]). The station's system is a
//!   function of the spine's point and tangent, so the sections and the feet have one
//!   polynomial piece's derivatives below the knot and another's above it. Every span ends
//!   there, and an end at one reads each side's own series.
//! - **A line where an analytic support's formulas change** ([`homes`]), a quarter turn's. The
//!   feet's points run on smoothly across it, and their parameters do not: the parameter is
//!   only `C1` there. The net stores points and is not concerned. A rail's proof reads the
//!   arc's formula on past the line and adds what the parameter moves by
//!   ([`HomeArc::moved`]).
//! - **An interior knot line of a NURBS support**. Past it the home piece's polynomial is
//!   another surface, so a box that leaves the piece is refused ([`leaves_piece`]) and the
//!   crossing is a joint ([`super::RailJoint`]).

use scx_curve::arcs::HomeArc;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::ParamAxis;

use super::spine::Spine;
use super::{Blend, KnotLine};
use crate::Surface;
use crate::procedural::base;

/// The interior knots of `kv` strictly between `lo` and `hi`, increasing, each once.
fn knots(kv: &KnotVector, lo: f64, hi: f64) -> impl DoubleEndedIterator<Item = f64> {
    let (d, knots) = (kv.domain(), kv.knots());
    let from = knots.partition_point(|&k| k <= lo.max(d.min()));
    let to = knots.partition_point(|&k| k < hi.min(d.max())).max(from);
    let inside = knots.get(from..to).unwrap_or(&[]);
    inside
        .iter()
        .enumerate()
        .filter(|&(i, k)| i == 0 || inside.get(i - 1) != Some(k))
        .map(|(_, &k)| k)
}

/// The interior knots of `spine` strictly between `lo` and `hi`, increasing, each once; none
/// for a spine of one formula.
pub(super) fn spine_knots(spine: &Spine, lo: f64, hi: f64) -> impl DoubleEndedIterator<Item = f64> {
    spine.breaks(lo, hi).into_iter()
}

/// Whether the box `u x v` runs past the domain of NURBS `s` along either axis; an analytic
/// kind has no domain to run past. Past it the support is its end piece's polynomial
/// continued ([`super::station::in_piece`]).
pub(super) fn past_domain(s: &Surface, u: Ivl, v: Ivl) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    [(ParamAxis::U, u), (ParamAxis::V, v)]
        .into_iter()
        .any(|(axis, x)| {
            let d = n.knot_vector(axis).domain();
            !(x.lo >= d.min() && x.hi <= d.max())
        })
}

/// Whether `to` is past an interior knot line of `s` from the piece holding `from`, along
/// either axis. The piece is taken from above at a line, as a station's is. Past the domain's
/// end the end piece is the surface, and a kind with one parametrisation has no pieces.
pub(super) fn leaves_piece(s: &Surface, from: Point2, to: Point2) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    [(ParamAxis::U, from.x, to.x), (ParamAxis::V, from.y, to.y)]
        .into_iter()
        .any(|(axis, a, b)| {
            let kv = n.knot_vector(axis);
            !a.is_finite()
                || b.is_nan()
                || if b < a {
                    knots(kv, b, a.next_up()).next().is_some()
                } else {
                    knots(kv, a, b).next().is_some()
                }
        })
}

/// The net's first span ends strictly between `lo` and `hi`, increasing, each once: the
/// spine's breaks ([`spine_knots`]: a NURBS spine's interior knots, and a joined spine's
/// joints whatever its pieces' kinds, row `PF2489`) and its own domain's ends where it has
/// them (row `PF1988`). The end piece's
/// polynomial is the spine past its domain, so no proof needs a domain end; the net still
/// cuts there (where the round leaves its own edge), and a rail joint met within a box
/// holding one is placed on it, so no span of the net is a sliver.
pub(super) fn net_breaks(spine: &Spine, lo: f64, hi: f64) -> Vec<f64> {
    let [start, end] = spine.ends();
    let inside = |t: f64| lo < t && t < hi;
    let mut out: Vec<f64> = start.filter(|&t| inside(t)).into_iter().collect();
    out.extend(spine_knots(spine, lo, hi));
    out.extend(end.filter(|&t| inside(t)));
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// Whether `t` is an interior knot of `spine`: the two sides' series are then of two
/// polynomials.
pub(super) fn at_spine_knot(spine: &Spine, t: f64) -> bool {
    spine_knots(spine, t.next_down(), t.next_up())
        .next()
        .is_some()
}

/// Whether the spine's second derivative is one value at `t`: at an interior knot of degree
/// `p` and multiplicity `m` the derivatives up to the `p - m`th are. The feet are a function
/// of the spine's point and tangent, so their derivative along it is then one value too.
fn turns_smoothly(spine: &Spine, t: f64) -> bool {
    !at_spine_knot(spine, t) || spine.smooth_at(t)
}

/// Per unknown (`u1, v1, u2, v2`), the arc whose formula a box about `x` is read with; `None`
/// where the direction has one formula or is a NURBS surface's.
pub(super) fn homes(blend: &Blend, x: [f64; 4]) -> [Option<HomeArc>; 4] {
    let [s1, s2] = blend.supports();
    let [u1, v1, u2, v2] = x;
    let arc = |s: &super::Support, axis, at| base::arcs(s.surface(), axis).map(|a| a.home(at));
    [
        arc(s1, ParamAxis::U, u1),
        arc(s1, ParamAxis::V, v1),
        arc(s2, ParamAxis::U, u2),
        arc(s2, ParamAxis::V, v2),
    ]
}

/// The box `x` of feet's parameters and their rates `dx`, enclosed with the arcs `from`, with
/// the arcs `to` ([`homes`]); `None` where a direction's two arcs do not meet.
pub(super) fn carried(
    to: [Option<HomeArc>; 4],
    from: [Option<HomeArc>; 4],
    mut x: [Ivl; 4],
    mut dx: [Ivl; 4],
) -> Option<([Ivl; 4], [Ivl; 4])> {
    for (((h, o), x), dx) in to.iter().zip(&from).zip(&mut x).zip(&mut dx) {
        if let (Some(h), Some(o)) = (h, o)
            && h != o
        {
            (*x, *dx) = h.carry(*o, *x, *dx)?;
        }
    }
    Some((x, dx))
}

/// Whether the box `inner` lies in `outer`.
pub(super) fn within(inner: [Ivl; 4], outer: [Ivl; 4]) -> bool {
    inner
        .iter()
        .zip(&outer)
        .all(|(i, o)| o.lo <= i.lo && i.hi <= o.hi)
}

impl Blend {
    /// The one interior knot line of a NURBS support that the feet cross from `from` to `to`
    /// (each line between them, ends included); `None` for none or more than one.
    #[must_use]
    pub fn crossed_line(&self, from: [Point2; 2], to: [Point2; 2]) -> Option<KnotLine> {
        let mut found = None;
        for (support, (s, (a, b))) in self.supports().iter().zip(from.iter().zip(&to)).enumerate() {
            let Surface::Nurbs(n) = s.surface() else {
                continue;
            };
            for (axis, p, q) in [(ParamAxis::U, a.x, b.x), (ParamAxis::V, a.y, b.y)] {
                let (lo, hi) = (p.min(q).next_down(), p.max(q).next_up());
                for knot in knots(n.knot_vector(axis), lo, hi) {
                    if found.is_some() {
                        return None;
                    }
                    found = Some(KnotLine {
                        support,
                        axis,
                        knot,
                    });
                }
            }
        }
        found
    }

    /// Whether the feet leave the pieces of the supports they lie on from `from` to `to`: an
    /// interior knot line of a NURBS support is between. A span is proved on one piece.
    #[must_use]
    pub fn crosses_line(&self, from: [Point2; 2], to: [Point2; 2]) -> bool {
        self.supports()
            .iter()
            .zip(from.iter().zip(&to))
            .any(|(s, (a, b))| leaves_piece(s.surface(), *a, *b))
    }

    /// The first interior knot of the spine strictly between `from` and `to`, going from
    /// `from`: a rail span ends there ([`Blend::rail_span`]).
    #[must_use]
    pub fn spine_knot_between(&self, from: f64, to: f64) -> Option<f64> {
        let mut inside = spine_knots(self.spine(), from.min(to), from.max(to));
        if from <= to {
            inside.next()
        } else {
            inside.next_back()
        }
    }

    /// Whether the feet's derivative along the spine is one value at `t`, so that a rail's
    /// knot there serves the spans on both sides ([`Blend::rail_knot_across`]).
    pub(super) fn feet_turn_smoothly(&self, t: f64) -> bool {
        turns_smoothly(self.spine(), t)
    }

    /// Whether `t` is an interior knot of the spine: a rail's knot there has two sides
    /// ([`Blend::rail_knot`]).
    #[must_use]
    pub fn at_spine_knot(&self, t: f64) -> bool {
        at_spine_knot(self.spine(), t)
    }

    /// The first line where a support's formulas change that the feet cross from `from` to
    /// `to` (`u1, v1, u2, v2`), by the share of the way along a straight run: the unknown, its
    /// value on the line and the length of the arcs there. Lines within `near` of an arc from
    /// `from` are passed over. It is where a march aims a span's end, and no proof rests on it.
    #[must_use]
    pub fn formula_line_between(
        &self,
        from: [f64; 4],
        to: [f64; 4],
        near: f64,
    ) -> Option<(usize, f64, f64)> {
        let [s1, s2] = self.supports();
        let axes = [
            (s1, ParamAxis::U),
            (s1, ParamAxis::V),
            (s2, ParamAxis::U),
            (s2, ParamAxis::V),
        ];
        let mut best: Option<(f64, (usize, f64, f64))> = None;
        for (i, (((s, axis), a), b)) in axes.into_iter().zip(from).zip(to).enumerate() {
            let Some(arcs) = base::arcs(s.surface(), axis) else {
                continue;
            };
            let l = arcs.span();
            let clear = near * l;
            let lines = if b > a {
                arcs.breaks(a + clear, b)
            } else {
                arcs.breaks(b, a - clear)
            };
            for line in lines.into_iter().flatten() {
                let share = (line - a) / (b - a);
                if share > 0.0 && share < 1.0 && best.is_none_or(|(s, _)| share < s) {
                    best = Some((share, (i, line, l)));
                }
            }
        }
        best.map(|(_, l)| l)
    }
}
