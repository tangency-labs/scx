// Written for solidcorex. Apache-2.0.
//! Which of its two crossings with a side face a rail on a circle ends at (row `PF8781`).
//!
//! A blend along an arc between a flat face and a face turned about the arc's axis has a circle
//! about that axis as its rail on the flat face. At an open end of the arc the flat face goes on
//! along a straight side edge. The line of that edge meets the rail's circle twice. One crossing
//! is the end's own: the one the vertex moves to as the blend grows from nothing. The other is
//! where the line comes round to the circle again. A rail run on to that one goes past the end
//! and round the next corner.
//!
//! Which one a trace meets first depends on how far it runs, so on the size asked. Here the end's
//! own is told in closed form before the trace. With the line at the angle `x` in from the arc's
//! tangent, the arc's radius `r` and the rail's `q`, the two stand at `x - g` and `x + g` about
//! the axis past the arc's end, `g = acos(r cos x / q)`. At `q = r` they are the vertex, at 0, and
//! `2x`. As `q` moves away from `r`, `g` changes steadily and stays between 0 and half a turn, so
//! neither of them passes `x` or half a turn from it: the own one stays in the half turn before
//! `x`, for a side that turns in, and in the half turn from `x` on for one that turns out or runs on
//! along the tangent.
//!
//! A fill's two ends can come together: on a short arc the lines of the two sides meet outside it,
//! and a rail as far out as that point has nothing left between its ends ([`ends_cross`]). The arc
//! left between them changes one way only as the rail's circle grows: the rate of its angle
//! by `log q` is the sum of two terms `-r c / sqrt(q^2 - r^2 c^2)`, `c` each side's `cos x`, the sign
//! turned for a side with `x` not positive. With the signs in the coefficients the sum keeps
//! one sign whatever `q` is. So past the size at which it is used up no larger one leaves any.

use scx_brep::{Brep, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Blend, Size};

use crate::link_edge::LinkEdge;

/// The halvings that find the size whose ends leave the least rail, past a double's digits.
const HALVINGS: usize = 64;

/// The end's own crossing of a rail, in the spine's parameter, the angle about the axis.
#[derive(Debug, Clone, Copy)]
pub(crate) struct OwnTurn {
    /// The end's vertex.
    vertex: f64,
    /// Which way the spine runs on past it: 1 or -1.
    way: f64,
    /// The crossing, past the vertex along `way`.
    at: f64,
    /// The half turn that holds it and not the other, past the vertex along `way`.
    within: [f64; 2],
    /// The arc's radius and the rail's.
    radii: [f64; 2],
    /// The side's angle with the arc's tangent.
    side: f64,
}

impl OwnTurn {
    /// The own crossing of the rail of `blend`, a blend along `e` alone (a pair is the one arc its
    /// curve is, row `PF7118`), on its support `k`, face `on`, at the end `v`; `foot` is any point of that rail, where the spine's parameter is
    /// `t`. `None` outside the family (a circular edge, `on` a plane square to its axis, the
    /// other support turned about it, one size all along, a straight side edge that does not turn
    /// in from the arc's tangent or back along the arc within the tangency), and where the line does
    /// not reach the rail's circle.
    pub(crate) fn of(
        body: &Brep,
        (e, v): (&LinkEdge<'_>, VertexId),
        blend: &Blend,
        (k, on): (usize, FaceId),
        (foot, t): (Point3, f64),
    ) -> Option<Self> {
        let end = e.ends(body).ok()?.iter().position(|&x| x == v)?;
        let (curve @ Curve::Circle(arc), over) = e.curve(body).ok()? else {
            return None;
        };
        let e = e.at_vertex(body, v)?;
        crate::runout::end_at(body, e, v)?;
        let (o, axis) = (arc.frame().origin(), Vec3::from(arc.frame().z()));
        let supports = blend.supports();
        let tol = body.resolution().approx().mm();
        if matches!(blend.size(), Size::Law(_))
            || !matches!(supports.get(k)?.surface(), Surface::Plane(_))
            || supports
                .iter()
                .any(|s| s.lead().is_some() || !crate::meridian::coaxial(s.surface(), o, axis, tol))
        {
            return None;
        }
        let (side, line) = crate::runout::support_edge(body, v, e, on)?;
        let out = crate::runout::leaving(body, side, v)?;
        let past = -crate::runout::leaving(body, e, v)?;
        // nor one that turns straight back along the arc: a cusp, read as before
        let along = crate::chain::within_tangency;
        if !matches!(line, Curve::Line(_)) || along(out, -past) {
            return None;
        }
        let across = |p: Point3| {
            let w = p - o;
            w - axis * w.dot(axis)
        };
        let (vertex, way) = if end == 0 {
            (over[0], -1.0)
        } else {
            (over[1], 1.0)
        };
        let from = across(curve.point(vertex));
        let r = from.length();
        // the rail's radius, negative past the axis
        let spoke = across(curve.point(t));
        let q = across(foot).dot(spoke) / spoke.length();
        let x = fmath::atan2(-out.dot(from) / r, out.dot(past));
        // a side along the tangent is a wall the blend runs on to, as one that turns out is; one
        // that turns in within the tangency ends it square
        let x = if x.abs() <= crate::chain::ROUNDING {
            0.0
        } else {
            x
        };
        let near = r * fmath::cos(x);
        if q.is_nan() || q <= near.abs() || (x > 0.0 && along(out, past)) {
            return None;
        }
        let g = fmath::acos(near / q);
        let half = core::f64::consts::PI;
        let (at, within) = if x > 0.0 {
            (x - g, [x - half, x])
        } else {
            (x + g, [x, x + half])
        };
        Some(Self {
            vertex,
            way,
            at,
            within,
            radii: [r, q],
            side: x,
        })
    }

    /// How far past the vertex the crossing lies; negative short of it.
    pub(crate) const fn past(&self) -> f64 {
        self.at
    }

    /// How far past the vertex the crossing of the end's rail of radius `q` lies.
    fn at_radius(&self, q: f64) -> f64 {
        let g = fmath::acos(self.radii[0] * fmath::cos(self.side) / q);
        if self.side > 0.0 {
            self.side - g
        } else {
            self.side + g
        }
    }

    /// How far past the vertex a trace may run and not come to the other crossing: always past the
    /// vertex, and past the own crossing.
    pub(crate) const fn most(&self) -> f64 {
        self.within[1]
    }

    /// The part of the rail from `inner` out to `reached` that holds the own crossing and not the
    /// other; `None` where the crossing is not on it.
    pub(crate) fn window(&self, inner: f64, reached: f64) -> Option<[f64; 2]> {
        let past = |t: f64| (t - self.vertex) * self.way;
        let [lo, hi] = self.within;
        let (a, b) = (past(inner).max(lo), past(reached).min(hi));
        (a <= self.at && self.at <= b).then(|| [a, b].map(|x| self.vertex + self.way * x))
    }
}

/// How the ends of a fill along an arc leave a rail too short to build ([`ends_cross`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndsCross {
    /// The rail left between the two ends, negative where they have passed each other.
    pub(crate) left: f64,
    /// The share of the size asked that leaves the room asked.
    pub(crate) share: f64,
}

/// Whether the two cut ends `ends` of a fill, along an arc that sweeps `sweep`, leave a rail no
/// longer than `least` between them, `None` an end square at its vertex. Read in closed
/// form from the two sides' lines, before any crossing is searched. `None` where more is left, and
/// for a cut into the part (its rail lies inside the arc, and what the sides' planes leave there is
/// right). The size named leaves `room`, and the rounding of the rail's radius more.
///
/// Beside a cylinder or a cone the rail's distance from the arc grows in proportion to the size:
/// both faces are lines through the edge in every section. Beside a sphere or a torus the share is
/// near that only; the insert builds at a size before it names it.
pub(crate) fn ends_cross(
    sweep: f64,
    ends: [Option<OwnTurn>; 2],
    [least, room]: [f64; 2],
) -> Option<EndsCross> {
    let [r, q] = ends.iter().flatten().next()?.radii;
    let left = |q: f64| {
        let past: f64 = ends.iter().flatten().map(|end| end.at_radius(q)).sum();
        q * (sweep + past)
    };
    let now = left(q);
    if !(q > r && now <= least && r * sweep > least) {
        return None;
    }
    let room = room.max(least) + crate::chain::ROUNDING * q;
    let (mut lo, mut hi) = (r, q);
    for _ in 0..HALVINGS {
        let mid = 0.5 * (lo + hi);
        if left(mid) > room {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(EndsCross {
        left: now,
        share: (lo - r) / (q - r),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn end(degrees: f64, [r, q]: [f64; 2]) -> OwnTurn {
        OwnTurn {
            vertex: 0.0,
            way: 1.0,
            at: 0.0,
            within: [0.0; 2],
            radii: [r, q],
            side: degrees.to_radians(),
        }
    }

    /// Two sides 30 degrees inside the tangents of an arc of 20 degrees meet at 20 + 60 = 80
    /// degrees, so on the arc's middle line at `r cos 30 / cos 40` from its centre. A rail just
    /// inside that is left some length, one just outside is not, and the size named is the one
    /// whose rail reaches it.
    #[test]
    fn two_cuts_cross_where_the_sides_lines_meet() {
        let (r, sweep) = (1.5, 20.0_f64.to_radians());
        let meet = r * fmath::cos(30.0_f64.to_radians()) / fmath::cos(40.0_f64.to_radians());
        let at = |q: f64| ends_cross(sweep, [Some(end(30.0, [r, q])); 2], [0.0; 2]);
        assert!(at(meet - 1e-9).is_none());
        let past = at(meet + 1e-9).unwrap();
        assert!(past.left < 0.0 && past.share < 1.0);
        let far = at(meet + 1.0).unwrap();
        assert!((r + far.share * (meet + 1.0 - r) - meet).abs() < 1e-7);
        // the same sides on an arc of 120 degrees or more never meet out there
        assert!(ends_cross(2.1, [Some(end(30.0, [r, 1e6])); 2], [0.0; 2]).is_none());
    }

    /// Beside a square end the plane through the arc's axis is the other line.
    #[test]
    fn a_square_end_and_a_cut_cross_on_the_square_end_s_plane() {
        let (r, sweep) = (1.5, 20.0_f64.to_radians());
        let meet = r * fmath::cos(30.0_f64.to_radians()) / fmath::cos(50.0_f64.to_radians());
        let at = |q: f64| ends_cross(sweep, [None, Some(end(30.0, [r, q]))], [0.0; 2]);
        assert!(at(meet - 1e-9).is_none());
        assert!(at(meet + 1e-9).is_some());
    }
}
