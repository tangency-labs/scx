// Written for solidcorex. Apache-2.0.

//! Row `PF7410` (review 1237X): which ball of an end's plane is the round's own.
//!
//! The plane an open link's centre march starts or ends in can hold several balls that touch
//! both supports: the mirror image across a hole, or one against a further piece of the same
//! surface. Each has the asked offsets, and how far it stands from the edge says nothing: in a
//! narrow wedge the round's own ball is many radii off, a wrong one can be near. What tells
//! the round's ball is that it is the edge itself grown to the asked size, so a ball is taken
//! only where it is linked to the edge ([`grown`]), or is the one the plane was given with.

use scx_brep::EdgeId;
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Support;

use super::radial::EndPlane;
use super::{ABOVE, CENTRE_TURN, centre_on};
use crate::TraceError;

/// The share of the size a ball is grown by at once, and the least: choices of method.
pub(super) const GROWN: f64 = 0.125;
pub(super) const FINEST: f64 = 1.0 / 4096.0;

/// How far a grown ball may stand from where its step's tangent puts it, as a share of the
/// step: a choice of method (a longer way off is a step to halve, or another ball).
const OFF_STEP: f64 = 0.5;

/// The least cosine between two balls' normals at a support for their feet to be one: a choice
/// of method.
const ONE_FOOT: f64 = 1.0 - 1e-6;

/// The least sine between the supports' normals the edge's sense is read at, as [`centre_on`]'s
/// corner asks.
const TANGENT: f64 = 1e-6;

/// Why an open link has no centre spine.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum NoSpine {
    /// A centre along it is not found, or an end's plane holds none, or the march does not reach
    /// the link's end.
    Missed,
    /// Which ball of the plane at the edge's parameter `t`, an end of the link, is the round's
    /// is not decided, or the march did not arrive at it.
    End { t: f64 },
}

impl NoSpine {
    /// The refusal of the undecided end on `edge` ([`TraceError::EndBall`]); `None` where a
    /// centre is only not found.
    pub(super) fn undecided(self, edge: EdgeId) -> Option<TraceError> {
        match self {
            Self::Missed => None,
            Self::End { t } => Some(TraceError::EndBall { edge, t }),
        }
    }
}

/// The ball at a link's end: its centre, the centres' unit tangent there (`m0 x m1`, as
/// [`centre_on`] gives it) and its feet.
#[derive(Clone, Copy, Debug)]
pub(super) struct EndBall {
    pub(super) centre: Point3,
    pub(super) tangent: Vec3,
    pub(super) feet: [Point2; 2],
}

/// What an end's plane holds.
#[derive(Clone, Copy, Debug)]
pub(super) enum End {
    /// The ball whose centre the plane was given by.
    Given(EndBall),
    /// The edge [`grown`] to its ball: sampled, and owed by a run that ends on it.
    Grown(EndBall),
    /// A ball touching both supports where the edge itself is not on both (a piece rolled onto
    /// the next face), so there is nothing to grow. It is the round's only where a march from a
    /// ball that is the round's comes to it.
    Near(EndBall),
}

impl End {
    /// The round's own ball, where the plane alone tells it.
    pub(super) const fn ball(self) -> Option<EndBall> {
        match self {
            Self::Given(b) | Self::Grown(b) => Some(b),
            Self::Near(_) => None,
        }
    }

    /// The centre a march that ends in the plane must come to.
    pub(super) const fn centre(self) -> Point3 {
        match self {
            Self::Given(b) | Self::Grown(b) | Self::Near(b) => b.centre,
        }
    }
}

/// Why an end's plane gives no [`End`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum NoEnd {
    /// No ball is found in it.
    Empty,
    /// It holds one, and that it is the round's is not decided; or the edge could not be read.
    Undecided,
}

/// The round's ball in `plane` at a link's end, whose edge runs through `edge` (a point and
/// its direction):
///
/// - a plane given by a ball's centre (a section two links share) holds that ball;
/// - else it is the ball [`grown`] from the edge.
///
/// The `seeds`, the link's middle feet and the feet of the plane's own point, only say whether
/// the plane holds a ball at all, and which one to come to where the edge is not on both
/// supports. That the two give one ball does not make it the round's: a further piece of a
/// support that runs along the near one, shifted, holds a ball with the same normals and the
/// same sense, and both seeds can reach it (review 1248V).
///
/// perf: PF7410: up to three centre solves and the edge's feet at an end, and the growth, eight
/// steps where none is halved.
///
/// # Errors
///
/// [`NoEnd`].
#[allow(clippy::too_many_arguments)]
pub(super) fn end_ball(
    supports: &[Support; 2],
    [middle, own]: [Option<[Point2; 2]>; 2],
    offsets: [f64; 2],
    edge: (Point3, Vec3),
    plane: EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<End, NoEnd> {
    let (a, _) = plane;
    let mut from = |feet: Option<[Point2; 2]>| {
        solved(supports, feet?, offsets, a, plane, scale, aim, budget, stop)
    };
    let found = [from(middle), from(own)];
    pick(
        supports, found, offsets, edge, plane, scale, aim, budget, stop,
    )
}

/// The ball in `plane` found by [`centre_on`] from the centre `x` and the feet `feet`, its feet
/// carried over a closed net's own seam: a search for a foot stops at the end of the net's
/// domain, and an edge that starts on that seam can have its ball's foot just past it. A foot
/// that stopped on an end whose other end is the same point is searched for again from there,
/// and that ball is the one where its foot leaves the end, or where none was found before (the
/// first foot, stopped short, held no ball).
///
/// perf: PF7410: one more centre solve where a foot stops on a closed net's seam.
#[allow(clippy::too_many_arguments)]
pub(super) fn solved(
    supports: &[Support; 2],
    feet: [Point2; 2],
    offsets: [f64; 2],
    x: Point3,
    (a, n): EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<EndBall> {
    // the ball found from `x` and `feet`, and the feet the search ended on, found or not
    let mut from = |x: Point3, mut feet: [Point2; 2]| {
        let ball = centre_on(
            supports, &mut feet, offsets, x, a, n, scale, aim, budget, stop,
        )
        .map(|(centre, tangent)| EndBall {
            centre,
            tangent,
            feet,
        });
        (ball, feet)
    };
    let (mut ball, mut ended) = from(x, feet);
    for (k, s) in supports.iter().enumerate() {
        let over = |feet: &[Point2; 2]| {
            let at = feet.get(k)?;
            over_seam(s.surface(), *at, aim)
        };
        let Some(to) = over(&ended) else {
            continue;
        };
        let mut feet = ended;
        if let Some(slot) = feet.get_mut(k) {
            *slot = to;
        }
        let (across, at) = from(ball.map_or(x, |b| b.centre), feet);
        if across.is_some() && (ball.is_none() || over(&at).is_none()) {
            (ball, ended) = (across, at);
        }
    }
    ball
}

/// Choose the starting chart of a centre march. A foot on a closed net can
/// be found just inside either end. From the outgoing end the first local
/// projection can fail before reaching the boundary, leaving no stopped
/// foot for `over_seam`. Only the seed changes: the corrector must still
/// solve the new ball and establish both contacts.
pub(super) fn start_on(
    supports: &[Support; 2],
    feet: &mut [Point2; 2],
    centre: Point3,
    tangent: Vec3,
    aim: f64,
) {
    for (s, at) in supports.iter().zip(feet) {
        for axis in [ParamAxis::U, ParamAxis::V] {
            if let Some(seed) = inward(s.surface(), *at, axis, centre, tangent, aim) {
                *at = seed;
            }
        }
    }
}

/// Both ends must represent the same contact, with matching normals.
/// The inward component is measured across the seam, not along a
/// parameter line: the net need not have orthogonal coordinates.
fn inward(
    surface: &Surface,
    at: Point2,
    axis: ParamAxis,
    centre: Point3,
    tangent: Vec3,
    aim: f64,
) -> Option<Point2> {
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    let (lo, hi) = net.knot_vector(axis).ends();
    let on = |t| match axis {
        ParamAxis::U => Point2::new(t, at.y),
        ParamAxis::V => Point2::new(at.x, t),
    };
    let (a, b) = (on(lo), on(hi));
    let p = surface.point(a);
    if !((surface.point(b) - p).length() <= aim) {
        return None;
    }
    let t = match axis {
        ParamAxis::U => at.x,
        ParamAxis::V => at.y,
    };
    let upper = (t - hi).abs() < (t - lo).abs();
    let end = if upper { b } else { a };
    // A close point alone need not be the same foot. Use the same
    // distance intervals as edge_contact, without widening the seam.
    if at != end
        && (!((surface.point(at) - surface.point(end)).length() <= aim)
            || !super::as_near(
                super::squared_distance(surface, at, centre),
                super::squared_distance(surface, end, centre),
            ))
    {
        return None;
    }
    let across = |q| {
        let j = surface.jet::<1>(q, ABOVE);
        let (u, v) = (j.get(1, 0)?, j.get(0, 1)?);
        let normal = u.cross(v).normalized()?.as_vec();
        let d = match axis {
            ParamAxis::U => v.cross(normal),
            ParamAxis::V => normal.cross(u),
        };
        Some((normal, d.dot(tangent)))
    };
    let ((n0, d0), (n1, d1)) = (across(a)?, across(b)?);
    if !(n0.dot(n1) >= ONE_FOOT) {
        return None;
    }
    if d0 > 0.0 && d1 > 0.0 && upper {
        Some(a)
    } else if d0 < 0.0 && d1 < 0.0 && !upper {
        Some(b)
    } else {
        None
    }
}

/// The same point of a net from the other end of its domain, where `at` stands on an end and
/// the net closes there (the two ends' points within `aim`); `None` elsewhere.
fn over_seam(surface: &Surface, at: Point2, aim: f64) -> Option<Point2> {
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    let other = |axis: ParamAxis, t: f64| {
        let (lo, hi) = net.knot_vector(axis).ends();
        let near = 4.0 * f64::EPSILON * lo.abs().max(hi.abs());
        if (t - lo).abs() <= near {
            Some(hi)
        } else if (t - hi).abs() <= near {
            Some(lo)
        } else {
            None
        }
    };
    let ends = [
        other(ParamAxis::U, at.x).map(|u| Point2::new(u, at.y)),
        other(ParamAxis::V, at.y).map(|v| Point2::new(at.x, v)),
    ];
    let here = surface.point(at);
    (ends.into_iter().flatten()).find(|to| (surface.point(*to) - here).length() <= aim)
}

/// [`end_ball`] of the balls the two seeds gave.
#[allow(clippy::too_many_arguments)]
fn pick(
    supports: &[Support; 2],
    [middle, own]: [Option<EndBall>; 2],
    offsets: [f64; 2],
    edge: (Point3, Vec3),
    plane: EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<End, NoEnd> {
    // two centres each within `aim` of the true one
    if let Some(known) = own.filter(|b| (b.centre - plane.0).length() <= 2.0 * aim) {
        return Ok(End::Given(known));
    }
    let stopped = match grown(supports, offsets, edge, plane, scale, aim, budget, stop) {
        Ok(ball) => {
            // the same ball as a seed solved it, the middle's first: near the wall's own radius
            // of curvature its feet are ill-conditioned, and the march goes on from them (the
            // crossed ellipses at 9.99)
            let seeds = [middle, own].into_iter().flatten();
            let mut same = seeds.filter(|b| {
                (b.centre - ball.centre).length() <= 2.0 * aim
                    && same_feet(supports, b.feet, ball.feet)
            });
            return Ok(End::Grown(same.next().unwrap_or(ball)));
        }
        Err(stopped) => stopped,
    };
    match (stopped, own.or(middle)) {
        // a search that failed or was cut short tells nothing of the plane, and one near a
        // corner of no angle finds no ball whether or not the plane holds one
        (Stopped::Unread | Stopped::InLine, _) | (Stopped::Lost, Some(_)) => Err(NoEnd::Undecided),
        (Stopped::OffEdge, Some(ball)) => Ok(End::Near(ball)),
        (Stopped::OffEdge | Stopped::Lost, None) => Err(NoEnd::Empty),
    }
}

/// Where a march that crosses its last plane ends: at `found`, the ball solved there from the
/// march's last one, where the centres' path (`sense` its way against `m0 x m1`, `tan` its
/// tangent before) does not turn back and it is the ball `to` the link is to end on. `None`
/// where no ball was solved, or it is another.
pub(super) fn arrived(
    found: Option<EndBall>,
    to: Point3,
    sense: f64,
    tan: Vec3,
    aim: f64,
) -> Option<(Point3, Vec3)> {
    let ball = found?;
    let t = ball.tangent * sense;
    // each within `aim` of the one centre
    let there = (ball.centre - to).length() <= 2.0 * aim;
    (there && t.dot(tan) >= 0.0).then_some((ball.centre, t))
}

/// The feet of the edge's point `p` on both supports.
fn edge_feet(
    supports: &[Support; 2],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<[Point2; 2]> {
    let mut feet = [Point2::ORIGIN; 2];
    for (s, slot) in supports.iter().zip(&mut feet) {
        *slot = s
            .surface()
            .invert(p, None, None, budget, stop)
            .ok()?
            .foot()
            .at;
    }
    Some(feet)
}

/// Whether two balls of one centre touch both supports at the same feet, by their normals.
fn same_feet(supports: &[Support; 2], x: [Point2; 2], y: [Point2; 2]) -> bool {
    match (normals(supports, x), normals(supports, y)) {
        (Some(a), Some(b)) => a.iter().zip(b).all(|(m, k)| m.dot(k) >= ONE_FOOT),
        _ => false,
    }
}

/// The supports' unit normals toward the ball at `feet`.
fn normals(supports: &[Support; 2], [u0, u1]: [Point2; 2]) -> Option<[Vec3; 2]> {
    let [s0, s1] = supports;
    let at =
        |s: &Support, uv: Point2| Some(s.surface().normal(uv, ABOVE)?.as_vec() * s.side().sign());
    Some([at(s0, u0)?, at(s1, u1)?])
}

/// Why [`grown`] gives no ball.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stopped {
    /// The edge's point is found not to be on both supports.
    OffEdge,
    /// Its feet were not found, or the budget or a stop ended the growth.
    Unread,
    /// The supports stand in line at it, to [`TANGENT`], and no ball grows from it. That alone is
    /// no runout: their normals may face each other, the ball far off (review 1260D). A round
    /// runs out where one ball touches both at the end's point (`touching_centre`), which is
    /// read before this.
    InLine,
    /// The growth folds, or loses the ball, before the asked size.
    Lost,
}

/// The edge at `p`, running along `d`, grown to the ball of the asked size in `plane`: the
/// balls of every share of the offsets, from none at `p`, the plane carried from the edge's
/// own there to `plane` along with them. Each ball is solved from the one before, moved along
/// the family's own derivative, and is taken as the next one only where
///
/// - it lies by [`OFF_STEP`] of the step at most from where that puts it,
/// - neither its normals nor the centres' path have turned past [`CENTRE_TURN`], and
/// - `(m0 x m1) . n` keeps its sign: it is zero where the family folds, and two balls on
///   either side of a fold have it opposite.
///
/// Else the step is halved, down to [`FINEST`] of the size, and it is lost there. The steps are
/// sampled: nothing between two of them is proved, and a run on a spine that ends on this ball
/// owes it ([`scx_num::cert::Owed::EndBallGrown`]).
///
/// # Errors
///
/// [`Stopped`].
#[allow(clippy::too_many_arguments)]
fn grown(
    supports: &[Support; 2],
    offsets: [f64; 2],
    (p, d): (Point3, Vec3),
    (a, n): EndPlane,
    scale: f64,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EndBall, Stopped> {
    use Stopped::{InLine, Lost, OffEdge, Unread};
    let (d, n) = (
        d.normalized().ok_or(Lost)?.as_vec(),
        n.normalized().ok_or(Lost)?.as_vec(),
    );
    // carried between the two, a plane faced against the edge would pass through none
    if !(d.dot(n) > 0.0) {
        return Err(Lost);
    }
    let size = offsets[0].abs().max(offsets[1].abs());
    let feet = edge_feet(supports, p, budget, stop).ok_or(Unread)?;
    // an end that is not on both supports is no edge of theirs: nothing to grow
    let on = |s: &Support, at: Point2| (s.surface().point(at) - p).length() <= FINEST * size;
    if !supports.iter().zip(feet).all(|(s, at)| on(s, at)) {
        return Err(OffEdge);
    }
    let (across, turn) = (a - p, n - d);
    let plane = |share: f64| (p + across * share, d + turn * share);
    let mut m = normals(supports, feet).ok_or(Lost)?;
    let along = m[0].cross(m[1]);
    if !(along.length() > TANGENT) {
        return Err(InLine);
    }
    let along = along * (1.0 / along.length());
    let sense = if along.dot(d) < 0.0 { -1.0 } else { 1.0 };
    let mut ball = EndBall {
        centre: p,
        tangent: along,
        feet,
    };
    let (mut share, mut step) = (0.0, GROWN);
    while share < 1.0 {
        // the family's derivative by the share: each foot's plane moves out by its offset, and
        // the end's plane as it is carried
        let (at, normal) = plane(share);
        let [m0, m1] = m;
        let along = m0.cross(m1);
        let det = normal.dot(along);
        if !(det * sense > 0.0) {
            return Err(Lost);
        }
        let carried = normal.dot(across) - turn.dot(ball.centre - at);
        let rate =
            (m1.cross(normal) * offsets[0] + normal.cross(m0) * offsets[1] + along * carried)
                * (1.0 / det);
        let next = f64::min(share + step, 1.0);
        let ahead = rate * (next - share);
        let guess = ball.centre + ahead;
        let (at, normal) = plane(next);
        budget.charge(1).map_err(|_| Unread)?;
        let taken = solved(
            supports,
            ball.feet,
            offsets.map(|o| o * next),
            guess,
            (at, normal),
            scale,
            aim,
            budget,
            stop,
        )
        .and_then(|b| {
            let k = normals(supports, b.feet)?;
            let follows = (b.centre - guess).length() <= OFF_STEP * ahead.length() + aim
                && b.tangent.dot(ball.tangent) >= CENTRE_TURN
                && b.tangent.dot(normal) * sense > 0.0
                && m.iter().zip(k).all(|(m, k)| m.dot(k) >= CENTRE_TURN);
            follows.then_some((b, k))
        });
        match taken {
            Some((b, k)) => {
                (ball, m, share) = (b, k, next);
                step = f64::min(2.0 * step, GROWN);
            }
            None if stop.is_set() => return Err(Unread),
            None if step > FINEST => step *= 0.5,
            None => return Err(Lost),
        }
    }
    Ok(ball)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Curve2, Ellipse, Line, Line2};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::blend::Side;
    use scx_surface::{Cylinder, Plane};

    use super::*;

    const AIM: f64 = 1e-6;
    /// The bent section's radius at the wedge's edge, about the axis `x = -AXIS`, along y.
    const AXIS: f64 = 40.0;

    /// Review 1237X's section: the plane y = 0 and the graph y = 0.2 x from x = -0.1 on, with
    /// y = -x - 0.12 to its left, one degree 1 net with its corner on a knot. The wedge opens
    /// to the right from the edge at the origin. Straight along z over [0, 40], or `bent` by a
    /// quarter turn about the axis at x = -[`AXIS`]. The ball is above the plane, below the graph.
    fn section(bent: bool) -> [Support; 2] {
        wedge(bent, &[(-6.0, 5.88), (-0.1, -0.02), (20.0, 4.0)], &[0.3])
    }

    /// Review 1248V's section: the same wedge, the graph's unused part y = 0.2 x + 3 up to
    /// x = -3, joined straight to the wedge's at x = -0.1. The ball there has the wedge's own
    /// normals and sense, 15 to its left.
    fn shifted(bent: bool) -> [Support; 2] {
        let profile = [(-8.0, 1.4), (-3.0, 2.4), (-0.1, -0.02), (20.0, 4.0)];
        wedge(bent, &profile, &[0.2, 0.4])
    }

    /// The plane y = 0 under the graph through `profile`, a corner at each of `corners`.
    fn wedge(bent: bool, profile: &[(f64, f64)], corners: &[f64]) -> [Support; 2] {
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap());
        let rows = profile.len();
        let u = KnotVector::new(1, [&[0.0, 0.0], corners, &[1.0, 1.0]].concat()).unwrap();
        let mut points = Vec::new();
        let (v, weights) = if bent {
            let half = 0.5_f64.sqrt();
            for &(x, y) in profile {
                let rho = AXIS + x;
                points.extend([[x, y, 0.0], [x, y, rho], [-AXIS, y, rho]]);
            }
            let w = [1.0, half, 1.0].repeat(rows);
            (
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Some(Net::new(rows, 3, w).unwrap()),
            )
        } else {
            for &(x, y) in profile {
                points.extend([[x, y, 0.0], [x, y, 40.0]]);
            }
            (KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(), None)
        };
        let across = if bent { 3 } else { 2 };
        let net = Net::new(rows, across, points).unwrap();
        let graph = NurbsSurface::new(u, v, net, weights).unwrap();
        [
            on(Surface::Plane(plane)),
            on(Surface::Nurbs(Arc::new(graph))),
        ]
    }

    #[test]
    fn a_march_leaves_a_closed_net_on_the_incoming_chart() {
        let wall = |tail| {
            wedge(
                false,
                &[(0., 0.), (1., 0.), (0., 1.), tail, (0., 0.)],
                &[0.25, 0.5, 0.75],
            )
        };
        let smooth = wall((-1., 0.));
        let x = Point3::new(0., 1., 20.);
        let from = |pair: &[Support; 2], u, direction| {
            let at = Point2::new(u, 0.5);
            let mut feet = [at; 2];
            start_on(pair, &mut feet, x, direction, AIM);
            assert_eq!(feet[0], at);
            feet[1].x
        };
        let hi = 1.0 - 64.0 * f64::EPSILON;
        let lo = 64.0 * f64::EPSILON;
        assert_eq!(from(&smooth, hi, Vec3::X), 0.);
        assert_eq!(from(&smooth, lo, -Vec3::X), 1.);
        assert_eq!(from(&smooth, hi, -Vec3::X), hi);
        assert_eq!(from(&smooth, lo, Vec3::Z), lo);
        // Close in space, but distinguishable in squared distance.
        let inside = 1.0 - AIM / 5.0;
        assert_eq!(from(&smooth, inside, Vec3::X), inside);
        assert_eq!(from(&wall((-1., 1.)), hi, Vec3::X), hi);
        assert_eq!(from(&section(false), hi, Vec3::X), hi);
    }

    /// The wedge's edge, by way of its parameter interval; `back` runs it the other way.
    fn edge(bent: bool, back: bool) -> (Curve, [f64; 2]) {
        if bent {
            let centre = Point3::new(-AXIS, 0.0, 0.0);
            let (axis, x) = if back {
                (Vec3::Y, Vec3::Z)
            } else {
                (-Vec3::Y, Vec3::X)
            };
            let frame = Frame::new(centre, axis, x).unwrap();
            let circle = Circle::new(frame, Length::from_mm(AXIS), Sense::Forward).unwrap();
            (Curve::Circle(circle), [0.0, core::f64::consts::FRAC_PI_2])
        } else {
            let (from, dir) = if back {
                (Point3::new(0.0, 0.0, 40.0), -Vec3::Z)
            } else {
                (Point3::ORIGIN, Vec3::Z)
            };
            (Curve::Line(Line::new(from, dir).unwrap()), [0.0, 40.0])
        }
    }

    /// The wedge's own centre by x, and the other one of [`section`] and of [`shifted`]: all
    /// have y = 1, and stand 1 from their piece of the graph.
    fn centres() -> [f64; 3] {
        let slope = 1.04_f64.sqrt();
        [
            (1.0 + slope) / 0.2,
            -1.12 - core::f64::consts::SQRT_2,
            (1.0 + slope - 3.0) / 0.2,
        ]
    }

    /// The ball at section coordinate `x` in the straight section's plane at the edge's `z`.
    fn ball_at(supports: &[Support; 2], x: f64, z: f64) -> EndBall {
        let c = Point3::new(x, 1.0, z);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut feet = edge_feet(supports, c, &mut budget, &stop).unwrap();
        let (centre, tangent) = centre_on(
            supports,
            &mut feet,
            [1.0, 1.0],
            c,
            c,
            Vec3::Z,
            1.0,
            AIM,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!((centre - c).length() <= AIM, "{x}: {centre:?}");
        EndBall {
            centre,
            tangent,
            feet,
        }
    }

    /// Row PF7410 (reviews 1237X, 1248V): each section holds two balls with the asked offsets,
    /// their feet the nearest on both supports, the wrong one nearer the edge; in the second
    /// its normals and its sense are the right one's too. Whichever seeds gave which, and where
    /// both gave the wrong one, the ball picked is the wedge's, grown from the edge.
    #[test]
    fn the_ball_picked_is_the_one_linked_to_the_edge_not_the_nearest() {
        let [x, turned, shift] = centres();
        for (supports, wrong) in [(section(false), turned), (shifted(false), shift)] {
            assert!(wrong.abs() * 2.0 < x);
            let (right, wrong) = (ball_at(&supports, x, 7.0), ball_at(&supports, wrong, 7.0));
            let p = Point3::new(0.0, 0.0, 7.0);
            for d in [Vec3::Z, -Vec3::Z] {
                for (i, found) in [
                    [Some(wrong), Some(right)],
                    [Some(right), Some(wrong)],
                    [Some(wrong), None],
                    [None, Some(wrong)],
                    [Some(wrong), Some(wrong)],
                    [Some(right), Some(right)],
                ]
                .into_iter()
                .enumerate()
                {
                    let got = pick(
                        &supports,
                        found,
                        [1.0, 1.0],
                        (p, d),
                        (p, d),
                        1.0,
                        AIM,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    let Ok(End::Grown(ball)) = got else {
                        panic!("{i}: {got:?}");
                    };
                    let c = ball.centre;
                    assert!((c - Point3::new(x, 1.0, 7.0)).length() <= AIM, "{i}: {c:?}");
                }
            }
        }
    }

    /// The second section's two balls cannot be told by their normals or their sense.
    #[test]
    fn a_shifted_piece_holds_a_ball_of_the_same_normals_and_sense() {
        let supports = shifted(false);
        let [x, _, shift] = centres();
        let (a, b) = (ball_at(&supports, x, 7.0), ball_at(&supports, shift, 7.0));
        assert!((a.centre - b.centre).length() > 14.9);
        assert!(a.tangent.dot(b.tangent) > 1.0 - 1e-12);
        let (m, k) = (
            normals(&supports, a.feet).unwrap(),
            normals(&supports, b.feet).unwrap(),
        );
        assert!(m.iter().zip(k).all(|(m, k)| m.dot(k) > 1.0 - 1e-12));
    }

    /// A plane given by a ball's own centre holds that ball, whatever the other seed gives, and
    /// nothing is grown; one whose edge is not on the supports has nothing to grow from, and
    /// says only which ball is there; one with no ball at all is empty.
    #[test]
    fn a_plane_given_by_its_ball_keeps_it_and_one_off_the_edge_decides_none() {
        let supports = section(false);
        let [x, wrong, _] = centres();
        let (right, wrong) = (ball_at(&supports, x, 7.0), ball_at(&supports, wrong, 7.0));
        let ask = |found: [Option<EndBall>; 2], point: Point3| {
            pick(
                &supports,
                found,
                [1.0, 1.0],
                (Point3::new(3.0, 0.0, 7.0), Vec3::Z),
                (point, Vec3::Z),
                1.0,
                AIM,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
        };
        let off = Point3::new(3.0, 0.0, 7.0);
        let both = [Some(wrong), Some(right)];
        let given = ask(both, right.centre);
        assert!(
            matches!(given, Ok(End::Given(b)) if b.centre == right.centre),
            "{given:?}"
        );
        let near = ask(both, off);
        assert!(matches!(near, Ok(End::Near(_))), "{near:?}");
        assert!(near.unwrap().ball().is_none());
        assert_eq!(ask([None, None], off).unwrap_err(), NoEnd::Empty);
    }

    /// A march ends only on a ball solved in its last plane, and on the link's own: not where
    /// none is solved there (its last centre within a step of the plane is no arrival), not on
    /// another ball of the plane, and not where the path has turned back.
    #[test]
    fn a_march_arrives_only_at_the_ball_it_is_to_end_on() {
        let supports = shifted(false);
        let [x, _, shift] = centres();
        let (right, wrong) = (ball_at(&supports, x, 7.0), ball_at(&supports, shift, 7.0));
        let (to, t) = (right.centre, right.tangent);
        assert_eq!(arrived(None, to, 1.0, t, AIM), None);
        assert_eq!(arrived(Some(wrong), to, 1.0, t, AIM), None);
        assert_eq!(arrived(Some(right), to, 1.0, -t, AIM), None);
        let at = Some((right.centre, t));
        assert_eq!(arrived(Some(right), to, 1.0, t, AIM), at);
        assert_eq!(
            arrived(Some(right), to, -1.0, -t, AIM),
            Some((right.centre, -t))
        );
    }

    /// The march of `supports` over `span` of the straight or bent wedge's edge, from middle
    /// feet under section coordinate `seed`.
    fn marched(
        supports: &[Support; 2],
        curve: &Curve,
        span: [f64; 2],
        (bent, seed): (bool, f64),
        r: f64,
    ) -> Result<super::super::Centres, NoSpine> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mid = curve.point(0.5 * (span[0] + span[1]));
        // the section's x direction there: from the axis, or x itself
        let out = if bent {
            (mid - Point3::new(-AXIS, 0.0, 0.0)) * (1.0 / AXIS)
        } else {
            Vec3::X
        };
        let feet = edge_feet(supports, mid + out * seed + Vec3::Y, &mut budget, &stop).unwrap();
        super::super::open_centre_spine(
            curve,
            span,
            supports,
            feet,
            [r, r],
            None,
            [None, None],
            false,
            AIM,
            &mut budget,
            &stop,
        )
    }

    /// The march of both sections, straight and bent, whole and split in two, each way along the
    /// edge, from middle feet on either piece of the graph: the wedge's centres from end to end,
    /// the two halves meet on one ball, and the ends' growth is told.
    #[test]
    fn a_centre_spine_keeps_to_the_wedge_it_rounds() {
        let [x, turned, shift] = centres();
        for (bent, back) in [(false, false), (false, true), (true, false), (true, true)] {
            let (curve, [ta, tb]) = edge(bent, back);
            let tm = 0.5 * (ta + tb);
            for (supports, wrong) in [(section(bent), turned), (shifted(bent), shift)] {
                for (span, seed) in [[ta, tb], [ta, tm], [tm, tb]]
                    .into_iter()
                    .flat_map(|span| [(span, x), (span, wrong)])
                {
                    let got = marched(&supports, &curve, span, (bent, seed), 1.0);
                    let at = format!("bent {bent}, back {back}, {span:?}, seed {seed}");
                    let got = got.unwrap_or_else(|no| panic!("{at}: {no:?}"));
                    assert!(got.grown, "{at}");
                    let spine = got.spine;
                    for i in 0..=64 {
                        let c = spine.point(span[0] + (span[1] - span[0]) * f64::from(i) / 64.0);
                        let across = if bent {
                            fmath::hypot(c.x + AXIS, c.z) - AXIS
                        } else {
                            c.x
                        };
                        assert!(
                            (across - x).abs() <= 3.0 * AIM && (c.y - 1.0).abs() <= 3.0 * AIM,
                            "{at}: {c:?}"
                        );
                    }
                    for t in span {
                        let p = curve.point(t);
                        let d = curve.jet::<1>(t, scx_nurbs::Approach::Above).d[0];
                        let off = (spine.point(t) - p).dot(d) / d.length();
                        assert!(off.abs() <= AIM, "{at}: {off} off the end plane");
                    }
                }
            }
        }
    }

    /// The plane y = 0 inside a bore of radius 5 along z meet square at (-5, 0). A ball between
    /// them fits up to 2.5, by `(5 - r)^2 = x^2 + r^2`. At 2 its centre is the one of
    /// `x = -sqrt(5)`, the edge's side; at 3 the end's plane holds none, both seeds fail, and
    /// there is no spine: a regular end is not reached by its plane alone.
    #[test]
    fn a_regular_end_with_no_ball_is_not_reached() {
        let on = |s: Surface, side: Side| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), side, Curve2::Line(rail))
        };
        let plane = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap());
        let bore = Cylinder::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
        let supports = [
            on(Surface::Plane(plane), Side::Front),
            on(Surface::Cylinder(bore), Side::Back),
        ];
        for (from, d) in [(0.0, Vec3::Z), (40.0, -Vec3::Z)] {
            let p = Point3::new(-5.0, 0.0, from);
            let ask = |r: f64| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let own = edge_feet(&supports, p, &mut budget, &stop);
                end_ball(
                    &supports,
                    [own, own],
                    [r, r],
                    (p, d),
                    (p, d),
                    40.0,
                    AIM,
                    &mut budget,
                    &stop,
                )
            };
            let c = ask(2.0).unwrap().ball().unwrap().centre;
            let truth = Point3::new(-5.0_f64.sqrt(), 2.0, from);
            assert!((c - truth).length() <= AIM, "{c:?}");
            assert_eq!(ask(3.0).unwrap_err(), NoEnd::Empty);
            let edge = Curve::Line(Line::new(p, d).unwrap());
            let got = marched(&supports, &edge, [0.0, 40.0], (false, 2.0), 3.0);
            assert_eq!(got.err(), Some(NoSpine::Missed));
        }
    }

    /// Review 1260D's section, the plane y = 0 and the plane y = 5e-7 x above it, their normals
    /// into the narrow wedge between them, so facing each other: along the edge at the origin they
    /// stand in line to [`TANGENT`], and the wedge's ball of 1 is 4e6 away. No end there is the
    /// round's, whichever way the edge runs, and no march ends in its plane. Nor does a search that
    /// was stopped, or had no budget, say that a point is off the edge.
    #[test]
    fn two_faces_in_line_whose_normals_face_each_other_are_no_runout() {
        let on = |up: Vec3, side: Side| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            let plane = Plane::new(Frame::new(Point3::ORIGIN, up, Vec3::Z).unwrap());
            Support::new(Arc::new(Surface::Plane(plane)), side, Curve2::Line(rail))
        };
        let tilted = Vec3::new(-5e-7, 1.0, 0.0);
        let supports = [on(Vec3::Y, Side::Front), on(tilted, Side::Back)];
        for (from, d) in [(0.0, Vec3::Z), (40.0, -Vec3::Z)] {
            let p = Point3::new(0.0, 0.0, from);
            let feet = edge_feet(&supports, p, &mut Budget::unlimited(), &Stop::new());
            let [m0, m1] = normals(&supports, feet.unwrap()).unwrap();
            assert!(m0.dot(m1) < 0.0 && m0.cross(m1).length() < TANGENT);
            // solved by hand: [`centre_on`] asks a corner of more than [`TANGENT`]
            let centre = Point3::new(4e6, 1.0, from);
            let feet = edge_feet(&supports, centre, &mut Budget::unlimited(), &Stop::new());
            let far = EndBall {
                centre,
                tangent: d,
                feet: feet.unwrap(),
            };
            for found in [[None, None], [Some(far), None], [None, Some(far)]] {
                let got = pick(
                    &supports,
                    found,
                    [1.0, 1.0],
                    (p, d),
                    (p, d),
                    40.0,
                    AIM,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert_eq!(got.unwrap_err(), NoEnd::Undecided);
            }
            let edge = Curve::Line(Line::new(p, d).unwrap());
            let got = marched(&supports, &edge, [0.0, 40.0], (false, 2.0), 1.0);
            assert!(matches!(got, Err(NoSpine::End { .. })), "{:?}", got.err());
        }
    }

    /// Beside it, a real runout: two rods of radius 5 along x and z, whose edge, the ellipse
    /// `x = z`, comes to (0, 5, 0), where their normals are one. The ball of 2 outside both
    /// touches both there, its centre at (0, 7, 0); every centre has `x = z` and
    /// `x^2 + y^2 = 49`. The march ends on it, and starts from it.
    #[test]
    fn a_round_runs_out_where_one_ball_touches_both() {
        let on = |along: Vec3| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            let frame = Frame::new(Point3::ORIGIN, along, Vec3::Y).unwrap();
            let rod = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
            let rod = Arc::new(Surface::Cylinder(rod));
            Support::new(rod, Side::Front, Curve2::Line(rail))
        };
        let supports = [on(Vec3::X), on(Vec3::Z)];
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(1.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 1.0),
        );
        let long = Length::from_mm(5.0 * core::f64::consts::SQRT_2);
        let edge =
            Ellipse::new(frame.unwrap(), long, Length::from_mm(5.0), Sense::Forward).unwrap();
        let edge = Curve::Ellipse(edge);
        // the ellipse's top, at a quarter turn or three
        let top = [0.5, 1.5].map(|k| k * core::f64::consts::PI);
        let top = top.into_iter().find(|&t| edge.point(t).y > 0.0).unwrap();
        for span in [[top - 1.0, top], [top, top + 1.0]] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mid = edge.point(0.5 * (span[0] + span[1]));
            let feet = edge_feet(&supports, mid, &mut budget, &stop).unwrap();
            let got = super::super::open_centre_spine(
                &edge,
                span,
                &supports,
                feet,
                [2.0, 2.0],
                None,
                [None, None],
                false,
                AIM,
                &mut budget,
                &stop,
            );
            let spine = got.unwrap_or_else(|no| panic!("{span:?}: {no:?}")).spine;
            let end = spine.point(top);
            assert!(
                (end - Point3::new(0.0, 7.0, 0.0)).length() <= AIM,
                "{end:?}"
            );
            for i in 0..=8 {
                let c = spine.point(span[0] + f64::from(i) / 8.0);
                let off = fmath::hypot(c.x, c.y) - 7.0;
                assert!((c.x - c.z).abs() <= 1e-4 && off.abs() <= 1e-4, "{c:?}");
            }
        }
    }

    /// A stop, or a budget spent, while an edge's feet are searched for is no edge off its faces:
    /// the net's end is undecided, where the seed's ball would else have been its target.
    #[test]
    fn a_search_cut_short_does_not_take_a_seed_s_ball() {
        let supports = section(false);
        let right = ball_at(&supports, centres()[0], 7.0);
        let stopped = Stop::new();
        stopped.set();
        for (mut budget, stop) in [
            (Budget::unlimited(), stopped),
            (Budget::new(0), Stop::new()),
        ] {
            let p = Point3::new(0.0, 0.0, 7.0);
            let got = pick(
                &supports,
                [Some(right), None],
                [1.0, 1.0],
                (p, Vec3::Z),
                (p, Vec3::Z),
                1.0,
                AIM,
                &mut budget,
                &stop,
            );
            assert_eq!(got.unwrap_err(), NoEnd::Undecided);
        }
    }

    /// Row PF7410 (20176-fillet-stem-foot-over-narrow-corner-rounds under Sample): an edge that
    /// starts on a closed net's own seam, the ball's foot past it. A rod of radius 10 along z, a
    /// net with its seam at (10, 0), against a plane through that point with the normal
    /// (0, 0.6, 0.8), or its mirror image: the ball of 2 stands `2 n` and along x from the
    /// point, on the cylinder of 12. One of the two feet lies over the seam from each end of the
    /// net. Stopped there, the ball stood on the seam's tangent plane, 0.06 off.
    #[test]
    fn a_ball_s_foot_goes_on_over_a_closed_net_s_seam() {
        let h = 0.5_f64.sqrt();
        let ring = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for (i, (x, y)) in ring.into_iter().enumerate() {
            points.extend([[10.0 * x, 10.0 * y, -20.0], [10.0 * x, 10.0 * y, 20.0]]);
            weights.extend([if i % 2 == 0 { 1.0 } else { h }; 2]);
        }
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let u = KnotVector::new(2, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rod = NurbsSurface::new(
            u,
            v,
            Net::new(9, 2, points).unwrap(),
            Some(Net::new(9, 2, weights).unwrap()),
        )
        .unwrap();
        let on = |s: Surface| {
            let rail = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap();
            Support::new(Arc::new(s), Side::Front, Curve2::Line(rail))
        };
        let p = Point3::new(10.0, 0.0, 0.0);
        for side in [1.0, -1.0] {
            let n = Vec3::new(0.0, 0.6 * side, 0.8);
            let wall = Plane::new(Frame::new(p, n, Vec3::X).unwrap());
            let supports = [
                on(Surface::Nurbs(Arc::new(rod.clone()))),
                on(Surface::Plane(wall)),
            ];
            let truth = Point3::new((144.0 - 1.44_f64).sqrt(), 1.2 * side, 1.6);
            let d = Vec3::X.cross(n);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let wall_foot = edge_feet(&supports, p, &mut budget, &stop).unwrap()[1];
            // the edge's point is at both ends of the net: from each of them
            for end in [0.0, 4.0] {
                let own = [Point2::new(end, 0.5), wall_foot];
                for d in [d, -d] {
                    let got = end_ball(
                        &supports,
                        [None, Some(own)],
                        [2.0, 2.0],
                        (p, d),
                        (p, d),
                        10.0,
                        AIM,
                        &mut budget,
                        &stop,
                    );
                    let c = got.unwrap().ball().unwrap().centre;
                    assert!((c - truth).length() <= AIM, "{side} from {end}: {c:?}");
                    let one = solved(
                        &supports,
                        own,
                        [2.0, 2.0],
                        p,
                        (p, d),
                        10.0,
                        AIM,
                        &mut budget,
                        &stop,
                    );
                    let c = one.unwrap().centre;
                    assert!((c - truth).length() <= AIM, "{side} from {end}: {c:?}");
                }
            }
        }
    }
}
