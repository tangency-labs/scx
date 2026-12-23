// Written for solidcorex. Apache-2.0.
//! A ball's strip across a corner of planes that an inward offset eliminates: the pin's
//! `eliminated_strip::spherical_strip_rails` (solidcraft#34026, pin #34118; row `PF7214`).
//!
//! A convex face of a ball (centre C, radius R) between four planes, such as what a ball leaves
//! of a block's upright edge: two opposite planes N1 and N2 are its rails, the other two cap its
//! ends. Its inset by `d` is the ball of radius `R - d`, and the ridge N1' ∩ N2' between the two
//! inset caps is a segment. A ball is convex, so once both ends of the segment are in it the
//! whole ridge is, and the face's inset is empty: N1' and N2' meet along the ridge as if the ball
//! had never cut the edge.
//!
//! Decided up front in rounded intervals, about the ball's centre. All of these are proved, or
//! the face is offset as any other:
//!
//! - the material lies on the ball's own side of the face, so the inward offset shrinks the ball
//!   (what a ball cut out of a block leaves at a corner has the same edges, all convex too, and
//!   its ball grows);
//! - every edge of the face is convex along its whole length ([`convex_along`]), so the face lies
//!   on the material side of all four planes;
//! - before the move both ends of the ridge stand outside the ball by more than the tolerance;
//!   after it both lie within the smaller ball grown by the tolerance, neither cap having passed
//!   the other, and the ball's outward direction at each lies strictly between N1 and N2;
//! - the face is the piece of the sphere that faces the ridge, not the large one the same four
//!   planes leave on its far side: its cap arcs lie in the polar caps of the ridge's ends, and its
//!   rails on the ridge's side of their circles. The arcs are read at their ends and middle, as
//!   the pin reads them, and only where the edge is stored as a circle, whose parameter is its
//!   angle, with at most half a turn from each point to the next. Each side read is at most half
//!   the circle, so an arc with those three points in it lies in it whole: a part out of it would
//!   be over half the circle between two of them. The two turns are measured and not taken from
//!   the arc's length: far from zero the middle parameter is rounded off the middle. Of a spline
//!   the middle parameter may lie anywhere on the arc, so a face with such an edge is offset as
//!   any other.
//!
//! A rail may be split in several edges at vertices of two edges (the ball's seam); an end may
//! not.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_curve::Curve;
use scx_local::TANGENT_ANGLE;
use scx_num::budget::{Budget, Stop};
use scx_num::eft::two_sum;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::neighbour;
use crate::error::OffsetError;
use crate::extinct::{Halfspace, one_sided, plane_of};

type Box3 = [Ivl; 3];

/// A stored coordinate, held within the rounding of its own size, so that a decision at large
/// coordinates fails where that rounding straddles it.
fn stored(x: f64) -> Ivl {
    let e = f64::EPSILON * x.abs();
    Ivl::checked(x - e, x + e)
}

fn of(x: f64, y: f64, z: f64) -> Box3 {
    [stored(x), stored(y), stored(z)]
}

fn vector(v: Vec3) -> Box3 {
    of(v.x, v.y, v.z)
}

fn sub([a, b, c]: Box3, [x, y, z]: Box3) -> Box3 {
    [a - x, b - y, c - z]
}

fn dot([a, b, c]: Box3, [x, y, z]: Box3) -> Ivl {
    a * x + b * y + c * z
}

fn cross([a, b, c]: Box3, [x, y, z]: Box3) -> Box3 {
    [b * z - c * y, c * x - a * z, a * y - b * x]
}

fn scaled([a, b, c]: Box3, s: Ivl) -> Box3 {
    [a * s, b * s, c * s]
}

fn length_squared([a, b, c]: Box3) -> Ivl {
    a.square() + b.square() + c.square()
}

/// A plane beside the face: its unit normal out of the material, and that normal's product with
/// a point of it measured from the ball's centre.
#[derive(Clone, Copy)]
struct Side {
    out: Box3,
    at: Ivl,
}

/// `n1 · (n2 × n3)` where it is proved off zero by `least`.
fn determinant([a, b, c]: [Box3; 3], least: f64) -> Option<Ivl> {
    let det = dot(a, cross(b, c));
    (det.is_finite() && (det.lo > least || det.hi < -least)).then_some(det)
}

/// Where three planes, each moved in by `d`, meet, from the ball's centre.
fn corner([a, b, c]: [Side; 3], d: f64, least: f64) -> Option<Box3> {
    let det = determinant([a.out, b.out, c.out], least)?;
    let rhs = |s: Side| s.at - Ivl::from(d);
    let (x, y, z) = (
        scaled(cross(b.out, c.out), rhs(a)),
        scaled(cross(c.out, a.out), rhs(b)),
        scaled(cross(a.out, b.out), rhs(c)),
    );
    let sum = |i: Ivl, j: Ivl, k: Ivl| (i + j + k) / det;
    let at = [
        sum(x[0], y[0], z[0]),
        sum(x[1], y[1], z[1]),
        sum(x[2], y[2], z[2]),
    ];
    at.iter().all(|c| c.is_finite()).then_some(at)
}

/// Whether `at` is a sum of the three normals with both of the first two weights proved
/// positive: the ball's outward direction there lies strictly between the two rails'.
fn between(at: Box3, [a, b, c]: [Box3; 3], least: f64) -> bool {
    let Some(det) = determinant([a, b, c], least) else {
        return false;
    };
    let first = dot(at, cross(b, c)) / det;
    let second = dot(at, cross(c, a)) / det;
    first.is_finite() && second.is_finite() && first.is_positive() && second.is_positive()
}

/// The consecutive edges of the face's loop on one neighbour.
struct Run {
    face: FaceId,
    plane: Halfspace,
    edges: Vec<EdgeId>,
}

/// The face's loop as four runs on four different planes, in order; `None` for any other loop,
/// or one of a neighbour not in `moved`.
fn runs(body: &Brep, p: FaceId, moved: &BTreeSet<FaceId>) -> Option<[Run; 4]> {
    let face = body.face(p)?;
    let mut loops = face.loops();
    let only = loops.next()?;
    if loops.next().is_some() {
        return None;
    }
    let mut runs: Vec<Run> = Vec::new();
    for u in only.uses() {
        let e = u.edge().id();
        let beside = neighbour(body, p, e).filter(|f| moved.contains(f))?;
        let plane = plane_of(body, beside)?;
        match runs.last_mut() {
            Some(last) if last.face == beside => last.edges.push(e),
            _ => runs.push(Run {
                face: beside,
                plane,
                edges: vec![e],
            }),
        }
    }
    if runs.len() > 1 && runs.first().map(|r| r.face) == runs.last().map(|r| r.face) {
        let mut tail = runs.pop()?.edges;
        let first = runs.first_mut()?;
        tail.append(&mut first.edges);
        first.edges = tail;
    }
    let faces: BTreeSet<FaceId> = runs.iter().map(|r| r.face).collect();
    let whole = runs.iter().all(|r| {
        r.edges.windows(2).all(|w| {
            let &[a, b] = w else { return false };
            let (Some(a), Some(b)) = (body.edge(a), body.edge(b)) else {
                return false;
            };
            a.ends()
                .into_iter()
                .find(|v| b.ends().contains(v))
                .and_then(|v| body.vertex(v))
                .is_some_and(|v| v.edges().count() == 2)
        })
    });
    if faces.len() != 4 || !whole {
        return None;
    }
    <[Run; 4]>::try_from(runs).ok()
}

/// The middle and the two ends of an arc of a circle, each end proved at most half a turn from
/// the middle; `None` for an arc where that is not so, and for an edge of any other shape, whose
/// middle parameter need not halve it (module docs).
fn three(shape: &EdgeShape) -> Option<[Point3; 3]> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(_),
        interval,
    } = shape
    else {
        return None;
    };
    let (mid, from, to) = (interval.mid(), interval.min(), interval.max());
    (within_half_a_turn(from, mid) && within_half_a_turn(mid, to))
        .then(|| [mid, from, to].map(|t| curve.point(t)))
}

/// Whether the angle `to` is at most half a turn past `from`, decided on their exact difference.
fn within_half_a_turn(from: f64, to: f64) -> bool {
    let (turn, rest) = two_sum(to, -from);
    // `rest` is at most half the last place of `turn`, and the double PI is under half a
    // turn: a `turn` under it is under half a turn whatever `rest` is
    turn < PI || (turn == PI && rest <= 0.0)
}

/// Whether the material beside the sphere's face `p` lies on the side of the ball's centre: the
/// sphere's natural normal points away from it, so the offset by `d` into the material makes the
/// radius `R - d` (`crate::faces` takes its sign from the same side).
fn holds_the_ball(body: &Brep, p: FaceId) -> bool {
    one_sided(body, p)
        && body
            .face(p)
            .is_some_and(|f| f.shell(FaceSide::Back).region().is_solid())
}

/// Whether face `p` is a ball's strip whose inset by `d` is proved empty between its rails
/// (module docs). `moved` are the faces the offset moves.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], from the proof of an edge's
/// convexity.
pub(super) fn eliminated(
    body: &Brep,
    p: FaceId,
    d: f64,
    tol: f64,
    moved: &BTreeSet<FaceId>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    if !holds_the_ball(body, p) {
        return Ok(false);
    }
    // Cheap first: the ridge's certificate, then the edges' convexity.
    let Some(edges) = ridge_closes(body, p, d, tol, moved) else {
        return Ok(false);
    };
    for e in edges {
        match convex_along(body, e, TANGENT_ANGLE, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Ok(_) | Err(_) => return Ok(false),
        }
    }
    Ok(true)
}

/// The edges of face `p` where it is the piece of a sphere that faces the ridge of two of its
/// four planes, and that ridge passes into the sphere made smaller by `d` (module docs, all but
/// the material's side and the edges' convexity); `None` for any other face.
fn ridge_closes(
    body: &Brep,
    p: FaceId,
    d: f64,
    tol: f64,
    moved: &BTreeSet<FaceId>,
) -> Option<Vec<EdgeId>> {
    let Surface::Sphere(ball) = body.face(p)?.surface() else {
        return None;
    };
    let (centre, radius) = (ball.frame().origin(), ball.radius().mm());
    if radius - d <= tol {
        return None;
    }
    let runs = runs(body, p, moved)?;
    let parallel = scx_num::fmath::sin(TANGENT_ANGLE);
    // the pin's least determinant of three normals it divides by
    let least = parallel * 1e-3;
    let from_centre = |q: Point3| sub(of(q.x, q.y, q.z), of(centre.x, centre.y, centre.z));
    let grown = (Ivl::from(radius) + Ivl::from(tol)).square();
    let shrunk = (Ivl::from(radius) - Ivl::from(d) + Ivl::from(tol)).square();
    let own = Ivl::from(radius).square();
    let past = Ivl::from(-d) - Ivl::from(tol);
    let side = |r: &Run| {
        let out = vector(r.plane.outward);
        Side {
            out,
            at: dot(out, from_centre(r.plane.origin)),
        }
    };
    let [r0, r1, r2, r3] = &runs;
    let found = [(r0, r2, r1, r3), (r1, r3, r0, r2)]
        .into_iter()
        .any(|(ra, rb, rc, rd)| {
            let (&[cap_c], &[cap_d]) = (rc.edges.as_slice(), rd.edges.as_slice()) else {
                return false;
            };
            if ra.plane.outward.cross(rb.plane.outward).length() <= parallel {
                return false;
            }
            let [a, b, c, e] = [side(ra), side(rb), side(rc), side(rd)];
            let ends = |d: f64| Some([corner([a, b, c], d, least)?, corner([a, b, e], d, least)?]);
            let (Some(before), Some([at_c, at_d])) = (ends(0.0), ends(d)) else {
                return false;
            };
            // the ridge outside the ball before, inside its inset after, between the caps
            let crossed = before.iter().all(|&v| length_squared(v).lo > grown.hi)
                && [at_c, at_d]
                    .iter()
                    .all(|&v| length_squared(v).hi <= shrunk.lo)
                && (dot(e.out, at_c) - e.at).hi <= past.lo
                && (dot(c.out, at_d) - c.at).hi <= past.lo
                && between(at_c, [a.out, b.out, c.out], least)
                && between(at_d, [a.out, b.out, e.out], least);
            if !crossed {
                return false;
            }
            let inside = |h: Halfspace, q: Point3| h.outward.dot(q - h.origin) < -tol;
            let points = |id: EdgeId| body.edge(id).and_then(|e| three(e.shape()));
            // the caps' arcs, in the polar caps of the ridge's ends
            let caps = [cap_c, cap_d].into_iter().zip(before).all(|(id, ridge)| {
                points(id).is_some_and(|q| {
                    inside(ra.plane, q[0])
                        && inside(rb.plane, q[0])
                        && q.iter().all(|&q| dot(from_centre(q), ridge).lo > own.hi)
                })
            });
            // the rails' arcs, on the ridge's side of their circles
            let ab = dot(a.out, b.out);
            let rail = |run: &Run, own: Box3, other: Box3, beyond: Halfspace| {
                let away = sub(scaled(own, ab), other);
                run.edges.iter().all(|&id| {
                    points(id).is_some_and(|q| {
                        inside(beyond, q[1])
                            && inside(beyond, q[2])
                            && q.iter().all(|&q| dot(from_centre(q), away).hi < 0.0)
                    })
                })
            };
            caps && rail(ra, a.out, b.out, rb.plane) && rail(rb, b.out, a.out, ra.plane)
        });
    found.then(|| runs.into_iter().flat_map(|r| r.edges).collect())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, PlainCx};
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::frame::Sense;
    use scx_num::units::Length;

    use super::*;

    /// The ball r 35.75 about the origin and the block of a quarter of it, x to 30, y to 20 and
    /// 12.5 to either side in z, under `op`: the block's part in the ball, or what the ball
    /// leaves at the block's corner. With the body, its one face on the ball and all its faces.
    fn at_the_corner(op: BooleanOp, cx: &mut Cx<'_>) -> (Brep, FaceId, BTreeSet<FaceId>) {
        let mm = Length::from_mm;
        let corner = Frame::new(Point3::new(0.0, 0.0, -12.5), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&corner, [30.0, 20.0, 25.0].map(mm), cx)
            .unwrap()
            .body;
        let ball = scx_make::sphere(&Frame::WORLD, mm(35.75), cx).unwrap().body;
        let made = boolean(&block, &ball, op, cx).unwrap().body;
        let round: Vec<FaceId> = made
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .collect();
        let &[round] = round.as_slice() else {
            panic!("faces on the ball: {round:?}");
        };
        let all = made.faces().map(scx_brep::Face::id).collect();
        (made, round, all)
    }

    /// The strip a ball leaves of the corner goes at 4; the wall it leaves on the other side of
    /// it does not. That wall has the same four planes, the same arcs and convex edges, and the
    /// same ridge, which an inset by 4 takes from 38.16 to 31.69 off the centre; but its ball
    /// grows, to 39.75, and the whole piece is gone.
    #[test]
    fn a_wall_outside_the_ball_is_no_strip_of_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut goes = |op| {
            let (body, round, all) = at_the_corner(op, cx);
            let tol = body.resolution().zone().mm();
            let edges = ridge_closes(&body, round, 4.0, tol, &all).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            assert!(edges.iter().all(|&e| matches!(
                convex_along(&body, e, TANGENT_ANGLE, &mut budget, &stop),
                Ok(ConvexAlong::Convex)
            )));
            eliminated(&body, round, 4.0, tol, &all, (&mut budget, &stop)).unwrap()
        };
        assert!(goes(BooleanOp::Intersect));
        assert!(!goes(BooleanOp::Subtract));
    }

    /// A stop or a spent budget in the edges' proof is the offset's, not a face kept.
    #[test]
    fn a_stop_and_a_spent_budget_are_passed_on() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let (body, round, all) = at_the_corner(BooleanOp::Intersect, &mut plain.cx(&doc));
        let tol = body.resolution().zone().mm();
        let asked = |mut budget: Budget, stop: &Stop| {
            eliminated(&body, round, 4.0, tol, &all, (&mut budget, stop))
        };
        let stop = Stop::new();
        stop.set();
        let stopped = asked(Budget::unlimited(), &stop);
        assert!(matches!(stopped, Err(OffsetError::Stopped)), "{stopped:?}");
        let spent = asked(Budget::new(0), &Stop::new());
        assert!(matches!(spent, Err(OffsetError::Exhausted)), "{spent:?}");
    }

    /// Only a circle's middle parameter halves its arc: 300 degrees of one as a spline are not
    /// read.
    #[test]
    fn only_an_arc_stored_as_a_circle_is_read() {
        let circle =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        let over = |to: f64| Extent1d::new(0.0, to).unwrap();
        let interval = over(300f64.to_radians());
        let edge = |curve, interval| EdgeShape::Curve { curve, interval };
        let [mid, ..] = three(&edge(circle.clone(), interval)).unwrap();
        let half = 150f64.to_radians();
        let want = Point3::new(scx_num::fmath::cos(half), scx_num::fmath::sin(half), 0.0);
        assert!((mid - want).length() < 1e-15);
        let spline = Curve::Nurbs(Arc::new(circle.nurbs_over(interval).unwrap()));
        assert!(three(&edge(spline, interval)).is_none());
        assert!(three(&edge(circle.clone(), over(7.0))).is_none());
        assert!(three(&EdgeShape::Collapsed).is_none());
    }

    /// Six radians from 2^53, where the doubles are two apart: the middle rounds to four past the
    /// start, over half a turn. On the direction five radians past the start the three points all
    /// read positive, and the arc between them, at two, negative. Four radians there, and half and
    /// full turns at zero, are read.
    #[test]
    fn an_arc_whose_middle_is_rounded_past_half_a_turn_is_not_read() {
        let circle =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        let read = |from: f64, to: f64| {
            let interval = Extent1d::new(from, to).unwrap();
            three(&EdgeShape::Curve {
                curve: circle.clone(),
                interval,
            })
        };
        let a = 9_007_199_254_740_992.0;
        let (s, c) = scx_num::fmath::sin_cos(a);
        let (s5, c5) = scx_num::fmath::sin_cos(5.0);
        let ahead = Vec3::new(c * c5 - s * s5, s * c5 + c * s5, 0.0);
        let along = |t: f64| (circle.point(t) - Point3::new(0.0, 0.0, 0.0)).dot(ahead);
        let mid = Extent1d::new(a, a + 6.0).unwrap().mid();
        assert_eq!(mid - a, 4.0);
        assert!([a, mid, a + 6.0].into_iter().all(|t| along(t) > 0.2));
        assert!(along(a + 2.0) < -0.9);
        assert!(read(a, a + 6.0).is_none());
        assert!(read(a, a + 4.0).is_some());
        for (from, to) in [(0.0, PI), (-PI, 0.0), (0.0, 2.0 * PI), (-PI, PI)] {
            assert!(read(from, to).is_some(), "{from} to {to}");
        }
    }

    /// The pin's `spherical_strip_retains_when_large_coordinates_straddle_tolerance`: a corner
    /// half the tolerance outside the smaller ball is held within it about the origin, and not
    /// at 5e8, where a coordinate's own rounding is wider than the tolerance.
    #[test]
    fn a_corner_within_the_tolerance_is_not_certified_at_large_coordinates() {
        let (tol, radius, d) = (1e-7, 35.75, 4.0);
        let c = (radius - d + 0.5 * tol) / 3f64.sqrt() + d;
        let shrunk = (Ivl::from(radius) - Ivl::from(d) + Ivl::from(tol)).square();
        let within = |s: f64| {
            let side = |out: Box3, at: Box3| Side {
                out,
                at: dot(out, sub(at, of(s, s, s))),
            };
            let sides = [
                side(of(1.0, 0.0, 0.0), of(s + c, s, s)),
                side(of(0.0, 1.0, 0.0), of(s, s + c, s)),
                side(of(0.0, 0.0, 1.0), of(s, s, s + c)),
            ];
            length_squared(corner(sides, d, 1e-6).unwrap()).hi <= shrunk.lo
        };
        assert!(within(0.0));
        assert!(!within(5e8));
    }
}
