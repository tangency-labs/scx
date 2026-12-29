// Written for solidcorex. Apache-2.0.
//! The rails' crossing X of a net turn mitre as the pin solves it (row PF4598): the pin's
//! `FilletBrep::calc_rail_int_rail_with_solvers` (`fillet_geom/p2.rs`), whose solve
//! (`FilletSolver::rail_rail_intersect`, `fillet_solver/p2.rs`) asks for the one ball both
//! rounds hold at once: a ball of the rounds' radius touching the shared support and both
//! rounds' other faces, X its foot on the shared support. The pin solves the two solvers'
//! equations together by Newton from a guess, its rails being the rolling balls' own feet,
//! not fitted curves.
//!
//! scx's fitted shared rails cross where their fits cross ([`super::crossing`]). Beside a
//! near-tangent turn the two rails run together over a long stretch, so their fits' crossing
//! stands far from the balls' (`1.2e-4` on the leaning plate turning one degree, `0.0107` beside
//! the plate's near-tangent folds, row PF4524); the ball's three equations are no worse
//! conditioned than the turn's angle, and read the faces exactly.
//!
//! A Newton solve with no certificate: read only in the sampled arm of
//! [`DecisionSite::MitreTwoPointTrace`](scx_num::cert::DecisionSite::MitreTwoPointTrace)
//! ([`super::sampled::two_point_mitre`]), whose licence records the rib it ends as sampled.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::closing::{self, RailAtVertex};
use super::{FaceRail, rail_foot};
use crate::corner::CornerError;

/// The most Newton steps the ball's solve takes (the section mitre's, the pin's `STEPS`).
const STEPS: usize = super::SECTION_STEPS;

/// How nearly the ball's three distances must equal the radius, relative to the ball's own
/// size (the pin's `AGREE` in `blend_corner/section_mitre.rs`, as [`super::Sections::meet`]
/// reads it). The size is local: the radius and the ball's reach in the solve's frame,
/// centred at the seed, never the ball's distance from the world's origin.
const AGREE: f64 = 1e-12;

/// How nearly each foot's whole offset must equal the radius along its face's normal before
/// X is taken, relative to the ball's local size: the ball's centre settled to [`AGREE`]
/// along the three normals, the rest is how square to its face each foot stands, which an
/// inversion settles to within rounding of a regular foot. A foot held on its face's
/// boundary (the nearest point of a bounded face, not a perpendicular one) misses by the
/// ball's reach past the boundary instead, so a millionth of that past the edge is caught
/// (t2 1221zzMM).
const CONTACT: f64 = 1e-9;

/// The finest miss, relative to the radius, the contact must resolve once the faces' moving
/// into the solve's frame is counted ([`rounding`]): where that rounding alone is larger,
/// a miss as large could pass as contact, so there is no X (row PF6204: at a billion mm
/// from the origin half a radius passed).
const RESOLVE: f64 = 1e-7;

/// The pin's X: the foot on face `faces[0]` (the shared support) of the ball of radius `r`
/// that touches all three of `faces` (the shared support and the two rounds' other faces),
/// solved by Newton in the ball's centre from the ball over `near` on the shared support's
/// side toward `toward` (the side point: the rounds stand over the support on its side).
///
/// Each distance is signed, toward the side of its face the rounds' balls stand on: the
/// side of `rounds[0]`, a point inside round A's ball, for the shared support and A's other
/// face, and of `rounds[1]`, inside round B's, for B's other face. The pin solves on the
/// rounds' own offset surfaces (`rail_rail_intersect` on the two solvers' equations), which
/// lie on that side only. An unsigned distance also holds the ball mirrored in a side face,
/// which touches the three surfaces on the wrong side of it (rows PF6005, PF6006: in a V
/// groove's tip on a sphere, the ball inside the groove, not the one both rim rounds hold).
///
/// The shared support's side is read from A alone: one ball touching it at X stands on one
/// side of it, so both rounds must stand on that side (a Turn's rounds do; rounds on opposite
/// sides of their support are a Mixed corner's, and hold no common ball). That premise is
/// checked, not assumed: B's side is read on its own share of the support, `support_b` (B's
/// face there, which may be another chart of it, a split support's other face). Each side is
/// a signed unit normal, the face's normal at the foot turned toward the round, and is
/// resolved only where the round's point stands off its foot more along that normal than
/// across it (a foot held on a face's edge, its offset leaning, decides no side). The two
/// rounds' signed normals of the support must agree, at the start and again at the solved
/// ball, where B's share is read afresh at the ball's foot on it and the ball must stand on
/// B's side of it, resolved the same way (t2 1221zzMM, 1221zzNG). Else there is no common
/// ball.
///
/// The solve runs in a frame centred at `near`: the faces' surfaces are moved there
/// ([`Surface::transformed`], an exact image up to rounding), so its settling and the contact
/// below are measured on the ball's own scale wherever the body stands (row PF6204).
///
/// X is taken only where each foot is a true contact: the ball's centre stands the radius
/// off it along its face's signed normal, the whole offset within [`CONTACT`] of the ball's
/// local size, with the moved faces' [`rounding`] added (a foot held on a bounded face's edge
/// can meet the normal equation with the ball missing the face). Where that rounding is
/// larger than [`RESOLVE`] of the radius the contact cannot be told from a miss: no X.
///
/// `None` where a face's foot or normal is undecided, a round's side is unresolved, the rounds
/// stand on opposite sides of the support, the three faces' normals at their feet run
/// together (no one ball), the solve does not settle within [`STEPS`], a foot is no contact,
/// a face cannot be moved into the solve's frame, or the frame's rounding is too coarse to
/// resolve the contact.
///
/// # Errors
///
/// [`CornerError::Faces`] for a face not in `body`; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`] from the feet's searches.
#[expect(
    clippy::too_many_arguments,
    reason = "the three faces, B's share of the support, the ball and its seeds, the run"
)]
pub(super) fn ball_foot(
    body: &Brep,
    faces: [FaceId; 3],
    support_b: FaceId,
    r: f64,
    (near, toward): (Point3, Point3),
    rounds: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let surface = |f: FaceId| -> Result<&Surface, CornerError> {
        Ok(body.face(f).ok_or(CornerError::Faces)?.surface())
    };
    let s = [surface(faces[0])?, surface(faces[1])?, surface(faces[2])?];
    ball_on(
        s,
        surface(support_b)?,
        r,
        (near, toward),
        rounds,
        budget,
        stop,
    )
}

/// The bound on how far the faces' images in the solve's frame centred at `o` stand from
/// the faces themselves near a ball of local size `size` there: a few roundings of the
/// coordinates moved (row PF6204).
fn rounding(o: Point3, size: f64) -> f64 {
    4.0 * f64::EPSILON * ((o - Point3::ORIGIN).length() + size)
}

/// What moving `s` costs: its net's control points, one for a surface without a net.
fn points_moved(s: &Surface) -> u64 {
    let n = match s {
        Surface::Nurbs(n) => n.points().points().len(),
        Surface::Procedural(p) => p.net().points().points().len(),
        _ => 1,
    };
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// [`ball_foot`] on the faces' surfaces `s` and B's share of the support `support_b`, in the
/// frame centred at `near`. The trace asks it too, before there are rails, how far past a concave
/// corner they cross (row PF11522).
pub(crate) fn ball_on(
    s: [&Surface; 3],
    support_b: &Surface,
    r: f64,
    (near, toward): (Point3, Point3),
    [in_a, in_b]: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let o = near;
    let to_local = Affine::translation(Point3::ORIGIN - o);
    // each face paid for before it is moved, a miss too; the shared support moved once
    let mut moved = |s: &Surface| -> Result<Option<Surface>, CornerError> {
        stop.check().map_err(|_| CornerError::Stopped)?;
        budget
            .charge(points_moved(s))
            .map_err(CornerError::Exhausted)?;
        Ok(s.transformed(&to_local).ok().map(|(s, _)| s))
    };
    let Some(s0) = moved(s[0])? else {
        return Ok(None);
    };
    let Some(s1) = moved(s[1])? else {
        return Ok(None);
    };
    let Some(s2) = moved(s[2])? else {
        return Ok(None);
    };
    let apart = if std::ptr::eq(s[0], support_b) {
        None
    } else {
        let Some(sb) = moved(support_b)? else {
            return Ok(None);
        };
        Some(sb)
    };
    let sb = apart.as_ref().unwrap_or(&s0);
    let local = |p: Point3| Point3::ORIGIN + (p - o);
    let got = ball_local(
        [&s0, &s1, &s2],
        sb,
        r,
        (Point3::ORIGIN, local(toward)),
        [local(in_a), local(in_b)],
        budget,
        stop,
    )?;
    let Some((q0, size)) = got else {
        return Ok(None);
    };
    // the contact checked on the moved faces stands within their rounding of the faces
    let round = rounding(o, size);
    if !(round <= RESOLVE * r) {
        return Ok(None);
    }
    Ok(Some(o + (q0 - Point3::ORIGIN)))
}

/// The ball's solve in the frame centred at the seed: X on the moved faces and the ball's
/// local size, `None` as [`ball_foot`] (its contact read to [`CONTACT`] there; the moved
/// faces' rounding, which needs the frame's centre, is [`ball_on`]'s).
fn ball_local(
    s: [&Surface; 3],
    support_b: &Surface,
    r: f64,
    (near, toward): (Point3, Point3),
    [in_a, in_b]: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, f64)>, CornerError> {
    let [support, _, _] = s;
    // the side of each face the balls stand on, as its chart's sign, and the shared
    // support's side as each round reads it, as a signed unit normal
    let mut side = [1.0_f64; 3];
    let mut up_a = Vec3::new(0.0, 0.0, 0.0);
    for (k, ((surface, m), slot)) in s
        .iter()
        .zip([in_a, in_a, in_b])
        .zip(side.iter_mut())
        .enumerate()
    {
        let Some(Side { sign, up }) = side_of(surface, m, budget, stop)? else {
            return Ok(None);
        };
        *slot = sign;
        if k == 0 {
            up_a = up;
        }
    }
    let Some(Side {
        sign: sign_b,
        up: up_b,
    }) = side_of(support_b, in_b, budget, stop)?
    else {
        return Ok(None);
    };
    if !(up_a.dot(up_b) > 0.0) {
        return Ok(None);
    }
    let mut at: [Option<Point2>; 3] = [None; 3];
    // the ball over `near`, on the side of the support `toward` stands
    let Some((p, uv)) = foot(support, near, None, budget, stop)? else {
        return Ok(None);
    };
    let Some(n) = support.normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = n.as_vec();
    let n = if n.dot(toward - p) < 0.0 { -n } else { n };
    let mut c = p + n * r;
    for _ in 0..STEPS {
        let mut g = [Vec3::new(0.0, 0.0, 0.0); 3];
        let mut f = [0.0; 3];
        let mut feet = [p; 3];
        let slots = g
            .iter_mut()
            .zip(f.iter_mut())
            .zip(side)
            .zip(feet.iter_mut());
        for ((surface, hint), (((gk, fk), sign), qk)) in s.iter().zip(at.iter_mut()).zip(slots) {
            let Some((q, uv)) = foot(surface, c, *hint, budget, stop)? else {
                return Ok(None);
            };
            *hint = Some(uv);
            *qk = q;
            let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            // the face's normal turned to the balls' side: the distance signed along it
            let n = n.as_vec() * sign;
            *gk = n;
            *fk = n.dot(c - q) - r;
        }
        // the ball's own size, in the frame centred at the seed
        let size = r + (c - Point3::ORIGIN).length();
        if f.iter().all(|x| x.abs() <= AGREE * size) {
            // each foot a contact: the whole offset the radius along the signed normal
            let touches = feet
                .iter()
                .zip(g)
                .all(|(q, n)| ((c - *q) - n * r).length() <= CONTACT * size);
            // the ball on B's side of B's share of the support, read afresh at the ball, and
            // that side agreeing with A's signed normal of the support at X
            let [q0, _, _] = feet;
            let [g0, _, _] = g;
            let Some(b) = side_of(support_b, c, budget, stop)? else {
                return Ok(None);
            };
            let sided = b.sign == sign_b && b.up.dot(g0) > 0.0;
            return Ok((touches && sided).then_some((q0, size)));
        }
        // g_k . delta = -f_k, by Cramer's rule
        let [g0, g1, g2] = g;
        let (c12, c20, c01) = (g1.cross(g2), g2.cross(g0), g0.cross(g1));
        let det = g0.dot(c12);
        if !(det.abs() > AGREE) {
            return Ok(None);
        }
        let [f0, f1, f2] = f;
        let delta = (c12 * f0 + c20 * f1 + c01 * f2) * (-1.0 / det);
        c += delta;
        if !(c.x.is_finite() && c.y.is_finite() && c.z.is_finite()) {
            return Ok(None);
        }
    }
    Ok(None)
}

/// The side of a surface a point stands on ([`side_of`]).
#[derive(Debug, Clone, Copy)]
struct Side {
    /// The sign of the point's offset along the chart's normal at its foot: for equations on
    /// that chart alone, never compared across charts.
    sign: f64,
    /// The chart's unit normal at the foot turned toward the point: a direction in space,
    /// to compare across charts.
    up: Vec3,
}

/// The side of surface `s` the point `m` stands on. `None` where the foot or its normal is
/// undecided, `m` lies on `s`, or the side is unresolved: `m` stands off its foot no more
/// along the normal than across it (a foot held on the face's edge, the offset leaning past
/// it, t2 1221zzNG).
fn side_of(
    s: &Surface,
    m: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Side>, CornerError> {
    let Some((q, uv)) = foot(s, m, None, budget, stop)? else {
        return Ok(None);
    };
    let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = n.as_vec();
    let off = m - q;
    let h = n.dot(off);
    let across = (off - n * h).length();
    if !(h.abs() > across) || !h.is_finite() {
        return Ok(None);
    }
    let sign = h.signum();
    Ok(Some(Side { sign, up: n * sign }))
}

/// The foot of `q` on `s` over its own domain, warm-started at `near`: the point and its
/// parameters; `None` where it is undecided.
fn foot(
    s: &Surface,
    q: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Point2)>, CornerError> {
    let Some(i) = crate::foot::on_surface(s.invert(q, near, None, budget, stop))? else {
        return Ok(None);
    };
    let uv = i.into_foot().at;
    Ok(Some((s.point(uv), uv)))
}

/// The pin's guesses for the ball's solve at a turn's vertex `v` whose rounded edges are
/// `edges`, with shared rails `rails` and radius `r` (`calc_rail_int_rail_with_solvers`):
/// the first, the midpoint of the points twice the radius along each rounded edge from the
/// vertex; where an edge is shorter than that (`past_end`, #17511) the rails' crossing to
/// second order at the vertex ([`closing::rails_crossing`]) instead, and where the edges meet
/// nearly straight on (`near_tangent`, leaving directions within `-0.996`) too. Elsewhere the
/// second-order crossing is a second guess, its ball taken only where it is another one
/// nearer the vertex ([`Guesses::second`], solidcore#3453).
pub(super) fn guesses(
    body: &Brep,
    v: VertexId,
    edges: [EdgeId; 2],
    rails: [&FaceRail; 2],
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Guesses>, CornerError> {
    let corner = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut points = [corner; 2];
    let mut past_end = false;
    let mut same_tol = 0.0_f64;
    for (slot, e) in points.iter_mut().zip(edges) {
        let Some((p, past)) = along(body, e, v, 2.0 * r) else {
            return Ok(None);
        };
        *slot = p;
        past_end |= past;
        let edge = body.edge(e).ok_or(CornerError::Faces)?;
        same_tol = same_tol.max(crate::chain::accuracy(body, edge));
    }
    let near_tangent = matches!(
        edges.map(|e| crate::runout::leaving(body, e, v)),
        [Some(a), Some(b)] if a.dot(b) <= -0.996
    );
    let second_order = |budget: &mut Budget| -> Result<Option<Point3>, CornerError> {
        let closing = closing::closing_edge(body, v, edges);
        let mut at = Vec::with_capacity(2);
        for (e, rail) in edges.into_iter().zip(rails) {
            let (t, _) = rail_foot(rail, corner, budget, stop)?;
            let Some(a) = RailAtVertex::of_edge(body, e, v, rail.curve.point(t)) else {
                return Ok(None);
            };
            at.push(a);
        }
        let Ok(at) = <[RailAtVertex; 2]>::try_from(at) else {
            return Ok(None);
        };
        Ok(Some(closing::rails_crossing(at, closing)))
    };
    let mid = points[0] + (points[1] - points[0]) * 0.5;
    let guesses = if past_end || near_tangent {
        let first = second_order(budget)?.unwrap_or(mid);
        Guesses {
            first,
            second: None,
            same_tol,
            corner,
        }
    } else {
        Guesses {
            first: mid,
            second: second_order(budget)?,
            same_tol,
            corner,
        }
    };
    Ok(Some(guesses))
}

/// The guesses the ball's solve starts from ([`guesses`]), with what picks between their
/// balls: two balls' feet within `same_tol` (the rounded edges' largest tolerance) are one,
/// and the second is taken only nearer the vertex's point `corner`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Guesses {
    pub(super) first: Point3,
    pub(super) second: Option<Point3>,
    pub(super) same_tol: f64,
    pub(super) corner: Point3,
}

impl Guesses {
    /// The foot the pin keeps of the first guess's `one` and the second's `two`: `two` where
    /// it is another one (farther than `same_tol` from `one`) nearer the corner.
    pub(super) fn pick(&self, one: Point3, two: Option<Point3>) -> Point3 {
        match two {
            Some(two)
                if (two - one).length() > self.same_tol
                    && (two - self.corner).length() < (one - self.corner).length() =>
            {
                two
            }
            _ => one,
        }
    }
}

/// The point at arc length `dist` along edge `e` from its end at `v`, and whether that runs
/// past the edge's far end (the pin's `arc_length_param`, read on past the end along the
/// curve); `None` where the edge has no curve or does not end at `v`. The length is summed by
/// Simpson's rule over [`ARC_SPANS`] spans of the edge's interval, continued past its far end.
fn along(body: &Brep, e: EdgeId, v: VertexId, dist: f64) -> Option<(Point3, bool)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (from, dir) = if edge.start().id() == v {
        (interval.min(), 1.0)
    } else if edge.end().id() == v {
        (interval.max(), -1.0)
    } else {
        return None;
    };
    let span = interval.max() - interval.min();
    if !(span > 0.0) {
        return None;
    }
    let h = span / ARC_SPANS as f64 * dir;
    let speed = |t: f64| curve.jet::<1>(t, Approach::Above).d[0].length();
    let (mut t, mut run) = (from, 0.0);
    // on past the far end as far again as the edge, where the edge is shorter than `dist`
    for _ in 0..2 * ARC_SPANS {
        let step = h / 6.0 * (speed(t) + 4.0 * speed(t + h / 2.0) + speed(t + h));
        let step = step.abs();
        if run + step >= dist {
            let w = if step > 0.0 { (dist - run) / step } else { 0.0 };
            let at = t + h * w;
            let past = !interval.contains_value(at, 0.0);
            return Some((curve.point(at), past));
        }
        run += step;
        t += h;
    }
    None
}

/// The spans [`along`] sums an edge's length over.
const ARC_SPANS: usize = 64;

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    //! t2 1221zzMM: the ball of radius 1 in the corner of the planes z = 0 (the shared
    //! support), x = 0 (A's other face) and y = 0 (B's), its centre (1, 1, 1) by the three
    //! signed plane equations, X = (1, 1, 0).
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use std::sync::Arc;

    use scx_brep::{Brep, Document, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    use super::{CornerError, ball_on};

    const NEAR: Point3 = Point3::new(0.4, 1.0, 0.0);
    const TOWARD: Point3 = Point3::new(0.0, 1.0, 1.0);
    /// Inside A's ball: over the support and off x = 0.
    const A: Point3 = Point3::new(0.5, 1.0, 0.5);
    /// Inside B's ball: over the support and off y = 0.
    const B: Point3 = Point3::new(0.4, 0.5, 0.5);
    const X: Point3 = Point3::new(1.0, 1.0, 0.0);

    /// The NURBS twin of the block `[w, 4, 4]` with its least corner at `at`, and its faces on
    /// the planes through `at` square to z, x and y: each a patch bounded to the face.
    fn twin_block(at: Point3, w: f64) -> (Brep, [FaceId; 3]) {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let size = [w, 4.0, 4.0].map(Length::from_mm);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let b = scx_make::block(&frame, size, &mut cx).unwrap().body;
        let on = |axis: Vec3| {
            b.faces()
                .find(|f| match f.surface() {
                    Surface::Plane(p) => {
                        let z = p.frame().z().as_vec();
                        z.cross(axis).length() < 1e-12
                            && (p.frame().origin() - at).dot(axis).abs() < 1e-9
                    }
                    _ => false,
                })
                .unwrap()
                .id()
        };
        let faces = [Vec3::Z, Vec3::X, Vec3::Y].map(on);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for f in faces {
            assert!(matches!(twin.face(f).unwrap().surface(), Surface::Nurbs(_)));
        }
        (twin, faces)
    }

    fn solve(s: [&Surface; 3], support_b: &Surface, rounds: [Point3; 2]) -> Option<Point3> {
        solve_at(s, support_b, Vec3::ZERO, rounds)
    }

    /// [`ball_on`] with its seeds moved by `d`, the faces' own.
    fn solve_at(
        s: [&Surface; 3],
        support_b: &Surface,
        d: Vec3,
        rounds: [Point3; 2],
    ) -> Option<Point3> {
        let mut budget = Budget::unlimited();
        ball_on(
            s,
            support_b,
            1.0,
            (NEAR + d, TOWARD + d),
            rounds.map(|p| p + d),
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    fn on_twin(w: f64) -> Option<Point3> {
        on_twin_at(0.0, w)
    }

    /// The solve on the twin block `[w, 4, 4]` and its seeds, all moved `dz` along z.
    fn on_twin_at(dz: f64, w: f64) -> Option<Point3> {
        let d = Vec3::new(0.0, 0.0, dz);
        let (b, [z, x, y]) = twin_block(Point3::ORIGIN + d, w);
        let s = |f: FaceId| b.face(f).unwrap().surface();
        solve_at([s(z), s(x), s(y)], s(z), d, [A, B])
    }

    fn plane(normal: Vec3) -> Surface {
        let x = if normal.cross(Vec3::X).length() > 0.5 {
            Vec3::X
        } else {
            Vec3::Y
        };
        Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, normal, x).unwrap()))
    }

    fn at_x(got: Option<Point3>, case: &str) {
        let p = got.unwrap_or_else(|| panic!("{case}: no X"));
        assert!(p.distance(X) < 1e-9, "{case}: {p:?}");
    }

    /// The faces long enough to hold the ball's feet (`w = 4`), and just long enough, the
    /// foot on B's face on its edge x = w (`w = 1`): X. Shorter, the ball's foot on B's face
    /// is held on the face's edge x = w while the ball stands at x = 1, past it: the normal
    /// equation holds there and the ball misses the face, so there is no X.
    #[test]
    fn a_foot_held_on_a_face_s_edge_is_no_contact() {
        at_x(on_twin(4.0), "w 4");
        at_x(on_twin(1.0), "w 1");
        for w in [0.5, 0.999_99] {
            assert_eq!(on_twin(w), None, "w {w}");
        }
    }

    /// The rounds' order swapped (B's faces first) gives the same ball.
    #[test]
    fn the_rounds_in_either_order_hold_one_ball() {
        let (b, [z, x, y]) = twin_block(Point3::ORIGIN, 4.0);
        let s = |f: FaceId| b.face(f).unwrap().surface();
        at_x(solve([s(z), s(y), s(x)], s(z), [B, A]), "swapped");
    }

    /// The support's normal pointing into the rounds' side or away from it, and B's share
    /// of the support a chart of either orientation: the sides are read in space, X holds.
    /// B standing under the support, the rounds on opposite sides of it, holds no common
    /// ball.
    #[test]
    fn the_support_s_side_is_read_in_space_not_by_chart() {
        let (x, y) = (plane(Vec3::X), plane(Vec3::Y));
        for up in [Vec3::Z, -Vec3::Z] {
            for b_up in [Vec3::Z, -Vec3::Z] {
                let (z, zb) = (plane(up), plane(b_up));
                let case = format!("support {up:?}, B's chart {b_up:?}");
                at_x(solve([&z, &x, &y], &zb, [A, B]), &case);
                let under = Point3::new(0.4, 0.5, -0.5);
                assert_eq!(solve([&z, &x, &y], &zb, [A, under]), None, "{case}");
            }
        }
    }

    /// Row PF6204 (t2 1221zzNG): the block, its faces and the seeds moved together far along
    /// z, the miss along x unchanged. The contact is measured on the ball's own scale, so a
    /// foot held on a face's edge is caught as at the origin; X stands where it did, moved.
    /// At a billion mm the faces' rounding in the ball's frame is past what tells a contact
    /// from a miss of a ten-millionth of the radius: no X for any width.
    #[test]
    fn contact_does_not_depend_on_where_the_body_stands() {
        for dz in [0.0, 1e6] {
            let x = X + Vec3::new(0.0, 0.0, dz);
            for w in [4.0, 1.0] {
                let p = on_twin_at(dz, w).unwrap_or_else(|| panic!("dz {dz} w {w}: no X"));
                assert!(p.distance(x) < 1e-9, "dz {dz} w {w}: {p:?}");
            }
            for w in [0.999_99, 0.999_9, 0.5] {
                assert_eq!(on_twin_at(dz, w), None, "dz {dz} w {w}");
            }
        }
        for w in [4.0, 1.0, 0.999_99, 0.999_9, 0.5] {
            assert_eq!(on_twin_at(1e9, w), None, "dz 1e9 w {w}");
        }
    }

    /// B's share of the support a patch beside A's (a split support), read afresh at the
    /// ball: its edge at x = 0.5, the ball's foot on it held there, half a radius short of the
    /// ball's, the offset standing more along the normal than across: B's side resolves, X.
    /// Its edge at x = -0.9, the foot held 1.9 short, the offset leaning: B's side at the
    /// ball is unresolved, no X.
    #[test]
    fn b_s_side_at_the_ball_is_read_afresh_and_a_leaning_one_is_unresolved() {
        let (x, y, z) = (plane(Vec3::X), plane(Vec3::Y), plane(Vec3::Z));
        let b = Point3::new(-1.0, 0.5, 0.5);
        for (end, holds) in [(0.5, true), (-0.9, false)] {
            let (twin, [zb, _, _]) = twin_block(Point3::new(-4.0, 0.0, 0.0), 4.0 + end);
            let zb = twin.face(zb).unwrap().surface();
            let got = solve([&z, &x, &y], zb, [A, b]);
            if holds {
                at_x(got, "edge 0.5");
            } else {
                assert_eq!(got, None, "edge -0.9");
            }
        }
    }

    /// The square `[-4, 4]` x `[-4, 4]` of the plane z = 0 as a net of 2 by `n` control points.
    fn dense(n: usize) -> Surface {
        let last = n - 1;
        let row = |x: f64| (0..n).map(move |j| [x, 8.0 * j as f64 / last as f64 - 4.0, 0.0]);
        let points = Net::new(2, n, row(-4.0).chain(row(4.0)).collect()).unwrap();
        let knots = |m: usize| {
            let mut k = vec![0.0];
            k.extend((0..m).map(|j| j as f64));
            k.push((m - 1) as f64);
            KnotVector::new(1, k).unwrap()
        };
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(2), knots(n), points, None).unwrap(),
        ))
    }

    /// Moving the faces into the solve's frame is paid for before it is done, the shared support
    /// once (review 1381T): with a support of 2 by 4,097 control points, given twice, no grant and
    /// one a point short end at the support's charge, one of its points at the next face's, a set stop before any charge, and the support given
    /// as a second surface costs its points again.
    #[test]
    fn the_faces_are_paid_for_before_they_are_moved_and_the_support_once() {
        const POINTS: u64 = 2 * 4097;
        let (support, copy) = (dense(4097), dense(4097));
        let (x, y) = (plane(Vec3::X), plane(Vec3::Y));
        let ask = |b: &Surface, budget: &mut Budget, stop: &Stop| {
            ball_on(
                [&support, &x, &y],
                b,
                1.0,
                (NEAR, TOWARD),
                [A, B],
                budget,
                stop,
            )
        };
        let mut whole = [0; 2];
        for (used, b) in whole.iter_mut().zip([&support, &copy]) {
            let mut budget = Budget::unlimited();
            let got = ask(b, &mut budget, &Stop::new()).unwrap().unwrap();
            assert!(got.distance(X) < 1e-9, "{got:?}");
            *used = budget.used();
        }
        assert_eq!(whole[1] - whole[0], POINTS);
        for (grant, used) in [(0, POINTS), (POINTS - 1, POINTS), (POINTS, POINTS + 1)] {
            let mut budget = Budget::new(grant);
            let got = ask(&support, &mut budget, &Stop::new());
            assert!(matches!(got, Err(CornerError::Exhausted(_))), "{got:?}");
            assert_eq!(budget.used(), used, "grant {grant}");
        }
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let got = ask(&support, &mut budget, &stop);
        assert!(matches!(got, Err(CornerError::Stopped)), "{got:?}");
        assert_eq!(budget.used(), 0);
    }
}
