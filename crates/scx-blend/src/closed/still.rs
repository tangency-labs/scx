// Written for solidcorex. Apache-2.0.

//! A ball that stands still along its edge (row `PF896`).
//!
//! Where one face is itself a round of the ball's radius on the ball's side (a cylinder or a
//! torus as wide as the ball), the ball touches it along a whole great circle, and the one
//! that touches the other face too is the same at every point of the edge
//! ([`Blend::still`]). The round is a piece of that ball: the triangle between its great
//! circle square to the collapsed face's axis or core circle, its foot on the other face (the
//! pole) and the sections of the links the run is joined to. It is a link of a chain of one
//! radius that crosses the end of an earlier round of that radius.
//!
//! A plane square to the edge need not hold the centre, so the edge is no spine for it. The
//! great circle is: every plane square to it holds the centre, and the rail on the collapsed
//! face is the circle itself. The run's limits are the circle's angles at the edge's two
//! vertices, each turned to the circle along the collapsed face. The centre's own conic
//! ([`crate::trace`]'s `centre`) is a spine the ball's centre moves along at the edge's
//! parameter; here the centre has no path, and the parameter is the circle's.
//!
//! The links beside it meet it in two of its arcs, so each ends where its own section holds
//! the centre ([`section`]), which is in general not at the vertex they join at: a plate's top
//! edge runs to the point above the foot of an earlier round, and its ball reaches that round
//! only further on. They are run again to there, on their faces continued past the edge.
//!
//! The pin builds the round so ([`classify_ball_on_collapsed_offset`],
//! `calc_ball_triangle_fillet_geom`). Like the pin's it needs one collapsed face, not two, an
//! arc of less than half a turn and a pole off the circle; and here both ends joined.
//!
//! A NURBS face is read as the cylinder or torus it is proved to be ([`recognize`]), as an
//! earlier round is after it is written and read. The proved distance and the difference
//! between its radius and the ball's count in the run's bound.
//!
//! [`classify_ball_on_collapsed_offset`]: Blend::still

use std::sync::Arc;

use scx_brep::{Brep, FaceId, UvSide, VertexId};
use scx_curve::{Circle, Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, ExactRound, Section, Side, Size, Spine, Still, Support};
use scx_surface::{Recognized, Surface, recognize};

use super::{
    Ask, ON_RADIUS, Pole, ROUNDING, Rail3, SHARE, Shape, constant2, foot_on, held_on, mirrored,
    most_bound, pole_sphere, rounding, surface_err, up,
};
use crate::chain::curve_of;
use crate::pieces::EdgePieces;
use crate::{Run, TraceError};

mod focal;
#[cfg(test)]
mod net_reach;
#[cfg(test)]
mod shared;

/// The run along the ball's great circle: its blend on that spine, its limits and middle
/// there, and its shape.
pub(super) struct Turned {
    /// The still ball's centre; `None` for a run whose centre moves ([`super::mitre`]).
    pub(super) centre: Option<Point3>,
    pub(super) blend: Blend,
    pub(super) lims: [f64; 2],
    pub(super) tm: f64,
    pub(super) shape: Shape,
    /// The proof owed where the ball was read by the face's curvature ([`focal`]).
    pub(super) sampled: Option<Owed>,
    /// What of the shape's bound is how far the net read by its curvature stands off the ball:
    /// geometry, not rounding ([`super::Closed::fit`]).
    pub(super) fit: f64,
}

/// The still ball's run (module docs), or `None` where the edge has none.
pub(super) fn turned(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Turned>, TraceError> {
    let (Section::Circle, Size::Constant(r)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    if ask.joins.iter().any(Option::is_none) {
        return Ok(None);
    }
    let r = r.mm();
    let Some(Reading::Still {
        still, off, focal, ..
    }) = read(ask, true, &[], budget, stop)?
    else {
        return Ok(None);
    };
    let (c, axis, k) = (still.centre(), still.along(), still.collapsed());
    let pk = 1 - k;
    // the crossing must be one point to the tolerance (the pin's angle, `tol` over its reach)
    let supports = ask.blend.supports();
    let (Some(collapsed), Some(other)) = (supports.get(k), supports.get(pk)) else {
        return Ok(None);
    };
    if !(still.sine() > ask.tol / still.reach().max(ask.tol)) || !held_on(ask, pk) {
        return Ok(None);
    }

    // the great circle, from the edge's start to its end, its middle at half a turn
    let Some(vs) = ask.edge.vertices(ask.body) else {
        return Ok(None);
    };
    let mid = still.towards(ask.blend.spine().point(ask.tm));
    // row PF2398: a face read by its curvature may have a curved focal curve (an earlier
    // round along a curved edge), and then its rim edges out of the edge's vertices do not
    // run square to the circle's plane: the circle ends where each such rim edge crosses
    // that plane ([`rim_crossing`]), not at the vertex turned square to the axis. Where no
    // rim edge crosses it on the ball, the vertex as before (and [`on_rim`] decides).
    let mut at = vs.map(scx_brep::Vertex::point);
    if focal {
        for (slot, v) in at.iter_mut().zip(vs.map(scx_brep::Vertex::id)) {
            if let Some(x) = rim_crossing(ask, k, v, (c, axis, r), budget)? {
                *slot = x;
            }
        }
    }
    let ends = at.map(|p| still.towards(p));
    let (Some(mid), [Some(e0), Some(e1)]) = (mid, ends) else {
        return Ok(None);
    };
    let angle = |z: Vec3, d: Vec3| fmath::atan2(z.dot(mid.cross(d)), mid.dot(d));
    let z = if angle(axis, e1) > 0.0 { axis } else { -axis };
    let [a0, a1] = [angle(z, e0), angle(z, e1)];
    let half = core::f64::consts::PI;
    if !(a0 < 0.0 && a1 > 0.0 && a1 - a0 < half) {
        return Ok(None);
    }
    let spine = Frame::new(c, z, -mid)
        .and_then(|f| Circle::new(f, Length::from_mm(r), Sense::Forward).ok())
        .map(Curve::Circle);
    let Some(spine) = spine else {
        return Ok(None);
    };
    let lims = [half + a0, half + a1];

    // the pole: the centre's foot on the other face, inside it
    let seed = |j: usize| ask.seeds.get(j).copied();
    let Some(tip) = foot_on(other.surface(), c, seed(pk), budget, stop)? else {
        return Ok(None);
    };
    let short = ((tip.1 - c).length() - r).abs();
    if !(short <= ON_RADIUS * (1.0 + r)) || side(pk, tip.0)? != UvSide::Inside {
        return Ok(None);
    }
    let Some(round) = pole_sphere(c, r, tip.1, still.sense()) else {
        return Ok(None);
    };

    // the rail on the collapsed face is the circle, met at both ends by the face's own edges
    let mut bound = short;
    let mut apart = off;
    let mut scale = c.to_vec().length() + r;
    for (i, t) in [lims[0], half, lims[1]].into_iter().enumerate() {
        let p = spine.point(t);
        let near = if i == 1 { seed(k) } else { None };
        let Some(foot) = foot_on(collapsed.surface(), p, near, budget, stop)? else {
            return Ok(None);
        };
        if i == 1 && side(k, foot.0)? != UvSide::Inside {
            return Ok(None);
        }
        apart = apart.max((p - foot.1).length());
        scale = scale.max(p.to_vec().length());
    }
    // the pole's own error is rounding, whatever the net's distance: `fit` does not hide it
    if !(up(2.0 * short + rounding(scale)) <= most_bound(ask.tol, scale)) {
        return Ok(None);
    }
    bound = up(2.0 * bound.max(apart) + rounding(scale));
    for (v, t) in vs.into_iter().zip(lims) {
        if !on_rim(ask, k, v.id(), spine.point(t), budget, stop)? {
            return Ok(None);
        }
    }

    let Ok(blend) = Blend::new(
        supports.clone(),
        spine.clone(),
        ask.blend.size().clone(),
        ask.blend.section(),
    ) else {
        return Ok(None);
    };
    let mut rails = vec![Rail3::Curve(spine)];
    rails.insert(pk, Rail3::Point(tip.1));
    Ok(Some(Turned {
        centre: Some(c),
        blend,
        lims,
        tm: half,
        shape: Shape {
            rails,
            bound,
            strays: 0.0,
            scale,
            round: Some(round),
            pole: Some(Pole {
                rail: pk,
                point: tip.1,
                uv: tip.0,
            }),
            rim: Vec::new(),
        },
        sampled: focal.then_some(focal::OWED),
        fit: if focal { (2.0 * apart).min(bound) } else { 0.0 },
    }))
}

/// The still ball between two cylinders of its radius whose axes meet (pin #26424, the
/// pin's two collapsed `Line` offsets classified as one fixed point ball by `lines_meet` in
/// `fillet_exact::fixed_centre`, `ball_zone_state`'s `ClosedPointBall`): the ball touches
/// each cylinder along its great circle square to that cylinder's axis, and its round is
/// the lune of the sphere between those two circles. Two cylinders of one radius whose axes
/// meet are mirror images in a plane bisecting the axes; the edge (their crossing, a mitre's
/// seam) lies in one such plane, and the lune is symmetric in it.
///
/// The run is taken along the great circle on support 0, as [`turned`] takes one collapsed
/// face's, and the rail on support 1 is that circle's mirror image, on the same parameter.
/// The two circles meet at the edge's one end that is on both (the lune's tip, where the
/// round vanishes: [`TraceEnd::Vanishes`](crate::TraceEnd::Vanishes)); the edge's other end
/// is joined to the next link, whose section there holds the centre, or is capped square to the
/// edge on a plane that does ([`capped_square`], row `PF11307`). The sphere is framed with its
/// pole at the tip, so both rails are its meridians.
///
/// `None` where the supports are not two such cylinders, the edge does not lie in the
/// bisecting plane, neither end is the tip, the other end is neither joined nor so capped, or a
/// rail is not on its face.
pub(super) fn lune(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Turned, usize)>, TraceError> {
    let (Section::Circle, Size::Constant(r)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    let r = r.mm();
    let supports = ask.blend.supports();
    let axes = supports.each_ref().map(|s| match s.surface() {
        Surface::Cylinder(cy) => Some((cy.frame().origin(), cy.frame().z().as_vec())),
        _ => None,
    });
    let [Some((o0, d0)), Some((o1, d1))] = axes else {
        return Ok(None);
    };
    // the blend's own decision: a sphere whose centre is on both axes
    let Some(ExactRound::Sphere(ball)) = ask.blend.exact() else {
        return Ok(None);
    };
    let c = ball.frame().origin();
    let off_axis = |o: Point3, d: Vec3| {
        let w = c - o;
        (w - d * w.dot(d)).length()
    };
    if !(off_axis(o0, d0) <= ask.tol && off_axis(o1, d1) <= ask.tol) {
        return Ok(None);
    }
    let Some(vs) = ask.edge.vertices(ask.body) else {
        return Ok(None);
    };
    let mid_pt = ask.blend.spine().point(ask.tm);
    // the bisecting plane that holds the edge
    let on_plane = |m: Vec3| {
        [vs[0].point(), vs[1].point(), mid_pt]
            .iter()
            .all(|p| (*p - c).dot(m).abs() <= ask.tol)
    };
    let Some(m) = [d0 - d1, d0 + d1]
        .into_iter()
        .filter_map(|m| m.normalized().map(|u| *u))
        .find(|m| on_plane(*m))
    else {
        return Ok(None);
    };
    let mirror = |v: Vec3| v - m * (2.0 * v.dot(m));
    // the tip: the end on both great circles; the other end joined
    let tip_at = |p: Point3| {
        let w = p - c;
        (w.length() - r).abs() <= ask.tol
            && w.dot(d0).abs() <= ask.tol
            && w.dot(d1).abs() <= ask.tol
    };
    let tip = match (tip_at(vs[0].point()), tip_at(vs[1].point())) {
        (false, true) => 1,
        (true, false) => 0,
        _ => return Ok(None),
    };
    let joined = 1 - tip;
    if ask.joins.get(tip).copied().flatten().is_some()
        || (ask.joins.get(joined).copied().flatten().is_none()
            && !capped_square(ask, c, joined, r, budget, stop)?)
    {
        return Ok(None);
    }

    // the great circle on support 0, from the edge's start to its end (as [`turned`])
    let towards = |p: Point3| {
        let w = p - o0;
        (w - d0 * w.dot(d0)).normalized().map(|u| *u)
    };
    let (Some(mid), Some(e0), Some(e1)) = (
        towards(mid_pt),
        towards(vs[0].point()),
        towards(vs[1].point()),
    ) else {
        return Ok(None);
    };
    let angle = |z: Vec3, d: Vec3| fmath::atan2(z.dot(mid.cross(d)), mid.dot(d));
    let z = if angle(d0, e1) > 0.0 { d0 } else { -d0 };
    let [a0, a1] = [angle(z, e0), angle(z, e1)];
    let half = core::f64::consts::PI;
    if !(a0 < 0.0 && a1 > 0.0 && a1 - a0 < half) {
        return Ok(None);
    }
    let circle = |z: Vec3, x: Vec3| {
        Frame::new(c, z, x)
            .and_then(|f| Circle::new(f, Length::from_mm(r), Sense::Forward).ok())
            .map(Curve::Circle)
    };
    // the rail on support 1: the circle's mirror image, point for point on its parameter
    let Some(spine) = circle(z, -mid) else {
        return Ok(None);
    };
    let at_half = spine.point(half);
    let Some(image) = mirrored(&spine, c + mirror(at_half - c), half) else {
        return Ok(None);
    };
    let lims = [half + a0, half + a1];

    // each rail on its cylinder and inside its face at its middle; its joined end on an edge
    // of its face out of the joined vertex
    let rails = [spine.clone(), image];
    let mut bound: f64 = 0.0;
    let mut scale = c.to_vec().length() + r;
    for (k, rail) in rails.iter().enumerate() {
        let Some(s) = supports.get(k) else {
            return Ok(None);
        };
        for (i, t) in [lims[0], half, lims[1]].into_iter().enumerate() {
            let p = rail.point(t);
            let near = if i == 1 {
                ask.seeds.get(k).copied()
            } else {
                None
            };
            let Some(foot) = foot_on(s.surface(), p, near, budget, stop)? else {
                return Ok(None);
            };
            if i == 1 && side(k, foot.0)? != UvSide::Inside {
                return Ok(None);
            }
            bound = bound.max((p - foot.1).length());
            scale = scale.max(p.to_vec().length());
        }
        let (Some(v), Some(&t)) = (vs.get(joined), lims.get(joined)) else {
            return Ok(None);
        };
        if !on_rim(ask, k, v.id(), rail.point(t), budget, stop)? {
            return Ok(None);
        }
    }
    let Some(v_tip) = vs.get(tip) else {
        return Ok(None);
    };
    let Some(round) = pole_sphere(c, r, v_tip.point(), ball.sense()) else {
        return Ok(None);
    };
    let Ok(blend) = Blend::new(
        supports.clone(),
        spine,
        ask.blend.size().clone(),
        ask.blend.section(),
    ) else {
        return Ok(None);
    };
    let [r0, r1] = rails;
    Ok(Some((
        Turned {
            centre: Some(c),
            blend,
            lims,
            tm: half,
            shape: Shape {
                rails: vec![Rail3::Curve(r0), Rail3::Curve(r1)],
                bound: up(2.0 * bound + rounding(scale)),
                strays: 0.0,
                scale,
                round: Some(round),
                pole: None,
                rim: Vec::new(),
            },
            sampled: None,
            fit: 0.0,
        },
        tip,
    )))
}

/// Whether the round of radius `r` stops at the edge's `end` on a cap square to it
/// ([`crate::plan::capped_past_both`]) whose plane holds `c`, within the tolerance.
fn capped_square(
    ask: &Ask<'_, '_>,
    c: Point3,
    end: usize,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let ends = ask.edge.vertices(ask.body);
    let Some(vertex) = ends.as_ref().and_then(|v| v.get(end)) else {
        return Ok(false);
    };
    let e = ask.edge.at_end(end);
    let Some(along) = crate::runout::leaving(ask.body, e, vertex.id()) else {
        return Ok(false);
    };
    if (c - vertex.point()).dot(along).abs() > ask.tol {
        return Ok(false);
    }
    match crate::plan::capped_past_both(ask.body, vertex.id(), e, r, budget, stop) {
        Ok(capped) => Ok(capped),
        Err(crate::PlanError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(TraceError::Stopped),
        Err(_) => Ok(false),
    }
}

/// The spine parameter at which the section of `run` at its `end` holds the centre `c` of the
/// ball the link beside it reaches there: the two blends meet in that ball's arc, as the pin's
/// Join puts it (the still ball beside it, row `PF896`; the other link's end ball at a joint
/// that turns, row `PF979`). Past the vertex the links join at, or short of it. `None` where
/// that is the vertex, to the run's bound, and where no section of the spine's, as far as it
/// goes, holds the centre: [`held`] tells the two apart.
pub(crate) fn section(
    body: &Brep,
    run: &Run,
    end: usize,
    c: Point3,
) -> Result<Option<f64>, TraceError> {
    Ok(match held(body, run, end, c)? {
        Some(Held::At(t)) => Some(t),
        Some(Held::Vertex) | None => None,
    })
}

/// Where the section of a run holding a centre lies ([`held`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Held {
    /// At this spine parameter, past the vertex or short of it.
    At(f64),
    /// At the vertex, to the run's bound: the run's end there holds it.
    Vertex,
}

/// The section of `run` at its `end` that holds the centre `c`, as [`section`]; `None` only
/// where no section of the spine's, as far as it goes, holds it.
pub(crate) fn held(
    body: &Brep,
    run: &Run,
    end: usize,
    c: Point3,
) -> Result<Option<Held>, TraceError> {
    held_along(body, run, end, c, run.blend().spine())
}

/// [`held`] on the spine `curve` in place of the run's own: its spine run on past the end
/// along the next link (rows `PF2333`, `PF2406`, [`crate::trace`]'s `spine_past`), on the
/// run's own parameter.
pub(crate) fn held_along(
    body: &Brep,
    run: &Run,
    end: usize,
    c: Point3,
    curve: &Spine,
) -> Result<Option<Held>, TraceError> {
    let (_, over) = run.along(body)?.curve(body)?;
    let (Some(&from), tm) = (over.get(end), 0.5 * (over[0] + over[1])) else {
        return Ok(None);
    };
    let Some(t) = through(curve, c, from, |t| (t - tm) * (from - tm) > 0.0) else {
        return Ok(None);
    };
    let moved = (curve.point(t) - curve.point(from)).length();
    Ok(Some(if moved > run.tolerance() * SHARE {
        Held::At(t)
    } else {
        Held::Vertex
    }))
}

/// The parameter of `curve` whose section (the plane square to it there) holds the point `c`,
/// by Newton's steps on the foot of `c` from `from`, each kept on the curve and where `keep`
/// takes it, to rounding; `None` where a step leaves those or the steps do not settle.
pub(crate) fn through(
    curve: &Spine,
    c: Point3,
    from: f64,
    keep: impl Fn(f64) -> bool,
) -> Option<f64> {
    let mut t = from;
    for _ in 0..SECTION_STEPS {
        let jet = curve.jet::<2>(t, Approach::Above);
        let [d1, d2] = jet.d;
        let w = jet.point - c;
        let slope = d1.dot(d1) + w.dot(d2);
        if !(slope > 0.0) {
            return None;
        }
        let step = w.dot(d1) / slope;
        t -= step;
        if !(curve.within(t) && keep(t)) {
            return None;
        }
        if step.abs() * d1.length() <= ROUNDING * (1.0 + c.to_vec().length()) {
            return Some(t);
        }
    }
    None
}

/// A still ball's open zone, as [`open_zone`] names it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Open {
    /// The face as wide as the ball.
    pub(crate) face: FaceId,
    /// The largest radius that fits: [`Open::radius`] less the fit margin.
    pub(crate) fits: f64,
    /// The face's radius toward the ball, unadjusted (the pin's `CollapsedOffset::radius`):
    /// the open geometric limit, no radius at or past it fits; the margin is taken off the
    /// size named only ([`Open::fits`]).
    pub(crate) radius: f64,
    /// Whether the face is as wide as the ball along part of the edge only (pin #2652):
    /// the radius named is the face's least there, and no lower size past an end is read.
    pub(crate) partial: bool,
}

/// The pin's open zone of a still ball (`ball_zone_open_at_an_end`, row `PF952`): where the
/// ball stands still along an open edge ([`read`]) and its round is not built as its piece
/// ([`turned`]), the face as wide as the ball and the largest radius that fits, where an end
/// of the edge that no other asked edge leaves ([`Rims`](super::Rims)'s `runs_on`) is open.
/// An end is open where the edge ends on side faces it crosses (not tangent to them, the
/// pin's `side_faces_crossed`) that all hold the ball's one touch on the other face: the
/// round's end would run down to that point and take the whole face there (pin #18190, a
/// notch's floor rounded at the notch's radius). Otherwise it is open where the plane square
/// to the edge there misses the centre: the ball has no section at that end. The radius
/// named is the face's less the fit margin ([`crate::plan::FIT_MARGIN`] of the edge's
/// tolerances), open as below it the ball rolls.
///
/// The ball stands still where one face is a cylinder or torus of its radius (or proved
/// one), and also, as the pin reads them:
/// - on a sphere of its radius, its centre the sphere's (the pin's point offset);
/// - on a face of no natural quadric (a NURBS face, or a procedural one whose still ball the
///   blend does not read itself: the pin's B-spline) as wide as the ball along the whole edge
///   by its curvature ([`focal`], pin #2652). An end is then judged on the focal curve read again at the end's own foot:
///   closed where it is a point there, where its tangent is square to the edge (the plane
///   square to the edge holds it), or where it meets the other face's offset (the pin's
///   end test for a focal curve).
///
/// Such a face as wide as the ball along part of the edge only is open whatever its ends, and
/// whether or not the other face carries the chain on at them ([`Open::partial`], pin #2652),
/// naming the face's least radius there.
///
/// The zone is read at the edge's points, as the size named for a ball the enclosure check
/// refused reads it (the pin's `creation_ball_zone_open(.., false)`); [`open_where_touching`]
/// reads it where the ball touches the faces.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn open_zone(
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Open>, TraceError> {
    Ok(zone(ask, &[], budget, stop)?.map(|(open, _)| open))
}

/// [`open_zone`], a zone the edge's points find open on a face read by its curvature read
/// again where the ball touches its faces ([`focal::contacts`]; solidcraft #23594, the pin's
/// `ball_zone`): the face's radius at the edge itself is not where the ball rolls, and the
/// round takes that strip away. The second reading only lifts the first: where it finds the
/// zone open too, the first one's answer stands (its radius named).
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn open_where_touching(
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Open>, TraceError> {
    let Some((open, by_curvature)) = zone(ask, &[], budget, stop)? else {
        return Ok(None);
    };
    // the pin solves the contacts unless both faces are analytic; they change only a face
    // read by its curvature, so only that one asks for them here
    if !by_curvature {
        return Ok(Some(open));
    }
    let contacts = focal::contacts(ask, budget, stop)?;
    if contacts.iter().all(Option::is_none) {
        return Ok(Some(open));
    }
    Ok(zone(ask, &contacts, budget, stop)?.map(|_| open))
}

/// [`open_zone`] read with `contacts` (none: at the edge's points), and whether the face was
/// read by its curvature ([`focal`]).
///
/// # Errors
///
/// The budget's and the stop's.
fn zone(
    ask: &Ask<'_, '_>,
    contacts: &[Option<[Point2; 2]>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Open, bool)>, TraceError> {
    let (Section::Circle, Size::Constant(r)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    let r = r.mm();
    let (Some(ends), Some(accuracy)) = (ask.edge.vertices(ask.body), ask.edge.accuracy(ask.body))
    else {
        return Ok(None);
    };
    if ends[0].id() == ends[1].id() {
        return Ok(None);
    }
    let margin = crate::plan::FIT_MARGIN * accuracy;
    let (c, k, named, focal) = match read(ask, true, contacts, budget, stop)? {
        Some(Reading::Partial { k, least }) => {
            let Some(&face) = ask.faces.get(k) else {
                return Ok(None);
            };
            let open = Open {
                face,
                fits: (least - margin).max(0.0),
                radius: least,
                partial: true,
            };
            return Ok(Some((open, true)));
        }
        Some(Reading::Still {
            still,
            named,
            focal,
            ..
        }) => (still.centre(), still.collapsed(), named, focal),
        None => match point(ask, r) {
            Some((c, k, gap)) => (c, k, r - gap, false),
            None => return Ok(None),
        },
    };
    let pk = 1 - k;
    let (Some(&face), Some(other)) = (ask.faces.get(k), ask.blend.supports().get(pk)) else {
        return Ok(None);
    };
    // the ball's one touch on the other face
    let Some((_, touch)) = foot_on(other.surface(), c, ask.seeds.get(pk).copied(), budget, stop)?
    else {
        return Ok(None);
    };
    let spine = ask.blend.spine();
    let (_, over) = ask.edge.curve(ask.body)?;
    let mut open = false;
    for (end, (vertex, join)) in ends.iter().zip(ask.joins).enumerate() {
        let v = vertex.point();
        if join.is_some() || ask.rims.runs_on(vertex.id(), &ask.edge) {
            continue;
        }
        // the edge's unit tangent at this end
        let Some(&t) = over.iter().min_by(|a, b| {
            (spine.point(**a) - v)
                .length()
                .total_cmp(&(spine.point(**b) - v).length())
        }) else {
            return Ok(None);
        };
        let Some(along) = spine.jet::<1>(t, Approach::Above).d[0].normalized() else {
            return Ok(None);
        };
        // the side faces the edge crosses at this end, each holding the touch or not
        let mut crossed = 0;
        let mut hold = true;
        let mut seen: Vec<FaceId> = Vec::new();
        for f in vertex.edges().flat_map(|e| e.fins().map(|fin| fin.face)) {
            if ask.faces.contains(&f) || seen.contains(&f) {
                continue;
            }
            seen.push(f);
            let Some(side) = ask.body.face(f) else {
                continue;
            };
            let s = side.surface();
            let Some((uv, _)) = foot_on(s, v, None, budget, stop)? else {
                continue;
            };
            let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
                continue;
            };
            // the pin's `EFF_ZERO_SQRT`: a face square to the edge's tangent within it is
            // tangent to the edge, not crossed
            if n.dot(*along).abs() > EFF_ZERO_SQRT {
                crossed += 1;
                let held = foot_on(s, touch, None, budget, stop)?
                    .is_some_and(|(_, p)| (p - touch).length() <= ask.tol);
                hold &= held;
            }
        }
        let side_holds = crossed > 0 && hold;
        let closes = if side_holds {
            false
        } else if focal {
            // the focal curve at this end's own foot
            let Some((here, dir)) = focal::at_end(ask, k, (end, v), r, contacts, budget, stop)?
            else {
                return Ok(None);
            };
            let meets = foot_on(
                other.surface(),
                here,
                ask.seeds.get(pk).copied(),
                budget,
                stop,
            )?
            .is_some_and(|(_, p)| ((p - here).length() - r).abs() <= ask.tol);
            dir.is_none_or(|d| d.dot(*along).abs() <= EFF_ZERO_SQRT) || meets
        } else {
            (c - v).dot(*along).abs() <= ask.tol
        };
        if !closes {
            open = true;
            break;
        }
    }
    if !open {
        return Ok(None);
    }
    let open = Open {
        face,
        fits: (named - margin).max(0.0),
        radius: named,
        partial: false,
    };
    Ok(Some((open, focal)))
}

/// The ball of radius `r` standing still in a sphere of its radius (to a share of the
/// tolerance) on its concave side: its centre, the sphere's support and the sphere's radius's
/// gap from the ball's (the pin's point offset).
fn point(ask: &Ask<'_, '_>, r: f64) -> Option<(Point3, usize, f64)> {
    ask.blend
        .supports()
        .iter()
        .enumerate()
        .find_map(|(k, s)| match s.surface() {
            Surface::Sphere(sphere) => {
                let away = sphere.sense().sign();
                let gap = (sphere.radius().mm() + away * s.side().sign() * r).abs();
                (gap <= SHARE * ask.tol).then(|| (sphere.frame().origin(), k, gap))
            }
            _ => None,
        })
}

/// The pin's `EFF_ZERO_SQRT` (`solidcore-kernel` `math.rs`).
const EFF_ZERO_SQRT: f64 = 1.0e-6;

/// Newton steps at most to a section through a centre.
const SECTION_STEPS: usize = 50;

/// The still ball of the asked blend, with how far the collapsed face is from the surface it
/// was read as and that surface's radius from the ball's, summed.
fn read(
    ask: &Ask<'_, '_>,
    held: bool,
    contacts: &[Option<[Point2; 2]>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reading>, TraceError> {
    let rounding = Length::from_mm(0.0);
    let [s0, s1] = ask.blend.supports();
    let quadric = |s: &Support| {
        matches!(
            s.surface(),
            Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_)
        )
    };
    // a face of no natural quadric (the pin's B-spline, #2652): a NURBS face, or a procedural
    // one that stands for no still ball's quadric
    let nurbs = |s: &Support| matches!(s.surface(), Surface::Nurbs(_));
    let free = |s: &Support| matches!(s.surface(), Surface::Procedural(_));
    let k = match (nurbs(s0), nurbs(s1)) {
        (false, false) => {
            if let Some(s) = ask.blend.still(rounding) {
                return Ok(Some(Reading::of(s, s.gap(), ask)));
            }
            match (free(s0), free(s1)) {
                (true, false) if quadric(s1) => 0,
                (false, true) if quadric(s0) => 1,
                _ => return Ok(None),
            }
        }
        (true, false) if quadric(s1) => 0,
        (false, true) if quadric(s0) => 1,
        (true, true) => return between_nets(ask, held, contacts, budget, stop),
        _ => return Ok(None),
    };
    // the pole's face must carry the chain on at both ends, or the round is not built; a face
    // as wide as the ball along part of the edge only is open whatever its ends (pin #2652)
    if held && !held_on(ask, 1 - k) {
        return Ok(by_curvature(ask, k, contacts, budget, stop)?
            .filter(|r| matches!(r, Reading::Partial { .. })));
    }
    let own = if k == 0 { s0 } else { s1 };
    let (Some(&face), Some(&seed)) = (ask.faces.get(k), ask.seeds.get(k)) else {
        return Ok(None);
    };
    // once per face, for all the chains planned on the body
    let rim = ask.rims.rim(face);
    let read = if let Some(read) = rim.round.get() {
        read.clone()
    } else {
        let read = recognised(ask, face, budget, stop)?;
        rim.round.get_or_init(|| read).clone()
    };
    let Some((surface, deviation)) = read else {
        // not proved a cylinder or torus over its box: read along the edge by its curvature
        return by_curvature(ask, k, contacts, budget, stop);
    };
    let Some((uv, _)) = foot_on(&surface, own.surface().point(seed), None, budget, stop)? else {
        return Ok(None);
    };
    let Some(rail) = constant2(uv) else {
        return Ok(None);
    };
    let as_read = Support::new(Arc::new(surface), own.side(), rail);
    let pair = if k == 0 {
        [as_read, s1.clone()]
    } else {
        [s0.clone(), as_read]
    };
    let Ok(blend) = Blend::new(
        pair,
        ask.blend.spine().clone(),
        ask.blend.size().clone(),
        ask.blend.section(),
    ) else {
        return Ok(None);
    };
    Ok(blend
        .still(Length::from_mm(SHARE * ask.tol))
        .filter(|s| s.collapsed() == k)
        .map(|s| Reading::of(s, deviation + s.gap(), ask)))
}

/// [`read`] between two NURBS faces (row `PF7913`: a side's round and an end wall both stored as
/// nets): the still ball where one of them is as wide as the ball all along the edge. A face as
/// wide along part of it only is the trace's to judge, as before.
///
/// perf: one reading of each face's bending at the edge's middle, for every such pair.
fn between_nets(
    ask: &Ask<'_, '_>,
    held: bool,
    contacts: &[Option<[Point2; 2]>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reading>, TraceError> {
    for k in 0..2 {
        if (held && !held_on(ask, 1 - k)) || !focal::wide_at_middle(ask, k, budget, stop)? {
            continue;
        }
        let read = by_curvature(ask, k, contacts, budget, stop)?;
        if let Some(Reading::Still { .. }) = read {
            return Ok(read);
        }
    }
    Ok(None)
}

/// Whether the asked blend's ball stands still ([`read`]), the chain's links beside it not
/// asked: its section is the great circle's, not one square to the edge, so a station of the
/// edge's has none ([`crate::trace::contact`]; row `PF1495`). The pin decides such a round by
/// its closed form (`classify_ball_on_collapsed_offset`) and probes no rail of it past a face
/// (`tangent_rollover_supports`, before `rails_wholly_past`).
///
/// # Errors
///
/// The budget's and the stop's, and a refused read of the collapsed face.
pub(crate) fn stands(
    ask: &Ask<'_, '_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let (Section::Circle, Size::Constant(_)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(false);
    };
    Ok(matches!(
        read(ask, false, &[], budget, stop)?,
        Some(Reading::Still { .. })
    ))
}

/// What [`read`] finds of a still ball.
#[derive(Debug, Clone, PartialEq)]
enum Reading {
    /// The still ball, with how far the collapsed face is from the surface it was read as
    /// and that surface's radius from the ball's, summed (`off`), the face's radius the zone
    /// names (`named`), and whether it was read by the face's curvature ([`focal`]).
    Still {
        still: Still,
        off: f64,
        named: f64,
        focal: bool,
    },
    /// Support `k`'s NURBS face is as wide as the ball along part of the edge only, its
    /// least radius there `least` ([`focal::Match::Partial`]).
    Partial { k: usize, least: f64 },
}

impl Reading {
    /// The still ball read off a surface, the face's radius the ball's less its gap.
    fn of(still: Still, off: f64, ask: &Ask<'_, '_>) -> Self {
        let r = match ask.blend.size() {
            Size::Constant(r) => r.mm(),
            _ => 0.0,
        };
        Self::Still {
            still,
            off,
            named: r - still.gap(),
            focal: false,
        }
    }
}

/// The still ball on support `k`'s NURBS face read by its curvature along the edge
/// ([`focal`], pin #2652), or the face as wide as the ball along part of the edge only.
/// `None` where it is as wide nowhere, or its offset collapses to a point (the pin builds no
/// piece for one and judges no end on it).
///
/// The still ball read is kept in the caller's rims ([`Shared`], row `PF2412`) and taken
/// again for another station's ask of the same question where that station's rails reach the
/// same crossing on every line of the walk that read it ([`focal::walks_alike`]); otherwise
/// it is read again.
fn by_curvature(
    ask: &Ask<'_, '_>,
    k: usize,
    contacts: &[Option<[Point2; 2]>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reading>, TraceError> {
    let Size::Constant(r) = ask.blend.size() else {
        return Ok(None);
    };
    let r = r.mm();
    // a reading at the ball's contacts (solidcraft #23594) is the station's own: not kept
    let key = Key::of(ask, k).filter(|_| contacts.is_empty());
    let kept = ask.rims.still_read(ask.edge.at_end(0));
    if let (Some(key), Some(kept)) = (&key, kept)
        && kept.key == *key
        && focal::walks_alike(ask, k, &kept.walk, r, budget, stop)?
    {
        return Ok(Some(kept.reading.clone()));
    }
    Ok(match focal::along(ask, k, r, contacts, budget, stop)? {
        focal::Match::Full {
            centre,
            along: Some(along),
            radius,
        } => focal::still(ask, k, (centre, along, radius), r, budget, stop)?.map(|read| {
            let reading = Reading::Still {
                still: read.still,
                off: read.off,
                named: radius,
                focal: true,
            };
            if let Some(key) = key {
                ask.rims.keep_still(
                    ask.edge.at_end(0),
                    Shared {
                        key,
                        reading: reading.clone(),
                        walk: read.walk,
                    },
                );
            }
            reading
        }),
        focal::Match::Partial(least) => Some(Reading::Partial { k, least }),
        focal::Match::Full { along: None, .. } | focal::Match::None => None,
    })
}

/// The question a still ball read by its face's curvature answers, all but the asking
/// station (row `PF2412`): the edge or the pair, the face read and which support it is, both supports'
/// surfaces and sides, the size, the section and the tolerance. Not the seeds or the rails,
/// which are the station's: they only start the walk's crossings ([`focal::Step`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Key {
    edges: EdgePieces,
    face: FaceId,
    k: usize,
    supports: [(Surface, Side); 2],
    size: Size,
    section: Section,
    tol: f64,
}

impl Key {
    /// `ask`'s question of support `k`'s face.
    fn of(ask: &Ask<'_, '_>, k: usize) -> Option<Self> {
        Some(Self {
            edges: ask.edge.into(),
            face: *ask.faces.get(k)?,
            k,
            supports: ask
                .blend
                .supports()
                .each_ref()
                .map(|s| (s.surface().clone(), s.side())),
            size: ask.blend.size().clone(),
            section: ask.blend.section(),
            tol: ask.tol,
        })
    }
}

/// A still ball read by its face's curvature, kept in the rims for the stations after
/// ([`by_curvature`], row `PF2412`): its question, the reading and the walk that found it.
#[derive(Debug)]
pub(crate) struct Shared {
    key: Key,
    reading: Reading,
    walk: Vec<focal::Step>,
}

impl Shared {
    /// The still ball's centre.
    #[cfg(test)]
    fn centre(&self) -> Option<Point3> {
        match &self.reading {
            Reading::Still { still, .. } => Some(still.centre()),
            Reading::Partial { .. } => None,
        }
    }
}

/// The cylinder or torus the NURBS `face` is, with the proved distance from it.
fn recognised(
    ask: &Ask<'_, '_>,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, f64)>, TraceError> {
    let Some(f) = ask.body.face(face) else {
        return Ok(None);
    };
    let s = f.surface();
    let dom = s.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let over = f.uv_box().and_then(|b| {
        let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
        let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
        Extent2d::from_bounds(u0, v0, u1, v1)
    });
    let (Some(over), Some(acc)) = (over, Accuracy::new(Length::from_mm(SHARE * ask.tol))) else {
        return Ok(None);
    };
    // the ball is put on the net's side of it, so one whose side is missing on it is not read
    let found = recognize(s, &over, acc, budget, stop)
        .map(|r| r.filter(|r| r.side_holds(over, || f.uv_enclosure())));
    match found {
        Ok(Some(Recognized {
            surface: surface @ (Surface::Cylinder(_) | Surface::Torus(_)),
            deviation,
            ..
        })) => Ok(Some((surface, deviation.mm()))),
        Ok(_) => Ok(None),
        Err(e) => surface_err(e).map_or(Ok(None), Err),
    }
}

/// Where a rim edge of the collapsed face `k` out of the vertex `v` (other than the asked
/// edge) crosses the plane through the still ball's centre `c` square to its `axis`, on the
/// ball (radius `r`) within the tolerance: the crossing nearest `v` along that edge, found by
/// its sign change over [`RIM_SAMPLES`] steps from `v`'s end and bisected (row `PF2398`).
/// `None` where no rim edge crosses the plane so.
///
/// # Errors
///
/// The budget's.
fn rim_crossing(
    ask: &Ask<'_, '_>,
    k: usize,
    v: VertexId,
    (c, axis, r): (Point3, Vec3, f64),
    budget: &mut Budget,
) -> Result<Option<Point3>, TraceError> {
    let Some(vertex) = ask.body.vertex(v) else {
        return Ok(None);
    };
    let vp = vertex.point();
    for e in vertex.edges() {
        let own = ask.edge.covers(e.id()) || !e.fins().any(|f| Some(&f.face) == ask.faces.get(k));
        let (false, Ok((curve, [a, b]))) = (own, curve_of(ask.body, e.id())) else {
            continue;
        };
        budget.charge(1)?;
        // from the vertex's end of the rim edge
        let (from, to) = if (curve.point(a) - vp).length() <= (curve.point(b) - vp).length() {
            (a, b)
        } else {
            (b, a)
        };
        let h = |t: f64| (curve.point(t) - c).dot(axis);
        let (mut lo, mut h_lo) = (from, h(from));
        for i in 1..=RIM_SAMPLES {
            let t = from + (to - from) * f64::from(i) / f64::from(RIM_SAMPLES);
            let h_t = h(t);
            if h_lo * h_t <= 0.0 {
                let (mut p, mut q) = (lo, t);
                for _ in 0..RIM_BISECTIONS {
                    let m = 0.5 * (p + q);
                    let h_m = h(m);
                    if h_lo * h_m <= 0.0 {
                        q = m;
                    } else {
                        p = m;
                        h_lo = h_m;
                    }
                }
                let x = curve.point(0.5 * (p + q));
                if ((x - c).length() - r).abs() <= ask.tol {
                    return Ok(Some(x));
                }
                break;
            }
            (lo, h_lo) = (t, h_t);
        }
    }
    Ok(None)
}

/// The steps along a rim edge at which [`rim_crossing`] looks for the plane's crossing.
const RIM_SAMPLES: u32 = 64;

/// The bisections of [`rim_crossing`]'s bracket: past an edge parameter's last bit.
const RIM_BISECTIONS: u32 = 64;

/// Whether the rail's end `p` is on an edge of the collapsed face out of the vertex `v`,
/// other than the asked one: the face is then trimmed along that edge to the rail.
pub(super) fn on_rim(
    ask: &Ask<'_, '_>,
    k: usize,
    v: VertexId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TraceError> {
    let Some(vertex) = ask.body.vertex(v) else {
        return Ok(false);
    };
    for e in vertex.edges() {
        let own = ask.edge.covers(e.id()) || !e.fins().any(|f| Some(&f.face) == ask.faces.get(k));
        let (false, Ok((curve, [a, b]))) = (own, curve_of(ask.body, e.id())) else {
            continue;
        };
        budget.charge(1)?;
        let domain = Extent1d::new(a, b);
        match curve.invert_within(p, domain.as_ref(), budget, stop) {
            Ok(inv)
                if domain.map_or_else(
                    || inv.foot().distance,
                    |d| curve.foot_within(&d, p, inv).distance,
                ) <= ask.tol =>
            {
                return Ok(true);
            }
            Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(TraceError::Stopped),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}
