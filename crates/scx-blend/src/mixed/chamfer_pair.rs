// Written for solidcorex. Apache-2.0.
//! The flat face that closes the corner of a filling and a cutting chamfer (row `PF7424`,
//! Brett D127): two chamfers of opposite convexity made in one blend and one edge `Eu` left
//! sharp at a vertex `V`, where [`MixedChamfers::Flat`](crate::MixedChamfers::Flat) is asked.
//! The pin's `FilletCornerKind::ThreeByTwoMixed` with its `chamfer` set
//! (`blend::fillet_corner::p3`, `create_planar_surface` of the corner's three vertices).
//!
//! **The corner.** The chamfers share a face `T`; each has a side face, the two faces `Eu`
//! lies between, both planes, so `Eu` is a line. The side rail of one chamfer, the *cross*
//! one, meets `Eu` itself, at `B`; the other's, the *extended* one, meets `Eu`'s line past `V`,
//! at `A`. The rails on `T` cross at `C`. The face is the plane through `A`, `B` and `C`: it
//! holds `Eu`'s line. Its sides are the cross chamfer's section from `C` to `B`, the extended
//! one's from `C` to `A`, and the line `A`-`B`, on `Eu`'s line and on the extended chamfer's
//! side face. `V` goes, and `Eu` ends at `B`. With a square corner, the cut `a` and the fill
//! `b`, `A = (-a, 0, 0)`, `B = (b, 0, 0)` and `C = (0, a, b)`; the two passes
//! ([`MixedChamfers::FillFirst`](crate::MixedChamfers::FillFirst)) hold `a (a + b)^2 / 6` more.
//!
//! **Where it fits** ([`read`]) is decided before anything is built, from the chamfers' own
//! closed-form rails and the edges of the three faces; where it does not, the corner is built
//! as [`MixedChamfers::FillFirst`](crate::MixedChamfers::FillFirst) builds it and a warning says
//! why ([`NoFlatCorner`]). No other shape is tried after a corner found to fit. It fits where:
//!
//! - both chamfers have straight sections of one size along the edge, on a plane, a cylinder or
//!   a cone, and rails that are lines or circles;
//! - `A`, `B` and `C` are there, each the crossing found nearest `V` (other crossings are not
//!   ruled out), and the triangle's least height is over [`CLEAR`] tolerances;
//! - each section is one piece between its two ends, at most one of them curved, and that one
//!   meets the triangle's other two sides at its own ends only;
//! - no other edge of the three faces crosses the corner's plane in the straight triangle
//!   `A B C` grown by two tolerances: an edge of `T` short of `C`, a hole, or the far end of a
//!   side face ([`clear`], which says what that leaves open);
//! - the next corner along a chamfer leaves its rails room ([`settle`]);
//! - no rail leaves its face on the way to the corner ([`off_the_face`]).
//!
//! The trace reads each rail past the corner, three times a chamfer of equal distances, and so
//! finds it off its face beyond the end the corner gives it: over a wall 10 thick from a third
//! of 10 on (row `PF9486`). No part of the rail there is built, so it is no leave of this blend
//! ([`Settled::past`]).
//!
//! A split of one surface or of one edge is no edge of the solid: those on the chamfers' faces are
//! taken out before anything is read ([`crate::own_splits::beside`]), so a split never changes the
//! answer.
//!
//! A rail may run on past its own edge's end at `V` to `C` (a corner over 90 degrees with
//! unequal sizes), on `T` still.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::NoFlatCorner;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::Exhausted;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::blend::Section;
use scx_surface::{
    Closed, CurveSurfaceHit, Plane, Surface, SurfaceError, intersect_curve, pcurve_of,
};

use super::three_two::on_line;
use super::{Solved, crossings, flat, lift, rails, run_faces, surface, trim_to};
use crate::corner::{Contact, CornerError, CornerFace, CornerRoute, SidesFrom, ends_at, face_at};
use crate::plan::{Bend, Character, Corner};
use crate::{BlendAsk, BlendFace, CornerEvent, Leave, Overflow, Plan, Run, Size};

/// The least height of the triangle `A B C`, in tolerances: its three points are each within a
/// tolerance, so a flatter one has no plane of its own.
const CLEAR: f64 = 8.0;

/// Why a corner's reading stops short: it does not fit, or the call ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Halt {
    /// The flat face does not fit.
    No(NoFlatCorner),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The call was stopped.
    Stopped,
}

impl From<NoFlatCorner> for Halt {
    fn from(why: NoFlatCorner) -> Self {
        Self::No(why)
    }
}

impl From<Halt> for CornerError {
    fn from(h: Halt) -> Self {
        match h {
            // the corner was read as fitting when it was routed
            Halt::No(_) => Self::Shape,
            Halt::Exhausted(x) => Self::Exhausted(x),
            Halt::Stopped => Self::Stopped,
        }
    }
}

fn halted(e: SurfaceError, why: NoFlatCorner) -> Halt {
    match e {
        SurfaceError::Exhausted(x) => Halt::Exhausted(x),
        SurfaceError::Stopped => Halt::Stopped,
        _ => Halt::No(why),
    }
}

/// One chamfer at the corner.
#[derive(Debug, Clone)]
struct Side {
    edge: EdgeId,
    /// Its face off `T`.
    face: FaceId,
    /// Its rail on `T`, then on its side face.
    rails: [Curve; 2],
    /// Its section by the corner's plane, from `C` to its end on `Eu`'s line.
    rib: (Curve, Extent1d),
}

/// The corner read ([`read`]).
#[derive(Debug, Clone)]
pub(crate) struct Fits {
    top: FaceId,
    /// The cross chamfer, then the extended one.
    sides: [Side; 2],
    a: Point3,
    b: Point3,
    c: Point3,
    plane: Plane,
}

impl Fits {
    /// The points where `edge`'s rails end here, with the rails: on `T`, then on its side face.
    fn ends(&self, edge: EdgeId) -> Option<[(FaceId, &Curve, Point3); 2]> {
        let k = self.sides.iter().position(|s| s.edge == edge)?;
        let s = self.sides.get(k)?;
        let end = if k == 0 { self.b } else { self.a };
        Some([(self.top, &s.rails[0], self.c), (s.face, &s.rails[1], end)])
    }
}

/// The faces edge `e` lies between.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect())
}

/// Whether `corner` is one the flat face is asked at: a filling and a cutting chamfer and one
/// sharp edge.
fn asked(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let ([a, b], [eu]) = (corner.blended(), corner.others()) else {
        return Ok(false);
    };
    let chord = |e: EdgeId| {
        crate::corner::ask_of(plan, asks, e).is_some_and(|x| x.section == Section::Chord)
    };
    if !(chord(*a) && chord(*b))
        || crate::corner::bend_of(plan, *a) == crate::corner::bend_of(plan, *b)
    {
        return Ok(false);
    }
    let size = body.resolution().approx().mm();
    match crate::plan::character(body, *eu, size, budget, stop) {
        Ok(Character::Sharp(_)) => Ok(true),
        Err(crate::PlanError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(Halt::Stopped),
        Ok(Character::Smooth) | Err(_) => Ok(false),
    }
}

/// The corners the flat face is asked at whose two chamfers are parted, one in the asks
/// `lead` made first and one in those made on what they leave
/// (`overflow_first`): the flat face is made in one pass only.
///
/// # Errors
///
/// [`Halt::Exhausted`] and [`Halt::Stopped`].
pub(crate) fn parted(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    lead: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<VertexId>, Halt> {
    let leads = |e: EdgeId| {
        crate::corner::ask_of(plan, asks, e).is_some_and(|x| {
            lead.iter()
                .filter_map(|&i| asks.get(i))
                .any(|l| core::ptr::eq(l, x))
        })
    };
    let mut out = Vec::new();
    for c in plan.corners() {
        if matches!(c.blended(), [a, b] if leads(*a) != leads(*b))
            && asked(body, plan, asks, c, budget, stop)?
        {
            out.push(c.vertex());
        }
    }
    Ok(out)
}

/// Reads the corner (module docs), or says why the flat face does not fit it.
///
/// Work: the four rails, three crossings, the triangle's sections, and one closed-form or
/// certified crossing of the plane per edge of the three faces.
fn read(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fits, Halt> {
    let tol = res.approx().mm();
    let (v, shape) = (corner.vertex(), NoFlatCorner::Shape);
    let ([e0, e1], [eu]) = (corner.blended(), corner.others()) else {
        return Err(shape.into());
    };
    let edges = [*e0, *e1];
    for e in edges {
        if crate::corner::ask_of(plan, asks, e).is_none_or(|a| matches!(a.size, Size::Law(_))) {
            return Err(NoFlatCorner::Varying.into());
        }
    }
    let vp = body.vertex(v).ok_or(shape)?.point();
    let on = |e: EdgeId| run_faces(plan, e).map_err(|_| shape);
    let faces = [on(edges[0])?, on(edges[1])?];
    let top = faces[0]
        .iter()
        .copied()
        .find(|f| faces[1].contains(f))
        .ok_or(shape)?;
    let off = |k: usize| {
        faces
            .get(k)
            .and_then(|f| f.iter().copied().find(|&x| x != top))
            .ok_or(shape)
    };
    let side_faces = [off(0)?, off(1)?];
    let sharp = body.edge(*eu).ok_or(shape)?;
    let beside = faces_of(body, *eu);
    if side_faces[0] == side_faces[1] || !side_faces.iter().all(|f| beside.contains(f)) {
        return Err(shape.into());
    }
    if !side_faces
        .iter()
        .all(|&f| matches!(surface(body, f), Some(Surface::Plane(_))))
    {
        return Err(NoFlatCorner::SharpEdgeBends.into());
    }
    // Eu's line from V, and its length
    let EdgeShape::Curve { curve, interval } = sharp.shape() else {
        return Err(shape.into());
    };
    crate::flat::line_of(curve, *interval, tol).ok_or(NoFlatCorner::SharpEdgeBends)?;
    let far = match crate::runout::end_at(body, *eu, v).ok_or(shape)? {
        0 => curve.point(interval.max()),
        _ => curve.point(interval.min()),
    };
    let length = (far - vp).length();
    let along = (far - vp).normalized().ok_or(shape)?.as_vec();

    // the chamfers' surfaces and rails
    let mut read = Vec::with_capacity(2);
    for (edge, face) in edges.into_iter().zip(side_faces) {
        let r = rails(plan, edge, top, tol).map_err(|_| shape)?;
        let s = crate::runout::run_of(plan, edge)
            .and_then(|(run, _)| run.exact())
            .ok_or(shape)?
            .surface();
        if !matches!(
            s,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        ) {
            return Err(shape.into());
        }
        // the side rail across Eu's line, nearest V, by its way along Eu from V
        let hit = on_line(&r.on_wall.0, vp, along, tol)
            .into_iter()
            .map(|p| (p, (p - vp).dot(along)))
            .min_by(|x, y| x.1.abs().total_cmp(&y.1.abs()))
            .ok_or(NoFlatCorner::NoRoom)?;
        read.push((edge, face, s, [r.top.0, r.on_wall.0], hit));
    }
    let [x, y] = <[_; 2]>::try_from(read).map_err(|_| shape)?;
    let (cross, ext) = if x.4.1 > y.4.1 { (x, y) } else { (y, x) };
    if !(cross.4.1 > tol && ext.4.1 < -tol) {
        return Err(shape.into());
    }
    if cross.4.1 >= length - tol {
        return Err(NoFlatCorner::NoRoom.into());
    }
    // the pin's role rule (`cross_uses_convex_fillet`): the chamfer that ends on Eu bends the
    // other way from it, so the face has the material on its right side
    let bend = crate::corner::bend_of(plan, cross.0).ok_or(shape)?;
    if !against(body, *eu, bend, tol, budget, stop)? {
        return Err(shape.into());
    }
    let (b, a) = (cross.4.0, ext.4.0);
    let c = rail_crossing(body, top, [&cross.3[0], &ext.3[0]], vp, tol)?;

    // the triangle, and how flat it is
    let n = (b - a).cross(c - a);
    let longest = [(b - a), (c - a), (c - b)]
        .iter()
        .fold(0.0_f64, |m, d| m.max(d.length()));
    let height = n.length() / longest;
    if height.is_nan() || height <= CLEAR * tol {
        return Err(NoFlatCorner::NoRoom.into());
    }
    let plane = Plane::new(Frame::new(a, n, b - a).ok_or(shape)?);
    let (cs, es) = (cross.2.clone(), ext.2.clone());
    let rib_c = section(&cs, &plane, [c, b], res, budget, stop)?;
    let rib_e = section(&es, &plane, [c, a], res, budget, stop)?;
    let curved = |r: &(Curve, Extent1d)| !matches!(r.0, Curve::Line(_));
    match (curved(&rib_c), curved(&rib_e)) {
        (false, false) => {}
        (true, false) => inside_corner(&rib_c, [c, b, a])?,
        (false, true) => inside_corner(&rib_e, [c, a, b])?,
        (true, true) => return Err(shape.into()),
    }
    clear(
        body,
        corner,
        [top, cross.1, ext.1],
        &plane,
        [a, b, c],
        res,
        budget,
        stop,
    )?;
    let side = |x: (EdgeId, FaceId, Surface, [Curve; 2], _), rib| Side {
        edge: x.0,
        face: x.1,
        rails: x.3,
        rib,
    };
    Ok(Fits {
        top,
        sides: [side(cross, rib_c), side(ext, rib_e)],
        a,
        b,
        c,
        plane,
    })
}

/// Whether the sharp edge `eu` bends the other way from `bend`.
fn against(
    body: &Brep,
    eu: EdgeId,
    bend: Bend,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    match crate::plan::character(body, eu, size, budget, stop) {
        Ok(Character::Sharp(b)) => Ok(b != bend),
        Err(crate::PlanError::Exhausted(x)) => Err(Halt::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(Halt::Stopped),
        Ok(Character::Smooth) | Err(_) => Ok(false),
    }
}

/// Of the crossings found of two rails on the face `on`, the one nearest `near`; it is not
/// proved to be the only one. Each rail is a line or a circle, the curves themselves and not
/// their runs: a line against either, or two circles on a plane.
fn rail_crossing(
    body: &Brep,
    on: FaceId,
    [p, q]: [&Curve; 2],
    near: Point3,
    tol: f64,
) -> Result<Point3, Halt> {
    let shape = NoFlatCorner::Shape;
    let unit = |d: Vec3| {
        d.normalized()
            .map(scx_num::vector3d::UnitVec3::as_vec)
            .ok_or(shape)
    };
    let found = match (p, q) {
        (Curve::Line(l), other) | (other, Curve::Line(l)) => {
            on_line(other, l.origin(), unit(l.direction())?, tol)
        }
        _ => {
            let Some(Surface::Plane(t)) = surface(body, on) else {
                return Err(shape.into());
            };
            let frame = t.frame();
            let (Some(fp), Some(fq)) = (flat(p, frame, tol), flat(q, frame, tol)) else {
                return Err(shape.into());
            };
            crossings(fp, fq)
                .into_iter()
                .filter_map(|x| lift(p, fp, frame, x))
                .collect()
        }
    };
    found
        .into_iter()
        .min_by(|x, y| (*x - near).length().total_cmp(&(*y - near).length()))
        .ok_or_else(|| NoFlatCorner::NoRoom.into())
}

/// The section of the chamfer `s` by `plane` between `ends`, from the first to the second in
/// its interval's order or against it: a line on a plane chamfer, else the one closed-form
/// piece of the analytic section that holds both, under half a turn.
fn section(
    s: &Surface,
    plane: &Plane,
    ends: [Point3; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Extent1d), Halt> {
    let (tol, shape) = (res.approx().mm(), NoFlatCorner::Shape);
    if let Surface::Plane(_) = s {
        let line = scx_curve::Line::through(ends[0], ends[1]).map_err(|_| shape)?;
        return Ok((Curve::Line(line), Extent1d::new(0.0, 1.0).ok_or(shape)?));
    }
    let mut feet = [Point2::new(0.0, 0.0); 2];
    for (slot, p) in feet.iter_mut().zip(ends) {
        let foot = s
            .invert(p, None, None, budget, stop)
            .map_err(|e| halted(e, shape))?
            .into_foot();
        *slot = foot.at;
    }
    // the short way round the axis
    if let Some(period) = s.domain().u.period() {
        feet[1].x += period * ((feet[0].x - feet[1].x) / period).round();
    }
    let boxed = |[p, q]: [Point2; 2], grow: f64| {
        let (lo, hi) = (
            Point2::new(p.x.min(q.x), p.y.min(q.y)),
            Point2::new(p.x.max(q.x), p.y.max(q.y)),
        );
        let pad = Vec2::new(grow * (hi.x - lo.x) + 1e-9, grow * (hi.y - lo.y) + 1e-9);
        Extent2d::from_corners(lo - pad, hi + pad).ok_or(shape)
    };
    let f = plane.frame();
    let local = |p: Point3| {
        let d = p - f.origin();
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let (se, pe) = (boxed(feet, 0.25)?, boxed(ends.map(local), 1.0)?);
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        analytic::section_by_plane(s, &se, plane, &pe, res)
    else {
        return Err(shape.into());
    };
    let half = 0.5 * core::f64::consts::TAU;
    for piece in curves.into_iter().filter(|p| p.near <= Length::ZERO) {
        let curve = piece.curve;
        let mut at = [0.0; 2];
        let mut held = true;
        for (slot, p) in at.iter_mut().zip(ends) {
            match curve.invert(p, None) {
                Ok(i) if i.foot().distance <= tol => *slot = i.foot().at,
                _ => held = false,
            }
        }
        if !held {
            continue;
        }
        if let Some(period) = curve.domain().period() {
            at[1] += period * ((at[0] - at[1]) / period).round();
            if (at[1] - at[0]).abs() >= half {
                continue;
            }
        }
        if let Some(over) =
            Extent1d::new(at[0].min(at[1]), at[0].max(at[1])).filter(|x| x.length() > 0.0)
        {
            return Ok((curve, over));
        }
    }
    Err(shape.into())
}

/// Whether the curved section from `c` to `d`, a conic's arc under half a turn, meets the
/// triangle's other sides `c`-`o` and `d`-`o` only at its own ends. The arc lies in the triangle
/// of its chord and its two end tangents, so it does where each tangent leaves its end strictly
/// on the triangle's side of the other side there.
fn inside_corner((curve, over): &(Curve, Extent1d), [c, d, o]: [Point3; 3]) -> Result<(), Halt> {
    let no = NoFlatCorner::Shape;
    let out = |t: f64, sense: f64| {
        let side = if sense > 0.0 {
            Approach::Above
        } else {
            Approach::Below
        };
        curve
            .tangent_dir(t, side)
            .map(|x| x.as_vec() * sense)
            .ok_or(no)
    };
    let (lo, hi) = (out(over.min(), 1.0)?, out(over.max(), -1.0)?);
    let from_lo = (curve.point(over.min()) - c).length() <= (curve.point(over.max()) - c).length();
    let (at_c, at_d) = if from_lo { (lo, hi) } else { (hi, lo) };
    let n = (d - c).cross(o - c);
    let turns = |x: Vec3, y: Vec3| x.cross(y).dot(n) > 1e-9 * x.length() * y.length() * n.length();
    if turns(at_c, o - c) && turns(o - d, at_d) {
        Ok(())
    } else {
        Err(no.into())
    }
}

/// Whether no edge of the corner's three faces but those at the vertex crosses `plane` in the
/// straight triangle `t` grown by two tolerances; an edge in the plane counts as one that does.
///
/// It bounds no distance: an edge may pass near the triangle without crossing the plane there,
/// and a side of the face that is an arc may leave the straight triangle. What the made faces do to
/// each other is the finish's and the interference check's to find.
#[allow(clippy::too_many_arguments)]
fn clear(
    body: &Brep,
    corner: &Corner,
    faces: [FaceId; 3],
    plane: &Plane,
    t: [Point3; 3],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), Halt> {
    let (tol, blocked) = (res.approx().mm(), NoFlatCorner::NoRoom);
    let f = plane.frame();
    let local = |p: Point3| {
        let d = p - f.origin();
        Point2::new(d.dot(*f.x()), d.dot(*f.y()))
    };
    let [a, b, c] = t.map(local);
    let grow = Vec2::new(2.0 * tol, 2.0 * tol);
    let window = Extent2d::from_corners(
        Point2::new(a.x.min(b.x).min(c.x), a.y.min(b.y).min(c.y)) - grow,
        Point2::new(a.x.max(b.x).max(c.x), a.y.max(b.y).max(c.y)) + grow,
    )
    .ok_or(blocked)?;
    let s = Surface::Plane(*plane);
    // anticlockwise in the plane's frame: its z is (b - a) x (c - a)
    let within = |p: Point2| {
        [(a, b), (b, c), (c, a)].into_iter().all(|(x, y)| {
            let d = y - x;
            super::cross(d, p - x) >= -2.0 * tol * d.length()
        })
    };
    let mut seen: Vec<EdgeId> = Vec::new();
    for face in faces {
        for id in crate::on_edge::face_edges(body, face) {
            let e = body.edge(id).ok_or(blocked)?;
            if seen.contains(&id) || e.ends().contains(&corner.vertex()) {
                continue;
            }
            seen.push(id);
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            budget.charge(1).map_err(Halt::Exhausted)?;
            let hits = intersect_curve(curve, interval, &s, &window, res, budget, stop)
                .map_err(|e| halted(e, blocked))?;
            for h in hits {
                match h {
                    CurveSurfaceHit::Point { point, .. } if !within(local(point)) => {}
                    _ => return Err(blocked.into()),
                }
            }
        }
    }
    Ok(())
}

/// What [`settle`] decides beside the routes.
#[derive(Debug, Default)]
pub(crate) struct Settled {
    /// The corners the flat face is asked at and does not close, each with why.
    pub(crate) left: Vec<(VertexId, NoFlatCorner)>,
    /// The leaves (chain, run, leave) past the end a flat corner gives their rail: no part of
    /// the blend.
    pub(crate) past: Vec<(usize, usize, Leave)>,
}

/// The corners of `plan` the flat face is asked at, each with how it is built: routed to it
/// ([`CornerRoute::ChamferPair`], `routes` changed), or left as routed, with why.
///
/// Every corner is read on its own first. Then, from all of them together, so no answer depends
/// on the order of the picks: a chamfer between two corners needs its rails to end in order on
/// both faces ([`NoFlatCorner::NoRoom`]); a chamfer whose rail leaves its face before it ends is
/// built on its own, by the trim of blends of one bend ([`NoFlatCorner::Passes`],
/// [`off_the_face`]); and where chains joined at corners still hold one that is built in passes,
/// none of theirs is flat ([`NoFlatCorner::Passes`]), since a pass would part the two chamfers.
pub(crate) fn settle(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &mut [(VertexId, CornerRoute)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Settled, Halt> {
    let mut found: Vec<(VertexId, Result<Fits, NoFlatCorner>)> = Vec::new();
    for (corner, (v, route)) in plan.corners().iter().zip(routes.iter()) {
        if *route != CornerRoute::Built(CornerEvent::Mixed)
            || !asked(body, plan, asks, corner, budget, stop)?
        {
            continue;
        }
        let r = match read(body, plan, asks, corner, res, budget, stop) {
            Ok(fits) => Ok(fits),
            Err(Halt::No(why)) => Err(why),
            Err(h) => return Err(h),
        };
        found.push((*v, r));
    }
    if found.is_empty() {
        return Ok(Settled::default());
    }
    let mut crowded = Vec::new();
    for (v, r) in &found {
        if let Ok(fits) = r
            && !far_ends_clear(body, plan, *v, fits, &found, res.approx().mm())?
        {
            crowded.push(*v);
        }
    }
    for (v, r) in &mut found {
        if crowded.contains(v) {
            *r = Err(NoFlatCorner::NoRoom);
        }
    }
    let tol = res.approx().mm();
    let off: Vec<VertexId> = found
        .iter()
        .filter(|(_, r)| {
            r.as_ref()
                .is_ok_and(|f| off_the_face(body, plan, f, &found, tol))
        })
        .map(|(v, _)| *v)
        .collect();
    for (v, r) in &mut found {
        if off.contains(v) {
            *r = Err(NoFlatCorner::Passes);
        }
    }
    // the groups that still hold a corner built in passes
    let groups = crate::mixed_order::groups(plan);
    let group = |v: VertexId| {
        plan.corner(v)
            .and_then(|c| c.blended().first())
            .and_then(|&e| groups.iter().position(|g| g.contains(&e)))
    };
    let fits = |v: VertexId| found.iter().any(|(x, r)| *x == v && r.is_ok());
    let passed: Vec<usize> = routes
        .iter()
        .filter(|(v, r)| *r == CornerRoute::Built(CornerEvent::Mixed) && !fits(*v))
        .filter_map(|(v, _)| group(*v))
        .collect();
    for (v, r) in &mut found {
        if r.is_ok() && group(*v).is_none_or(|g| passed.contains(&g)) {
            *r = Err(NoFlatCorner::Passes);
        }
    }
    let mut left = Vec::new();
    let past = leaves(plan)
        .filter(|(_, r, l)| past_a_flat_end(body, r, l, &found, tol))
        .map(|((chain, run), _, l)| (chain, run, *l))
        .collect();
    for (v, r) in found {
        match r {
            Ok(f) => {
                if let Some((_, slot)) = routes.iter_mut().find(|(x, _)| *x == v) {
                    *slot = CornerRoute::ChamferPair {
                        edges: f.sides.map(|s| s.edge),
                    };
                }
            }
            Err(why) => left.push((v, why)),
        }
    }
    Ok(Settled { left, past })
}

/// The leaves of the plan's rails, each with its chain and run.
fn leaves(plan: &Plan) -> impl Iterator<Item = ((usize, usize), &Run, &Leave)> {
    plan.overflows().iter().filter_map(|o| {
        let Overflow::Leaves { chain, run, leave } = o else {
            return None;
        };
        let r = plan.chains().get(*chain)?.trace()?.runs().get(*run)?;
        Some(((*chain, *run), r, leave))
    })
}

/// Whether a rail of a chamfer of `fits` leaves its face where the chamfer is built: not past
/// the end a flat corner of `found` gives it, at either end of its edge.
fn off_the_face(
    body: &Brep,
    plan: &Plan,
    fits: &Fits,
    found: &[(VertexId, Result<Fits, NoFlatCorner>)],
    tol: f64,
) -> bool {
    leaves(plan).any(|(_, r, l)| {
        fits.sides.iter().any(|s| r.covers(s.edge)) && !past_a_flat_end(body, r, l, found, tol)
    })
}

/// Whether `leave` of `run` lies past the end that the flat corner at that end of the run's edge
/// gives the rail, `C`, `A` or `B`, by more than its own bound and a tolerance. The pin reads no
/// leave past an end of the edge as an overflow: the corner there trims the rail
/// (`FilletSolver::rails_fit_their_faces`, `leaves_past_an_end`). `A` may stand past the edge's
/// end, and `C` on either side of it, so it is the corner's own end that decides here.
fn past_a_flat_end(
    body: &Brep,
    run: &Run,
    leave: &Leave,
    found: &[(VertexId, Result<Fits, NoFlatCorner>)],
    tol: f64,
) -> bool {
    let read = || {
        // of a pair (row PF7118) its outer end, and the piece that ends there
        let link = run.along(body).ok()?;
        let v = link.ends(body).ok()?.get(leave.end()).copied()?;
        let e = link.at_end(leave.end());
        let (_, Ok(fits)) = found.iter().find(|(x, _)| *x == v)? else {
            return None;
        };
        let face = *run.faces().get(leave.rail())?;
        let (_, rail, end) = fits.ends(e)?.into_iter().find(|x| x.0 == face)?;
        let from = body.vertex(v)?.point();
        // away from the edge, along it at V
        let out = -crate::runout::leaving(body, e, v)?;
        let foot = |p: Point3| rail.invert(p, None).ok().map(|i| i.foot().at);
        let (at_v, at_end, at_leave) = (foot(from)?, foot(end)?, foot(leave.point())?);
        let way = rail.tangent_dir(at_v, Approach::Above)?.as_vec().dot(out);
        let sense = if way < 0.0 { -1.0 } else { 1.0 };
        let (mut to_end, mut to_leave) = ((at_end - at_v) * sense, (at_leave - at_v) * sense);
        if let Some(period) = rail.domain().period() {
            // the corner's end by the short way from V; the leave on the side of V's section it
            // was traced on, within a turn of it
            to_end -= period * (to_end / period).round();
            let (_, [first, last]) = link.curve(body).ok()?;
            let [lo, hi] = leave.t();
            let beyond = if leave.end() == 0 {
                lo.max(hi) <= first
            } else {
                lo.min(hi) >= last
            };
            to_leave = to_leave.rem_euclid(period) - if beyond { 0.0 } else { period };
        }
        let apart = (leave.point() - end).length();
        Some(to_leave > to_end && apart > leave.bound() + tol)
    };
    read().unwrap_or(false)
}

/// Whether each chamfer of `fits`, at `v`, has its rails end here before the corner at its far
/// vertex ends them, on both its faces: that corner's own flat face where it has one, else the
/// crossing with the next blend's rail on the face they share. A chamfer that only ends there is
/// held by the edges of its faces ([`clear`]).
fn far_ends_clear(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    fits: &Fits,
    found: &[(VertexId, Result<Fits, NoFlatCorner>)],
    tol: f64,
) -> Result<bool, Halt> {
    for s in &fits.sides {
        let ends = body.edge(s.edge).ok_or(NoFlatCorner::Shape)?.ends();
        let Some(w) = ends.into_iter().find(|&w| w != v) else {
            return Ok(false);
        };
        let (Some(vp), Some(wp)) = (body.vertex(v), body.vertex(w)) else {
            return Ok(false);
        };
        let Some(next) = plan.corner(w) else { continue };
        if next.blended().len() < 2 {
            continue;
        }
        let Some(here) = fits.ends(s.edge) else {
            return Ok(false);
        };
        let theirs = found.iter().find_map(|(x, r)| match r {
            Ok(f) if *x == w => f.ends(s.edge),
            _ => None,
        });
        for (face, rail, end) in here {
            let stop_at = if let Some(t) = &theirs {
                t.iter().find(|x| x.0 == face).map(|x| x.2)
            } else {
                let mut at = None;
                for &g in next.blended().iter().filter(|&&g| g != s.edge) {
                    if !run_faces(plan, g).is_ok_and(|f| f.contains(&face)) {
                        continue;
                    }
                    let Ok(r) = rails(plan, g, face, tol) else {
                        return Ok(false);
                    };
                    match rail_crossing(body, face, [rail, &r.top.0], wp.point(), tol) {
                        Ok(p) => at = Some(p),
                        Err(Halt::No(_)) => return Ok(false),
                        Err(h) => return Err(h),
                    }
                }
                at
            };
            let Some(stop_at) = stop_at else { continue };
            if !in_order(rail, [vp.point(), end, stop_at, wp.point()], tol) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether `rail` passes the feet of the second point and then the third going from the first's
/// to the last's, a tolerance or more apart.
fn in_order(rail: &Curve, at: [Point3; 4], tol: f64) -> bool {
    let mut t = [0.0; 4];
    for (slot, p) in t.iter_mut().zip(at) {
        let Ok(i) = rail.invert(p, None) else {
            return false;
        };
        *slot = i.foot().at;
    }
    if let Some(period) = rail.domain().period() {
        // each on the turn about the first
        let first = t[0];
        for x in &mut t {
            *x += period * ((first - *x) / period).round();
        }
    }
    let sense = if t[3] >= t[0] { 1.0 } else { -1.0 };
    (t[2] - t[1]) * sense > 0.0 && (rail.point(t[2]) - rail.point(t[1])).length() > tol
}

/// The faces of the chamfers of `asks` at every vertex where just a filling and a cutting one
/// meet, whatever other edges it has: a split may end there, and is not an edge of the solid.
///
/// # Errors
///
/// [`Halt::Exhausted`] and [`Halt::Stopped`].
pub(crate) fn faces_at(
    body: &Brep,
    asks: &[BlendAsk],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, Halt> {
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for a in asks.iter().filter(|a| a.section == Section::Chord) {
        for &e in &a.edges {
            for v in body.edge(e).map(scx_brep::Edge::ends).into_iter().flatten() {
                at.entry(v).or_default().push(e);
            }
        }
    }
    let mut out = BTreeSet::new();
    for meet in at.values() {
        let &[a, b] = meet.as_slice() else { continue };
        let mut bends = Vec::with_capacity(2);
        for e in [a, b] {
            match crate::plan::character(body, e, size, budget, stop) {
                Ok(Character::Sharp(bend)) => bends.push(bend),
                Err(crate::PlanError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
                Err(crate::PlanError::Stopped) => return Err(Halt::Stopped),
                Ok(Character::Smooth) | Err(_) => {}
            }
        }
        if matches!(bends.as_slice(), [p, q] if p != q) {
            out.extend(faces_of(body, a));
            out.extend(faces_of(body, b));
        }
    }
    Ok(out.into_iter().collect())
}

/// The NURBS faces at the corners the flat face is asked at that are proved planes
/// ([`crate::flat::proved_plane`]), where every face there is a plane or so proved: put on
/// their planes, the blend is read again on that body. This is geometry promotion: the caller
/// asks [`Cx::promotes`](scx_brep::op::Cx::promotes) first.
pub(crate) fn on_planes(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::flat::CornerFlats>, Halt> {
    let acc = scx_num::units::Accuracy::new(res.approx()).ok_or(NoFlatCorner::Shape)?;
    let (mut first, mut with) = (None, BTreeMap::new());
    for (corner, (v, route)) in plan.corners().iter().zip(routes) {
        if *route != CornerRoute::Built(CornerEvent::Mixed)
            || !asked(body, plan, asks, corner, budget, stop)?
        {
            continue;
        }
        let mut here = Vec::new();
        let mut planes = true;
        for &e in corner.blended().iter().chain(corner.others()) {
            for f in faces_of(body, e) {
                if !matches!(surface(body, f), Some(Surface::Nurbs(_)))
                    || here.iter().any(|(x, _)| *x == f)
                {
                    continue;
                }
                match crate::flat::proved_plane(body, f, acc, budget, stop) {
                    Ok(Some(p)) => here.push((f, Surface::Plane(p))),
                    Ok(None) => planes = false,
                    Err(crate::flat::Halt::Exhausted(x)) => return Err(Halt::Exhausted(x)),
                    Err(crate::flat::Halt::Stopped) => return Err(Halt::Stopped),
                }
            }
        }
        if planes && !here.is_empty() {
            first = first.or(Some(*v));
            with.extend(here);
        }
    }
    Ok(first.map(|vertex| crate::flat::CornerFlats {
        vertex,
        // the flat body's answer stands: its own reading decides the corner there
        replaces: true,
        with: with.into_iter().collect(),
        repairs: Vec::new(),
    }))
}

/// Builds the corner at `v` (module docs), routed to it by [`settle`]: the rails end at `C` on
/// `T` and at `A` and `B` on `Eu`'s line, each chamfer on its section by the corner's plane.
///
/// # Errors
///
/// [`CornerError::Shape`] where the corner does not read as it did when it was routed;
/// [`CornerError::Faces`], [`CornerError::Trim`] and [`CornerError::Pcurve`] where a face end,
/// a rail or a pcurve is not the corner's; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let tol = res.approx().mm();
    let at_v = plan.corner(v).ok_or(CornerError::Faces)?;
    // perf: the corner is read again here, once per flat corner, rather than carried
    let fits = read(body, plan, asks, at_v, res, budget, stop)?;
    let ends = ends_at(all, v);
    if ends.len() != 2 {
        return Err(CornerError::Faces);
    }
    let plane = Surface::Plane(fits.plane);
    let (mut ribs, mut like) = (Vec::with_capacity(2), None);
    for (slot, s) in fits.sides.iter().enumerate() {
        let mut mine = None;
        for &x in &ends {
            if face_at(all, x)?.covers(s.edge) {
                mine = Some(x);
            }
        }
        let x = mine.ok_or(CornerError::Faces)?;
        like = like.or(Some(x));
        let end = if slot == 0 { fits.b } else { fits.a };
        let f = face_at(all, x)?;
        let blend = f.surface.clone();
        for rail in &mut f.rails {
            let p = if rail.face == fits.top {
                fits.c
            } else if rail.face == s.face {
                end
            } else {
                return Err(CornerError::Faces);
            };
            trim_to(body, &blend, rail, x.2, p, res, tol, s.edge)?;
        }
        let (curve, over) = &s.rib;
        crate::corner::end_on(all, x, v, slot, curve, *over, &plane, res, &mut ribs)?;
    }
    let [cross, ext] = &fits.sides;
    let contact = scx_curve::Line::through(fits.a, fits.b).map_err(|_| CornerError::Shape)?;
    let curve = Curve::Line(contact);
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    let support = surface(body, ext.face).ok_or(CornerError::Faces)?;
    let on = |s: &Surface| pcurve_of(&curve, s, over, res).map_err(CornerError::Pcurve);
    let contacts = vec![Contact {
        face: ext.face,
        on_corner: on(&plane)?,
        on_face: on(support)?,
        curve: curve.clone(),
        over,
        on_face_stands: None,
    }];
    let alike = alike(body, v, &fits).ok_or(CornerError::Shape)?;
    let points = vec![
        (fits.b, vec![cross.face, ext.face]),
        (fits.a, vec![ext.face]),
        (fits.c, vec![fits.top]),
    ];
    Ok(Solved {
        shape: crate::made_corner::CornerShape::MixedFlatEnd,
        faces: vec![CornerFace {
            vertex: v,
            surface: plane,
            ribs,
            like: like.ok_or(CornerError::Faces)?,
            sides: SidesFrom::Stated { alike },
            contacts,
            seams: Vec::new(),
            pole: false,
        }],
        points,
    })
}

/// Whether the corner's plane and the extended chamfer's side face, both through `Eu`'s line,
/// have normals that leave the solid alike. Across that line the solid lies between the side
/// face, going off by `d`, and the corner's plane, going off by `c`: with `m` normal to the side
/// face, out of the solid, `(c . m) d - (c . d) m` is normal to the plane and out of it, at any
/// angle; with `m` turned round it is too. The side face turns by more than half a turn at `V`
/// (its rail ends past `V`), so on `Eu` it goes off away from its own chamfer's edge.
fn alike(body: &Brep, v: VertexId, fits: &Fits) -> Option<bool> {
    let ext = fits.sides.get(1)?;
    let x = (fits.b - fits.a).normalized()?.as_vec();
    let across = |w: Vec3| w - x * w.dot(x);
    let end = crate::runout::end_at(body, ext.edge, v)?;
    let d = -across(crate::cliff::leaving_at(body, ext.edge, v, end)?)
        .normalized()?
        .as_vec();
    let c = across(fits.c - fits.a).normalized()?.as_vec();
    let Surface::Plane(side) = surface(body, ext.face)? else {
        return None;
    };
    let normal = |p: &Plane| p.frame().z().as_vec();
    let m = normal(side);
    let out = d * c.dot(m) - m * c.dot(d);
    Some(out.dot(normal(&fits.plane)) > 0.0)
}
