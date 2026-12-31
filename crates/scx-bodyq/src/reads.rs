// Written for solidcorex. Apache-2.0.
//! The query and measure map's missing functions (research 74 §1.3, BW9): what a body can
//! be asked about an edge, a face or a point, as closed forms on `&Brep`.
//!
//! Every function takes the body by `&Brep`, charges its work to the caller's `Budget` and
//! polls the `Stop`, and answers with a typed error; none takes an `accept` or `tol`
//! parameter. The one length is coincidence: `scx_num::units::coincident` of the body's
//! resolution and the entity's accuracy, as `classify_point` reads it. The map from the
//! pin's functions to these and to the rest of the crate is the table in research 74's
//! BW9 section.
//!
//! | pin | here |
//! |---|---|
//! | `Query::edge_at(e, t)`: `None` for a traced curve | [`edge_at`]: every curve has a jet; a collapsed edge is refused |
//! | `Query::edge_distance(e, p, sag)`: a sampled polyline | [`edge_distance`]: the closed-form foot and both ends |
//! | `Query::face_uv(f, p, accept)`: `None` beyond `accept` | [`face_uv`]: the foot and its gap; the caller compares |
//! | `Query::face_normal(f, uv)`: `forward` flag | [`outward_normal`]: out of the material, by the regions |
//! | `query::face_normal_angle::normal_angle_interval` (#23138) | [`face_normal_angle`]: the sense by the regions; a whole tube is proved |
//! | `Query::face_contains`, `faces_at` | [`face_contains`], [`faces_at`] |
//! | `Query::faces_against` | [`faces_against`] |
//! | `closest_to_point` (`closest_to_members`) | [`closest_to_point`], with the proof stated |
//! | `closest_to_points` (#32523) | [`closest_to_points`] |
//! | `contact::classified_material` (#32523) | [`classified_material`], [`class_material`] |
//! | `contact::trim_segments` (#32523) | [`trim_segments`] of a use's [`UseGeom`] |
//! | `face_line_hits`, `face_line_nearest` | [`face_line_hits`], [`face_line_nearest`] |
//! | `rim_edges` | [`rim_edges`] |
//! | `turn_to_parallel`: a 1e-6 square test and 1e-9 along-axis test | [`turn_to_parallel`] against a [`Near`] |

use core::ops::ControlFlow;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, Face, FaceId, FaceRecord, FaceSide, LoopRecord, Region,
    UseGeom, UvSide,
};
use scx_curve::{Curve, Curve2, CurveError, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::bezier::{HomogeneousSpan, bezier_spans};
use scx_surface::{Contact, Surface, TurnedHit, Turns, intersect_curve, read_as};

use crate::classify::PointClass;
use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::{ABOVE, coincidence, edge_foot, face_foot, recorded, surface_foot, uv_rank};
use crate::reach::{Near, finite, finite_point, unit3};

fn face_of(body: &Brep, id: FaceId) -> Result<Face<'_>, BodyqError> {
    body.face(id)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(id),
        }))
}

fn no_edge(id: EdgeId) -> BodyqError {
    BodyqError::Refused(BodyqRefusal::NoEntity {
        entity: Entity::Edge(id),
    })
}

/// A point of an edge's curve and the curve's derivative there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgePoint {
    /// The point.
    pub point: Point3,
    /// The first derivative with respect to the curve's parameter (not unit; it points
    /// the way the parameter grows, which is from the edge's start to its end).
    pub tangent: Vec3,
}

/// The point and derivative of edge `edge`'s curve at parameter `t`. `t` is the curve's
/// own parameter, as in the edge's interval; a conic's is an angle in radians. A NURBS
/// curve's knot is read from above.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge (it has no curve), or a `t`
/// that is not finite.
pub fn edge_at(body: &Brep, edge: EdgeId, t: f64) -> Result<EdgePoint, BodyqError> {
    finite(t)?;
    let e = body.edge(edge).ok_or_else(|| no_edge(edge))?;
    let EdgeShape::Curve { curve, .. } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let jet = curve.jet::<1>(t, Approach::Above);
    Ok(EdgePoint {
        point: jet.point,
        tangent: jet.d[0],
    })
}

/// The point of an edge's curve nearest a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeClosest {
    /// The nearest point.
    pub point: Point3,
    /// Its parameter on the curve (an end vertex's is the interval's end it is at).
    pub parameter: f64,
    /// Its distance from the point.
    pub distance: Length,
}

fn closest_on(
    body: &Brep,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeClosest, BodyqError> {
    let e = body.edge(edge).ok_or_else(|| no_edge(edge))?;
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let mut best: Option<EdgeClosest> = None;
    let mut keep = |point: Point3, parameter: f64, d: f64| {
        if best.is_none_or(|b| d < b.distance.mm()) {
            best = Some(EdgeClosest {
                point,
                parameter,
                distance: Length::from_mm(d),
            });
        }
    };
    // The start vertex is at the interval's start, the end vertex at its end.
    keep(
        e.start().point(),
        interval.min(),
        e.start().point().distance(p),
    );
    keep(e.end().point(), interval.max(), e.end().point().distance(p));
    if let Some((t, q, d)) = edge_foot(e, p, budget, stop)? {
        keep(q, t, d);
    }
    best.ok_or(BodyqError::Defect(BodyqDefect::NoEdgeBox { edge }))
}

/// The point of edge `edge`'s curve over its interval nearest `p`, with its parameter.
/// One unit for the foot, plus one for an ellipse whose whole-curve foot is off
/// the arc. An outside parabola or hyperbola foot adds the point solver's
/// work. This search uses conic coordinates and scales its tolerance to
/// the query and nearer end. The returned point and distance still round
/// in the body's frame. A NURBS edge adds the span and search costs.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge or a `p` that is not finite;
/// Unsupported for a NURBS curve the inversion does not take or if the
/// open-conic solver cannot resolve the retained arc. Exhausted or Cancelled.
pub fn edge_closest_point(
    body: &Brep,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeClosest, BodyqError> {
    finite_point(p)?;
    closest_on(body, edge, p, budget, stop)
}

/// [`edge_closest_point`] on the curve alone: its ends are the curve's own points at the ends of
/// the edge's interval, and where the end vertices are stored says nothing. For a caller that
/// compares two edges by their curves, as the full check does. The same work.
///
/// # Errors
///
/// As [`edge_closest_point`].
pub fn edge_curve_closest_point(
    body: &Brep,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeClosest, BodyqError> {
    finite_point(p)?;
    let e = body.edge(edge).ok_or_else(|| no_edge(edge))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let (parameter, point, distance) = edge_foot(e, p, budget, stop)?.unwrap_or_else(|| {
        let [a, b] = [interval.min(), interval.max()].map(|t| {
            let q = curve.point(t);
            (t, q, q.distance(p))
        });
        if b.2 < a.2 { b } else { a }
    });
    Ok(EdgeClosest {
        point,
        parameter,
        distance: Length::from_mm(distance),
    })
}

/// The nearest point of edge `edge` to `p` for the members of a set: a collapsed edge is its
/// vertex.
fn edge_nearest(
    body: &Brep,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, f64), BodyqError> {
    let e = body.edge(edge).ok_or_else(|| no_edge(edge))?;
    if matches!(e.shape(), EdgeShape::Collapsed) {
        let q = e.start().point();
        return Ok((q, q.distance(p)));
    }
    let c = closest_on(body, edge, p, budget, stop)?;
    Ok((c.point, c.distance.mm()))
}

/// How far `p` is from edge `edge`: the least distance to its curve over its interval, the
/// foot and the two end vertices (a collapsed edge is its vertex). Work as
/// for [`edge_closest_point`].
///
/// # Errors
///
/// Refused for an edge the body does not have or a `p` that is not finite; Unsupported for a
/// NURBS curve the inversion does not take or if the open-conic solver cannot resolve the
/// retained arc of a parabola or hyperbola; Exhausted or Cancelled.
pub fn edge_distance(
    body: &Brep,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Length, BodyqError> {
    finite_point(p)?;
    edge_nearest(body, edge, p, budget, stop).map(|(_, d)| Length::from_mm(d))
}

/// The foot of a point on a face's surface, and where it lies against the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceUv {
    /// The foot's (u, v), placed in the face's uv box.
    pub uv: Point2,
    /// The foot.
    pub point: Point3,
    /// The distance from the point to the foot.
    pub gap: Length,
    /// Where the foot lies against the face's region: `None` when the face's boundary
    /// cannot say ([`Face::contains_uv`]).
    pub side: Option<UvSide>,
}

/// The nearest point of face `face`'s surface to `p`, its uv and where that lies against the
/// face. One unit of work.
///
/// # Errors
///
/// Refused for a face the body does not have or a `p` that is not finite; Unsupported for a
/// NURBS surface the inversion does not take; Exhausted or Cancelled.
pub fn face_uv(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceUv, BodyqError> {
    finite_point(p)?;
    let f = face_of(body, face)?;
    let foot = face_foot(f, p, budget, stop)?;
    Ok(FaceUv {
        uv: foot.uv,
        point: foot.point,
        gap: Length::from_mm(foot.distance),
        side: foot.side,
    })
}

/// The unit normal of face `face` at `uv`, out of its material: the natural normal when the
/// front side is air, its reverse when the front is solid. `None` where the surface has no
/// normal (a pole or an apex).
///
/// # Errors
///
/// Refused for a face the body does not have, a `uv` that is not finite, or a face with
/// material on both sides or neither ([`NoMaterialSide`](BodyqRefusal::NoMaterialSide)).
pub fn outward_normal(body: &Brep, face: FaceId, uv: Point2) -> Result<Option<Vec3>, BodyqError> {
    finite(uv.x)?;
    finite(uv.y)?;
    let f = face_of(body, face)?;
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front == back {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    let sign = if front { -1.0 } else { 1.0 };
    Ok(f.surface().normal(uv, ABOVE).map(|n| n.as_vec() * sign))
}

/// [`outward_normal`] at the nearest point of `face`'s surface to `p`: at [`face_uv`]'s uv.
///
/// perf: where that uv lies against the face's loops is not asked, which is the dear part at a
/// point on them, as a vertex is (row PF6562).
///
/// # Errors
///
/// As [`face_uv`] and [`outward_normal`].
pub fn outward_normal_near(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BodyqError> {
    finite_point(p)?;
    let (uv, _, _) = surface_foot(face_of(body, face)?, p, budget, stop)?;
    outward_normal(body, face, uv)
}

/// A proved interval `[lo, hi]` (radians, within `0..=PI`) of the angle between `direction`
/// and the normal out of face `face`'s material at every point of the face: the surface's
/// normal cones over the face's uv box less the pieces its trim proves outside
/// ([`Surface::normal_angle_over`], [`Face::side_of_cell`]), in the sense the regions give (as [`outward_normal`]). An upper end below a quarter turn makes the
/// projection along `direction` a local diffeomorphism on the face, not one to one (a
/// helical ramp is not).
///
/// `None` for a direction of no length, a face whose uv box is unbounded, or one with a
/// normal that vanishes on it (a cone's apex, a net's pole) or cannot be enclosed (a
/// procedural surface other than an exact net). A whole tube or sphere is proved, where the
/// pin's one cone over the face refuses it.
///
/// # Errors
///
/// Refused for a face the body does not have, a `direction` not finite, or a face with
/// material on both sides or neither; [`Exhausted`](BodyqError::Exhausted) and
/// [`Cancelled`](BodyqError::Cancelled) as the budget and stop say (one unit per piece).
pub fn face_normal_angle(
    body: &Brep,
    face: FaceId,
    direction: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, BodyqError> {
    for c in [direction.x, direction.y, direction.z] {
        finite(c)?;
    }
    let f = face_of(body, face)?;
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front == back {
        return Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { face }));
    }
    // the uv box holds the pcurves' enclosures, which may pass the face's own ends: at an end
    // square to the direction that would read as normals past it
    let Some(r) = f.uv_enclosure().or_else(|| f.uv_box()) else {
        return Ok(None);
    };
    // the angle to the reversed normal is the angle to the reversed direction: exact
    let d = if front { -direction } else { direction };
    let mut outside = |cell| f.side_of_cell(cell) == Some(UvSide::Outside);
    f.surface()
        .normal_angle_over(r, d, &mut outside, budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face))
}

/// Whether `p` is on face `face`: within coincidence of its surface and inside its loops, or
/// within coincidence of one of its edges (a face holds its own edges). A foot the face's
/// boundary cannot place (`side` is `None`) counts only by its edges.
///
/// # Errors
///
/// As [`face_uv`].
pub fn face_contains(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let f = face_uv(body, face, p, budget, stop)?;
    on_face(body, face, p, &f, budget, stop)
}

/// [`face_contains`] for a caller that pays for all of it or may stop it: the face's region
/// ([`Face::read_region_within`]), the look for the side at the foot's own uv
/// ([`Face::contains_uv_by`]) and the list of the edges too, each step before it is made. The answer is
/// the same.
///
/// # Errors
///
/// As [`face_contains`].
pub fn face_contains_paid(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    finite_point(p)?;
    let f = face_of(body, face)?;
    f.read_region_within(budget, stop).map_err(|e| match e {
        CurveError::Exhausted(x) => BodyqError::of_budget(x),
        CurveError::Stopped => BodyqError::Cancelled,
        _ => BodyqError::Defect(BodyqDefect::NoUvBox { face }),
    })?;
    let (uv, _, gap) = surface_foot(f, p, budget, stop)?;
    if gap > coincidence(body, f.accuracy()) {
        return Ok(false);
    }
    let mut pay = |units: u64| -> Result<(), BodyqError> {
        budget.charge(units)?;
        #[cfg(test)]
        tests::sets_the_stop(stop, budget.used());
        Ok(stop.check()?)
    };
    if f.contains_uv_by(uv, &mut pay)? == Some(UvSide::Inside) {
        return Ok(true);
    }
    let mut edges = Vec::new();
    for l in &f.record().loops {
        pay(1)?;
        for uses in l.uses.chunks(1024) {
            pay(uses.len().div_ceil(16) as u64)?;
            edges.extend(uses.iter().map(|u| u.edge));
        }
    }
    on_edges(body, edges, p, budget, stop)
}

/// [`face_contains`] with the loops at the positions `left_out` of face `face`'s loops left
/// out (the pin's `face_holds_except`, #29090): `p` within coincidence of the surface and
/// inside the region the other loops bound, or within coincidence of one of their edges. A
/// weld's toe over a hole of its face is on the face with the hole's loop left out. With
/// none left out, exactly [`face_contains`]; with every loop left out, the whole surface.
///
/// One unit of work for the foot, one per edge read.
///
/// # Errors
///
/// As [`face_uv`].
pub fn face_contains_except(
    body: &Brep,
    face: FaceId,
    p: Point3,
    left_out: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let foot = face_uv(body, face, p, budget, stop)?;
    let f = face_of(body, face)?;
    let rec = f.record();
    if left_out.is_empty() || !(0..rec.loops.len()).any(|i| left_out.contains(&i)) {
        return on_face(body, face, p, &foot, budget, stop);
    }
    if foot.gap.mm() > coincidence(body, f.accuracy()) {
        return Ok(false);
    }
    let kept: Vec<LoopRecord> = rec
        .loops
        .iter()
        .enumerate()
        .filter(|(i, _)| !left_out.contains(i))
        .map(|(_, l)| l.clone())
        .collect();
    if kept.is_empty() {
        return Ok(true);
    }
    // perf: the kept loops' boundary is enclosed afresh each call (a record in no body keeps
    // no cells), as `point_within_face_outline`'s outline; asked only for a point off the
    // face with all its loops.
    let region = FaceRecord::new(rec.surface.clone(), rec.sides, kept);
    if region.contains_uv(foot.uv) == Some(UvSide::Inside) {
        return Ok(true);
    }
    on_loop_edges(body, &region.loops, p, budget, stop)
}

/// Whether `p` lies inside face `face`, away from its boundary: within coincidence of its
/// surface, inside its loops and not within coincidence of any of its edges. The pin's
/// `point_3d_classify` answering `PointClassType::Face` (not on an edge or a vertex, not off
/// the face), as `blend_corner::end_face_mitre`'s `inside_face` reads it. One unit of work for
/// the foot, one per edge read.
///
/// # Errors
///
/// As [`face_uv`].
pub fn face_interior(
    body: &Brep,
    face: FaceId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let foot = face_uv(body, face, p, budget, stop)?;
    let f = face_of(body, face)?;
    if foot.gap.mm() > coincidence(body, f.accuracy()) || foot.side != Some(UvSide::Inside) {
        return Ok(false);
    }
    Ok(!on_loop_edges(body, &f.record().loops, p, budget, stop)?)
}

/// The foot of `p` on face `face`'s surface, when `p` lies within `tolerance` of the surface
/// inside the face's outer boundary or on it, else `None`: [`face_contains`] against the
/// outer loop alone, so a point over an opening an inner loop cuts (the mouth of a bore or a
/// pocket) passes and one past the face's edge (in the notch of an L-shaped face) does not.
/// The pin's `point_within_face_outline` (`query::face::p1`, PF1478). A face with no outer
/// loop (holes in the whole domain: a band round a cylinder, a sphere with a hole) has no
/// outline of its own and is read against all its loops, as [`face_contains`]; the pin reads
/// its first loop there.
///
/// On the boundary is within coincidence of an outer edge (a face holds its own edges), as
/// [`face_contains`] reads it. One unit of work for the foot, one per outer edge read.
///
/// # Errors
///
/// As [`face_uv`]; refused for a `tolerance` that is not finite and positive.
pub fn point_within_face_outline(
    body: &Brep,
    face: FaceId,
    p: Point3,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BodyqError> {
    let tol = finite(tolerance.mm())?;
    if tol <= 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let foot = face_uv(body, face, p, budget, stop)?;
    if foot.gap.mm() > tol {
        return Ok(None);
    }
    let f = face_of(body, face)?;
    let rec = f.record();
    let outer = rec
        .loops
        .first()
        .filter(|l| rec.loops.len() > 1 && l.is_outer(&rec.surface) == Some(true));
    let (side, bounds) = match outer {
        Some(outer) => {
            // perf: the outline's boundary is enclosed afresh each call (a record of one
            // loop keeps no cells): one loop's pcurves, no more than the face's own first read.
            let outline = FaceRecord::new(rec.surface.clone(), rec.sides, vec![outer.clone()]);
            (outline.contains_uv(foot.uv), std::slice::from_ref(outer))
        }
        None => (foot.side, rec.loops.as_slice()),
    };
    if side == Some(UvSide::Inside) {
        return Ok(Some(foot.point));
    }
    let on = on_loop_edges(body, bounds, foot.point, budget, stop)?;
    Ok(on.then_some(foot.point))
}

/// The foot of `p` on face `face`'s surface, when `p` lies on the face within `tolerance`:
/// the foot within `tolerance` of `p` and inside the face's loops, or on one of its edges
/// (within that edge's coincidence, a face holds its own edges), else `None`. The pin's
/// `point_on_face` (`query::face::p1`), which classifies the dropped point against the face's
/// own trim loops and takes a point on the face, an edge or a vertex. A foot that the loops'
/// enclosures prove a rounding error outside its boundary (a straight boundary charted a few
/// `1e-16` off the seam its foot lands on) is on the face by its edge, as the pin's edge class
/// takes it, where [`FaceUv::side`] alone would call it outside. [`point_within_face_outline`]
/// reads the outer loop alone.
///
/// One unit of work for the foot, one per edge read.
///
/// # Errors
///
/// As [`face_uv`]; refused for a `tolerance` that is not finite and positive.
pub fn point_on_face(
    body: &Brep,
    face: FaceId,
    p: Point3,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BodyqError> {
    let tol = finite(tolerance.mm())?;
    if tol <= 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let foot = face_uv(body, face, p, budget, stop)?;
    if foot.gap.mm() > tol {
        return Ok(None);
    }
    if foot.side == Some(UvSide::Inside) {
        return Ok(Some(foot.point));
    }
    let f = face_of(body, face)?;
    let on = on_loop_edges(body, &f.record().loops, foot.point, budget, stop)?;
    Ok(on.then_some(foot.point))
}

fn on_face(
    body: &Brep,
    face: FaceId,
    p: Point3,
    foot: &FaceUv,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let f = face_of(body, face)?;
    if foot.gap.mm() > coincidence(body, f.accuracy()) {
        return Ok(false);
    }
    if foot.side == Some(UvSide::Inside) {
        return Ok(true);
    }
    on_loop_edges(body, &f.record().loops, p, budget, stop)
}

/// Whether `p` is within coincidence of an edge of `loops`.
fn on_loop_edges(
    body: &Brep,
    loops: &[LoopRecord],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let edges = loops.iter().flat_map(|l| &l.uses).map(|u| u.edge).collect();
    on_edges(body, edges, p, budget, stop)
}

/// Whether `p` is within coincidence of one of `edges`, in the order of their ids.
fn on_edges(
    body: &Brep,
    mut edges: Vec<EdgeId>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    edges.sort_unstable();
    edges.dedup();
    for id in edges {
        stop.check()?;
        let Some(e) = body.edge(id) else { continue };
        let (_, d) = edge_nearest(body, id, p, budget, stop)?;
        if d <= coincidence(body, recorded(e.accuracy())) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces `p` lies on ([`face_contains`]), nearest first (ties by id), each with how far
/// `p` is from its surface. Only faces whose box holds `p` are read.
///
/// # Errors
///
/// As [`face_uv`] for the faces read.
pub fn faces_at(
    body: &Brep,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Length, FaceId)>, BodyqError> {
    finite_point(p)?;
    let Some(at) = Extent3d::from_point(p) else {
        return Ok(Vec::new());
    };
    let mut out: Vec<(Length, FaceId)> = Vec::new();
    for f in body.faces_meeting(at) {
        stop.check()?;
        if f.bounding_box().is_some_and(|b| !b.contains_point(p, 0.0)) {
            continue;
        }
        let foot = face_uv(body, f.id(), p, budget, stop)?;
        if on_face(body, f.id(), p, &foot, budget, stop)? {
            out.push((foot.gap, f.id()));
        }
    }
    out.sort_by(|a, b| a.0.mm().total_cmp(&b.0.mm()).then(a.1.cmp(&b.1)));
    Ok(out)
}

/// The faces that face against the curves `samples` lie on, in id order. A sample is a point
/// on a curve and its direction there; a face through it is meant to face along that
/// direction crossed with `normal` (as an extruded sheet's walls face, out of a region whose
/// outer loop runs counter-clockwise about `normal`). Each face a sample lies on
/// ([`faces_at`]) is judged there by its normal ([`face_normal_at`](crate::face_normal_at)):
/// out of the material, and a sheet's face (neither side solid) by its own upward side, as the
/// pin's `Query::faces_against` reads a sheet face's forward normal (KC-21: SolidCraft turns
/// a sheet's faces by this). A face's judgements are summed, and a face whose sum is below
/// zero faces against them. A sample whose direction runs along `normal`, a face with no
/// normal or solid on both sides there, and a face no sample lies on say nothing.
///
/// # Errors
///
/// Refused for a `normal` or sample that is not finite or a `normal` of no length; those of
/// [`faces_at`] and [`face_normal_at`](crate::face_normal_at).
pub fn faces_against(
    body: &Brep,
    normal: Vec3,
    samples: &[(Point3, Vec3)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, BodyqError> {
    let normal = unit3(normal)?;
    let mut votes: BTreeMap<FaceId, f64> = BTreeMap::new();
    for &(p, d) in samples {
        finite_point(p)?;
        if !d.is_finite() {
            return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
        }
        let Some((_, want)) = d.cross(normal).length_and_unit() else {
            continue;
        };
        let want = want.as_vec();
        for (_, f) in faces_at(body, p, budget, stop)? {
            match crate::measure::face_normal_at(body, f, p, budget, stop) {
                Ok(Some(n)) => *votes.entry(f).or_insert(0.0) += n.dot(want),
                Ok(None) | Err(BodyqError::Refused(BodyqRefusal::NoMaterialSide { .. })) => {}
                Err(e) => return Err(e),
            }
        }
    }
    Ok(votes
        .into_iter()
        .filter(|&(_, v)| v < 0.0)
        .map(|(f, _)| f)
        .collect())
}

/// The nearest point of a set of faces and edges to a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nearest {
    /// The member (a face or an edge of those asked for) it lies on.
    pub member: Entity,
    /// The point.
    pub point: Point3,
    /// Its distance from the point.
    pub distance: Length,
    /// Whether `distance` is the least over every member asked for, not only over `member`. A
    /// member's own distance is exact for an edge and for a face whose foot is inside it or
    /// that is a plane; a face of another kind whose foot lies outside it gives its boundary's
    /// nearest point, an upper bound (it may have a nearer interior point at another local
    /// minimum of the distance). So the least is exact only where its member's is and every
    /// member with an upper bound only is proved no nearer by its box (t2 zzFW: an exact 3
    /// from a plane is not the body's distance while a trimmed face's 7.2 may really be 1).
    pub exact: bool,
}

/// The member of `faces` and `edges` nearest `p`, with the point on it, or `None` for no
/// members. A face's nearest point is its surface's foot when that lies inside the face,
/// else the nearest point of its boundary edges. Ties go to the lower entity (faces after
/// edges; lower id first).
///
/// # Errors
///
/// Refused for a face or edge the body does not have or a `p` that is not finite;
/// Unsupported for a NURBS member the inversion does not take, unless it is a face that lies
/// farther than the nearest member, which is not needed; Exhausted or Cancelled.
///
/// Work: that of the members measured and, where the faces are three or more, a unit for each
/// face's box and one for each box a search looks at.
pub fn closest_to_point(
    body: &Brep,
    faces: &[FaceId],
    edges: &[EdgeId],
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Nearest>, BodyqError> {
    finite_point(p)?;
    let edges: BTreeSet<EdgeId> = edges.iter().copied().collect();
    nearest_of(
        body,
        &Boxed::new(body, faces, budget, stop)?,
        &edges,
        p,
        budget,
        stop,
    )
}

/// Faces to measure points against, each once, in a tree of their boxes.
struct Boxed {
    /// The faces in the tree, by id.
    faces: Vec<FaceId>,
    /// Their boxes, in the same order: each holds every place the face can answer with
    /// ([`Face::box_with_rim`]).
    boxes: Vec<Extent3d>,
    tree: BoxTree<Extent3d>,
    /// The faces measured for every point, by id: those with no box (they reach infinity), and
    /// all of them where they are one or two.
    always: Vec<FaceId>,
}

impl Boxed {
    /// Each face's box costs one unit; one or two faces need none. Refused for a face the body
    /// does not have; Exhausted or Cancelled.
    fn new(
        body: &Brep,
        faces: &[FaceId],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BodyqError> {
        let ids: BTreeSet<FaceId> = faces.iter().copied().collect();
        let (mut boxed, mut boxes, mut always) = (Vec::new(), Vec::new(), Vec::new());
        // perf: there is little to leave out of two faces, and their boxes are not free.
        let few = ids.len() <= 2;
        for id in ids {
            stop.check()?;
            let f = face_of(body, id)?;
            if few {
                always.push(id);
                continue;
            }
            budget.charge(1)?;
            // perf: a body asked for the first time makes its edges' boxes here (10 us for six
            // faces, 15 for ten), more than a first question saves on up to twelve faces: a query
            // asked once of a small body pays it, and one or two more questions gain it back.
            if let Some(b) = f.box_with_rim() {
                boxed.push(id);
                boxes.push(b);
            } else {
                always.push(id);
            }
        }
        let tree = BoxTree::new(&boxes);
        // set while the tree was built, with no point after it to see it
        stop.check()?;
        Ok(Self {
            faces: boxed,
            tree,
            boxes,
            always,
        })
    }

    /// The place in `faces` of the face whose box is nearest `p`, by the boxes alone.
    fn nearest_box(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, BodyqError> {
        let mut best: Option<(f64, usize)> = None;
        let walked = self.tree.visit_pruned(
            &mut best,
            |l, r| r.min_distance_to_point(p) < l.min_distance_to_point(p),
            |best, bx| {
                box_test(budget, stop)?;
                ControlFlow::Continue(
                    best.is_none_or(|(least, _)| bx.min_distance_to_point(p) < least),
                )
            },
            |best, i| {
                if let Some(bx) = self.boxes.get(i) {
                    *best = Some((bx.min_distance_to_point(p), i));
                }
                ControlFlow::Continue(())
            },
        );
        match walked {
            ControlFlow::Continue(()) => Ok(best.map(|(_, i)| i)),
            ControlFlow::Break(e) => Err(e),
        }
    }
}

/// One box of the tree's walk tested: one unit.
fn box_test(budget: &mut Budget, stop: &Stop) -> ControlFlow<BodyqError> {
    let done = stop
        .check()
        .map_err(BodyqError::from)
        .and_then(|()| budget.charge(1).map_err(BodyqError::of_budget));
    match done {
        Ok(()) => ControlFlow::Continue(()),
        Err(e) => ControlFlow::Break(e),
    }
}

/// What a search for the nearest member has so far.
#[derive(Default)]
struct Search {
    best: Option<Nearest>,
    /// The boxes of the members whose own distance is an upper bound only.
    open: Vec<Option<Extent3d>>,
    /// The faces the method cannot measure, and why.
    failed: Vec<(FaceId, BodyqError)>,
}

impl Search {
    /// Keeps `c` where it is nearer than the best so far, or as near and first in the order of
    /// the members (edges, then faces, by id), whichever was measured first.
    fn keep(&mut self, c: Nearest) {
        let rank = |m: Entity| (matches!(m, Entity::Face(_)), m);
        if self.best.is_none_or(|b| {
            let (new, old) = (c.distance.mm(), b.distance.mm());
            new < old || (new == old && rank(c.member) < rank(b.member))
        }) {
            self.best = Some(c);
        }
    }

    /// Whether what lies in `bx` is farther from `p` than the best so far (the box holds a face;
    /// its distance is rounded, so by a margin).
    fn past(&self, bx: Extent3d, p: Point3) -> bool {
        let gap = bx.min_distance_to_point(p) * (1.0 - scx_num::certified::gamma(8));
        self.best.is_some_and(|b| gap > b.distance.mm())
    }

    /// Whether a face whose every answer is in `bx` can neither win nor tie, as it would be
    /// measured: far from the origin a measured distance rounds by the size of the coordinates.
    fn leaves_out(&self, bx: Extent3d, p: Point3) -> bool {
        let ends = [bx.min(), bx.max(), p].map(Point3::to_array);
        let most = ends.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
        let gap = bx.min_distance_to_point(p) * (1.0 - scx_num::certified::gamma(8));
        let least = gap - most * scx_num::certified::gamma(64);
        self.best.is_some_and(|b| least > b.distance.mm())
    }

    /// Measures face `id`. That the method cannot is kept for the end ([`Self::failure`]); any
    /// other error ends the search ([`Self::defer`]).
    fn measure(
        &mut self,
        body: &Brep,
        id: FaceId,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BodyqError> {
        let measured = measure_face(body, id, p, self, budget, stop);
        self.defer(id, measured)
    }

    /// Keeps an Unsupported of face `id` for the end: a nearer face can make it needless. A
    /// defect is a bug whichever face wins, so it is an error at once, as for an edge; so are a
    /// refusal, a spent budget and a stop.
    fn defer(&mut self, id: FaceId, measured: Result<(), BodyqError>) -> Result<(), BodyqError> {
        match measured {
            Err(e @ BodyqError::Unsupported(_)) => {
                self.failed.push((id, e));
                Ok(())
            }
            other => other,
        }
    }

    /// Why the search has no answer: the failure of the first face, by id, that the method cannot
    /// measure and whose box, `box_of` it, does not leave it out. Asked at the end, so it does
    /// not depend on the order the faces were met in: a face left out by the last best was no
    /// nearer, and one that is not was met whatever the order.
    fn failure(
        &self,
        p: Point3,
        box_of: impl Fn(FaceId) -> Option<Extent3d>,
    ) -> Option<BodyqError> {
        self.failed
            .iter()
            .filter(|(id, _)| box_of(*id).is_none_or(|bx| !self.leaves_out(bx, p)))
            .min_by_key(|(id, _)| *id)
            .map(|(_, e)| *e)
    }
}

/// [`closest_to_point`] of a finite `p`. A face whose box is farther than a member already
/// measured is not measured: it is no nearer, and it leaves the least distance exact
/// ([`Nearest::exact`]).
fn nearest_of(
    body: &Brep,
    faces: &Boxed,
    edges: &BTreeSet<EdgeId>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Nearest>, BodyqError> {
    let mut search = Search::default();
    for &id in edges {
        stop.check()?;
        let (point, d) = edge_nearest(body, id, p, budget, stop)?;
        search.keep(Nearest {
            member: Entity::Edge(id),
            point,
            distance: Length::from_mm(d),
            exact: true,
        });
    }
    for &id in &faces.always {
        search.measure(body, id, p, budget, stop)?;
    }
    // The face with the nearest box first: it mostly rules out the others. An edge can be nearer
    // than every box: then no face is measured.
    let first = faces.nearest_box(p, budget, stop)?;
    if let Some((&id, &bx)) = first.and_then(|i| faces.faces.get(i).zip(faces.boxes.get(i)))
        && !search.leaves_out(bx, p)
    {
        search.measure(body, id, p, budget, stop)?;
    }
    let walked = faces.tree.visit_pruned(
        &mut (&mut search, budget),
        |l, r| r.min_distance_to_point(p) < l.min_distance_to_point(p),
        |(search, budget), bx| {
            box_test(budget, stop)?;
            ControlFlow::Continue(!search.leaves_out(*bx, p))
        },
        |(search, budget), i| match faces.faces.get(i) {
            Some(&id) if Some(i) != first => match search.measure(body, id, p, budget, stop) {
                Ok(()) => ControlFlow::Continue(()),
                Err(e) => ControlFlow::Break(e),
            },
            _ => ControlFlow::Continue(()),
        },
    );
    if let ControlFlow::Break(e) = walked {
        return Err(e);
    }
    let box_of = |id| body.face(id).and_then(Face::box_with_rim);
    if let Some(e) = search.failure(p, box_of) {
        return Err(e);
    }
    // A member with an upper bound only is no nearer than the least where its box is farther.
    let proved = search
        .open
        .iter()
        .all(|bx| bx.is_some_and(|bx| search.past(bx, p)));
    Ok(search.best.map(|b| Nearest {
        exact: b.exact && proved,
        ..b
    }))
}

/// Measures `p` against face `id`: its surface's foot where that is inside the face, else the
/// nearest point of its boundary.
fn measure_face(
    body: &Brep,
    id: FaceId,
    p: Point3,
    search: &mut Search,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BodyqError> {
    stop.check()?;
    let f = face_of(body, id)?;
    let foot = face_uv(body, id, p, budget, stop)?;
    if foot.side == Some(UvSide::Inside) {
        search.keep(Nearest {
            member: Entity::Face(id),
            point: foot.point,
            distance: foot.gap,
            exact: true,
        });
        return Ok(());
    }
    // The foot is off the face, or the face cannot say: the nearest boundary point.
    let mut loop_edges: Vec<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
    loop_edges.sort_unstable();
    loop_edges.dedup();
    let mut near: Option<(Point3, f64)> = None;
    for e in loop_edges {
        let (q, d) = edge_nearest(body, e, p, budget, stop)?;
        if near.is_none_or(|(_, b)| d < b) {
            near = Some((q, d));
        }
    }
    let exact = foot.side.is_some() && matches!(f.surface(), Surface::Plane(_));
    if !exact {
        search.open.push(f.bounding_box());
    }
    if let Some((point, d)) = near {
        search.keep(Nearest {
            member: Entity::Face(id),
            point,
            distance: Length::from_mm(d),
            exact,
        });
    }
    Ok(())
}

/// [`closest_to_point`] of each of `points` against the faces `faces`, in order (the pin's
/// `closest_to_points`, #32523): the faces are checked, and their boxes put in a tree, once for
/// all the points. Each point has its own answer: a refusal of its own (a point that is not
/// finite), a member the method does not take or a defect is that point's and leaves the others measured. A spent budget or a
/// stop is never a point's: it ends the call at the point it comes at, and no later point is
/// measured. `Ok(None)` for a point when `faces` is empty.
///
/// # Errors
///
/// Refused for a face the body does not have; Exhausted or Cancelled.
pub fn closest_to_points(
    body: &Brep,
    faces: &[FaceId],
    points: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Result<Option<Nearest>, BodyqError>>, BodyqError> {
    let (faces, edges) = (Boxed::new(body, faces, budget, stop)?, BTreeSet::new());
    let mut found = Vec::with_capacity(points.len());
    for &p in points {
        let one = finite_point(p).and_then(|_| nearest_of(body, &faces, &edges, p, budget, stop));
        match one {
            // (a stop is the caller's, not this point's: the points after it are not measured)
            Err(e @ (BodyqError::Exhausted { .. } | BodyqError::Cancelled)) => return Err(e),
            one => found.push(one),
        }
    }
    Ok(found)
}

/// Whether a point of class `class` is in the material of `body`: `Some(true)` in a solid
/// region, `Some(false)` in a void or outside, `None` on the boundary.
#[must_use]
pub fn class_material(body: &Brep, class: PointClass) -> Option<bool> {
    match class {
        PointClass::In(r) => Some(body.region(r).is_some_and(Region::is_solid)),
        PointClass::On(_) => None,
    }
}

/// Whether a point of this classification is in the material of `body`; `None` on its boundary
/// and for a classification that could not answer (refused, unsupported, a defect): the pin's
/// `classified_material` (#32523), which reads a failed classification as undecided, never as a
/// side. A spent budget or a stop is the caller's.
///
/// # Errors
///
/// Exhausted or Cancelled, as the classification was.
pub fn classified_material(
    body: &Brep,
    class: Result<PointClass, BodyqError>,
) -> Result<Option<bool>, BodyqError> {
    match class {
        Ok(class) => Ok(class_material(body, class)),
        Err(e @ (BodyqError::Exhausted { .. } | BodyqError::Cancelled)) => Err(e),
        // (undecided: the pin's answer for a classification that failed)
        Err(_) => Ok(None),
    }
}

/// The homogeneous control points of each Bézier span of a use's uv trim, in order along its
/// interval, each with a bound of how far the trim may be from the span, per coordinate (the
/// pin's `trim_segments` and `nurb_segments`, #32523): its pcurve's NURBS form over the edge's
/// interval ([`scx_curve::Curve2::nurbs_over`]) cut at every knot, the bound 0; an angle wave
/// (a plane's oblique section of a cylinder, which the pin's pcurve is a rational curve of)
/// as its exact rational form, per arc a cubic ([`scx_curve::AngleWave2::rational_spans`]),
/// the bound its rounding's. A collapsed edge's use is its point, one span of no length. `None`
/// for a pcurve with no such form, or a span whose weights are not positive or whose values
/// are not finite (no hull).
#[must_use]
pub fn trim_segments(geom: &UseGeom) -> Option<Vec<(HomogeneousSpan<2>, f64)>> {
    let spans: Vec<(HomogeneousSpan<2>, f64)> = match geom {
        UseGeom::Pcurve {
            curve: Curve2::AngleWave(w),
            interval,
        } => {
            let (spans, error) = w.rational_spans(interval.min(), interval.max())?;
            spans.into_iter().map(|s| (s, error)).collect()
        }
        UseGeom::Pcurve { curve, interval } => bezier_spans(&curve.nurbs_over(*interval)?)?
            .into_iter()
            .map(|s| (s, 0.0))
            .collect(),
        UseGeom::Point(p) => vec![(vec![(p.to_array(), 1.0); 2], 0.0)],
    };
    spans
        .iter()
        .flat_map(|(s, _)| s)
        .all(|(q, w)| *w > 0.0 && w.is_finite() && q.iter().all(|v| v.is_finite()))
        .then_some(spans)
}

/// A place a line meets a face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineHit {
    /// The distance from the line's `through` point along its direction (negative behind).
    pub t: f64,
    /// The point.
    pub point: Point3,
    /// The face's (u, v) there.
    pub uv: Point2,
    /// Whether the line crosses the surface or only touches it.
    pub contact: Contact,
}

/// How a line meets a face ([`face_line_meets`]).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct LineMeets {
    /// The places it meets the face at, each shown in the face's trim or on its border.
    pub hits: Vec<LineHit>,
    /// Those where the trim does not tell ([`scx_brep::Face::contains_uv`] is `None`, which a face of a
    /// proved region can answer too): on the face, or in a hole of it. [`face_line_hits`] has both.
    pub undecided: Vec<LineHit>,
    /// The stretches, as distances along the line, over which it lies on the face's surface within the
    /// box of the face's (u, v): the trim is not read, so part of one may lie beside the face.
    pub along: Vec<Extent1d>,
}

/// Every place the whole line through `through` along `direction` (both ways, as far as the
/// body's box reaches) meets face `face` within its trim, ordered along the line, each place
/// once (a place on a periodic surface's seam too). A stretch of the line lying on the face is
/// no single place and is left out. A place within coincidence of the face's boundary
/// ([`UvSide::Near`]) is kept, and so is one the trim does not place: [`face_line_meets`] tells
/// that one apart.
///
/// Every surface kind is met: a NURBS face by the certified curve-surface search, a procedural
/// (blend, sweep) face through its net within the zone, as the ray cast and the pick read it
/// (`BO32c`, `BO32f`): a place is then the net's, within the net's bound of the definition.
/// The pin's `face_line_hits` meets the face's stored NURBS form the same way.
///
/// # Errors
///
/// Refused for a face the body does not have, a point that is not finite or a direction of no
/// length; Unsupported for a procedural face with no net within the zone over its box, or a
/// NURBS meeting the search cannot decide; Exhausted or Cancelled.
pub fn face_line_hits(
    body: &Brep,
    face: FaceId,
    through: Point3,
    direction: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<LineHit>, BodyqError> {
    let (hits, _) = line_meets(body, face, through, direction, budget, stop)?;
    Ok(hits.into_iter().map(|(h, _)| h).collect())
}

/// [`face_line_hits`], the places the face's trim does not tell of apart, with the stretches the
/// line may run along the face, which are no places.
///
/// # Errors
///
/// As [`face_line_hits`].
pub fn face_line_meets(
    body: &Brep,
    face: FaceId,
    through: Point3,
    direction: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LineMeets, BodyqError> {
    let (found, along) = line_meets(body, face, through, direction, budget, stop)?;
    let mut out = LineMeets {
        along,
        ..LineMeets::default()
    };
    for (h, told) in found {
        if told {
            out.hits.push(h);
        } else {
            out.undecided.push(h);
        }
    }
    Ok(out)
}

/// The places of [`face_line_hits`], each with whether the trim tells of it, and the stretches of
/// [`LineMeets::along`].
type Meetings = (Vec<(LineHit, bool)>, Vec<Extent1d>);

/// [`face_line_hits`] and [`face_line_meets`], read once.
fn line_meets(
    body: &Brep,
    face: FaceId,
    through: Point3,
    direction: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Meetings, BodyqError> {
    finite_point(through)?;
    let d = unit3(direction)?;
    let f = face_of(body, face)?;
    let Some(bx) = body.bounding_box() else {
        return Ok(Meetings::default());
    };
    let reach = bx.max_distance_to_point(through) * 1.0625 + 1.0;
    let ray = BodyqError::Defect(BodyqDefect::Ray);
    let curve = Curve::Line(Line::new(through, d).map_err(|_| ray)?);
    let ce = Extent1d::new(-reach, reach).ok_or(ray)?;
    let se = f
        .uv_box()
        .ok_or(BodyqError::Defect(BodyqDefect::NoUvBox { face }))?;
    let turns = Turns::of(f.surface(), &se).map_err(|e| BodyqError::of_surface(e, face))?;
    let se = *turns.window();
    // A procedural face is met through its net (PF1474), as `pick` meets it.
    let zone = body.resolution().zone().mm();
    let (target, _gap) = read_as(f.surface(), &se, zone, Proofs::Prove, budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face))?;
    let found = intersect_curve(&curve, &ce, &target, &se, body.resolution(), budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face))?;
    let (mut hits, mut along) = Meetings::default();
    let found = turns
        .hits(found, body.resolution(), |uv| uv_rank(f, uv))
        .map_err(|e| BodyqError::of_surface(e, face))?;
    for h in found {
        match h {
            TurnedHit::Point {
                t,
                uv,
                point,
                contact,
                ..
            } => {
                let side = f.contains_uv(uv);
                if side != Some(UvSide::Outside) {
                    let hit = LineHit {
                        t,
                        point,
                        uv,
                        contact,
                    };
                    hits.push((hit, side.is_some()));
                }
            }
            TurnedHit::Overlap { t } => along.push(t),
        }
    }
    hits.sort_by(|a, b| a.0.t.total_cmp(&b.0.t));
    Ok((hits, along))
}

/// Of the places the line meets face `face` ([`face_line_hits`]), the nearest to `through` on
/// either side. Meetings as near as each other within `tie` are a tie, which goes to the one
/// furthest along `direction` (ahead rather than behind: a line through a cylinder's axis
/// meets its wall ahead). `None` where the line misses the face or only runs along it.
///
/// # Errors
///
/// As [`face_line_hits`]; refused for a `tie` that is negative or not finite.
pub fn face_line_nearest(
    body: &Brep,
    face: FaceId,
    through: Point3,
    direction: Vec3,
    tie: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BodyqError> {
    let tie = finite(tie.mm())?;
    if tie < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let hits = face_line_hits(body, face, through, direction, budget, stop)?;
    let Some(least) = hits.iter().map(|h| h.t.abs()).min_by(f64::total_cmp) else {
        return Ok(None);
    };
    Ok(hits
        .iter()
        .filter(|h| h.t.abs() <= least + tie)
        .max_by(|a, b| a.t.total_cmp(&b.t))
        .map(|h| h.point))
}

/// The rim of the faces `faces`: the edges a face of the set uses exactly once, in id order
/// (the pin's ops `measure::rim_edges`, `on_set == 1`), and the edges the set uses more than
/// once that a face outside it also meets. So an edge between the set and a face outside it is
/// on the rim, and so is a sheet's free edge, which no face lies across. A seam (the same face
/// on both sides) and an edge between two faces of the set are not on it. Past the pin: where a
/// face of the set is slit along an edge that faces outside it also meet (an edge of four
/// fins), the pin leaves the edge off the rim and reads past it; here it stays on, so
/// [`crate::outline_cuts`] refuses it as not manifold rather than guessing. Empty where the faces
/// close up on their own.
///
/// # Errors
///
/// Refused for a face the body does not have.
pub fn rim_edges(body: &Brep, faces: &[FaceId]) -> Result<Vec<EdgeId>, BodyqError> {
    let mut set = BTreeSet::new();
    for &f in faces {
        face_of(body, f)?;
        set.insert(f);
    }
    let mut out = Vec::new();
    for e in body.edges() {
        let (on_set, outside) = e.uses().fold((0_usize, 0_usize), |(on, off), u| {
            if set.contains(&u.lp().face().id()) {
                (on + 1, off)
            } else {
                (on, off + 1)
            }
        });
        if on_set == 1 || (on_set > 1 && outside > 0) {
            out.push(e.id());
        }
    }
    Ok(out)
}

/// Why [`turn_to_parallel`] cannot answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ParallelTurnError {
    /// The normal is not square to the axis over the reach: it is not the normal of a side
    /// of the axis.
    NotASide,
    /// The line runs along the axis over the reach: turning about the axis never makes a
    /// direction square to it parallel to the line.
    AlongAxis,
    /// A vector that is not finite or of no length.
    Refused(BodyqRefusal),
}

/// The turn about `axis`, in radians in `(-pi/2, pi/2]`, that makes a direction square to
/// `axis` (the side whose normal is `face_normal`) parallel to `line`, a line having no
/// sense. The three vectors need not be unit.
///
/// The normal is square to the axis when `|n . a|` times the reach is within coincidence
/// (the normal tilts off the square by no more than coincidence over the reach), and the line
/// is along the axis when `|a x l|` times the reach is.
///
/// # Errors
///
/// [`ParallelTurnError`], see its variants.
pub fn turn_to_parallel(
    axis: Vec3,
    face_normal: Vec3,
    line: Vec3,
    near: &Near,
) -> Result<f64, ParallelTurnError> {
    let u = |v: Vec3| unit3(v).map_err(|_| refusal(v));
    let (a, n, l) = (u(axis)?, u(face_normal)?, u(line)?);
    let (c, r) = (near.coincidence().mm(), near.reach().mm());
    if n.dot(a).abs() * r > c {
        return Err(ParallelTurnError::NotASide);
    }
    if a.cross(l).length() * r <= c {
        return Err(ParallelTurnError::AlongAxis);
    }
    a.square_turn(n, l)
        .map_err(|_| ParallelTurnError::Refused(BodyqRefusal::NoDirection))
}

fn refusal(v: Vec3) -> ParallelTurnError {
    ParallelTurnError::Refused(if v.is_finite() {
        BodyqRefusal::NoDirection
    } else {
        BodyqRefusal::NotFinite
    })
}

#[cfg(test)]
#[path = "reads_paid_tests.rs"]
mod tests;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod failure_tests {
    use super::*;
    use crate::error::BodyqUnsupported;

    /// A face the method cannot measure fails the search only where its box could hold the
    /// nearest place, whichever was met first; of two such the lower id says why.
    #[test]
    fn a_face_not_measured_counts_only_where_it_could_be_nearest() {
        let p = Point3::new(0.0, 0.0, 0.0);
        let ids: Vec<FaceId> = {
            let doc = scx_brep::Document::default();
            let size = [Length::from_mm(1.0); 3];
            let frame = &scx_num::frame::Frame::WORLD;
            let made = scx_testkit::bodies::made::block(frame, size, &doc).unwrap();
            made.body.faces().map(Face::id).collect()
        };
        let at = |x: f64| Extent3d::from_point(Point3::new(x, 0.0, 0.0));
        let e = |k: usize| {
            BodyqError::Unsupported(BodyqUnsupported::Nurbs {
                at: Entity::Face(ids[k]),
            })
        };
        let best = Nearest {
            member: Entity::Face(ids[0]),
            point: Point3::new(1.0, 0.0, 0.0),
            distance: Length::from_mm(1.0),
            exact: true,
        };
        let ask = |best, order: &[usize], x: [Option<Extent3d>; 6]| {
            let failed = order.iter().map(|&k| (ids[k], e(k))).collect();
            let search = Search {
                best,
                open: Vec::new(),
                failed,
            };
            search.failure(p, |id| x[ids.iter().position(|&i| i == id).unwrap()])
        };
        let boxes = [at(1.0), at(3.0), at(0.5), at(1.0), at(2.0), None];
        for (order, want) in [
            (&[1, 4][..], None),
            (&[4, 3, 2, 1], Some(e(2))),
            (&[1, 2, 3, 4], Some(e(2))),
            (&[4, 3], Some(e(3))),
            (&[1, 5], Some(e(5))),
            (&[], None),
        ] {
            assert_eq!(ask(Some(best), order, boxes), want, "{order:?}");
        }
        assert_eq!(ask(None, &[4, 1], boxes), Some(e(1)));
    }

    /// Only what the method cannot measure waits for the end: a defect met while a face is
    /// measured is an error at once, though a nearer face is known.
    #[test]
    fn a_defect_is_never_left_out() {
        let doc = scx_brep::Document::default();
        let frame = &scx_num::frame::Frame::WORLD;
        let made = scx_testkit::bodies::made::block(frame, [Length::from_mm(1.0); 3], &doc);
        let face = made.unwrap().body.faces().next().unwrap().id();
        let mut search = Search {
            best: Some(Nearest {
                member: Entity::Face(face),
                point: Point3::new(0.0, 0.0, 0.0),
                distance: Length::from_mm(0.0),
                exact: true,
            }),
            ..Search::default()
        };
        for e in [
            BodyqError::Defect(BodyqDefect::NoUvBox { face }),
            BodyqError::Refused(BodyqRefusal::NotFinite),
            BodyqError::Exhausted { limit: 1 },
            BodyqError::Cancelled,
        ] {
            assert_eq!(search.defer(face, Err(e)), Err(e));
            assert!(search.failed.is_empty(), "{e:?}");
        }
        let at = Entity::Face(face);
        let e = BodyqError::Unsupported(BodyqUnsupported::Nurbs { at });
        assert_eq!(search.defer(face, Err(e)), Ok(()));
        assert_eq!(search.failed, [(face, e)]);
    }
}
