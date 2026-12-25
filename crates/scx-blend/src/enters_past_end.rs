// Written for solidcorex. Apache-2.0.
//! Whether a round's rail that is off its face beside the middle of the rounded edge lies on
//! it further along (row `PF7802`, pin #36708).
//!
//! | Rust              | Pin                                                                     |
//! |-------------------|-------------------------------------------------------------------------|
//! | [`rail_middle`]   | `session/tangent_rollover.rs` `clear_rails_entering_face_past_ends`     |
//! | [`first_reach`]   | `session/trace_reach.rs` `curved_side_back_reach`, `seam_continuation`  |
//!
//! A wall stands on a floor between two barrels: the edge runs from the inner barrel to the
//! outer, and as the barrels fall away from the wall, a round's rail on the floor lies further
//! along than the edge does, past its middle and, for a larger round, wholly past its end. The
//! trace starts at the edge's middle and finds the rail off the floor. The round is one the
//! two barrels cut, no round that has rolled off its floor.
//!
//! The pin steps the ball past both ends along the edge's line, 32 stations up to half the
//! trace's reach, and asks for each whether its contact is on the face. Between two planes the
//! rail is a line, and here the question is decided: the face's side edge from each end of
//! the edge is followed to its first meeting with that line, and the rail is on the face
//! between the two where it is on it at the middle and meets no other edge of it on the way (a
//! hole drilled there parts it, and the round is then not this module's). No other part of the face counts, however near the line passes it. Where
//! that stretch holds the edge's middle, this is not the case at hand: a rail off its face there
//! is held off by something that stands on the face.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{CurveSurfaceHit, Plane, Surface, SurfaceError};

use crate::TraceError;
use crate::chain::read;

/// The most side edges followed from an end (the pin's `MAX_HOPS`).
const MAX_HOPS: usize = 8;
/// The cosine of the turn within which a side edge carries the one before on (the pin's
/// `SEAM_COS`, 0.8 degrees).
const SEAM_COS: f64 = 1.0 - 1.0e-4;

/// The parameter of the line edge `e` abreast of the middle of the rail on plane `face` of a
/// round `r` along it, its other face a plane too, between the side edges that leave `e`'s two
/// ends (the module docs): from there the rail runs to its end at either. `None` where the rail
/// does not lie on `face` all the way between them (a hole parts it), and where the edge's own middle is abreast of that
/// stretch: a rail off its face there has not to come onto it past an end, something else (a
/// wall across the floor) holds it off.
///
/// # Errors
///
/// Those of reading the edge ([`read`]), the budget's and the stop's.
pub(crate) fn rail_middle(
    body: &Brep,
    e: EdgeId,
    face: FaceId,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let plane = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    if !edge.fins().all(|f| plane(f.face)) {
        return Ok(None);
    }
    let at = read(body, e, interval.mid(), budget, stop)?;
    let Some(k) = at.faces.iter().position(|&f| f == face) else {
        return Ok(None);
    };
    let [b0, b1] = at.into;
    let into = if k == 0 { b0 } else { b1 };
    // the ball between two planes at the angle `a` touches each `r / tan(a / 2)` from the edge
    let cos = b0.dot(b1);
    let off = r * ((1.0 + cos) / (1.0 - cos)).sqrt();
    let ends = [edge.start(), edge.end()];
    let [p0, p1] = ends.map(scx_brep::Vertex::point);
    let Some(along) = (p1 - p0).normalized() else {
        return Ok(None);
    };
    let along = along.as_vec();
    let Some(frame) = Frame::new(p0 + into * off, into, along) else {
        return Ok(None);
    };
    let rail = Plane::new(frame);
    let mut reach = [0.0; 2];
    for (slot, v) in reach.iter_mut().zip(ends) {
        let Some(p) = first_reach(body, e, v.id(), face, &rail, budget, stop)? else {
            return Ok(None);
        };
        *slot = (p - p0).dot(along);
    }
    let [from, to] = reach;
    let zone = body.resolution().zone().mm();
    let long = (p1 - p0).length();
    if to - from <= zone || (from < 0.5 * long && 0.5 * long < to) {
        return Ok(None);
    }
    // nothing between the two parts the rail from the face: no edge of it meets the rail there
    // (a hole's rim, a slot's), and the middle is on it
    for x in body.face(face).into_iter().flat_map(scx_brep::Face::uses) {
        let Some(side) = body.edge(x.record().edge) else {
            return Ok(None);
        };
        let Some(hits) = meets(body, side, &rail, budget, stop)? else {
            return Ok(None);
        };
        let between = |p: Point3| {
            let s = (p - p0).dot(along);
            from + zone < s && s < to - zone
        };
        if hits.iter().any(|h| match h {
            CurveSurfaceHit::Point { point, .. } => between(*point),
            CurveSurfaceHit::Overlap { .. } => true,
        }) {
            return Ok(None);
        }
    }
    let middle = f64::midpoint(from, to);
    let on = p0 + into * off + along * middle;
    match scx_bodyq::face_contains(body, face, on, budget, stop) {
        Ok(true) => Ok(Some(interval.min() + middle / long * interval.length())),
        Err(scx_bodyq::BodyqError::Cancelled) => Err(TraceError::Stopped),
        Err(scx_bodyq::BodyqError::Exhausted { limit }) => {
            Err(TraceError::Exhausted(scx_num::budget::Exhausted { limit }))
        }
        Ok(false) | Err(_) => Ok(None),
    }
}

/// Where the edge `side` meets the plane `rail`, by the curve's parameter; `None` where it has
/// no curve or the search does not answer.
fn meets(
    body: &Brep,
    side: scx_brep::Edge<'_>,
    rail: &Plane,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CurveSurfaceHit>>, TraceError> {
    let EdgeShape::Curve { curve, interval } = side.shape() else {
        return Ok(None);
    };
    let size = 2.0
        * body
            .bounding_box()
            .map_or(0.0, |b| (b.max() - b.min()).length())
        + 1.0;
    let Some(span) = Extent1d::new(-size, size) else {
        return Ok(None);
    };
    let hits = scx_surface::intersect_curve(
        curve,
        interval,
        &Surface::Plane(*rail),
        &Extent2d::from_intervals(span, span),
        body.resolution(),
        budget,
        stop,
    );
    match hits {
        Ok(hits) => Ok(Some(hits)),
        Err(SurfaceError::Exhausted(x)) => Err(TraceError::Exhausted(x)),
        Err(SurfaceError::Stopped) => Err(TraceError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Where the side edge of `face` from the end `v` of `e` first meets the plane `rail`, with
/// the edges that carry it on smoothly between the same two faces. `None` where it does not,
/// or runs along the plane.
fn first_reach(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    face: FaceId,
    rail: &Plane,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, TraceError> {
    let faces = |x: &scx_brep::Edge<'_>| {
        let mut f: Vec<FaceId> = x.fins().map(|f| f.face).collect();
        f.sort_unstable();
        f
    };
    let mut from = v;
    let mut last = e;
    let mut before: Option<(Vec<FaceId>, Vec3)> = None;
    for _ in 0..MAX_HOPS {
        let Some(at) = body.vertex(from) else {
            return Ok(None);
        };
        let mut next = at.edges().filter(|x| {
            x.id() != last
                && x.fins().any(|f| f.face == face)
                && before.as_ref().is_none_or(|(of, way)| {
                    *of == faces(x)
                        && crate::runout::leaving(body, x.id(), from)
                            .is_some_and(|t| t.dot(*way) >= SEAM_COS)
                })
        });
        let (Some(side), None) = (next.next(), next.next()) else {
            return Ok(None);
        };
        let forward = side.start().id() == from;
        if forward && side.end().id() == from {
            return Ok(None);
        }
        let Some(hits) = meets(body, side, rail, budget, stop)? else {
            return Ok(None);
        };
        // sorted by the curve's parameter
        let first = if forward { hits.first() } else { hits.last() };
        match first {
            Some(CurveSurfaceHit::Point { point, .. }) => return Ok(Some(*point)),
            Some(CurveSurfaceHit::Overlap { .. }) => return Ok(None),
            None => {}
        }
        let far = if forward { side.end() } else { side.start() }.id();
        let Some(way) = crate::runout::leaving(body, side.id(), far) else {
            return Ok(None);
        };
        before = Some((faces(&side), -way));
        last = side.id();
        from = far;
    }
    Ok(None)
}
