// Written for solidcorex. Apache-2.0.
//! A cylinder's seam turned through a vertex of its face (pin #27115: the blend's
//! `seam_pieces::cylinder_seam_through`, the surface turned about its axis by the angle from
//! the seam to the point, given to `seam_turn::turn_seam`).
//!
//! The face wraps about its axis: its one seam is a ruling from a closed circle about the
//! axis (its rim) to a vertex on a feature (two tubes mitred: the mitre's ellipse, in pieces).
//! The seam is turned so that its ruling runs through a vertex `to` that the face's loop
//! already has (a point where the ellipse's halves meet): the rim's end of the seam turns
//! with the surface, as [`super::turn_seam`] turns it, and the feature's end is carried from
//! the vertex it ended at to `to`, the seam grown or shrunk along its ruling to `to`'s height
//! (the loop relinked as for a seam moved off a feature, [`super::lift`]). The two pieces of
//! the feature that the old seam end split are then joined there where the caller asks.
//!
//! A sphere's seam (row PF6154, beyond the pin, which turns only cylinders' seams) is a
//! meridian from its pole to a vertex on a feature (a box's foot on the sphere): turned the
//! same way, the pole (on the axis) stays, and the feature's end is carried to `to` along the
//! turned meridian, grown or shrunk to `to`'s height.
//!
//! The turn crosses no other edge: every edge of the face not at `to` keeps its hull of
//! angles clear of the new seam's, and an edge ending at `to` is proved to reach the new
//! seam's angle only at `to` (its hull clear away from `to`, its angle about the axis strictly
//! monotone on the stretch next to `to`: the cross term of its point and its derivative's
//! enclosure keeps one sign).

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::lift::{Ends, at_height, meridian, move_end};
use super::{
    FaceRead, Hull, Layout, Rims, Rotation, SeamError, Turned, carried, chain, layout, moves,
    read_draft, seam_frame, turned_surface, write_all_fitting,
};
use crate::document::Document;
use crate::draft::Draft;
use crate::id::{FaceId, VertexId};
use crate::record::EdgeShape;

/// The most halvings of an edge's stretch next to `to` before its clearance is given up.
const HALVINGS: u32 = 16;

/// Turns cylinder or sphere face `face`'s seam about its axis so that it runs through vertex `to` of
/// the face's loop (module docs). Where `join` is set, the two edges the old seam's feature
/// end split are joined at the vertex it left ([`chain::join_inner`]: only where they run
/// on, the draft unchanged otherwise); the caller leaves them apart where their crease
/// closes there (the pin's `seam_turn::crease_closes_at`). A seam that already ends at `to`
/// is left as it is (a turn by 0).
///
/// # Errors
///
/// [`SeamError`], the draft unchanged: an absent face or vertex, a pending edge; a face that
/// is not a cylinder or a sphere ([`SeamError::NotClosed`] for a face with no seam); a seam
/// other than one ruling from a closed rim to a feature, or on a sphere one meridian from a
/// pole to a feature ([`SeamError::SeamShape`]); `to` not on the
/// face's loop, on the axis, or off the turned ruling ([`SeamError::OffRuling`]); an edge
/// the turned seam would cross, or one ending at `to` not proved clear
/// ([`SeamError::Crossing`]); the exact writer's refusal ([`SeamError::Pcurves`]).
pub fn turn_seam_through(
    draft: &mut Draft,
    face: FaceId,
    to: VertexId,
    join: bool,
    doc: &Document,
) -> Result<Turned, SeamError> {
    through(draft, face, to, join, *doc, None)
}

/// [`turn_seam_through`], a face whose pcurves the exact writer cannot write (a fitted
/// intersection curve of a Boolean's draft) written by the fitting writer on `budget`
/// instead, each fitted use proved with no raise: its gap certified within D10's sum, its
/// edge's reach, the zone and its certified off-surface gap.
///
/// # Errors
///
/// As [`turn_seam_through`]; [`SeamError::Pcurves`] also where a fit is not proved or is
/// raised (past D10's sum).
pub fn turn_seam_through_fitting(
    draft: &mut Draft,
    face: FaceId,
    to: VertexId,
    join: bool,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Turned, SeamError> {
    through(draft, face, to, join, *doc, Some((budget, stop)))
}

/// [`turn_seam_through`], fitting where `fit` gives a budget.
fn through(
    draft: &mut Draft,
    face: FaceId,
    to: VertexId,
    join: bool,
    doc: Document,
    fit: Option<(&mut Budget, &Stop)>,
) -> Result<Turned, SeamError> {
    let zone = doc.resolution().zone().mm();
    let read = read_draft(draft, face, zone)?;
    let off = || SeamError::OffRuling { face, vertex: to };
    let sphere = match read.surface {
        Surface::Cylinder(_) => false,
        Surface::Sphere(_) => true,
        _ => return Err(SeamError::NotClosed { face }),
    };
    let target = draft
        .vertex(to)
        .ok_or_else(|| SeamError::Absent { entity: to.into() })?
        .record()
        .point;
    if !read.edges.iter().any(|e| e.ends.contains(&to)) {
        return Err(off());
    }
    let frame = seam_frame(&read.surface, face)?;
    let whole = layout(&read, &frame);
    let seam = match whole.seams.as_slice() {
        [] => return Err(SeamError::NotClosed { face }),
        &[seam] => seam,
        &[first, ..] => {
            return Err(SeamError::SeamShape {
                face,
                edge: read
                    .edges
                    .get(first)
                    .ok_or(SeamError::NotClosed { face })?
                    .id,
            });
        }
    };
    let e = read.edges.get(seam).ok_or_else(off)?.clone();
    let shape_err = SeamError::SeamShape { face, edge: e.id };
    // a cylinder's seam is a ruling, a sphere's a meridian from its pole (row PF6154)
    let EdgeShape::Curve { curve, interval } = &e.shape else {
        return Err(shape_err);
    };
    let reach = e.reach.max(zone);
    match curve {
        Curve::Line(_) if !sphere => {}
        Curve::Circle(c) if sphere && meridian(c, &frame, reach) => {}
        _ => return Err(shape_err),
    }
    if e.ends.contains(&to) {
        return Ok(Turned {
            face,
            by: 0.0,
            was: read.surface.clone(),
            now: read.surface,
            edges: Vec::new(),
            vertices: Vec::new(),
            neighbours: Vec::new(),
            joins: Vec::new(),
            carried_whole: false,
            lifted: None,
            spline: None,
            slid: false,
        });
    }
    // The feature's end of the seam: the one end whose leaving makes the rest a layout the
    // turn carries (the other end on a closed rim about the axis, or a sphere's pole: on the
    // axis, so no vertex but the feature's end moves).
    let edges = || {
        draft
            .edges()
            .map(|x| (x.id(), x.ends(), x.fins().any(|f| f.face != face)))
    };
    let mut found = None;
    for (end, &left) in e.ends.iter().enumerate() {
        if !whole.moved.contains(&left) {
            continue;
        }
        let moved: Vec<VertexId> = whole.moved.iter().copied().filter(|&v| v != left).collect();
        // a sphere's seam from its pole: the pole stays where it is (on the axis)
        let at_pole = sphere && moved.is_empty();
        let (mut rims, mut rest) = (Vec::new(), Vec::new());
        for (i, g) in read.edges.iter().enumerate() {
            if i == seam {
                continue;
            }
            if g.ends.iter().any(|v| moved.contains(v)) {
                rims.push(i);
            } else {
                rest.push(i);
            }
        }
        let lay = Layout {
            seams: vec![seam],
            rims,
            rest,
            moved,
        };
        let others = edges().filter(|(id, ..)| *id != e.id);
        if (lay.moved.is_empty() && !at_pole)
            || carried(&read, &frame, &lay, face, Rims::Closed, others).is_err()
        {
            continue;
        }
        if found.is_some() {
            return Err(shape_err);
        }
        found = Some((end, left, lay));
    }
    let Some((end, left, mut lay)) = found else {
        return Err(shape_err);
    };
    // The turn: the angle of `to` about the axis from the seam, in turns.
    let w = target - frame.origin();
    let (x, y) = (w.dot(frame.x().as_vec()), w.dot(frame.y().as_vec()));
    if fmath::hypot(x, y) <= e.reach.max(zone) {
        return Err(off());
    }
    let by = (fmath::atan2(y, x) / TAU).rem_euclid(1.0);
    let rot = Rotation::new(frame, by);
    // The seam grown (or shrunk) along its ruling to `to`'s height, its feature end landing
    // on `to` once turned.
    let h = w.dot(frame.z().as_vec());
    let s = at_height(curve, *interval, &frame, h).ok_or_else(off)?;
    let grown_iv = if end == 0 {
        Extent1d::new(s, interval.max())
    } else {
        Extent1d::new(interval.min(), s)
    }
    .ok_or_else(off)?;
    if (rot.point(curve.point(s)) - target).length() > reach
        || (curve.point(grown_iv.max()) - curve.point(grown_iv.min())).length() <= reach
    {
        return Err(off());
    }
    let mut grown: FaceRead = read.clone();
    if let Some(g) = grown.edges.get_mut(seam) {
        g.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: grown_iv,
        };
    }
    // The edges ending at `to` meet the new seam there: each proved to reach its angle
    // nowhere else, then left out of the crossing test the moves make.
    let mut at_to = Vec::new();
    for &i in &lay.rest {
        let Some(g) = read.edges.get(i) else { continue };
        if g.ends.contains(&to) {
            if !clear_but_at(g, &frame, by, to) {
                return Err(SeamError::Crossing { face, edge: g.id });
            }
            at_to.push(i);
        }
    }
    lay.rest.retain(|i| !at_to.contains(i));
    let (moved_edges, vertices, neighbours) = moves(draft, &grown, &frame, &lay, &rot, by, face)?;
    let now = turned_surface(&read.surface, &frame, by, face)?;
    let backup = draft.clone();
    let ends = Ends {
        seam: e.id,
        end,
        left,
        at: loop_of(draft, face, e.id).ok_or_else(off)?,
    };
    if move_end(draft, face, ends, to).is_none() {
        *draft = backup;
        return Err(off());
    }
    let shapes: Vec<_> = moved_edges
        .iter()
        .map(|(id, _, after)| (*id, after.clone()))
        .collect();
    let points: Vec<_> = vertices.iter().map(|&(id, _, after)| (id, after)).collect();
    if let Err(err) = write_all_fitting(
        draft,
        doc,
        (face, now.clone()),
        &neighbours,
        &shapes,
        &points,
        fit,
    ) {
        *draft = backup;
        return Err(err);
    }
    let joins = if join {
        chain::join_inner(draft, &[left], doc)
    } else {
        Vec::new()
    };
    Ok(Turned {
        face,
        by,
        was: read.surface,
        now,
        edges: moved_edges,
        vertices,
        neighbours,
        joins,
        carried_whole: false,
        slid: true,
        lifted: None,
        spline: None,
    })
}

/// The loop of `face` holding `seam`.
fn loop_of(draft: &Draft, face: FaceId, seam: crate::id::EdgeId) -> Option<usize> {
    draft
        .face(face)?
        .record()
        .loops
        .iter()
        .position(|l| l.uses.iter().any(|u| u.edge == seam))
}

/// Whether edge `g`, ending at `to` (and not closed there), reaches the angle `by` (turns)
/// about `frame`'s axis only at `to`: for some halving of the stretch next to `to`, the hull
/// of the rest of the edge is clear of `by`, and on the stretch the angle is strictly
/// monotone (the cross term `x y' - y x'` of the enclosed point and derivative, in the
/// frame's coordinates, keeps one sign).
fn clear_but_at(g: &super::FaceEdge, frame: &Frame, by: f64, to: VertexId) -> bool {
    let EdgeShape::Curve { curve, interval } = &g.shape else {
        return false;
    };
    if g.ends[0] == g.ends[1] {
        return false;
    }
    let at_hi = g.ends[1] == to;
    let (lo, hi) = (interval.min(), interval.max());
    let o = frame.origin();
    let (fx, fy) = (frame.x().as_vec(), frame.y().as_vec());
    let along = |p: &Point3<Ivl>, a: scx_num::vector3d::Vec3| {
        (p.x - Ivl::from(o.x)) * Ivl::from(a.x)
            + (p.y - Ivl::from(o.y)) * Ivl::from(a.y)
            + (p.z - Ivl::from(o.z)) * Ivl::from(a.z)
    };
    let turning = |a: f64, b: f64| {
        let jet = curve.enclose_jet_over(a, b);
        let [d] = jet.d;
        let (x, y) = (along(&jet.point, fx), along(&jet.point, fy));
        let dot = |v: scx_num::vector3d::Vec3| {
            d.x * Ivl::from(v.x) + d.y * Ivl::from(v.y) + d.z * Ivl::from(v.z)
        };
        let cross = x * dot(fy) - y * dot(fx);
        cross.is_finite() && cross.mig() > 0.0
    };
    let mut step = 0.5 * (hi - lo);
    for _ in 0..HALVINGS {
        let (near, far) = if at_hi {
            ((hi - step, hi), Extent1d::new(lo, hi - step))
        } else {
            ((lo, lo + step), Extent1d::new(lo + step, hi))
        };
        let Some(far) = far else { return false };
        let mut hull = Hull::new();
        hull.add_curve(frame, curve, far, g.reach);
        if !hull.holds(by) && turning(near.0, near.1) {
            return true;
        }
        step *= 0.5;
    }
    false
}
