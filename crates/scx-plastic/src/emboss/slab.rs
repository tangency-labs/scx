// Written for solidcorex. Apache-2.0.
//! The slab an emboss cuts its pieces from: the solid between the wall and its offset by the depth.
//!
//! The wall is taken from the body as a sheet and thickened, so the slab's sides stand square to the
//! wall whatever the faces beside it do. Moving the wall within the body instead would carry those faces
//! on past the wall, and beside a chamfer they lean in over the profile and cut it off (PF6779).
//!
//! The slab starts at the wall. The pin starts it a little behind, so that its pieces overlap the body;
//! that overlap leaves the body where a side leans under the wall, and enters a face that hangs over it.
//!
//! A hole drilled through the wall goes on through the slab in its own direction ([`Hole`]): square to
//! a round wall its side would flare, and a hole in a bore would narrow under raised text.

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Region, Seg2, Segment, SketchPiece};
use scx_surface::Surface;

use super::clip::{self, From, Labels};
use super::rims::{self, Rims, Rule};
use super::{EmbossCause, EmbossError, fail, wrap};
use crate::error::Stage;

/// A hole drilled through the wall: a cylinder whose material is outside it, met by the wall in one
/// closed curve round it.
struct Hole {
    /// The wall's edges on it.
    rim: BTreeSet<EdgeId>,
    /// The part of the cylinder that passes the slab: where it starts, which way and how far.
    from: Point3,
    along: Vec3,
    length: f64,
    radius: f64,
}

/// The slab, and what each face of it stands at.
pub(super) struct Slab {
    pub(super) body: Brep,
    /// [`From::Wall`] where it starts, [`From::Cap`] for its other end, [`From::Beside`] for a side.
    pub(super) faces: Labels,
    /// The wall's edges the sides are labelled with.
    pub(super) rims: Rims,
}

impl Slab {
    /// The faces beside the wall along a side labelled `edges`; none for a hole carried on through.
    pub(super) fn along(&self, edges: &BTreeSet<EdgeId>) -> BTreeSet<FaceId> {
        edges
            .iter()
            .filter_map(|e| self.rims.get(e))
            .filter(|r| matches!(r.rule, Rule::Square(_)))
            .map(|r| r.by)
            .collect()
    }
}

/// The solid between the wall and its offset by `depth`, out of the material for a positive one.
///
/// `flat` is the plane of a flat wall. One in several faces is taken as its outline on that plane: its
/// faces lie in it within the resolution, not to the last digit, and a sheet of two planes that nearly
/// agree has no crease to thicken about.
///
/// The slab goes on across the wall's openings whose edges are all in `shut`.
pub(super) fn slab(
    body: &Brep,
    wall: &[FaceId],
    flat: Option<&Frame>,
    shut: &BTreeSet<EdgeId>,
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Slab, EmbossError> {
    if let Some(on) = flat.filter(|_| wall.len() > 1) {
        return outlined(body, (wall, on), &BTreeSet::new(), depth, cx);
    }
    let wall: BTreeSet<FaceId> = wall.iter().copied().collect();
    let rims: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| e.fins().filter(|f| wall.contains(&f.face)).count() == 1)
        .collect();
    let beside = rims::read(rims.iter().copied(), &wall, flat);
    let mut holes = holes(body, &wall, &rims, depth.abs());
    holes.retain(|h| h.rim.is_disjoint(shut));
    let whole = if let Some(ring) = ring(body, &wall, &rims, &beside, &holes, depth, cx)? {
        ring
    } else {
        // A hole's rim in one face of the wall is a loop of its own there, and is left out of the sheet.
        // One across several faces stays, its side square to the wall.
        holes.retain(|h| {
            wall.iter().any(|&f| {
                body.face(f).is_some_and(|f| {
                    f.loops()
                        .any(|l| l.uses().all(|u| h.rim.contains(&u.edge().id())))
                })
            })
        });
        let drilled = holes.iter().flat_map(|h| &h.rim);
        let closing = drilled.chain(shut).copied().collect();
        thickened(body, &wall, &beside, &closing, depth, cx)?
    };
    drilled(body, whole, &holes, cx)
}

/// How a wall lies, for text sunk past its edge.
pub(super) enum Lies {
    /// In the plane of this frame, its z out of the material.
    Flat(Frame),
    /// In that plane, but held as another surface, which this operation may not read as a plane
    /// ([`Cx::promotes`]).
    Unread(Frame),
    /// Not in a plane.
    Curved,
}

/// How `face` lies. Of a face held as another surface the plane is the one it is recognized as, proved
/// within the resolution of every point of the face: a floor at a depth from it is at that depth from
/// the wall, wherever over the wall, and `z` is square to it, whichever way a net that waves
/// within the resolution turns at one point.
pub(super) fn lies(body: &Brep, face: FaceId, cx: &Cx<'_>) -> Result<Lies, EmbossError> {
    let f = body
        .face(face)
        .ok_or_else(|| fail(Stage::Params, EmbossCause::NoFace))?;
    if outward(f).is_none() {
        return Err(fail(Stage::Params, EmbossCause::NoWall));
    }
    let on = scx_bodyq::face_plane_within(body, face, &mut cx.budget(), cx.stop)
        .map_err(|e| fail(Stage::Params, EmbossCause::Fit(e)))?;
    Ok(match on {
        None => Lies::Curved,
        Some(on) if matches!(f.surface(), Surface::Plane(_)) || cx.promotes() => Lies::Flat(on),
        Some(on) => Lies::Unread(on),
    })
}

/// The flat wall `face` is of, `on` its plane: it and the faces in one plane with it, no point of them
/// further than `tol` from it, reached from it across the edges they share.
pub(super) fn flat_wall(
    body: &Brep,
    face: FaceId,
    on: &Frame,
    tol: f64,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, EmbossError> {
    let n = Vec3::from(on.z());
    let height = on.origin().to_vec().dot(n);
    // A bound on the whole face's height over the plane, never a reading at points of it, and the pin's
    // bound on two axes along one another. A face that is not bounded is not of the wall.
    let level = |f: scx_brep::Face<'_>| -> Result<bool, EmbossError> {
        let within = scx_bodyq::face_range_along(f, n)
            .is_ok_and(|h| h.lo >= height - tol && h.hi <= height + tol);
        Ok(within
            && matches!(lies(body, f.id(), cx)?, Lies::Flat(by) if Vec3::from(by.z()).dot(n) > 1.0 - 1e-8))
    };
    let mut wall = vec![face];
    let mut next = 0;
    while let Some(&f) = wall.get(next) {
        next += 1;
        let Some(f) = body.face(f) else { continue };
        for fin in f.uses().flat_map(|u| u.edge().fins()) {
            if !wall.contains(&fin.face)
                && let Some(by) = body.face(fin.face)
                && level(by)?
            {
                wall.push(fin.face);
            }
        }
    }
    Ok(wall)
}

/// The world axis least along `d`.
fn across(d: Vec3) -> Vec3 {
    [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| a.dot(d).abs().total_cmp(&b.dot(d).abs()))
        .unwrap_or(Vec3::X)
}

/// The solid between the plane of a flat wall and its offset by `depth` over the outline of the wall and
/// the faces of `past` together, seen square to the wall. `past` holds only faces that fall away from
/// the wall, so nothing of it lies over the outline. A hole drilled through the wall goes on through.
pub(super) fn outlined(
    body: &Brep,
    (wall, on): (&[FaceId], &Frame),
    past: &BTreeSet<FaceId>,
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Slab, EmbossError> {
    let wall: BTreeSet<FaceId> = wall.iter().copied().collect();
    let rims: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| e.fins().filter(|f| wall.contains(&f.face)).count() == 1)
        .collect();
    let beside = rims::read(rims.iter().copied(), &wall, Some(on));
    let mut holes = holes(body, &wall, &rims, depth.abs());
    holes.retain(|h| {
        !h.rim
            .iter()
            .any(|e| beside.get(e).is_some_and(|r| past.contains(&r.by)))
    });
    let all: BTreeSet<FaceId> = wall.union(past).copied().collect();
    let (region, across) = outline(body, &all, &holes, on, cx)?;
    let span = scx_make::Span::new(
        Length::from_mm(depth.min(0.0)),
        Length::from_mm(depth.max(0.0)),
    );
    let made = scx_make::extrude(&region, on, span, cx)
        .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?;
    let (first, last) = if depth > 0.0 {
        (made.faces.start, made.faces.end)
    } else {
        (made.faces.end, made.faces.start)
    };
    let mut faces = Labels::from([(first, From::Wall), (last, From::Cap)]);
    for (&side, &edge) in made
        .faces
        .walls
        .iter()
        .flatten()
        .zip(across.iter().flatten())
    {
        faces.insert(side, From::Beside(BTreeSet::from([edge])));
    }
    // the outline's edges, and the holes' left out of it
    let mut of = rims::read(
        across.iter().flatten().filter_map(|&e| body.edge(e)),
        &all,
        Some(on),
    );
    of.extend(beside);
    let whole = Slab {
        faces,
        body: made.body,
        rims: of,
    };
    drilled(body, whole, &holes, cx)
}

/// `faces`' outline on the plane of `on`, seen square to it, the rims of `holes` left out; and for each
/// segment of its loops, as the region was given them, the edge it is of.
fn outline(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    holes: &[Hole],
    on: &Frame,
    cx: &mut Cx<'_>,
) -> Result<(Region, Vec<Vec<EdgeId>>), EmbossError> {
    let unread = |edge| fail(Stage::Params, EmbossCause::Outline { edge });
    // the outline's edges as they run round the faces, by the vertex each starts at
    let mut from: BTreeMap<VertexId, (VertexId, EdgeId, Sense)> = BTreeMap::new();
    for u in faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
    {
        let e = u.edge();
        if e.fins().filter(|f| faces.contains(&f.face)).count() != 1
            || holes.iter().any(|h| h.rim.contains(&e.id()))
        {
            continue;
        }
        if e.fins().all(|f| faces.contains(&f.face)) {
            return Err(unread(e.id()));
        }
        let next = (u.end().id(), e.id(), u.record().sense);
        if from.insert(u.start().id(), next).is_some() {
            return Err(unread(e.id()));
        }
    }
    let zone = cx.doc.resolution().zone().mm();
    let mut loops: Vec<(Vec<Segment>, Vec<EdgeId>)> = Vec::new();
    while let Some((start, (mut at, edge, sense))) = from.pop_first() {
        let mut run = vec![(edge, sense)];
        while at != start {
            let (next, edge, sense) = from.remove(&at).ok_or_else(|| unread(edge))?;
            run.push((edge, sense));
            at = next;
        }
        let edges: Vec<EdgeId> = run.iter().map(|r| r.0).collect();
        let seen = scx_bodyq::project_edges(body, on, &edges, cx)
            .map_err(|_| fail(Stage::Params, EmbossCause::Outline { edge }))?;
        let (mut segments, mut across) = (Vec::new(), Vec::new());
        for ((edge, sense), pieces) in run.into_iter().zip(seen) {
            let mut part = Vec::new();
            for piece in pieces.ok_or_else(|| unread(edge))? {
                part.extend(segment(&piece, zone).ok_or_else(|| unread(edge))?);
            }
            if sense == Sense::Reversed {
                part = part.iter().rev().map(Segment::reversed).collect();
            }
            across.extend(part.iter().map(|_| edge));
            segments.extend(part);
        }
        loops.push((segments, across));
    }
    // The outer one encloses the most: by the area under its own curves, since a thin ring's two differ by
    // less than a polygon through points of them would. `Region::new` proves the others inside it.
    let mut outer = (0, f64::NEG_INFINITY);
    if loops.len() > 1 {
        for (i, (l, _)) in loops.iter().enumerate() {
            let size = Polycurve::new(l.clone(), cx.doc.resolution())
                .map_err(|e| fail(Stage::Make, EmbossCause::Make(scx_make::MakeError::from(e))))?
                .signed_area()
                .abs();
            if size > outer.1 {
                outer = (i, size);
            }
        }
    }
    if loops.is_empty() {
        return Err(fail(Stage::Params, EmbossCause::NoFace));
    }
    loops.swap(0, outer.0);
    let (mut holes, across): (Vec<_>, Vec<_>) = loops.into_iter().unzip();
    let outer = holes.remove(0);
    Region::new(outer, holes, cx.doc.resolution())
        .map(|region| (region, across))
        .map_err(|e| fail(Stage::Make, EmbossCause::Make(scx_make::MakeError::from(e))))
}

/// A projected edge's piece as segments of an outline; `None` for a spline no segment holds.
fn segment(piece: &SketchPiece, zone: f64) -> Option<Vec<Segment>> {
    Some(match piece {
        SketchPiece::Seg(Seg2::Line { a, b }) => vec![Segment::line(*a, *b)],
        SketchPiece::Seg(
            arc @ Seg2::Arc {
                centre,
                radius,
                sweep,
                ..
            },
        ) => {
            let sense = if *sweep > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let (a, b) = (arc.start()?, arc.end()?);
            if a.distance(b) <= zone && sweep.abs() > PI {
                vec![Segment::circle_seamed_at(*centre, *radius, a, sense)?]
            } else {
                vec![Segment::arc(*centre, a, b, sense)]
            }
        }
        SketchPiece::Seg(_) => return None,
        SketchPiece::Spline(c) => {
            // An arc seen edge on: its controls lie along the line between its ends.
            let p: Vec<Point2> = c.points().iter().map(|p| Point2::new(p[0], p[1])).collect();
            let (a, b) = (*p.first()?, *p.last()?);
            let d = b - a;
            let straight = d.length() > zone
                && p.iter().all(|q| {
                    let t = (*q - a).dot(d) / d.dot(d);
                    (0.0..=1.0).contains(&t) && q.distance(a + d * t) <= zone
                });
            if straight {
                vec![Segment::line(a, b)]
            } else {
                scx_planar::nurbs_segments(c).ok()?
            }
        }
    })
}

/// The slab with `holes` of `from` drilled on through it.
fn drilled(
    from: &Brep,
    mut whole: Slab,
    holes: &[Hole],
    cx: &mut Cx<'_>,
) -> Result<Slab, EmbossError> {
    if holes.is_empty() {
        return Ok(whole);
    }
    let mut drills = Vec::new();
    let mut labels = Vec::new();
    for h in holes {
        let frame = Frame::new(h.from, h.along, across(h.along))
            .ok_or_else(|| fail(Stage::Params, EmbossCause::Frame))?;
        let (r, l) = (Length::from_mm(h.radius), Length::from_mm(h.length));
        let drill = scx_make::cylinder(&frame, r, l, cx)
            .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?
            .body;
        // One rule for the whole rim: its faces are on one cylinder.
        let on = h.rim.first().and_then(|e| whole.rims.get(e));
        if let Some(rule) = on.and_then(|r| rims::bore(from, r.by)) {
            for e in &h.rim {
                if let Some(rim) = whole.rims.get_mut(e) {
                    rim.rule = rule;
                }
            }
        }
        let side = From::Beside(h.rim.clone());
        labels.push(drill.faces().map(|f| (f.id(), side.clone())).collect());
        drills.push(drill);
    }
    let drills: Vec<&Brep> = drills.iter().collect();
    let first = (&whole.body, &whole.faces);
    let (body, faces) = joined(first, &drills, &labels, BooleanOp::Subtract, cx)?;
    Ok(Slab {
        body,
        faces,
        rims: whole.rims,
    })
}

/// 1 where a face's natural normal points away from its material, -1 where into it; `None` for a
/// face with material on both sides or on neither.
pub(super) fn outward(f: scx_brep::Face<'_>) -> Option<f64> {
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid());
    match (front, back) {
        (false, true) => Some(1.0),
        (true, false) => Some(-1.0),
        _ => None,
    }
}

/// The side of the slab at `f`: those of the wall's edges `beside` that are in it.
fn side(f: scx_brep::Face<'_>, beside: &Rims) -> BTreeSet<EdgeId> {
    f.uses()
        .map(|u| u.edge().id())
        .filter(|e| beside.contains_key(e))
        .collect()
}

/// `first` with `rest` taken off it or joined to it, and the labels of the result.
fn joined(
    first: (&Brep, &Labels),
    rest: &[&Brep],
    labels: &[Labels],
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Labels), EmbossError> {
    let done = boolean_all(first.0, rest, op, cx)
        .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
    let rest: Vec<&Labels> = labels.iter().collect();
    let faces = clip::traced(&done.changes, first.1, &rest);
    Ok((done.body, faces))
}

/// The holes drilled through a flat or a cylindrical wall, `depth` the slab's.
fn holes(body: &Brep, wall: &BTreeSet<FaceId>, rims: &[Edge<'_>], depth: f64) -> Vec<Hole> {
    // the wall's edges on a bore, in runs joined at their ends
    let mut runs: Vec<(BTreeSet<EdgeId>, Vec<VertexId>, FaceId)> = Vec::new();
    for e in rims {
        let Some(by) = e.fins().map(|f| f.face).find(|f| !wall.contains(f)) else {
            continue;
        };
        let Some((_, _, _, false)) = wrap::cylinder_of(body, by) else {
            continue;
        };
        let mut run = (
            BTreeSet::from([e.id()]),
            vec![e.start().id(), e.end().id()],
            by,
        );
        let (joins, apart): (Vec<_>, Vec<_>) = runs.into_iter().partition(|(_, at, on)| {
            at.iter().any(|v| run.1.contains(v)) && same_cylinder(body, *on, by)
        });
        for (edges, at, _) in joins {
            run.0.extend(edges);
            run.1.extend(at);
        }
        runs = apart;
        runs.push(run);
    }
    runs.into_iter()
        .filter_map(|(rim, at, by)| {
            // closed: each vertex joins two ends
            if at
                .iter()
                .any(|v| at.iter().filter(|w| *w == v).count() != 2)
            {
                return None;
            }
            let (o, a, radius, _) = wrap::cylinder_of(body, by)?;
            match body.face(*wall.first()?)?.surface() {
                Surface::Plane(pl) => {
                    // A closed curve of a plane that crosses the axis goes round the cylinder.
                    let n = Vec3::from(pl.frame().z());
                    let slope = a.dot(n);
                    let on = o + a * ((pl.frame().origin() - o).dot(n) / slope);
                    // At `depth` from the wall the hole's side is this far along the axis from where
                    // the axis crosses the wall, and no further; 1 mm more leaves it clear of the slab.
                    let tilt = a.cross(n).length();
                    let half = (depth + radius * tilt + 1.0) / slope.abs();
                    let from = on - a * half;
                    half.is_finite().then_some(Hole {
                        rim,
                        from,
                        along: a,
                        length: 2.0 * half,
                        radius,
                    })
                }
                Surface::Cylinder(c) => {
                    let (wo, wa, r) = (
                        c.frame().origin(),
                        Vec3::from(c.frame().z()),
                        c.radius().mm(),
                    );
                    // The point of the hole's axis nearest the wall's.
                    let across = a.cross(wa);
                    let n = Vec3::from(across.normalized()?);
                    let off = (o - wo).dot(n).abs();
                    let foot = o + a * ((wo - o).cross(wa).dot(across) / across.dot(across));
                    // Every line of the hole passes inside the slab's inner circle, so it crosses the
                    // wall once each way from there, and the hole's rim goes round it.
                    if off + radius >= r - depth {
                        return None;
                    }
                    // Which way it leaves the wall's axis, read square to that axis: along a hole
                    // that leans, a point of its rim can lie behind the foot.
                    let on = body.edge(*rim.first()?)?.start().point();
                    let out = (on - foot).dot(a - wa * a.dot(wa)) >= 0.0;
                    let along = if out { a } else { -a };
                    Some(Hole {
                        rim,
                        from: foot,
                        along,
                        length: (r + depth + radius + 1.0) / across.length(),
                        radius,
                    })
                }
                _ => None,
            }
        })
        .collect()
}

fn same_cylinder(body: &Brep, a: FaceId, b: FaceId) -> bool {
    a == b
        || body
            .face(a)
            .zip(body.face(b))
            .is_some_and(|(a, b)| a.surface() == b.surface())
}

/// The slab of a cylindrical wall that goes round whole between two circles about its axis, but for
/// `holes`: the ring between two cylinders. `None` for any other wall.
fn ring(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    rims: &[Edge<'_>],
    beside: &Rims,
    holes: &[Hole],
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Slab>, EmbossError> {
    let Some((o, a, r, outside)) = wall.first().and_then(|&f| wrap::cylinder_of(body, f)) else {
        return Ok(None);
    };
    let zone = cx.doc.resolution().zone().mm();
    let mut ends: Vec<f64> = Vec::new();
    let mut at_end: Vec<(f64, EdgeId)> = Vec::new();
    for e in rims {
        if holes.iter().any(|h| h.rim.contains(&e.id())) {
            continue;
        }
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = e.shape()
        else {
            return Ok(None);
        };
        let at = c.frame().origin() - o;
        let height = at.dot(a);
        if (at - a * height).length() > zone
            || (c.radius().mm() - r).abs() > zone
            || Vec3::from(c.frame().z()).cross(a).length() * r > zone
        {
            return Ok(None);
        }
        at_end.push((height, e.id()));
        if !ends.iter().any(|h| (h - height).abs() <= zone) {
            ends.push(height);
        }
    }
    let [lo, hi] = ends[..] else {
        return Ok(None);
    };
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    let to = if outside { r + depth } else { r - depth };
    // One segment round each, so that the cap is one face.
    let circle = |r: f64, sense: Sense| vec![Segment::circle(Point2::new(0.0, 0.0), r, sense)];
    let made = Region::new(
        circle(r.max(to), Sense::Forward),
        vec![circle(r.min(to), Sense::Reversed)],
        cx.doc.resolution(),
    )
    .ok()
    .zip(
        body.face(*wall.first().unwrap_or(&FaceId::from_raw(0)))
            .and_then(|f| match f.surface() {
                Surface::Cylinder(c) => Frame::new(o, a, Vec3::from(c.frame().x())),
                _ => None,
            }),
    );
    let Some((region, frame)) = made else {
        return Ok(None);
    };
    let span = scx_make::Span::new(Length::from_mm(lo), Length::from_mm(hi));
    let body = scx_make::extrude(&region, &frame, span, cx)
        .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?
        .body;
    // its two ends are its plane faces
    let sides = body.faces().map(|f| {
        let by = match f.surface() {
            Surface::Cylinder(c) if (c.radius().mm() - r).abs() < (c.radius().mm() - to).abs() => {
                return (f.id(), None);
            }
            Surface::Plane(p) => {
                let height = (p.frame().origin() - o).dot(a);
                let near = |h: f64| (h - lo).abs() < (h - hi).abs();
                at_end
                    .iter()
                    .filter(|(h, _)| near(*h) == near(height))
                    .map(|&(_, e)| e)
                    .collect()
            }
            _ => BTreeSet::new(),
        };
        (f.id(), Some(by))
    });
    let faces = labelled(sides);
    Ok(Some(Slab {
        body,
        faces,
        rims: beside.clone(),
    }))
}

/// The labels of the slab's faces, each given with the wall's edges along it (`None` for the wall, empty for
/// its offset).
fn labelled(sides: impl Iterator<Item = (FaceId, Option<BTreeSet<EdgeId>>)>) -> Labels {
    sides
        .map(|(f, along)| {
            let from = match along {
                None => From::Wall,
                Some(edges) if edges.is_empty() => From::Cap,
                Some(edges) => From::Beside(edges),
            };
            (f, from)
        })
        .collect()
}

/// The wall's faces in connected pieces, every face of a piece with its natural normal on the same
/// side of the material: the normal points away from it (`true`) or into it.
fn pieces(body: &Brep, wall: &BTreeSet<FaceId>) -> Option<Vec<(Vec<FaceId>, bool)>> {
    let mut left: BTreeMap<FaceId, bool> = BTreeMap::new();
    for &f in wall {
        left.insert(f, outward(body.face(f)?)? > 0.0);
    }
    let mut out = Vec::new();
    while let Some((first, away)) = left.pop_first() {
        let mut piece = vec![first];
        let mut at = 0;
        while let Some(&f) = piece.get(at) {
            at += 1;
            for u in body.face(f)?.uses() {
                for fin in u.edge().fins() {
                    if left.get(&fin.face) == Some(&away) {
                        left.remove(&fin.face);
                        piece.push(fin.face);
                    }
                }
            }
        }
        out.push((piece, away));
    }
    Some(out)
}

/// The wall as a sheet, the openings of the edges `closing` closed, thickened by `depth`.
fn thickened(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    beside: &Rims,
    closing: &BTreeSet<EdgeId>,
    depth: f64,
    cx: &mut Cx<'_>,
) -> Result<Slab, EmbossError> {
    let d = Length::from_mm(depth.abs());
    let open = |e: scx_brep::FinishCause| fail(Stage::Make, EmbossCause::Sheet(e));
    let mut parts = Vec::new();
    let mut labels = Vec::new();
    let pieces = pieces(body, wall).ok_or_else(|| fail(Stage::Params, EmbossCause::NoWall))?;
    for (piece, away) in pieces {
        let gone: Vec<FaceId> = body
            .faces()
            .map(scx_brep::Face::id)
            .filter(|f| !piece.contains(f))
            .collect();
        let mut sheet = body
            .without_faces(&gone, cx.doc)
            .map_err(|e| open(e.cause))?;
        if !closing.is_empty() {
            sheet = closed(&sheet, closing, cx).map_err(open)?;
        }
        let how = if away == (depth > 0.0) {
            Thicken::Out(d)
        } else {
            Thicken::In(d)
        };
        let part = thicken(&sheet, how, Join::Extend, cx)
            .map_err(|e| fail(Stage::Make, EmbossCause::Offset(e)))?
            .body;
        // The wall's own faces and edges keep their ids in it; a side stands on such an edge.
        let faces = labelled(part.faces().map(|f| {
            let by = (!wall.contains(&f.id())).then(|| side(f, beside));
            (f.id(), by)
        }));
        parts.push(part);
        labels.push(faces);
    }
    let (Some((first, rest)), Some((own, with))) = (parts.split_first(), labels.split_first())
    else {
        return Err(fail(Stage::Params, EmbossCause::NoFace));
    };
    let (body, faces) = if rest.is_empty() {
        (first.clone(), own.clone())
    } else {
        let rest: Vec<&Brep> = rest.iter().collect();
        joined((first, own), &rest, with, BooleanOp::Union, cx)?
    };
    Ok(Slab {
        body,
        faces,
        rims: beside.clone(),
    })
}

/// The sheet with the rims `rims` gone from its faces.
fn closed(
    sheet: &Brep,
    rims: &BTreeSet<EdgeId>,
    cx: &Cx<'_>,
) -> Result<Brep, scx_brep::FinishCause> {
    let rim = |e: EdgeId| rims.contains(&e);
    let mut draft = sheet.edit();
    for f in sheet.faces() {
        if f.uses().any(|u| rim(u.edge().id()))
            && let Some(record) = draft.face_mut(f.id())
        {
            record.loops.retain(|l| !l.uses.iter().all(|u| rim(u.edge)));
        }
    }
    let gone: Vec<Edge<'_>> = sheet.edges().filter(|e| rim(e.id())).collect();
    for e in &gone {
        draft.remove_edge(e.id());
    }
    for v in sheet.vertices() {
        if v.edges().all(|e| rim(e.id())) {
            draft.remove_vertex(v.id());
        }
    }
    draft.finish(cx.doc).map(|(b, _)| b).map_err(|e| e.cause)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::op::PlainCx;

    /// A ring 0.1 wide, 1e4 from the origin, its outer circle in one arc and its inner one in five of
    /// uneven length: the outer is told from the inner, and the outline is the ring.
    #[test]
    fn a_thin_ring_s_outer_circle_is_told_from_its_inner_one() {
        let doc = scx_brep::Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let c = Point2::new(1e4, -1e4);
        let at = |turn: f64| {
            let (s, k) = scx_num::fmath::sin_cos(turn);
            Point2::new(c.x + 9.9 * k, c.y + 9.9 * s)
        };
        let cuts = [0.0, 0.1, 0.7, 2.5, 4.0];
        let inner: Vec<Segment> = (0..5)
            .map(|i| Segment::arc(c, at(cuts[i]), at(cuts[(i + 1) % 5]), Sense::Forward))
            .collect();
        for above in [true, false] {
            let outer = vec![Segment::circle(c, 10.0, Sense::Forward)];
            let region = Region::new(outer, vec![inner.clone()], doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
            let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx).unwrap();
            // the end cap's outline from above, and the start's from below
            let (face, on) = if above {
                (made.faces.end, Frame::WORLD)
            } else {
                let down = Frame::new(Point3::new(0.0, 0.0, 0.0), -Vec3::Z, Vec3::X).unwrap();
                (made.faces.start, down)
            };
            let (got, across) =
                outline(&made.body, &BTreeSet::from([face]), &[], &on, &mut cx).unwrap();
            assert_eq!(got.holes().len(), 1);
            assert_eq!([across[0].len(), across[1].len()], [1, 5]);
            let want = PI * (100.0 - 9.9 * 9.9);
            assert!((got.area() - want).abs() < 1e-6, "{} {want}", got.area());
        }
    }
}
