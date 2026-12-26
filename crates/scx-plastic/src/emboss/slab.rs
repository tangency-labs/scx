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
//! An opening of the wall whose sides run straight one way goes on through the slab that way ([`Hole`]):
//! square to a round wall its side would flare, and an opening in a bore would narrow under raised text.
//! What is straight is read in `straight`, for a drilled hole, a square one, a slot and one held as a net
//! alike. Any other opening of a round wall stands square to it, and is named ([`Slab::flared`]): text raised
//! over it is refused.

use core::cmp::Ordering;
use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, VertexId};
use scx_curve::Curve;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_planar::{Polycurve, Region, Seg2, Segment, SketchPiece};
use scx_surface::Surface;

use super::channel;
use super::clip::{self, From, Labels};
use super::opening::{self, Around, Run};
use super::rims::{self, Rims, Rule};
use super::straight::{self, Section};
use super::tapered::{self, Drill, On, Way};
use super::{EmbossCause, EmbossError, fail, wrap};
use crate::error::Stage;

/// An opening of the wall whose sides run one way, met by the wall in one closed curve round it.
pub(super) struct Hole {
    /// The wall's edges on it.
    pub(super) rim: BTreeSet<EdgeId>,
    /// Which way it goes through the slab.
    pub(super) along: Vec3,
    pub(super) across: Across,
}

/// What an opening is across its way, and the part of it that passes the slab.
pub(super) enum Across {
    /// A stored cylinder's circle, its material outside it: from this point of its axis, this far.
    Round {
        radius: f64,
        from: Point3,
        length: f64,
    },
    /// Any other section, and how far along the way from its plane the part starts and ends.
    Section(Section, [f64; 2]),
    /// A cone, narrower or wider along its way.
    Cone(Drill),
}

/// Why an opening does not go on through the slab the way its sides run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Flare {
    /// Its sides do not run one way, nor on one cone, or it is not proved to pass the slab.
    NotStraight,
    /// It is not decided whether it is one ([`Around::Unread`]).
    Undecided,
    /// Its cone comes to its apex in the slab.
    Closes,
    /// Its cone runs into another opening in the slab.
    Meets,
}

/// The slab, and what each face of it stands at.
pub(super) struct Slab {
    pub(super) body: Brep,
    /// [`From::Wall`] where it starts, [`From::Cap`] for its other end, [`From::Beside`] for a side.
    pub(super) faces: Labels,
    /// The wall's edges the sides are labelled with.
    pub(super) rims: Rims,
    /// The faces across the runs of the wall's edges along which the slab's sides may leave the body's own, and
    /// why. On a flat wall only those of openings with a side ruled by lines at a slant to the wall's normal.
    pub(super) flared: BTreeMap<FaceId, Flare>,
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
/// `wrapped` is for a profile bent round the wall: the edges of the openings the slab goes on across. Such a
/// profile's own sides stand square to the wall, and so do the slab's along every opening but a drilled round
/// hole (D105, PF7632). Without it every opening that is straight goes on its own way.
pub(super) fn slab(
    body: &Brep,
    wall: &[FaceId],
    flat: Option<&Frame>,
    wrapped: Option<&BTreeSet<EdgeId>>,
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
    let mut holes = holes(body, &wall, &rims, depth);
    let mut closing_in = BTreeSet::new();
    let runs = if let Some(shut) = wrapped {
        holes.retain(|h| h.rim.is_disjoint(shut));
        Vec::new()
    } else {
        let runs = runs(body, &wall, &rims, &holes);
        holes.extend(straight_holes(body, &wall, &runs, &holes, depth, cx));
        if depth > 0.0 {
            let (cones, shut) = cones(body, &wall, &runs, &holes, depth, cx);
            holes.extend(cones);
            closing_in = shut;
        }
        if flat.is_none() {
            holes.extend(channel::channels(body, &wall, &rims, &holes, depth, cx));
        }
        runs
    };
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
        let closing = drilled
            .chain(wrapped.into_iter().flatten())
            .copied()
            .collect();
        thickened(body, &wall, &beside, &closing, depth, cx)?
    };
    let mut whole = drilled(body, whole, &holes, cx)?;
    whole.flared = flares(body, &runs, &holes, &closing_in, flat, cx, depth);
    let met = met(&whole, &holes, &runs);
    whole.flared.extend(met);
    Ok(whole)
}

/// The tapered openings among `runs` not drilled yet, and the first edge of each that closes in the slab.
fn cones(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    runs: &[Run],
    others: &[Hole],
    depth: f64,
    cx: &Cx<'_>,
) -> (Vec<Hole>, BTreeSet<EdgeId>) {
    let zone = cx.doc.resolution().zone().mm();
    let (mut holes, mut shut) = (Vec::new(), BTreeSet::new());
    let Some(wall) = wall.first().and_then(|&f| body.face(f)) else {
        return (holes, shut);
    };
    let on = match wall.surface() {
        Surface::Plane(p) => {
            let Some(out) = outward(wall) else {
                return (holes, shut);
            };
            let n = Vec3::from(p.frame().z()) * out;
            On::Flat(p.frame().origin(), n, depth)
        }
        Surface::Cylinder(c) => {
            On::Round(c.frame(), radii(body, wall.id(), c.radius().mm(), depth))
        }
        _ => return (holes, shut),
    };
    for run in runs.iter().filter(|r| r.around == Around::Opening) {
        let rim: BTreeSet<EdgeId> = run.edges.iter().map(|(e, _)| *e).collect();
        if rim.iter().any(|&e| drills(others, e)) {
            continue;
        }
        match tapered::way(body, &run.edges, &on, zone) {
            Some(Way::Through(drill)) => holes.push(Hole {
                rim,
                along: drill.frame.z().into(),
                across: Across::Cone(drill),
            }),
            Some(Way::Closes) => shut.extend(rim),
            None => {}
        }
    }
    (holes, shut)
}

/// Whether `run` goes round a flat milled in a round wall: one plane along the axis,
/// in one face or two, between planes square to it.
/// The wall is cut off there as at a chamfer and the slab stands square to it, as where a flat runs out
/// through the wall's end.
fn milled_flat(body: &Brep, run: &Run) -> bool {
    let wall = run.edges.first().and_then(|&(e, by)| {
        let fins = body.edge(e)?.fins().map(|f| f.face).find(|f| *f != by)?;
        match body.face(fins)?.surface() {
            Surface::Cylinder(c) => Some(Vec3::from(c.frame().z())),
            _ => None,
        }
    });
    let Some(axis) = wall else { return false };
    let mut floor: Option<Frame> = None;
    let planes = run.edges.iter().all(|&(_, by)| {
        let Some(Surface::Plane(p)) = body.face(by).map(Face::surface) else {
            return false;
        };
        let on = *p.frame();
        let n = Vec3::from(on.z());
        if n.dot(axis).abs() > 1.0 - 1e-9 {
            return true;
        }
        let first = *floor.get_or_insert(on);
        n.dot(axis).abs() < 1e-9
            && n.cross(first.z().into()).length() < 1e-9
            && (on.origin() - first.origin()).dot(n).abs() < 1e-9
    });
    planes && floor.is_some()
}

/// The faces of the openings among `runs` that `holes` does not carry on, `shut` the edges of those that close.
fn flares(
    body: &Brep,
    runs: &[Run],
    holes: &[Hole],
    shut: &BTreeSet<EdgeId>,
    flat: Option<&Frame>,
    cx: &Cx<'_>,
    depth: f64,
) -> BTreeMap<FaceId, Flare> {
    let mut out = BTreeMap::new();
    for run in runs.iter().filter(|r| r.around != Around::End) {
        if run.edges.iter().any(|&(e, _)| drills(holes, e)) || milled_flat(body, run) {
            continue;
        }
        let why = if run.edges.iter().any(|(e, _)| shut.contains(e)) {
            Flare::Closes
        } else if run.around == Around::Unread {
            Flare::Undecided
        } else {
            Flare::NotStraight
        };
        // On a flat wall the slab's own side is right along a side square to it. One ruled by lines that leave
        // the wall at another slant goes on that way, and is named; a rounded edge has no way on.
        let zone = cx.doc.resolution().zone().mm();
        let slants = |n: Vec3| {
            let mut sides = run.edges.iter().filter_map(|&(_, by)| body.face(by));
            sides.any(|f| {
                straight::leaves(f.surface(), n, depth.abs(), zone)
                    && straight::drift(f.surface(), n, depth.abs()).is_none_or(|d| d > zone)
            })
        };
        let named = flat.is_none_or(|on| why == Flare::NotStraight && slants(on.z().into()));
        if named || why == Flare::Closes {
            out.extend(run.edges.iter().map(|&(_, by)| (by, why)));
        }
    }
    out
}

/// The faces of the tapered ones of `holes` that run into another opening of the wall in the slab: their side
/// there borders that opening's.
fn met(slab: &Slab, holes: &[Hole], runs: &[Run]) -> Vec<(FaceId, Flare)> {
    let open = |e: &EdgeId| {
        drills(holes, *e)
            || runs
                .iter()
                .any(|r| r.around != Around::End && r.edges.iter().any(|(of, _)| of == e))
    };
    let mut out = Vec::new();
    for h in holes.iter().filter(|h| matches!(h.across, Across::Cone(_))) {
        let own = |f: FaceId| matches!(slab.faces.get(&f), Some(From::Beside(of)) if !of.is_disjoint(&h.rim));
        let other = |f: FaceId| {
            !own(f) && matches!(slab.faces.get(&f), Some(From::Beside(of)) if of.iter().any(open))
        };
        let meets = slab
            .body
            .edges()
            .any(|e| e.fins().any(|f| own(f.face)) && e.fins().any(|f| other(f.face)));
        if meets {
            let by = h.rim.iter().filter_map(|e| slab.rims.get(e));
            out.extend(by.map(|r| (r.by, Flare::Meets)));
        }
    }
    out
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
    let level = |f: Face<'_>| -> Result<bool, EmbossError> {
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
pub(super) fn across(d: Vec3) -> Vec3 {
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
    let mut holes = holes(body, &wall, &rims, depth);
    let runs = runs(body, &wall, &rims, &holes);
    holes.extend(straight_holes(body, &wall, &runs, &holes, depth, cx));
    let mut shut = BTreeSet::new();
    if depth > 0.0 {
        let (cones, closing) = cones(body, &wall, &runs, &holes, depth, cx);
        holes.extend(cones);
        shut = closing;
    }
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
        flared: flares(body, &runs, &holes, &shut, Some(on), cx, depth),
    };
    let mut whole = drilled(body, whole, &holes, cx)?;
    let met = met(&whole, &holes, &runs);
    whole.flared.extend(met);
    Ok(whole)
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
        .flat_map(Face::uses)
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
    let (mut drills, mut labels) = (Vec::new(), Vec::new());
    // a cone can run into another drill, and what a face of two tools joined first came from is not kept:
    // each is taken off by itself
    let mut cones = Vec::new();
    for h in holes {
        let make = |e| fail(Stage::Make, EmbossCause::Make(e));
        // One rule for the whole rim: its faces run one way.
        let (drill, rule) = match &h.across {
            Across::Round {
                radius,
                from: start,
                length,
            } => {
                let frame = Frame::new(*start, h.along, across(h.along))
                    .ok_or_else(|| fail(Stage::Params, EmbossCause::Frame))?;
                let (r, l) = (Length::from_mm(*radius), Length::from_mm(*length));
                let made = scx_make::cylinder(&frame, r, l, cx).map_err(make)?;
                let on = h.rim.first().and_then(|e| whole.rims.get(e));
                (made.body, on.and_then(|r| rims::bore(from, r.by)))
            }
            Across::Section(section, [lo, hi]) => {
                let drill = section.swept(*lo, *hi, cx).map_err(make)?;
                (drill, Some(Rule::Along(h.along)))
            }
            Across::Cone(c) => {
                let [start, end] = c.radii.map(Length::from_mm);
                let made = scx_make::cone(&c.frame, [start, end], Length::from_mm(c.length), cx);
                let rule = Rule::Cone(c.apex, h.along);
                (made.map_err(make)?.body, Some(rule))
            }
        };
        if let Some(rule) = rule {
            for e in &h.rim {
                if let Some(rim) = whole.rims.get_mut(e) {
                    rim.rule = rule;
                }
            }
        }
        let side = From::Beside(h.rim.clone());
        let label: Labels = drill.faces().map(|f| (f.id(), side.clone())).collect();
        if matches!(h.across, Across::Cone(_)) {
            cones.push((drill, label));
        } else {
            labels.push(label);
            drills.push(drill);
        }
    }
    let (mut body, mut faces) = (whole.body, whole.faces);
    if !drills.is_empty() {
        let drills: Vec<&Brep> = drills.iter().collect();
        let op = BooleanOp::Subtract;
        (body, faces) = joined((&body, &faces), &drills, &labels, op, cx)?;
    }
    // perf: one Boolean for each cone
    for (cone, label) in cones {
        let op = BooleanOp::Subtract;
        (body, faces) = joined((&body, &faces), &[&cone], &[label], op, cx)?;
    }
    Ok(Slab {
        body,
        faces,
        rims: whole.rims,
        flared: whole.flared,
    })
}

/// 1 where a face's natural normal points away from its material, -1 where into it; `None` for a
/// face with material on both sides or on neither.
pub(super) fn outward(f: Face<'_>) -> Option<f64> {
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region().is_solid());
    match (front, back) {
        (false, true) => Some(1.0),
        (true, false) => Some(-1.0),
        _ => None,
    }
}

/// The side of the slab at `f`: those of the wall's edges `beside` that are in it.
fn side(f: Face<'_>, beside: &Rims) -> BTreeSet<EdgeId> {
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

/// The least and the most radius of the slab on the cylinder `wall` of radius `r`, `depth` thick out of the
/// material: the wall itself is one of them, and the slab is all to one side of it.
pub(super) fn radii(body: &Brep, wall: FaceId, r: f64, depth: f64) -> [Ivl; 2] {
    let out = wrap::cylinder_of(body, wall).is_some_and(|(_, _, _, outside)| outside);
    let (r, thick) = (Ivl::from(r), Ivl::from(depth.abs()));
    if out == (depth > 0.0) {
        [r, r + thick]
    } else {
        [r - thick, r]
    }
}

/// The boundary `rims` of `wall` in its runs, the rim of each of `holes` one of its own.
fn runs(body: &Brep, wall: &BTreeSet<FaceId>, rims: &[Edge<'_>], holes: &[Hole]) -> Vec<Run> {
    let apart: Vec<&BTreeSet<EdgeId>> = holes.iter().map(|h| &h.rim).collect();
    opening::runs(body, wall, rims, &apart)
}

/// Whether one of `holes` is drilled along the edge.
fn drills(holes: &[Hole], e: EdgeId) -> bool {
    holes.iter().any(|h| h.rim.contains(&e))
}

/// The openings among `runs` that are no stored cylinder but run straight one way (`straight`): each side
/// proved within the resolution of its own surface run on, over all of the way through the slab. On a flat
/// wall one square to it is left to the slab, whose side is the same there.
fn straight_holes(
    body: &Brep,
    wall: &BTreeSet<FaceId>,
    runs: &[Run],
    round: &[Hole],
    depth: f64,
    cx: &Cx<'_>,
) -> Vec<Hole> {
    let zone = cx.doc.resolution().zone().mm();
    let Some(on) = wall.first().and_then(|&f| body.face(f)) else {
        return Vec::new();
    };
    runs.iter()
        .filter(|r| r.around == Around::Opening && !r.edges.iter().any(|&(e, _)| drills(round, e)))
        .filter_map(|run| {
            let run = &run.edges;
            let by: Vec<FaceId> = run.iter().map(|(_, by)| *by).collect();
            straight::ways(body, &by)
                .into_iter()
                .find_map(|way| straight_hole(body, on, run, way, depth, zone))
        })
        .collect()
}

/// The opening `run` goes round of the wall that `on` is a face of, where each side of it is proved to run
/// along `way`.
fn straight_hole(
    body: &Brep,
    on: Face<'_>,
    run: &[(EdgeId, FaceId)],
    way: Vec3,
    depth: f64,
    zone: f64,
) -> Option<Hole> {
    let (section, ends) = match on.surface() {
        Surface::Plane(pl) => {
            let n = Vec3::from(pl.frame().z());
            if straight::drift_of(n, way, depth.abs())? <= zone {
                return None;
            }
            let way = if way.dot(n) < 0.0 { -way } else { way };
            let section = Section::of(body, run, (way, across(way)), zone)?;
            let slope = way.dot(n);
            let f = &section.frame;
            let (x, y) = (Vec3::from(f.x()).dot(n), Vec3::from(f.y()).dot(n));
            let [[x0, x1], [y0, y1]] = section.extent();
            let up = (pl.frame().origin() - f.origin()).dot(n);
            let heights =
                [(x0, y0), (x1, y0), (x0, y1), (x1, y1)].map(|(p, q)| (up - x * p - y * q) / slope);
            let [lo, hi] = heights
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &h| {
                    [lo.min(h), hi.max(h)]
                });
            // 1 mm more leaves it clear of the slab
            let past = (depth.abs() + 1.0) / slope;
            (section, [lo - past, hi + past])
        }
        Surface::Cylinder(c) => {
            let n = way.cross(c.frame().z().into()).normalized()?;
            let section = Section::of(body, run, (way, n.into()), zone)?;
            let slab = radii(body, on.id(), c.radius().mm(), depth);
            let ends = passes(&section.frame, section.extent(), c.frame(), slab)?;
            (section, ends)
        }
        _ => return None,
    };
    let way = Vec3::from(section.frame.z());
    let length = (Ivl::from(ends[1]) - Ivl::from(ends[0])).hi;
    let straight = run.iter().all(|&(_, f)| {
        body.face(f)
            .and_then(|f| straight::drift(f.surface(), way, length))
            .is_some_and(|d| d <= zone)
    });
    straight.then(|| Hole {
        rim: run.iter().map(|(e, _)| *e).collect(),
        along: way,
        across: Across::Section(section, ends),
    })
}

/// How far `p` is from the axis of `on`.
pub(super) fn away(p: Vec3<Ivl>, on: &Frame) -> Ivl {
    let held = |v: Vec3| v.map(Ivl::from);
    let a = held(on.z().into());
    (p - held(on.origin().to_vec())).cross(a).norm() / a.norm()
}

/// Where the drill of a section starts and ends along the z of its frame `f`, so that it goes through
/// one side of the slab about the axis of `on`, from its least radius to its most, and not the other. The
/// section lies in the box `[[x0, x1], [y0, y1]]`.
///
/// The box's middle place is only a candidate. At the end there each corner is proved inside the least
/// radius, so all of the box is, a disc being convex: every line of the drill then crosses the slab once
/// each way from there. At the other end each corner is proved past the most, the same way square to the axis.
/// `None` where that is not proved. The two places are the ones proved, to be swept between as they are.
pub(super) fn passes(
    f: &Frame,
    [[x0, x1], [y0, y1]]: [[f64; 2]; 2],
    on: &Frame,
    [least, most]: [Ivl; 2],
) -> Option<[f64; 2]> {
    let a = Vec3::from(on.z());
    let z = Vec3::from(f.z());
    let square = |v: Vec3| v - a * v.dot(a);
    let (w, d) = (square(f.origin() - on.origin()), square(z));
    let middle = |y: f64| -(w + square(f.y().into()) * y).dot(d) / d.dot(d);
    let (m0, m1) = (middle(y0), middle(y1));
    let mid = 0.5 * (m0 + m1);
    let length = (most.hi + 1.0) / d.length() + 0.5 * (m0 - m1).abs();
    // the rim is at 0 on the way
    let far = if mid < 0.0 {
        mid + length
    } else {
        mid - length
    };
    let held = |v: Vec3| v.map(Ivl::from);
    let corner = |x: f64, y: f64, up: f64| {
        held(f.origin().to_vec())
            + held(f.x().into()) * Ivl::from(x)
            + held(f.y().into()) * Ivl::from(y)
            + held(z) * Ivl::from(up)
    };
    // square to the axis in the plane of the axis and the way, however long
    let out = held(a).cross(held(z)).cross(held(a));
    let holds = [(x0, y0), (x1, y0), (x0, y1), (x1, y1)]
        .into_iter()
        .all(|(x, y)| {
            let end = corner(x, y, far) - held(on.origin().to_vec());
            let past = end.dot(out) / out.norm();
            let past = if mid < 0.0 { past.lo } else { -past.hi };
            away(corner(x, y, mid), on).hi < least.lo && past > most.hi
        });
    holds.then_some([mid.min(far), mid.max(far)])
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
                    // At the depth from the wall the hole's side is this far along the axis from where
                    // the axis crosses the wall, and no further; 1 mm more leaves it clear of the slab.
                    let tilt = a.cross(n).length();
                    let half = (depth.abs() + radius * tilt + 1.0) / slope.abs();
                    let from = on - a * half;
                    half.is_finite().then_some(Hole {
                        rim,
                        along: a,
                        across: Across::Round {
                            radius,
                            from,
                            length: 2.0 * half,
                        },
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
                    let foot = o + a * ((wo - o).cross(wa).dot(across) / across.dot(across));
                    // The hole's disc about there is inside the slab's inner circle, so every line of the
                    // hole crosses the wall once each way from there, and the hole's rim goes round it.
                    // Bounded, with how far the point as computed is off the hole's own axis: one that only
                    // touches the circle is not taken, nor one along the wall's axis, whose point is NaN.
                    let at = foot.to_vec().map(Ivl::from);
                    let own = body.face(by).and_then(|f| match f.surface() {
                        Surface::Cylinder(c) => Some(*c.frame()),
                        _ => None,
                    })?;
                    let off = away(at, c.frame()) + away(at, &own) + Ivl::from(radius);
                    let [Ivl { lo: within, .. }, _] = radii(body, *wall.first()?, r, depth);
                    if off.hi.partial_cmp(&within) != Some(Ordering::Less) {
                        return None;
                    }
                    // Which way it leaves the wall's axis, read square to that axis: along a hole
                    // that leans, a point of its rim can lie behind the foot.
                    let on = body.edge(*rim.first()?)?.start().point();
                    let out = (on - foot).dot(a - wa * a.dot(wa)) >= 0.0;
                    let along = if out { a } else { -a };
                    Some(Hole {
                        rim,
                        along,
                        across: Across::Round {
                            radius,
                            from: foot,
                            length: (r + depth.abs() + radius + 1.0) / across.length(),
                        },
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
        flared: BTreeMap::new(),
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
            .map(Face::id)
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
        flared: BTreeMap::new(),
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

    /// A section 0.5 x 0.1 whose way leans by some 1e-6 from a bore's axis, 1e7 along it. One of its lines stays
    /// 5e-5 outside the slab's least radius of 29, which the normal of the two directions alone, rounded, does not
    /// tell over that length; one a hundredth narrower lies inside. Whichever point of its axis the bore is held at.
    #[test]
    fn a_line_of_a_section_just_outside_the_slab_is_seen_from_far_along_the_axis() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let near = Frame::new(Point3::ORIGIN, a, Vec3::X).unwrap();
        let a = Vec3::from(near.z());
        let way = Vec3::new(1.000_001, 1.999_998, 3.000_003)
            .normalized()
            .unwrap();
        let n = Vec3::from(way.cross(a).normalized().unwrap());
        let at = Point3::new(
            2_672_586.964_973_089_8,
            5_345_216.921_397_112,
            8_017_851.019_990_7,
        );
        let radii = [29.0, 31.0].map(Ivl::from);
        for origin in [Point3::ORIGIN, Point3::ORIGIN + a * 1e7] {
            let on = Frame::new(origin, a, Vec3::X).unwrap();
            for turned in [way.into(), -Vec3::from(way)] {
                let f = Frame::new(at, turned, n).unwrap();
                let over = |x: f64| passes(&f, [[0.0, x], [0.0, 0.1]], &on, radii);
                assert_eq!(over(0.5), None, "{origin:?}");
                let [lo, hi] = over(0.49).unwrap();
                assert!(lo <= 0.0 && hi >= 0.0, "{lo} {hi}");
            }
        }
    }

    /// The end of the drill inside the slab is the very place the section is proved inside at: got from the
    /// other end and the length instead it came out 1e-16 short of it, and the section's corner outside. Along
    /// the way and against it.
    #[test]
    fn a_drill_ends_where_its_section_is_proved_inside() {
        let on = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let (r, depth) = (Ivl::from(0.002), Ivl::from(0.001_776_393_202_250_001));
        let (least, most) = (r - depth, r + depth);
        for turn in [1.0, -1.0] {
            let way = Vec3::new(-0.6, 0.0, 0.8) * turn;
            let f = Frame::new(Point3::new(0.002, 0.0, 0.0), way, Vec3::Y).unwrap();
            // the frame's y turns with the way
            let y = [[0.0, 0.0005], [-0.0005, 0.0]][usize::from(turn < 0.0)];
            let ends = passes(&f, [[0.0, 0.0001], y], &on, [least, most]).unwrap();
            let near = if turn > 0.0 { ends[1] } else { ends[0] };
            for x in [0.0, 0.0001] {
                for y in y {
                    let at = [
                        (Vec3::from(f.x()), x),
                        (f.y().into(), y),
                        (f.z().into(), near),
                    ]
                    .into_iter()
                    .fold(f.origin().to_vec().map(Ivl::from), |p, (v, by)| {
                        p + v.map(Ivl::from) * Ivl::from(by)
                    });
                    assert!(away(at, &on).hi < least.lo, "{turn} {x} {y}: {near}");
                }
            }
        }
    }
}
