// Written for solidcorex. Apache-2.0.
//! The round corner of a pocket, a window or an inside corner whose rim tube pinches at the
//! corner's axis in a rounded outset (the pin's `tube_pinch::corners`, #33343; row PF4749).
//!
//! **The event.** A wall `W` on part of a cylinder of radius `rho` about the line `C + t a`, the
//! material outside it, between two planes `P0` and `P1` parallel to the axis that it meets
//! tangentially along straight edges (the straight walls either side of the corner), and two
//! planes square to the axis: the top `T` (a rim, convex) and the other end (a second rim, or a
//! floor the outset leaves below the apex). The outset is by `d >= rho`, so the tube about the
//! rim's arc folds at the axis and the join refuses it ([`OffsetError::TubeFolds`]).
//!
//! **The geometry.** With the walls made sharp (`W` removed, `P0` and `P1` run on to their
//! line `K + t a`) the body `B_s` lies inside `B`, and its outset inside `B`'s. They differ only
//! over the corner, above the apex height `h* = sqrt(d^2 - rho^2)`: between them lies `R`,
//! bounded by the straight rims' tube cylinders (`B_s`'s outset there) and the corner's torus
//! `v in [pi/2, v*]` over the arc (`v* = acos(-rho / d)`), which meets the cylinders
//! tangentially along its end meridians and closes at the apex `(axis, h*)`. The torus has
//! `rho < d`: a spindle torus's apple ([`scx_surface::SpindlePart`]), not a
//! [`scx_surface::Torus`].
//!
//! **How it is built.** `B_s` is `B` with the walls deleted ([`scx_local::delete_faces`]: a face
//! with four neighbours, two of them tangent planes meeting in a line, closes to that line),
//! offset as before, and in its outset: the top's offset takes the arc of radius `rho` at
//! height `d` in place of its square corner, each cylinder the end meridian in place of its
//! part past the arc's end, the cylinders' common edge is cut at the apex, and the torus patch
//! (the meridian turned about the axis across the arc) is added ([`cornered`]).
//!
//! A corner whose arc is a major arc (a teardrop window's) or that some other face of the
//! body comes within the distance of ([`clear`]) is refused as its tube's fold, with the
//! largest size the pin proves regular, `rho - tol`. Any other step that does not come off
//! leaves the outset to the join as before (the pin's `or_none`): a fallback the pin makes
//! too, so a result the join then builds records [`Owed::PinRetry`] (in `offset_sheet`).
//!
//! Round holes grown past their radius (the pin's `tube_pinch` proper, #33289, row PF4659) are
//! [`holes`]: [`with_pinched_rims`] runs both as the pin's `offset_with_pinched_rims` does, the
//! holes first.

use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, StepBudget};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, VertexId,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{SpindlePart, Surface, TorusPart};

use crate::error::OffsetError;
use crate::join::Offset;

mod holes;

/// A rim of a pinched corner: where its wall meets a plane square to its axis.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CornerRim {
    /// The arc's centre on the axis, in the rim's plane.
    pub(crate) centre: Point3,
    /// The plane's outward normal (unit), along the axis.
    pub(crate) out: Vec3,
    /// The arc's ends, on `P0` and on `P1`.
    pub(crate) ends: [Point3; 2],
    /// The arc's edge.
    pub(crate) edge: EdgeId,
}

/// A corner whose rims' tubes pinch at its axis.
#[derive(Debug, Clone)]
pub(crate) struct Corner {
    /// The wall's face.
    pub(crate) wall: FaceId,
    /// The two straight walls either side, `P0` beside the arc's first end.
    sides: [FaceId; 2],
    /// The two planes square to the axis: the rims' and a floor's.
    ends: [FaceId; 2],
    /// The wall's edges with the sides (the straight lines).
    lines: [EdgeId; 2],
    /// Its rims (one under a floor, two for a wall through the part).
    pub(crate) rims: Vec<CornerRim>,
    /// The cylinder's radius, mm.
    pub(crate) rho: f64,
    /// Whether the corner's rims pinch but this event does not build it: its wall is a major
    /// arc (a teardrop's), or something else of the body comes within the distance of its
    /// region ([`clear`]). Such a corner is refused as its tube's fold.
    pub(crate) blocked: bool,
}

/// The apex height `h* = sqrt(d^2 - rho^2)` over the rim, `0` where `d < rho`.
fn apex_height(rho: f64, d: f64) -> f64 {
    (d * d - rho * rho).max(0.0).sqrt()
}

/// The unit radial direction of `p` from the axis through `c` along unit `a`; `None` on it.
fn radial(p: Point3, c: Point3, a: Vec3) -> Option<Vec3> {
    let off = p - c;
    let w = off - a * off.dot(a);
    let l = w.length();
    (l.is_finite() && l > 0.0).then(|| w * (1.0 / l))
}

/// The sharp corner `K` the arc of radius `rho` about `c` from direction `u0` to `u1` rounds:
/// where the lines tangent at its ends meet.
fn sharp_corner(c: Point3, rho: f64, u0: Vec3, u1: Vec3) -> Point3 {
    c + (u0 + u1) * (rho / (1.0 + u0.dot(u1)))
}

/// Whether two boxes share no point.
fn apart(a: &Extent3d, b: &Extent3d) -> bool {
    a.are_disjoint(b, 0.0)
}

/// The box of the points within `r` of the axis segment from `c + h0 a` to `c + h1 a`; `None`
/// for one not finite.
fn column(c: Point3, a: Vec3, r: f64, h0: f64, h1: f64) -> Option<Extent3d> {
    let (p, q) = (c + a * h0, c + a * h1);
    Extent3d::spanning(p, q)?.expanded(r)
}

/// A face's point and outward normal where it is a plane; `None` for any other face.
fn plane(body: &Brep, f: FaceId) -> Option<(Point3, Vec3)> {
    scx_bodyq::outward_plane(body, f)
        .ok()
        .map(|p| (p.point, p.outward))
}

/// The edges of face `w` with the one face across each, in loop order; `None` where an edge
/// has no face across or more than one (a seam, a non-manifold edge).
fn edges_across(body: &Brep, w: FaceId) -> Option<Vec<(EdgeId, FaceId)>> {
    let face = body.face(w)?;
    let mut out = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let mut across = e.fins().map(|n| n.face).filter(|&g| g != w);
        let (Some(g), None) = (across.next(), across.next()) else {
            return None;
        };
        out.push((e.id(), g));
    }
    Some(out)
}

/// The points of edge `e`'s two vertices.
fn edge_ends(body: &Brep, e: EdgeId) -> Option<[Point3; 2]> {
    let edge = body.edge(e)?;
    Some([edge.start().point(), edge.end().point()])
}

/// One side of the wall: its line edge and plane face.
type Side = (EdgeId, FaceId);
/// One end of the wall: its arc edge, plane face, height along the axis and outward normal.
type End = (EdgeId, FaceId, f64, Vec3);

/// The corner whose wall is the face `w`, where the outset by `d` pinches its rims; `None`
/// otherwise (see the module notes).
fn pinched_corner(body: &Brep, w: FaceId, d: f64, tol: f64) -> Option<Corner> {
    let cyl = scx_bodyq::cylinder_face(body, w).ok()?;
    let (origin, axis, rho) = (
        cyl.axis_point,
        cyl.axis.normalized()?.as_vec(),
        cyl.radius.mm(),
    );
    if !(rho > tol && rho.is_finite() && d >= rho - tol) {
        return None;
    }
    // a hole's wall: the outward normal points at the axis
    if cyl.material_toward_axis {
        return None;
    }
    let face = body.face(w)?;
    let at = face.surface().point(face.uv_box()?.mid());
    let r_at = radial(at, origin, axis)?;
    // its edges: two lines along the axis with planes parallel to it, two arcs with planes
    // square to it, each across one face
    let mut sides: Vec<Side> = Vec::new();
    let mut ends: Vec<End> = Vec::new();
    for (e, g) in edges_across(body, w)? {
        let (p, n) = plane(body, g)?;
        let along = n.dot(axis);
        if along.abs() <= 1e-9 {
            sides.push((e, g));
        } else if (along.abs() - 1.0).abs() <= 1e-9 {
            ends.push((e, g, (p - origin).dot(axis), n));
        } else {
            return None;
        }
    }
    let ([s0, s1], [e0, e1]) = (sides.as_slice(), ends.as_slice()) else {
        return None;
    };
    if s0.1 == s1.1 || e0.1 == e1.1 || (e0.2 - e1.2).abs() <= tol {
        return None;
    }
    // the side planes touch the wall along its lines: their normals along the wall's there
    for &(e, g) in [s0, s1] {
        let [v, _] = edge_ends(body, e)?;
        let u = radial(v, origin, axis)?;
        let (_, n) = plane(body, g)?;
        // the wall's outward normal there is -u: the side's must be too
        if n.dot(u) > -1.0 + 1e-9 {
            return None;
        }
    }
    // each end: a rim (facing away from the wall along the axis) or a floor (facing into it)
    let mut rims = Vec::new();
    for (own, other) in [(e0, e1), (e1, e0)] {
        let (arc, _, h, n) = *own;
        let away = n.dot(axis) * (h - other.2) > 0.0;
        let centre = origin + axis * h;
        let out = n.normalized()?.as_vec();
        if away {
            // the arc's ends, ordered: the one on s0's line first
            let [pa, pb] = edge_ends(body, arc)?;
            let on = |line: EdgeId, p: Point3| {
                edge_ends(body, line)
                    .is_some_and(|ends| ends.iter().any(|v| v.distance(p) <= 10.0 * tol))
            };
            let ends = if on(s0.0, pa) && on(s1.0, pb) {
                [pa, pb]
            } else if on(s0.0, pb) && on(s1.0, pa) {
                [pb, pa]
            } else {
                return None;
            };
            rims.push(CornerRim {
                centre,
                out,
                ends,
                edge: arc,
            });
        } else {
            // a floor: its raised plane must stay under the apex (the dimple not cut)
            let depth = (h - other.2).abs();
            if d - depth > apex_height(rho, d) + tol {
                return None;
            }
        }
    }
    if rims.is_empty() {
        return None;
    }
    // a corner, not a slot's end: the arc short of a half turn
    let mut major = false;
    for rim in &rims {
        let u0 = radial(rim.ends[0], rim.centre, rim.out)?;
        let u1 = radial(rim.ends[1], rim.centre, rim.out)?;
        if u0.dot(u1) <= -1.0 + 1e-6 {
            return None;
        }
        // the wall is the minor arc between its ends (a round corner, not a teardrop's major
        // arc): its middle's direction from the axis lies between the ends' directions, on
        // the side of their sum (sharp_corner, the short arc and the torus's turn all take
        // that arc)
        if r_at.dot(u0 + u1) <= 0.0 {
            major = true;
        }
    }
    let mut corner = Corner {
        wall: w,
        sides: [s0.1, s1.1],
        ends: [e0.1, e1.1],
        lines: [s0.0, s1.0],
        rims,
        rho,
        blocked: major,
    };
    if !corner.blocked {
        corner.blocked = !clear(body, &corner, d, tol);
    }
    Some(corner)
}

/// Whether nothing of `body` but the corner's own faces comes within `d` of its region `R`:
/// each other face apart from the box of the points within `d` of the corner's column over
/// each rim, or behind the rim's plane and apart from the corner's column.
fn clear(body: &Brep, corner: &Corner, d: f64, tol: f64) -> bool {
    let rho = corner.rho;
    let h_star = apex_height(rho, d);
    let own = |f: FaceId| f == corner.wall || corner.sides.contains(&f) || corner.ends.contains(&f);
    for rim in &corner.rims {
        let (c, a) = (rim.centre, rim.out);
        // the region the corner changes lies between its arc and the sharp corner K, at most
        // |K - C| = rho / cos(phi / 2) from the axis (phi the arc's turn), not rho
        let (Some(u0), Some(u1)) = (radial(rim.ends[0], c, a), radial(rim.ends[1], c, a)) else {
            return false;
        };
        let reach = sharp_corner(c, rho, u0, u1).distance(c).max(rho);
        let (Some(near), Some(col)) = (
            column(c, a, reach + d + tol, h_star - d - tol, 2.0 * d + tol),
            column(c, a, reach + tol, h_star - d - tol, tol),
        ) else {
            return false;
        };
        for f in body.faces() {
            if own(f.id()) {
                continue;
            }
            let Some(bx) = f.bounding_box() else {
                return false;
            };
            if apart(&bx, &near) {
                continue;
            }
            let behind = bx.corners().iter().all(|&p| (p - c).dot(a) <= tol);
            if behind && apart(&bx, &col) {
                continue;
            }
            return false;
        }
    }
    true
}

/// The corners of `body` whose rims' tubes pinch at their axes in a rounded outset by `d`.
pub(crate) fn pinched_corners(body: &Brep, d: f64) -> Vec<Corner> {
    let tol = body.resolution().xsect().mm();
    let out: Vec<Corner> = body
        .faces()
        .filter_map(|f| pinched_corner(body, f.id(), d, tol))
        .collect();
    // two corners sharing a side's straight edge would edit one edge twice
    for (i, a) in out.iter().enumerate() {
        for b in out.iter().skip(i + 1) {
            if a.lines.iter().any(|l| b.lines.contains(l)) {
                return Vec::new();
            }
        }
    }
    out
}

/// The plain outset of a solid, for [`with_pinched_rims`] to run on the filled and sharpened
/// body.
pub(crate) type Outset<'o> =
    dyn FnMut(&Brep, &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> + 'o;

/// What [`with_pinched_rims`] made of a body.
pub(crate) enum Pinched {
    /// No round hole or corner of the body pinches: the outset is the join's.
    No,
    /// The holes and corners built.
    Built(Box<Done<Offset>>),
    /// Holes or corners pinch but a step of the build did not come off: the outset is the
    /// join's, as the pin falls back (its `or_none`).
    FellBack,
}

/// The refusal of a hole or corner whose rims pinch but that this event does not build: its
/// first rim's tube folds, regular up to `rho - tol` (the pin's `TubeFolds` with `largest`).
fn folds(edge: EdgeId, rho: f64, tol: f64) -> OffsetError {
    let largest = rho - tol;
    OffsetError::TubeFolds {
        edge,
        largest: (largest > 0.0).then(|| Length::from_mm(largest)),
    }
}

/// The rounded outset of solid `body` by `distance` where it has round holes ([`holes`]) or
/// round corners whose rim tubes pinch at their axes (the pin's `offset_with_pinched_rims`):
/// `Err` [`OffsetError::TubeFolds`] where one is blocked (a hole first), [`Pinched::No`] where
/// there is none, [`Pinched::FellBack`] where the build does not come off, else the outset; a stop or
/// a spent budget of a step is returned.
/// The holes are filled and the corners made sharp in one deletion, `outset` (the plain
/// outset of a solid) moves that body, and the dimples and corners are then cut into it.
pub(crate) fn with_pinched_rims(
    body: &Brep,
    distance: Length,
    outset: &mut Outset<'_>,
    cx: &mut Cx<'_>,
) -> Result<Pinched, OffsetError> {
    let d = distance.mm();
    if !(d.is_finite() && d > 0.0) {
        return Ok(Pinched::No);
    }
    let tol = body.resolution().xsect().mm();
    // perf: every rounded outset of a solid reads each face once for a hole wall on a
    // cylinder (`scx_bodyq::cylinder_face`, for holes and for corners), and each hole or
    // corner found reads every face's box.
    let holes = holes::pinched_holes(body, d);
    if let Some(h) = holes.iter().find(|h| !h.clear) {
        let Some(rim) = h.rims.first() else {
            return Ok(Pinched::FellBack);
        };
        return Err(folds(rim.edge, h.rho, tol));
    }
    let corners = pinched_corners(body, d);
    if let Some(c) = corners.iter().find(|c| c.blocked) {
        let Some(rim) = c.rims.first() else {
            return Ok(Pinched::FellBack);
        };
        return Err(folds(rim.edge, c.rho, tol));
    }
    if holes.is_empty() && corners.is_empty() {
        return Ok(Pinched::No);
    }
    // the holes' walls and floors and the corners' walls, deleted together: a hole's rim
    // loops drop from their planes (the pin's `filled`), a corner's neighbours close to their
    // line (its `sharpened`)
    let walls: Vec<FaceId> = holes
        .iter()
        .flat_map(|h| h.walls.iter().copied().chain(h.floor))
        .chain(corners.iter().map(|c| c.wall))
        .collect();
    let (sharp, left) = match scx_local::delete_as_step(body, &walls, cx) {
        Ok(done) => done,
        Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(Pinched::FellBack), Err),
    };
    let moved = match outset(&sharp.body, cx) {
        Ok(done) => done,
        Err(e) if e.out_of_work() => {
            return Err(OffsetError::of_spent(e.kind()).unwrap_or(e));
        }
        Err(_) => return Ok(Pinched::FellBack),
    };
    // the corners are read where the walls have come to (row PF13934)
    if let Err(e) = left.hold(&moved.body, &moved.changes, cx) {
        return OffsetError::of_spent(e.kind()).map_or(Ok(Pinched::FellBack), Err);
    }
    let moved = sharp.kind().then(moved);
    let Report { work: before, .. } = moved.report;
    let mut reads = Reads::after(before, cx);
    let cut = cut_in(moved, (&holes, &corners), d, *cx.doc, &mut reads);
    let read = reads.left.used() - before;
    let Some(mut done) = cut else {
        cx.scratch.note_unreported(read);
        return reads.ended.map_or(Ok(Pinched::FellBack), Err);
    };
    done.report.extend(Report::empty(read));
    Ok(Pinched::Built(Box::new(done)))
}

/// What the cuts read on the moved body, all on one budget.
struct Reads<'s> {
    left: StepBudget,
    stop: &'s Stop,
    /// The stop or the spent budget that a read ended at.
    ended: Option<OffsetError>,
}

impl<'s> Reads<'s> {
    /// On what `before`, the work of the steps before, leaves of the budget.
    fn after(before: u64, cx: &Cx<'s>) -> Self {
        let mut left = cx.budget();
        left.record(before);
        Self {
            left,
            stop: cx.stop,
            ended: None,
        }
    }

    /// The parameters of `p` on `surface`; `None` where they are not read.
    fn foot(&mut self, surface: &Surface, p: Point3) -> Option<Point2> {
        match surface.invert(p, None, None, &mut self.left, self.stop) {
            Ok(found) => Some(found.foot().at),
            Err(e) => {
                self.ended = OffsetError::of_spent(e.kind());
                None
            }
        }
    }

    /// Whether the face `f` of `body` holds `p`, not where that is not decided; `None` at a stop or a
    /// spent budget.
    fn holds(&mut self, body: &Brep, f: FaceId, p: Point3) -> Option<bool> {
        match scx_bodyq::face_contains(body, f, p, &mut self.left, self.stop) {
            Ok(holds) => Some(holds),
            Err(e) => {
                self.ended = OffsetError::of_spent(e.kind());
                self.ended.is_none().then_some(false)
            }
        }
    }
}

/// `moved` with the dimples of `holes` and then `corners` cut into it; `None` where one of the two does
/// not come off.
fn cut_in(
    moved: Done<Offset>,
    (holes, corners): (&[holes::Hole], &[Corner]),
    d: f64,
    doc: Document,
    reads: &mut Reads<'_>,
) -> Option<Done<Offset>> {
    let mut done = moved;
    if !holes.is_empty() {
        let (made, changes) = holes::dimpled(&done.body, holes, d, doc, reads)?;
        done = done.then(Done::new(made, changes, Report::empty(0)));
    }
    if !corners.is_empty() {
        let (made, changes) = cornered(&done.body, corners, d, doc, reads)?;
        done = done.then(Done::new(made, changes, Report::empty(0)));
    }
    Some(done)
}

/// `sense` read against the face's outward normal: as it is where the face's front is its
/// outside, reversed where it is its inside.
const fn outward(sense: Sense, front_out: bool) -> Sense {
    if front_out { sense } else { sense.reversed() }
}

/// The two uses of `face`'s loops on `a` and `b` that meet at a vertex, in loop order, as
/// (loop, position of the first, whether `a` comes first); `None` where they are not next to
/// each other in one loop.
fn pair_at(draft: &Draft, face: FaceId, a: EdgeId, b: EdgeId) -> Option<(usize, usize, bool)> {
    let view = draft.face(face)?;
    for (li, l) in view.record().loops.iter().enumerate() {
        let n = l.uses.len();
        for i in 0..n {
            let (x, y) = (l.uses.get(i)?.edge, l.uses.get((i + 1) % n)?.edge);
            if (x, y) == (a, b) {
                return Some((li, i, true));
            }
            if (x, y) == (b, a) {
                return Some((li, i, false));
            }
        }
    }
    None
}

/// `face` with the two uses [`pair_at`] found replaced by one use of `edge` in `sense`, its
/// pcurve written and the others kept as they are; `None` where it does not come off.
fn replace_pair(
    draft: &mut Draft,
    face: FaceId,
    (li, i): (usize, usize),
    edge: EdgeId,
    sense: Sense,
    doc: Document,
) -> Option<()> {
    let doc = &doc;
    let mut kept = draft.kept_uses(face, doc)?;
    draft.edit_face(face, |rec| {
        let l = rec.loops.get_mut(li)?;
        let n = l.uses.len();
        let j = (i + 1) % n;
        let mut first = l.uses.get(i)?.clone();
        first.edge = edge;
        first.sense = sense;
        first.bound = None;
        // the second out first, so the first's position holds
        if j > i {
            l.uses.remove(j);
            *l.uses.get_mut(i)? = first;
        } else {
            *l.uses.get_mut(i)? = first;
            l.uses.remove(j);
        }
        Some(())
    })??;
    draft.write_pcurves_kept(face, doc, &mut kept).ok()
}

/// The piece of `edge` past `t` on the side away from vertex `v` (one of its ends): splits
/// the edge there and returns (the new vertex, the piece towards `v`).
fn cut_towards(
    draft: &mut Draft,
    edge: EdgeId,
    at: Point3,
    v: VertexId,
) -> Option<(VertexId, EdgeId)> {
    let (curve, interval, start) = {
        let e = draft.edge(edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape()? else {
            return None;
        };
        (curve.clone(), *interval, e.ends()[0])
    };
    let foot = curve.invert(at, Some(&interval)).ok()?;
    if !foot.is_inside() {
        return None;
    }
    let t = foot.foot().at;
    if !(interval.min() < t && t < interval.max()) {
        return None;
    }
    let (nv, ne) = draft.split_edge(edge, t).ok()?;
    // `edge` now runs from its start to `nv`, `ne` from `nv` to its old end
    Some((nv, if start == v { edge } else { ne }))
}

/// The vertex of `edge` away from its end `v` where it lies within `10 tol` of `at`; `None`
/// where it does not.
fn far_end_at(draft: &Draft, edge: EdgeId, v: VertexId, at: Point3, tol: f64) -> Option<VertexId> {
    let [x, y] = draft.edge(edge)?.ends();
    let far = if x == v { y } else { x };
    (draft.vertex(far)?.point().distance(at) <= 10.0 * tol).then_some(far)
}

/// A circular arc edge from `from` to `to` about `centre`, of radius `r`, in the plane square
/// to `z`, turned by `angle` (radians) from `from` about `z`.
fn arc_edge(
    draft: &mut Draft,
    centre: Point3,
    z: Vec3,
    r: f64,
    from: (Point3, VertexId),
    to: VertexId,
    angle: f64,
) -> Option<EdgeId> {
    let frame = Frame::new(centre, z, from.0 - centre)?;
    let circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    let interval = Extent1d::new(0.0, angle)?;
    let shape = EdgeShape::Curve {
        curve: Curve::Circle(circle),
        interval,
    };
    draft.add_edge(EdgeGeom::new(shape, [from.1, to])).ok()
}

/// `o` (the outset of the sharpened body) with each corner's region added (module notes):
/// per rim, the top's offset takes the short arc of radius `rho` at height `d` in place of its
/// square corner, each cylinder the end meridian in place of its part past the arc's end, the
/// cylinders' common edge is cut at the apex, and the torus patch closes the three. `None`
/// where any part of it is not found or the body does not finish.
fn cornered(
    o: &Brep,
    corners: &[Corner],
    d: f64,
    doc: Document,
    reads: &mut Reads<'_>,
) -> Option<(Brep, Changes)> {
    let tol = o.resolution().xsect().mm();
    let mut draft = o.edit();
    for c in corners {
        let rho = c.rho;
        let h_star = apex_height(rho, d);
        // the meridians' turn from the top to the apex, `v* - pi / 2`
        let dip = fmath::asin((rho / d).min(1.0));
        for rim in &c.rims {
            let a = rim.out;
            let u0 = radial(rim.ends[0], rim.centre, a)?;
            let u1 = radial(rim.ends[1], rim.centre, a)?;
            let kk = sharp_corner(rim.centre, rho, u0, u1) + a * d;
            let ends = [rim.ends[0] + a * d, rim.ends[1] + a * d];
            let centre = rim.centre + a * d;
            let apex = rim.centre + a * h_star;
            // the vertex at the sharp corner of the top's offset and its three edges
            let vk = draft
                .vertices()
                .find(|v| v.point().distance(kk) <= 10.0 * tol)?
                .id();
            let at_k: Vec<(EdgeId, Point3)> = draft
                .vertex(vk)?
                .edges()
                .filter_map(|e| {
                    let [x, y] = e.ends();
                    let other = if x == vk { y } else { x };
                    Some((e.id(), draft.vertex(other)?.point()))
                })
                .collect();
            if at_k.len() != 3 {
                return None;
            }
            // the lines along the top run from K' towards the arc's ends; the third edge, the
            // cylinders' common one, runs down
            let mut lines: [Option<EdgeId>; 2] = [None, None];
            let mut down = None;
            for &(e, p) in &at_k {
                let dir = p - kk;
                if dir.dot(a).abs() <= 10.0 * tol {
                    for (slot, end) in lines.iter_mut().zip(ends) {
                        let (Some(x), Some(y)) = ((end - kk).normalized(), dir.normalized()) else {
                            continue;
                        };
                        if x.as_vec().dot(y.as_vec()) > 1.0 - 1e-9 {
                            *slot = Some(e);
                        }
                    }
                } else if dir.dot(a) < 0.0 {
                    down = Some(e);
                }
            }
            let ([Some(l0), Some(l1)], Some(bis)) = (lines, down) else {
                return None;
            };
            // the faces: the top's offset (on both lines) and each line's cylinder
            let faces_of = |e: EdgeId| -> Vec<FaceId> {
                match draft.edge(e) {
                    Some(e) => e.fins().map(|f| f.face).collect(),
                    None => Vec::new(),
                }
            };
            let (f0, f1) = (faces_of(l0), faces_of(l1));
            let &top = f0.iter().find(|f| f1.contains(f))?;
            let &cyl0 = f0.iter().find(|&&f| f != top)?;
            let &cyl1 = f1.iter().find(|&&f| f != top)?;
            // the top's sides: its outward normal is `a`
            let (top_sides, top_front_out) = {
                let face = draft.face(top)?;
                let Surface::Plane(p) = face.surface() else {
                    return None;
                };
                (face.record().sides, p.frame().z().as_vec().dot(a) > 0.0)
            };
            // cut the lines at the arc's ends and the common edge at the apex
            let (e0, p0) = cut_towards(&mut draft, l0, ends[0], vk)?;
            let (e1, p1) = cut_towards(&mut draft, l1, ends[1], vk)?;
            // at `d == rho` the apex is the common edge's far end (`h* = 0`, where the moved
            // sides meet on the axis): nothing of it is left past the apex and the whole edge
            // goes, as the pin's `piece_from` leaves none and its swap drops the edge (PF4824)
            let (va, q) = match far_end_at(&draft, bis, vk, apex, tol) {
                Some(v) => (v, bis),
                None => cut_towards(&mut draft, bis, apex, vk)?,
            };
            // the new edges: the top's arc from the first end to the second, the meridians
            // from each end down to the apex
            let turn = fmath::acos(u0.dot(u1).clamp(-1.0, 1.0));
            let arc = arc_edge(
                &mut draft,
                centre,
                u0.cross(u1),
                rho,
                (ends[0], e0),
                e1,
                turn,
            )?;
            let m0 = arc_edge(
                &mut draft,
                rim.ends[0],
                u0.cross(a),
                d,
                (ends[0], e0),
                va,
                dip,
            )?;
            let m1 = arc_edge(
                &mut draft,
                rim.ends[1],
                u1.cross(a),
                d,
                (ends[1], e1),
                va,
                dip,
            )?;
            // the top: the arc in place of the two pieces at K'
            let (li, i, p0_first) = pair_at(&draft, top, p0, p1)?;
            let top_sense = if p0_first {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            replace_pair(&mut draft, top, (li, i), arc, top_sense, doc)?;
            // each cylinder: its meridian in place of its line's piece and the common edge's
            for (cyl, p, m) in [(cyl0, p0, m0), (cyl1, p1, m1)] {
                let (li, i, p_first) = pair_at(&draft, cyl, p, q)?;
                let sense = if p_first {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                replace_pair(&mut draft, cyl, (li, i), m, sense, doc)?;
            }
            for e in [p0, p1, q] {
                if draft.edge(e)?.fins().len() != 0 {
                    return None;
                }
                draft.remove_edge(e);
            }
            draft.remove_vertex(vk);
            // the torus patch: the apple of the spindle torus about the axis, its tube the
            // circle of radius d about the arc
            let frame = Frame::new(rim.centre, a, u0)?;
            let part = SpindlePart::new(
                &frame,
                Length::from_mm(rho),
                Length::from_mm(d),
                TorusPart::Apple,
            )
            .ok()?;
            let surface = Surface::Procedural(Arc::new(part.surface().clone()));
            // its natural normal against the outward one (away from the tube's centre) at the
            // arc's middle, half way down
            let mid = (u0 + u1).normalized()?.as_vec();
            let half = 0.5 * dip;
            let probe =
                rim.centre + mid * (rho - d * fmath::sin(half)) + a * (d * fmath::cos(half));
            let uv = reads.foot(&surface, probe)?;
            let n = surface.normal(uv, [Approach::Above; 2])?.as_vec();
            let torus_front_out = n.dot(probe - (rim.centre + mid * rho)) > 0.0;
            let outside = if top_front_out {
                top_sides[0]
            } else {
                top_sides[1]
            };
            let inside = if top_front_out {
                top_sides[1]
            } else {
                top_sides[0]
            };
            let sides = if torus_front_out {
                [outside, inside]
            } else {
                [inside, outside]
            };
            // its loop: the arc the other way to the top's (read outward), down the meridian at
            // the arc's far end, round the pole, up the other
            let arc_sense = outward(
                outward(top_sense, top_front_out).reversed(),
                torus_front_out,
            );
            let pole = draft
                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [va, va]))
                .ok()?;
            let (down_m, up_m) = if arc_sense == Sense::Forward {
                (m1, m0)
            } else {
                (m0, m1)
            };
            let uses = vec![
                (arc, arc_sense),
                (down_m, Sense::Forward),
                (pole, Sense::Forward),
                (up_m, Sense::Reversed),
            ];
            let loops = draft.exact_loops(&surface, &[uses], &doc).ok()?;
            draft
                .add_face(FaceRecord::new(surface, sides, loops))
                .ok()?;
        }
    }
    draft.finish(&doc).ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    use scx_brep::op::PlainCx;
    use scx_check::Why;
    use scx_num::frame::Frame;

    /// A plate with a round hole of radius 2, grown by 3, its plain outset ended by faces left undecided: for
    /// want of the caller's budget that is the answer, for a limit of the search's own the route falls back.
    #[test]
    fn an_outset_left_undecided_for_want_of_budget_is_no_fallback() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let plate = scx_make::block(
            &Frame::WORLD,
            [40.0, 30.0, 10.0].map(mm),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let at = Frame::new(Point3::new(20.0, 15.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&at, mm(2.0), mm(12.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let op = scx_boolean::BooleanOp::Subtract;
        let holed =
            scx_boolean::boolean(&plate.body, &pin.body, op, &mut PlainCx::new().cx(&doc)).unwrap();
        let grown = |why: Why| {
            let mut asked = 0;
            let mut outset = |filled: &Brep, _: &mut Cx<'_>| {
                asked += 1;
                let mut faces = filled.faces().map(scx_brep::Face::id);
                let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
                Err(OffsetError::FacesUndecided { a, b, why })
            };
            let mut own = PlainCx::new();
            let made = with_pinched_rims(&holed.body, mm(3.0), &mut outset, &mut own.cx(&doc));
            assert_eq!(asked, 1);
            made
        };
        assert!(matches!(grown(Why::Exhausted), Err(OffsetError::Exhausted)));
        assert!(matches!(grown(Why::Ceiling), Ok(Pinched::FellBack)));
    }

    /// The moved plane over each rim of a hole and the foot on its skin are read on the one budget of the
    /// cuts: what that takes is enough, on any less it is spent, and a stop is a stop.
    #[test]
    fn a_holes_dimples_are_read_on_the_budget_of_the_cuts() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let size = [40.0, 30.0, 10.0].map(mm);
        let plate = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc)).unwrap();
        let at = Frame::new(Point3::new(20.0, 15.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let pin = scx_make::cylinder(&at, mm(2.0), mm(12.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let op = scx_boolean::BooleanOp::Subtract;
        let holed =
            scx_boolean::boolean(&plate.body, &pin.body, op, &mut PlainCx::new().cx(&doc)).unwrap();
        let holes = holes::pinched_holes(&holed.body, 3.0);
        assert_eq!(holes.len(), 1);
        let cx = &mut PlainCx::new();
        let round = crate::Join::Round;
        let grown = crate::offset_sheet(&plate.body, mm(3.0), round, &mut cx.cx(&doc)).unwrap();
        let (go, halt) = (Stop::new(), Stop::new());
        halt.set();
        let cut = |grant: u64, stop: &Stop| {
            let mut own = PlainCx::with_budget(grant);
            let mut reads = Reads::after(0, &own.cx_stopping(&doc, stop));
            let made = holes::dimpled(&grown.body, &holes, 3.0, doc, &mut reads);
            let faces = made.map(|(b, _)| b.faces().count());
            (faces, reads.ended, reads.left.used())
        };
        let (faces, _, cost) = cut(u64::MAX, &go);
        // a skin over each rim
        assert_eq!(faces, Some(grown.body.faces().count() + 2));
        assert_eq!(cut(cost, &go), (faces, None, cost));
        for grant in 0..cost {
            let (made, ended, _) = cut(grant, &go);
            assert_eq!(
                (made, ended),
                (None, Some(OffsetError::Exhausted)),
                "{grant}"
            );
        }
        let (made, ended, _) = cut(cost, &halt);
        assert_eq!((made, ended), (None, Some(OffsetError::Stopped)));
    }
}
