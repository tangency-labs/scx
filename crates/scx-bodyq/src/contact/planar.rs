// Written for solidcorex. Apache-2.0. Ported from solidcore's `query/planar_disjoint.rs`
// (the pin's #22050).
//! Whether two solids share interior volume where every face meeting their overlap box is a
//! plane with straight edges: the last stage of [`super::interiors`] (the pin's stage 3).
//!
//! A tenon flush in a slot, crossing bars or rings sharing a wall have no separating plane
//! or cylinder, and often no vertex of either body inside the other. Here each body's faces
//! that meet the overlap box are read as exact planar polygons, and four checks run each way:
//!
//! | Check | Overlap when |
//! |---|---|
//! | vertices | a polygon vertex is strictly in the other body's material |
//! | edges | a piece of an edge, cut at every plane of the other's faces, has its middle in it |
//! | face pairs | coplanar faces of one outward normal share 2D interior; transverse faces cross in both interiors; an edge lies in a face's interior and its own faces wrap below it |
//! | face interiors | a strict interior point of a face is in the other body |
//!
//! Every check that cannot decide marks the answer [`Interiors::Undecided`], but a proved
//! overlap later still wins; [`Interiors::Disjoint`] only when every check passes.
//!
//! **Strict points.** A point within the pin's `eps` of an overlap face is on the boundary.
//! Otherwise [`super::material`] decides; where it finds the point on the boundary (inside
//! coincidence) yet strictly off every overlap face, a unique nearest face whose polygon
//! holds the point's foot decides the side by its outward normal, so a shallow penetration
//! below the body's coincidence is still seen.
//!
//! **Curved loops and edges** that stay clear of the other body's grown box are left out (a
//! whole loop) or replaced by their chord (an edge), keeping inside/outside parity for every
//! point of the other body; their boxes are kept so no interior point is taken inside them.
//!
//! **Constants** are the pin's: `eps` is `1e-9` of the union box's diagonal (at least 1 mm);
//! the overlap box grows by 16 coincidences; a sub-tolerance slab is one within two
//! coincidences under an opposite face (normals within `-0.9999`); `1e-12` is the pin's
//! length below which an edge or direction is degenerate and `1e-18` its parallel test.
//! The pin's caps on faces, segment pairs and scan events are budget charges here (74 R6).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::line::nearest_on_segment_2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Interiors, material};
use crate::error::BodyqError;
use crate::geom::coincidence;

/// The pin's relative resolution of the proof: `eps` is this times the union box's diagonal.
const EPS_REL: f64 = 1e-9;

/// The pin's growth of the overlap box, in coincidences.
const REGION_GROWTH: f64 = 16.0;

/// The pin's length below which an edge, or a direction's length, is degenerate.
const DEGENERATE: f64 = 1e-12;

/// The pin's test for two 2D directions (or a line and an edge) being parallel.
const PARALLEL_2D: f64 = 1e-18;

/// The pin's opposite-normal test for a sub-tolerance slab.
const OPPOSITE: f64 = -0.9999;

/// One straight edge of a planar face, in loop order.
#[derive(Clone, Copy, Debug)]
struct PlanarEdge {
    edge: EdgeId,
    start: Point3,
    end: Point3,
    start_2d: [f64; 2],
    end_2d: [f64; 2],
    /// A chord standing for a curved edge whose box stays clear of the other body's.
    synthetic: bool,
}

/// A planar face in the overlap region as exact 3D and 2D polygon loops.
struct PlanarFace {
    face: FaceId,
    origin: Point3,
    /// Out of the material.
    normal: Vec3,
    u: Vec3,
    v: Vec3,
    bbox: Extent3d,
    loops_3d: Vec<Vec<Point3>>,
    loops_2d: Vec<Vec<[f64; 2]>>,
    edges: Vec<PlanarEdge>,
    /// Boxes of the curved loops left out and the curved edges replaced by chords.
    omitted: Vec<Extent3d>,
}

impl PlanarFace {
    fn project_2d(&self, p: Point3) -> [f64; 2] {
        let d = p - self.origin;
        [d.dot(self.u), d.dot(self.v)]
    }

    fn lift_3d(&self, uv: [f64; 2]) -> Point3 {
        self.origin + self.u * uv[0] + self.v * uv[1]
    }
}

/// A point against a solid, with no blind band under its coincidence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Strict {
    Inside,
    Outside,
    OnBoundary,
    Undecided,
}

/// A 2D point against a polygon with holes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PolyClass {
    Inside,
    Boundary,
    Outside,
}

/// One span of a line clipped against a planar face.
#[derive(Clone, Copy, Debug)]
struct LineSpan {
    s0: f64,
    s1: f64,
    kind: SpanKind,
}

#[derive(Clone, Copy, Debug)]
enum SpanKind {
    Interior,
    BoundaryEdge { edge: EdgeId, inward: Vec3 },
}

/// Folds checks: an overlap ends the proof, an undecided check is remembered.
#[derive(Default)]
struct Tally {
    undecided: bool,
}

impl Tally {
    /// `Some(Overlap)` to return at once.
    fn take(&mut self, v: Interiors) -> Option<Interiors> {
        match v {
            Interiors::Overlap => Some(Interiors::Overlap),
            Interiors::Undecided => {
                self.undecided = true;
                None
            }
            Interiors::Disjoint => None,
        }
    }

    fn verdict(&self) -> Interiors {
        if self.undecided {
            Interiors::Undecided
        } else {
            Interiors::Disjoint
        }
    }
}

/// Whether `a` and `b` share interior volume when every face meeting their overlap box is
/// planar with straight edges (see the module note): [`Interiors::Undecided`] for any face
/// there that is not.
pub(super) fn interiors(
    a: &Brep,
    b: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let (Some(ba), Some(bb)) = (a.bounding_box(), b.bounding_box()) else {
        return Ok(Interiors::Undecided);
    };
    let Some(overlap) = ba.intersect(bb) else {
        return Ok(Interiors::Disjoint);
    };
    let scale = ba.union(bb).size().length().max(1.0);
    if !scale.is_finite() {
        return Ok(Interiors::Undecided);
    }
    let (tol_a, tol_b) = (coincidence(a, None), coincidence(b, None));
    let tol_max = tol_a.max(tol_b);
    let eps = EPS_REL * scale;
    let grow = REGION_GROWTH * tol_max;
    let (Some(region), Some(other_a), Some(other_b)) =
        (overlap.expanded(grow), bb.expanded(grow), ba.expanded(grow))
    else {
        return Ok(Interiors::Undecided);
    };
    let Some(faces_a) = planar_faces(a, region, other_a, eps, budget, stop)? else {
        return Ok(Interiors::Undecided);
    };
    let Some(faces_b) = planar_faces(b, region, other_b, eps, budget, stop)? else {
        return Ok(Interiors::Undecided);
    };
    let edge_faces_a = index_edge_faces(&faces_a);
    let edge_faces_b = index_edge_faces(&faces_b);
    let mut tally = Tally::default();
    let sides = [
        (&faces_a, b, &faces_b, tol_b),
        (&faces_b, a, &faces_a, tol_a),
    ];
    for &(from, other, other_faces, tol) in &sides {
        let v = check_vertices(from, other, other_faces, tol, eps, budget, stop)?;
        if let Some(no) = tally.take(v) {
            return Ok(no);
        }
    }
    for &(from, other, other_faces, tol) in &sides {
        let v = check_edges(from, other, other_faces, tol, eps, budget, stop)?;
        if let Some(no) = tally.take(v) {
            return Ok(no);
        }
    }
    let pairs = check_face_pairs(
        [&faces_a, &faces_b],
        [&edge_faces_a, &edge_faces_b],
        tol_max,
        eps,
        budget,
        stop,
    )?;
    if let Some(no) = tally.take(pairs) {
        return Ok(no);
    }
    for &(from, other, other_faces, tol) in &sides {
        let v = check_face_interiors(from, other, other_faces, tol, eps, budget, stop)?;
        if let Some(no) = tally.take(v) {
            return Ok(no);
        }
    }
    Ok(tally.verdict())
}

/// Every face of `body` whose box meets `region`, read as a planar polygon; `None` when one
/// of them cannot be (see [`planar_face`]).
fn planar_faces(
    body: &Brep,
    region: Extent3d,
    other_region: Extent3d,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<PlanarFace>>, BodyqError> {
    let mut out = Vec::new();
    for face in body.faces() {
        stop.check()?;
        budget.charge(1)?;
        let Some(bbox) = face.bounding_box() else {
            return Ok(None);
        };
        if bbox.are_disjoint(&region, 0.0) {
            continue;
        }
        let Some(pf) = planar_face(face, bbox, other_region, eps) else {
            return Ok(None);
        };
        out.push(pf);
    }
    Ok(Some(out))
}

/// One face as a planar polygon with its outward normal: `None` for a face that is not a
/// plane, has material on both sides or neither, has a curved edge (or a loop of fewer than
/// three edges) meeting `other_region`, or a vertex off its plane by more than `eps`. A
/// curved loop clear of `other_region` is left out, a curved edge clear of it becomes its
/// chord.
fn planar_face(
    face: Face<'_>,
    bbox: Extent3d,
    other_region: Extent3d,
    eps: f64,
) -> Option<PlanarFace> {
    let Surface::Plane(plane) = face.surface() else {
        return None;
    };
    let frame = plane.frame();
    let support = frame.origin();
    let front = face.shell(FaceSide::Front).region().is_solid();
    if front == face.shell(FaceSide::Back).region().is_solid() {
        return None;
    }
    let normal = frame.z().as_vec() * if front { -1.0 } else { 1.0 };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let (u, v) = if front { (y, x) } else { (x, y) };
    if !finite(support) {
        return None;
    }

    let mut raw_loops: Vec<Vec<(EdgeId, Point3, bool)>> = Vec::new();
    let mut omitted = Vec::new();
    for lp in face.loops() {
        let mut items = Vec::new();
        let mut has_curved = false;
        for us in lp.uses() {
            let e = us.edge();
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                return None;
            };
            let is_line = matches!(curve, Curve::Line(_));
            has_curved |= !is_line;
            let pt = us.start().point();
            if !finite(pt) {
                return None;
            }
            items.push((e.id(), pt, !is_line));
        }
        if items.is_empty() {
            return None;
        }
        let n = items.len();
        if !has_curved && n >= 3 {
            raw_loops.push(items);
            continue;
        }
        // A loop with a curved edge, or fewer than three: box each edge.
        let mut boxes = Vec::with_capacity(n);
        let mut loop_box: Option<Extent3d> = None;
        for (i, &(id, p0, _)) in items.iter().enumerate() {
            let p1 = items.get((i + 1) % n)?.1;
            let eb = edge_box(face, id, p0, p1, eps)?;
            loop_box = Some(loop_box.map_or(eb, |acc| acc.union(eb)));
            boxes.push(eb);
        }
        let loop_box = loop_box?;
        if loop_box.are_disjoint(&other_region, 0.0) {
            // The whole loop is clear of the other body: dropping it keeps the parity of
            // every point of it.
            omitted.push(loop_box);
            continue;
        }
        if n < 3 {
            return None;
        }
        for (i, (&(_, p0, synthetic), &eb)) in items.iter().zip(&boxes).enumerate() {
            let p1 = items.get((i + 1) % n)?.1;
            if synthetic {
                if !eb.are_disjoint(&other_region, 0.0) || (p1 - p0).length() <= DEGENERATE {
                    return None;
                }
                omitted.push(eb);
            }
        }
        raw_loops.push(items);
    }
    if raw_loops.is_empty() {
        return None;
    }

    // The 2D frame on the support plane near the loops; every vertex on it within `eps`.
    let anchor = raw_loops.first()?.first()?.1;
    let origin = anchor - normal * (anchor - support).dot(normal);
    let mut loops_3d = Vec::new();
    let mut loops_2d = Vec::new();
    let mut edges = Vec::new();
    for items in raw_loops {
        let n = items.len();
        let mut pts_3d = Vec::with_capacity(n);
        let mut pts_2d = Vec::with_capacity(n);
        for &(_, p, _) in &items {
            if (p - support).dot(normal).abs() > eps || (p - origin).dot(normal).abs() > eps {
                return None;
            }
            let d = p - origin;
            pts_3d.push(p);
            pts_2d.push([d.dot(u), d.dot(v)]);
        }
        for (i, &(edge, start, synthetic)) in items.iter().enumerate() {
            let next = (i + 1) % n;
            let end = items.get(next)?.1;
            if (end - start).length() <= DEGENERATE {
                return None;
            }
            edges.push(PlanarEdge {
                edge,
                start,
                end,
                start_2d: *pts_2d.get(i)?,
                end_2d: *pts_2d.get(next)?,
                synthetic,
            });
        }
        loops_3d.push(pts_3d);
        loops_2d.push(pts_2d);
    }
    Some(PlanarFace {
        face: face.id(),
        origin,
        normal,
        u,
        v,
        bbox,
        loops_3d,
        loops_2d,
        edges,
        omitted,
    })
}

/// The certified box of edge `id` of `face` (grown by its accuracy and the resolution),
/// joined with its chord `p0..p1` and grown by `pad`.
fn edge_box(face: Face<'_>, id: EdgeId, p0: Point3, p1: Point3, pad: f64) -> Option<Extent3d> {
    let e = face
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.id() == id)?;
    let chord = Extent3d::spanning(p0, p1)?;
    e.bounding_box()?.union(chord).expanded(pad)
}

fn finite(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// Each edge's overlap-region faces, chords left out (for the convexity check).
fn index_edge_faces(faces: &[PlanarFace]) -> BTreeMap<EdgeId, Vec<usize>> {
    let mut map: BTreeMap<EdgeId, Vec<usize>> = BTreeMap::new();
    for (idx, face) in faces.iter().enumerate() {
        for edge in face.edges.iter().filter(|e| !e.synthetic) {
            let list = map.entry(edge.edge).or_default();
            if !list.contains(&idx) {
                list.push(idx);
            }
        }
    }
    map
}

/// `p` against `body` (whose overlap faces are `faces`) with no blind band under its
/// coincidence `tol` (see the module note).
fn classify_strict(
    body: &Brep,
    faces: &[PlanarFace],
    p: Point3,
    tol: f64,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Strict, BodyqError> {
    let mut d_min = f64::INFINITY;
    let mut second = f64::INFINITY;
    let mut nearest: Option<&PlanarFace> = None;
    for face in faces {
        let d = point_to_face_distance_3d(face, p);
        if d < d_min {
            second = d_min;
            d_min = d;
            nearest = Some(face);
        } else if d < second {
            second = d;
        }
        if d_min <= eps {
            return Ok(Strict::OnBoundary);
        }
    }
    Ok(match material(body, p, budget, stop)? {
        Some(true) => Strict::Inside,
        Some(false) => Strict::Outside,
        // On the boundary within coincidence yet strictly off every overlap face: a unique
        // nearest face over the point's foot tells the side.
        None => nearest
            .filter(|face| {
                d_min <= 2.0 * tol
                    && d_min + eps < second
                    && point_in_polygon_2d(&face.loops_2d, face.project_2d(p), eps)
                        == PolyClass::Inside
            })
            .map_or(Strict::Undecided, |face| {
                let signed = (p - face.origin).dot(face.normal);
                if signed < -eps {
                    Strict::Inside
                } else if signed > eps {
                    Strict::Outside
                } else {
                    Strict::Undecided
                }
            }),
    })
}

/// The verdict of a point: inside is an overlap.
fn point_verdict(s: Strict, tally: &mut Tally) -> Option<Interiors> {
    match s {
        Strict::Inside => Some(Interiors::Overlap),
        Strict::Undecided => {
            tally.undecided = true;
            None
        }
        Strict::Outside | Strict::OnBoundary => None,
    }
}

/// Check A: every polygon vertex of `from` against `other`.
fn check_vertices(
    from: &[PlanarFace],
    other: &Brep,
    other_faces: &[PlanarFace],
    tol: f64,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let mut tested: Vec<Point3> = Vec::new();
    let mut tally = Tally::default();
    for &p in from.iter().flat_map(|f| f.loops_3d.iter().flatten()) {
        if tested.iter().any(|&q| (q - p).length() <= eps) {
            continue;
        }
        tested.push(p);
        let s = classify_strict(other, other_faces, p, tol, eps, budget, stop)?;
        if let Some(no) = point_verdict(s, &mut tally) {
            return Ok(no);
        }
    }
    Ok(tally.verdict())
}

/// Check B: every edge of `from`, cut at every plane of `other_faces` its box meets, by the
/// middle of each piece.
fn check_edges(
    from: &[PlanarFace],
    other: &Brep,
    other_faces: &[PlanarFace],
    tol: f64,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut tally = Tally::default();
    for edge in from.iter().flat_map(|f| f.edges.iter()) {
        if edge.synthetic || !seen.insert(edge.edge) {
            continue;
        }
        stop.check()?;
        let dir = edge.end - edge.start;
        let len = dir.length();
        let Some(e_box) = Extent3d::spanning(edge.start, edge.end).and_then(|b| b.expanded(eps))
        else {
            tally.undecided = true;
            continue;
        };
        if !(len > eps && len.is_finite()) {
            tally.undecided = true;
            continue;
        }
        let mut params = vec![0.0_f64, 1.0];
        for g in other_faces {
            if e_box.are_disjoint(&g.bbox, 0.0) {
                continue;
            }
            let denom = dir.dot(g.normal);
            if denom.abs() <= DEGENERATE * len {
                continue;
            }
            let t = (g.origin - edge.start).dot(g.normal) / denom;
            if t > 0.0 && t < 1.0 && t.is_finite() {
                params.push(t);
            }
        }
        params.sort_by(f64::total_cmp);
        let merged = dedup_sorted(&params, (eps / len).max(DEGENERATE));
        for pair in merged.windows(2) {
            let &[t0, t1] = pair else {
                continue;
            };
            if (t1 - t0) * len <= eps {
                continue;
            }
            let mid = edge.start + dir * (0.5 * (t0 + t1));
            let s = classify_strict(other, other_faces, mid, tol, eps, budget, stop)?;
            if let Some(no) = point_verdict(s, &mut tally) {
                return Ok(no);
            }
        }
    }
    Ok(tally.verdict())
}

/// Check D: one strict interior point of every face of `from` against `other`.
fn check_face_interiors(
    from: &[PlanarFace],
    other: &Brep,
    other_faces: &[PlanarFace],
    tol: f64,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let mut tally = Tally::default();
    for face in from {
        stop.check()?;
        let Some(pt) = face_interior_point_3d(face, eps, budget)? else {
            tally.undecided = true;
            continue;
        };
        let s = classify_strict(other, other_faces, pt, tol, eps, budget, stop)?;
        if let Some(no) = point_verdict(s, &mut tally) {
            return Ok(no);
        }
    }
    Ok(tally.verdict())
}

/// Check C: every pair of faces whose boxes come within two coincidences.
fn check_face_pairs(
    faces: [&[PlanarFace]; 2],
    edge_faces: [&BTreeMap<EdgeId, Vec<usize>>; 2],
    tol_max: f64,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let mut tally = Tally::default();
    for f in faces[0] {
        stop.check()?;
        let Some(f_box) = f.bbox.expanded(2.0 * tol_max) else {
            tally.undecided = true;
            continue;
        };
        for g in faces[1] {
            if f_box.are_disjoint(&g.bbox, 0.0) {
                continue;
            }
            budget.charge(1)?;
            let v = check_face_pair([f, g], faces, edge_faces, tol_max, eps, budget, stop)?;
            if let Some(no) = tally.take(v) {
                return Ok(no);
            }
        }
    }
    Ok(tally.verdict())
}

/// The least and most signed heights of `face`'s vertices over a plane.
fn signed_range_on_plane(face: &PlanarFace, origin: Point3, normal: Vec3) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &p in face.loops_3d.iter().flatten() {
        let d = (p - origin).dot(normal);
        lo = lo.min(d);
        hi = hi.max(d);
    }
    (lo, hi)
}

/// `g`'s loops in `f`'s 2D frame.
fn loops_in(f: &PlanarFace, g: &PlanarFace) -> Vec<Vec<[f64; 2]>> {
    g.loops_3d
        .iter()
        .map(|lp| lp.iter().map(|&p| f.project_2d(p)).collect())
        .collect()
}

/// One face pair: coplanar (C1), a sub-tolerance slab, strictly apart, or transverse (C2).
#[allow(clippy::too_many_arguments)]
fn check_face_pair(
    [f, g]: [&PlanarFace; 2],
    [faces_a, faces_b]: [&[PlanarFace]; 2],
    [edge_faces_a, edge_faces_b]: [&BTreeMap<EdgeId, Vec<usize>>; 2],
    tol_max: f64,
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Interiors, BodyqError> {
    let (min_g_on_f, max_g_on_f) = signed_range_on_plane(g, f.origin, f.normal);
    let (min_f_on_g, max_f_on_g) = signed_range_on_plane(f, g.origin, g.normal);
    let ndot = f.normal.dot(g.normal);

    // C1: every vertex of each on the other's plane within `eps`.
    if min_g_on_f.abs().max(max_g_on_f.abs()) <= eps
        && min_f_on_g.abs().max(max_f_on_g.abs()) <= eps
    {
        if ndot > 0.0
            && polygons_2d_interiors_overlap(&f.loops_2d, &loops_in(f, g), eps, budget, stop)?
        {
            return Ok(Interiors::Overlap);
        }
        return Ok(Interiors::Disjoint);
    }

    // A sub-tolerance slab: `g` just under `f`, facing it, overlapping in projection.
    if max_g_on_f < -eps
        && max_g_on_f >= -2.0 * tol_max
        && ndot < OPPOSITE
        && polygons_2d_interiors_overlap(&f.loops_2d, &loops_in(f, g), eps, budget, stop)?
    {
        return Ok(Interiors::Overlap);
    }

    // Strictly on one side of either plane: they cannot cross.
    if min_g_on_f > eps || max_g_on_f < -eps || min_f_on_g > eps || max_f_on_g < -eps {
        return Ok(Interiors::Disjoint);
    }

    // C2: the planes' line across both faces.
    let cross = f.normal.cross(g.normal);
    let c2 = cross.dot(cross);
    if !(c2 > DEGENERATE * DEGENERATE && c2.is_finite()) {
        return Ok(Interiors::Undecided);
    }
    let dir = cross / c2.sqrt();
    let df = (f.origin - Point3::ORIGIN).dot(f.normal);
    let dg = (g.origin - Point3::ORIGIN).dot(g.normal);
    let raw = Point3::ORIGIN + (g.normal.cross(cross) * df + cross.cross(f.normal) * dg) / c2;
    let p_line = raw + dir * (f.origin - raw).dot(dir);
    if !finite(p_line)
        || (p_line - f.origin).dot(f.normal).abs() > eps * 10.0
        || (p_line - g.origin).dot(g.normal).abs() > eps * 10.0
    {
        return Ok(Interiors::Undecided);
    }
    let Some(spans_f) =
        clip_line_to_face_2d(f, f.project_2d(p_line), [dir.dot(f.u), dir.dot(f.v)], eps)
    else {
        return Ok(Interiors::Undecided);
    };
    let Some(spans_g) =
        clip_line_to_face_2d(g, g.project_2d(p_line), [dir.dot(g.u), dir.dot(g.v)], eps)
    else {
        return Ok(Interiors::Undecided);
    };
    for sf in &spans_f {
        for sg in &spans_g {
            if sf.s1.min(sg.s1) - sf.s0.max(sg.s0) <= eps {
                continue;
            }
            let v = match (sf.kind, sg.kind) {
                (SpanKind::Interior, SpanKind::Interior) => return Ok(Interiors::Overlap),
                (SpanKind::Interior, SpanKind::BoundaryEdge { edge, inward }) => {
                    edge_in_face_interior(
                        f.normal,
                        g.face,
                        edge,
                        inward,
                        faces_b,
                        edge_faces_b,
                        eps,
                    )
                }
                (SpanKind::BoundaryEdge { edge, inward }, SpanKind::Interior) => {
                    edge_in_face_interior(
                        g.normal,
                        f.face,
                        edge,
                        inward,
                        faces_a,
                        edge_faces_a,
                        eps,
                    )
                }
                (SpanKind::BoundaryEdge { .. }, SpanKind::BoundaryEdge { .. }) => {
                    Interiors::Disjoint
                }
            };
            if v != Interiors::Disjoint {
                return Ok(v);
            }
        }
    }
    Ok(Interiors::Disjoint)
}

/// An edge of one body (of its face `face`, `inward` into it) lying in the interior of a
/// face of the other with outward normal `target`: apart only when the edge is convex and
/// both its faces stay on the outward side.
fn edge_in_face_interior(
    target: Vec3,
    face: FaceId,
    edge: EdgeId,
    inward: Vec3,
    own_faces: &[PlanarFace],
    own_edge_faces: &BTreeMap<EdgeId, Vec<usize>>,
    eps: f64,
) -> Interiors {
    let side = inward.dot(target);
    if side < -eps {
        return Interiors::Overlap;
    }
    if side <= eps {
        return Interiors::Undecided;
    }
    let Some(incident) = own_edge_faces.get(&edge) else {
        return Interiors::Undecided;
    };
    let mut other: Option<&PlanarFace> = None;
    for cand in incident.iter().filter_map(|&i| own_faces.get(i)) {
        if cand.face != face {
            if other.is_some() {
                return Interiors::Undecided;
            }
            other = Some(cand);
        }
    }
    let Some(other) = other else {
        return Interiors::Undecided;
    };
    let convex = inward.dot(other.normal);
    if convex < -eps {
        Interiors::Disjoint
    } else if convex > eps {
        Interiors::Overlap
    } else {
        Interiors::Undecided
    }
}

// ---- 2D polygons ---------------------------------------------------------------------------

fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

/// The least distance from `p` to the segment `a..b`.
pub(super) fn segment_distance_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let [p, a, b] = [p, a, b].map(Point2::from_array);
    p.distance(nearest_on_segment_2d(p, a, b).0)
}

/// The closing segments of each loop.
fn segments(loops: &[Vec<[f64; 2]>]) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
    loops.iter().flat_map(|lp| {
        let n = lp.len();
        (0..n).filter_map(move |i| Some((*lp.get(i)?, *lp.get((i + 1) % n)?)))
    })
}

fn point_in_polygon_2d(loops: &[Vec<[f64; 2]>], p: [f64; 2], eps: f64) -> PolyClass {
    let mut inside = false;
    for (a, b) in segments(loops) {
        if segment_distance_2d(p, a, b) <= eps {
            return PolyClass::Boundary;
        }
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x_hit = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if x_hit > p[0] {
                inside = !inside;
            }
        }
    }
    if inside {
        PolyClass::Inside
    } else {
        PolyClass::Outside
    }
}

fn point_to_face_distance_3d(face: &PlanarFace, p: Point3) -> f64 {
    let h = (p - face.origin).dot(face.normal).abs();
    let uv = face.project_2d(p);
    if point_in_polygon_2d(&face.loops_2d, uv, 0.0) != PolyClass::Outside {
        return h;
    }
    let d_edge = segments(&face.loops_2d)
        .map(|(a, b)| segment_distance_2d(uv, a, b))
        .fold(f64::INFINITY, f64::min);
    fmath::hypot(h, d_edge)
}

/// The polygon's spans on the line at height `y`, even-odd.
fn scanline_intervals_2d(loops: &[Vec<[f64; 2]>], y: f64) -> Vec<(f64, f64)> {
    let mut xs: Vec<f64> = segments(loops)
        .filter(|(a, b)| (a[1] > y) != (b[1] > y))
        .map(|(a, b)| a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]))
        .filter(|x| x.is_finite())
        .collect();
    xs.sort_by(f64::total_cmp);
    let mut out = Vec::with_capacity(xs.len() / 2);
    let mut it = xs.into_iter();
    while let (Some(x0), Some(x1)) = (it.next(), it.next()) {
        out.push((x0, x1));
    }
    out
}

/// A point of the face's interior farthest from its edges among the middles of its scan
/// bands, clear of the left-out boxes; `None` when none is more than `eps` inside.
fn face_interior_point_3d(
    face: &PlanarFace,
    eps: f64,
    budget: &mut Budget,
) -> Result<Option<Point3>, BodyqError> {
    let mut ys: Vec<f64> = face.loops_2d.iter().flatten().map(|p| p[1]).collect();
    // Split the bands around the left-out boxes so a hole there hides no band.
    for ob in &face.omitted {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for c in ob.corners() {
            let v = face.project_2d(c)[1];
            lo = lo.min(v);
            hi = hi.max(v);
        }
        ys.extend([lo, hi].into_iter().filter(|v| v.is_finite()));
    }
    budget.charge(ys.len() as u64)?;
    ys.sort_by(f64::total_cmp);
    let ys = dedup_sorted(&ys, eps);
    let mut best: Option<(f64, [f64; 2])> = None;
    for pair in ys.windows(2) {
        let &[y0, y1] = pair else {
            continue;
        };
        if y1 - y0 <= 2.0 * eps {
            continue;
        }
        budget.charge(1)?;
        let y_mid = 0.5 * (y0 + y1);
        for (x0, x1) in scanline_intervals_2d(&face.loops_2d, y_mid) {
            if x1 - x0 <= 2.0 * eps {
                continue;
            }
            let cand = [0.5 * (x0 + x1), y_mid];
            if !face.omitted.is_empty() {
                let pt = face.lift_3d(cand);
                if face.omitted.iter().any(|ob| ob.contains_point(pt, 0.0)) {
                    continue;
                }
            }
            let clearance = segments(&face.loops_2d)
                .map(|(a, b)| segment_distance_2d(cand, a, b))
                .fold(f64::INFINITY, f64::min);
            if clearance > eps && best.is_none_or(|(d, _)| clearance > d) {
                best = Some((clearance, cand));
            }
        }
    }
    let Some((_, uv)) = best else {
        return Ok(None);
    };
    if point_in_polygon_2d(&face.loops_2d, uv, eps) != PolyClass::Inside {
        return Ok(None);
    }
    Ok(Some(face.lift_3d(uv)))
}

/// Whether two 2D polygons with holes share interior: a sweep over every vertex height and
/// every crossing of their edges, one unit of `budget` per segment pair and per band.
fn polygons_2d_interiors_overlap(
    a: &[Vec<[f64; 2]>],
    b: &[Vec<[f64; 2]>],
    eps: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let mut ys: Vec<f64> = a.iter().chain(b).flatten().map(|p| p[1]).collect();
    for (a0, a1) in segments(a) {
        stop.check()?;
        let da = sub2(a1, a0);
        for (b0, b1) in segments(b) {
            budget.charge(1)?;
            let db = sub2(b1, b0);
            let denom = cross2(da, db);
            if denom.abs() <= PARALLEL_2D {
                continue;
            }
            let diff = sub2(b0, a0);
            let t = cross2(diff, db) / denom;
            let u = cross2(diff, da) / denom;
            if (0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u) {
                let y = a0[1] + t * da[1];
                if y.is_finite() {
                    ys.push(y);
                }
            }
        }
    }
    ys.sort_by(f64::total_cmp);
    let ys = dedup_sorted(&ys, eps);
    for pair in ys.windows(2) {
        let &[y0, y1] = pair else {
            continue;
        };
        if y1 - y0 <= eps {
            continue;
        }
        budget.charge(1)?;
        let y_mid = 0.5 * (y0 + y1);
        let ivs_b = scanline_intervals_2d(b, y_mid);
        for (a0, a1) in scanline_intervals_2d(a, y_mid) {
            if ivs_b.iter().any(|&(b0, b1)| a1.min(b1) - a0.max(b0) > eps) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The spans of the line through `origin` along `dir` (2D, in `face`'s frame) inside the
/// face or along one of its edges; `None` when a boundary span cannot be read (a chord, two
/// edges, or no room to probe its inward side).
fn clip_line_to_face_2d(
    face: &PlanarFace,
    origin: [f64; 2],
    dir: [f64; 2],
    eps: f64,
) -> Option<Vec<LineSpan>> {
    let len = fmath::hypot(dir[0], dir[1]);
    if !(len > DEGENERATE && len.is_finite()) {
        return None;
    }
    let dir = [dir[0] / len, dir[1] / len];
    let perp = [-dir[1], dir[0]];
    let mut params = Vec::new();
    for edge in &face.edges {
        let da = cross2(dir, sub2(edge.start_2d, origin));
        let db = cross2(dir, sub2(edge.end_2d, origin));
        if da.abs() <= eps && db.abs() <= eps {
            params.push(dot2(sub2(edge.start_2d, origin), dir));
            params.push(dot2(sub2(edge.end_2d, origin), dir));
        } else if (da <= eps && db >= -eps) || (da >= -eps && db <= eps) {
            let denom = da - db;
            if denom.abs() > PARALLEL_2D {
                let t = (da / denom).clamp(0.0, 1.0);
                let hit = [
                    edge.start_2d[0] + t * (edge.end_2d[0] - edge.start_2d[0]),
                    edge.start_2d[1] + t * (edge.end_2d[1] - edge.start_2d[1]),
                ];
                let s = dot2(sub2(hit, origin), dir);
                if s.is_finite() {
                    params.push(s);
                }
            }
        }
    }
    if params.len() < 2 {
        return Some(Vec::new());
    }
    params.sort_by(f64::total_cmp);
    let params = dedup_sorted(&params, eps);
    let mut out = Vec::new();
    for pair in params.windows(2) {
        let &[s0, s1] = pair else {
            continue;
        };
        if s1 - s0 <= eps {
            continue;
        }
        let s_mid = 0.5 * (s0 + s1);
        let mid = [origin[0] + s_mid * dir[0], origin[1] + s_mid * dir[1]];
        match point_in_polygon_2d(&face.loops_2d, mid, eps) {
            PolyClass::Outside => {}
            PolyClass::Inside => out.push(LineSpan {
                s0,
                s1,
                kind: SpanKind::Interior,
            }),
            PolyClass::Boundary => {
                // The one edge along the line under `mid`, and the inward side across it.
                let mut found: Option<EdgeId> = None;
                let mut min_other = f64::INFINITY;
                for edge in &face.edges {
                    let da = cross2(dir, sub2(edge.start_2d, origin));
                    let db = cross2(dir, sub2(edge.end_2d, origin));
                    let d = segment_distance_2d(mid, edge.start_2d, edge.end_2d);
                    if da.abs() <= eps && db.abs() <= eps && d <= eps {
                        if edge.synthetic || found.is_some() {
                            return None;
                        }
                        found = Some(edge.edge);
                    } else {
                        min_other = min_other.min(d);
                    }
                }
                let edge = found?;
                let probe = (0.25 * min_other).min(0.25 * (s1 - s0));
                if !(probe > 2.0 * eps && probe.is_finite()) {
                    return None;
                }
                let at = |k: f64| [mid[0] + k * probe * perp[0], mid[1] + k * probe * perp[1]];
                let inward_2d = match (
                    point_in_polygon_2d(&face.loops_2d, at(1.0), eps),
                    point_in_polygon_2d(&face.loops_2d, at(-1.0), eps),
                ) {
                    (PolyClass::Inside, PolyClass::Outside) => perp,
                    (PolyClass::Outside, PolyClass::Inside) => [-perp[0], -perp[1]],
                    _ => return None,
                };
                out.push(LineSpan {
                    s0,
                    s1,
                    kind: SpanKind::BoundaryEdge {
                        edge,
                        inward: face.u * inward_2d[0] + face.v * inward_2d[1],
                    },
                });
            }
        }
    }
    Some(out)
}

/// `sorted` with each value within `tol` of the one kept before it dropped.
fn dedup_sorted(sorted: &[f64], tol: f64) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::new();
    for &x in sorted {
        if out.last().is_none_or(|&prev| (x - prev).abs() > tol) {
            out.push(x);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ring(n: usize, r: f64, ox: f64) -> Vec<Vec<[f64; 2]>> {
        let pts = (0..n)
            .map(|i| {
                let ang = core::f64::consts::TAU * (i as f64) / (n as f64);
                [ox + r * fmath::cos(ang), r * fmath::sin(ang)]
            })
            .collect();
        vec![pts]
    }

    /// The pin's `polygon_overlap_budget_exhaustion_returns_none`: a sweep whose segment
    /// pairs pass the budget answers `Exhausted`, never a verdict from part of its events.
    #[test]
    fn a_polygon_sweep_past_its_budget_is_exhausted_not_decided() {
        let (a, b) = (ring(300, 1.0, 0.0), ring(300, 1.0, 5.0));
        let mut budget = Budget::new(65_536);
        let got = polygons_2d_interiors_overlap(&a, &b, 1e-9, &mut budget, &Stop::new());
        assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{got:?}");
        let got =
            polygons_2d_interiors_overlap(&a, &b, 1e-9, &mut Budget::unlimited(), &Stop::new());
        assert!(!got.unwrap());
    }

    #[test]
    fn squares_overlap_by_area_not_by_a_shared_side() {
        let sq = |x: f64| vec![vec![[x, 0.0], [x + 1.0, 0.0], [x + 1.0, 1.0], [x, 1.0]]];
        let mut b = Budget::unlimited();
        let s = Stop::new();
        assert!(polygons_2d_interiors_overlap(&sq(0.0), &sq(0.5), 1e-9, &mut b, &s).unwrap());
        assert!(!polygons_2d_interiors_overlap(&sq(0.0), &sq(1.0), 1e-9, &mut b, &s).unwrap());
    }

    #[test]
    fn a_point_is_inside_a_square_with_a_hole_only_off_the_hole() {
        let loops = vec![
            vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]],
            vec![[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]],
        ];
        assert_eq!(
            point_in_polygon_2d(&loops, [0.5, 2.0], 1e-9),
            PolyClass::Inside
        );
        assert_eq!(
            point_in_polygon_2d(&loops, [2.0, 2.0], 1e-9),
            PolyClass::Outside
        );
        assert_eq!(
            point_in_polygon_2d(&loops, [1.0, 2.0], 1e-9),
            PolyClass::Boundary
        );
    }
}
