// Written for solidcorex. Apache-2.0.
//! Faces whose edges' polylines do not bound a region though the edges do, mended on the
//! polylines alone, after a face was refused and before any is meshed again. A plane's
//! boundary is placed in its frame, any other face's by its pcurves, as each face's own
//! boundary is.
//!
//! Each edge is sampled to its own chord, apart from the others of its face. Two faults come of
//! it:
//!
//! - **A near miss.** Two curves run closer than their chords sag, and the chords cross. Both
//!   segments are cut on their curves at the crossing (the pin's `untangle`), at most
//!   [`MEND_ROUNDS`] times over. A pair is cut only where the two pieces of curve are proved
//!   at least the body's zone apart ([`Curve::proved_apart`]): edges that meet are pinched (a
//!   planar face) or refused, however fine their chords.
//! - **A spike of no width.** One straight edge runs back along another, its end vertex inside
//!   the other, which has no point there. The vertex goes into the other's polyline, so every
//!   face on that edge has it, and the shared run is two sides that bound nothing between them.
//!   So does each sample of either inside the other's segment along the run (an edge sampled to
//!   a curved neighbour's size beside one its two planes leave whole), so both runs have the
//!   same nodes. Only a node proved within the zone of the edge is put in, its distance is added to the
//!   polyline's chord, and only where the two runs are then one segment, once each way round
//!   the face: edges that only touch stay refused.
//! - **A touch.** On a planar face, two curves that meet where their chords cross (not proved
//!   apart) share the boundary node nearest the crossing chord, within the spec's chord of it
//!   (the pin's `snap_touches`): the boundary passes it twice. A node whose pinch would turn
//!   part of its loop inside out by more than the chord is not put in, so edges that cross at
//!   an angle stay refused. A curved face has no pinch: its node, off the surface, would have
//!   the faces on that edge meet otherwise than along it.
//! - **A sample on a chord.** A sample of one curve (not a vertex) lies on another's chord,
//!   strictly inside it, though the chords do not cross: the chord is cut on its curve at the
//!   sample's projection (the pin's `tangle::events`, its end events).
//!
//! What a face needs is read from the polylines of one round and put in for all faces at once,
//! so neither the faces' order nor the edges' changes it. A face with anything else amiss is
//! left as it is, and refused as it was.

use core::cmp::Ordering;
use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::predicates::orient2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface};

use crate::error::{TessDefect, TessError};
use crate::ids::{edge_id, face_id};
use crate::mesh::Mesh;
use crate::spec::TessSpec;

/// The most rounds of cuts at crossings (the pin's `MAX_UNTANGLE`).
const MEND_ROUNDS: usize = 16;

/// The most steps to a common point of two curves whose chords cross.
const MEET_STEPS: usize = 5;

/// How near a face's edges are taken to run: within the body's `zone` they meet; and within
/// the `chord` of the spec one's chord may take a node of another where the two meet, `None`
/// where none is put in.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Reach {
    pub(crate) zone: Length,
    pub(crate) chord: Option<f64>,
}

impl Reach {
    /// The reach on `face`. A pinch on a curved face is not made: its node, off the face's
    /// surface, has the faces on that edge meet along it otherwise than the edge (a wrong
    /// round's rail, refused).
    fn on(self, face: Face<'_>) -> Self {
        match plane_of(face) {
            Some(_) => self,
            None => Self {
                chord: None,
                ..self
            },
        }
    }

    pub(crate) fn of(spec: &TessSpec) -> Self {
        Self {
            zone: spec.resolution().zone(),
            chord: Some(spec.chord().mm()),
        }
    }
}

/// A point to put inside a segment of an edge's polyline.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Cut {
    /// The polyline, by its place in the mesh's edges, and the segment in it.
    pub(crate) line: usize,
    pub(crate) segment: usize,
    /// The fraction of the segment's parameters to put it at.
    pub(crate) at: f64,
    /// The vertex to put there, with a bound on its distance from the curve at `at`; `None` for
    /// the curve's own point.
    pub(crate) vertex: Option<(u32, f64)>,
}

impl Cut {
    pub(crate) fn order(&self, other: &Self) -> Ordering {
        (self.line, self.segment)
            .cmp(&(other.line, other.segment))
            .then(self.at.total_cmp(&other.at))
            .then(self.vertex.map(|v| v.0).cmp(&other.vertex.map(|v| v.0)))
    }
}

/// A segment of a face's boundary.
struct Side<'b> {
    line: usize,
    segment: usize,
    /// Its ends' mesh indices and places in the plane, in the polyline's own sense.
    ends: [u32; 2],
    uv: [Point2; 2],
    /// Whether the face runs it in that sense.
    sense: Sense,
    curve: &'b Curve,
    /// The curve's parameters at its ends.
    over: [f64; 2],
    /// Its loop, and the place in that loop's [`Ring`] of the end the face runs it from.
    ring: usize,
    from: usize,
}

/// A face loop's nodes as the face runs them: each node's mesh index and place in the plane.
type Ring = Vec<(u32, Point2)>;

impl Side<'_> {
    fn straight(&self) -> bool {
        matches!(self.curve, Curve::Line(_))
    }

    fn cut(&self, at: f64) -> Option<Cut> {
        (0.0 < at && at < 1.0).then_some(Cut {
            line: self.line,
            segment: self.segment,
            at,
            vertex: None,
        })
    }
}

/// Whether `e` is a refusal [`repair`] may mend: of a planar face, or a crack.
pub(crate) fn mendable(body: &Brep, e: &TessError) -> bool {
    match faulty(e) {
        Some(face) => body.face(face).is_some(),
        None => matches!(e, TessError::Defect(TessDefect::Crack { .. })),
    }
}

/// The face whose boundary `e` names.
pub(crate) fn faulty(e: &TessError) -> Option<FaceId> {
    match *e {
        TessError::Defect(TessDefect::Crossing { face } | TessDefect::Duplicate { face }) => {
            Some(face_id(face))
        }
        _ => None,
    }
}

fn plane_of(face: Face<'_>) -> Option<&Plane> {
    match face.surface() {
        Surface::Plane(plane) => Some(plane),
        _ => None,
    }
}

/// Mends the polylines of the wireframe `on` ([`crate::wire::wire`]) for the planar faces of
/// `ids`, sorted, by `put` ([`crate::face::cut_edges`]). Whether any changed; with `must`, not unless that face
/// has no fault left that is known.
pub(crate) fn repair(
    body: &Brep,
    reach: Reach,
    ids: &[FaceId],
    must: Option<FaceId>,
    on: &mut (Mesh, Vec<Vec<f64>>),
    line_of: &[usize],
    mut put: impl FnMut(&mut (Mesh, Vec<Vec<f64>>), &[Cut]) -> Result<(), TessError>,
    stop: &Stop,
) -> Result<bool, TessError> {
    let mut look: BTreeSet<FaceId> = ids.iter().copied().collect();
    let mut changed = false;
    for round in 0..=MEND_ROUNDS {
        let mut cuts = Vec::new();
        // The refused face first: with no mend for it the rest is not looked at.
        let first = must.filter(|f| look.contains(f));
        let rest = look.iter().copied().filter(|f| Some(*f) != first);
        for id in first.into_iter().chain(rest) {
            stop.check()?;
            match found(body, reach, id, on, line_of, stop)? {
                // The refused face's fault is not one of these.
                Some(found) if round == 0 && must == Some(id) && found.is_empty() => {
                    return Ok(false);
                }
                Some(found) => cuts.extend(found),
                None if must == Some(id) => return Ok(false),
                None => {}
            }
        }
        if cuts.is_empty() {
            return Ok(changed);
        }
        if round == MEND_ROUNDS {
            break;
        }
        cuts.sort_unstable_by(Cut::order);
        cuts.dedup_by(|a, b| a.order(b) == Ordering::Equal);
        look = cuts
            .iter()
            .filter_map(|c| body.edge(edge_id(on.0.edges.get(c.line)?.edge)))
            .flat_map(|e| e.uses().map(|u| u.face().id()).collect::<Vec<_>>())
            .filter(|f| ids.binary_search(f).is_ok())
            .collect();
        put(on, &cuts)?;
        changed = true;
    }
    // Still crossing: the refused face's own refusal stands.
    Ok(changed && must.is_none())
}

/// Whether any of the refused `faces` has a fault [`repair`] mends: with none, no cut on another
/// face would mesh one.
pub(crate) fn hopeful(
    body: &Brep,
    reach: Reach,
    mut faces: impl Iterator<Item = FaceId>,
    on: &(Mesh, Vec<Vec<f64>>),
    line_of: &[usize],
    stop: &Stop,
) -> Result<bool, TessError> {
    faces.try_fold(false, |any, id| {
        if any {
            return Ok(true);
        }
        stop.check()?;
        let found = found(body, reach, id, on, line_of, stop)?;
        Ok(found.is_some_and(|cuts| !cuts.is_empty()))
    })
}

/// The planar face `id`'s [`faults`], `None` where a polyline is missing too; on any other
/// surface none is looked for.
fn found(
    body: &Brep,
    reach: Reach,
    id: FaceId,
    on: &(Mesh, Vec<Vec<f64>>),
    line_of: &[usize],
    stop: &Stop,
) -> Result<Option<Vec<Cut>>, TessError> {
    let Some(face) = body.face(id) else {
        return Ok(Some(Vec::new()));
    };
    let reach = reach.on(face);
    segments(body, on, line_of, face).map_or(Ok(None), |(s, rings)| {
        faults(&s, &rings, &on.0, body.vertices().len(), reach, stop)
    })
}

/// `face`'s boundary and its loops' [`Ring`]s, or `None` where a polyline is missing. A
/// plane's places are its frame's; any other face's, its pcurves' at the samples'
/// parameters, as the face's own boundary is placed ([`crate::curved::gather`]).
fn segments<'b>(
    body: &'b Brep,
    (wire, params): &(Mesh, Vec<Vec<f64>>),
    line_of: &[usize],
    face: Face<'b>,
) -> Option<(Vec<Side<'b>>, Vec<Ring>)> {
    let frame = plane_of(face).map(|plane| {
        let f = plane.frame();
        (f.origin(), f.x().as_vec(), f.y().as_vec())
    });
    let mut out = Vec::new();
    let mut rings = Vec::new();
    for (ring, lp) in face.loops().enumerate() {
        let mut nodes: Ring = Vec::new();
        for u in lp.uses() {
            let edge = u.edge().id();
            let line = *line_of.get(edge.index())?;
            let (points, inner) = (&wire.edges.get(line)?.points, params.get(line)?);
            let EdgeShape::Curve { curve, interval } = body.edge(edge)?.shape() else {
                continue;
            };
            if points.len() != inner.len() + 2 {
                return None;
            }
            let ts = core::iter::once(interval.min())
                .chain(inner.iter().copied())
                .chain(core::iter::once(interval.max()));
            // The polyline's segments, each from the node at its place in `nodes`: the face
            // runs a reversed use from its last node.
            let (base, n) = (nodes.len(), points.len() - 1);
            let from_of = |segment: usize| match u.sense() {
                Sense::Forward => base + segment,
                Sense::Reversed => base + n - 1 - segment,
            };
            let place = |i: u32, t: f64| -> Option<Point2> {
                match (frame, u.geom()) {
                    // As a planar face's own boundary is placed ([`crate::face`]).
                    (Some((o, x, y)), _) => {
                        let d = *wire.positions.get(i as usize)? - o;
                        Some(Point2::new(d.dot(x), d.dot(y)))
                    }
                    (None, UseGeom::Pcurve { curve, .. }) => Some(curve.point(t)),
                    (None, UseGeom::Point(p)) => Some(*p),
                }
            };
            let mut placed = Vec::with_capacity(points.len());
            let mut last: Option<(u32, Point2, f64)> = None;
            for (segment, (&i, t)) in points.iter().zip(ts).enumerate() {
                let here = (i, place(i, t)?, t);
                if let Some(from) = last {
                    out.push(Side {
                        line,
                        segment: segment - 1,
                        ends: [from.0, here.0],
                        uv: [from.1, here.1],
                        sense: u.sense(),
                        curve,
                        over: [from.2, here.2],
                        ring,
                        from: from_of(segment - 1),
                    });
                }
                placed.push((here.0, here.1));
                last = Some(here);
            }
            // Each node but the last, which the next use starts from.
            match u.sense() {
                Sense::Forward => nodes.extend(placed.get(..n)?),
                Sense::Reversed => nodes.extend(placed.get(1..)?.iter().rev()),
            }
        }
        rings.push(nodes);
    }
    Some((out, rings))
}

/// The cuts that mend a face's boundary `s` (its loops `rings`), none for one with no fault;
/// `None` where one of its faults has no mend.
fn faults(
    s: &[Side<'_>],
    rings: &[Ring],
    wire: &Mesh,
    vertices: usize,
    reach: Reach,
    stop: &Stop,
) -> Result<Option<Vec<Cut>>, TessError> {
    let zone = reach.zone;
    let mut cuts = Vec::new();
    // Two curves that meet where their chords cross: the chords share a node there instead.
    let share = |a: &Side<'_>, b: &Side<'_>, cuts: &mut Vec<Cut>| {
        let Some(chord) = reach.chord else {
            return false;
        };
        let found: Vec<Cut> = [a, b]
            .into_iter()
            .filter_map(|on| pinch(on, rings, wire, chord))
            .collect();
        let any = !found.is_empty();
        cuts.extend(found);
        any
    };
    let mut crossings = Vec::new();
    let mut inside = Vec::new();
    let mut touching = Vec::new();
    for [i, j] in close(s, zone.mm()) {
        let (Some(a), Some(b)) = (s.get(i), s.get(j)) else {
            continue;
        };
        // A run along each other first: rounding may have its two sides cross.
        let before = inside.len();
        if a.straight() && b.straight() && a.line != b.line {
            for (on, of) in [(a, b), (b, a)] {
                // Its vertices, and its samples: an edge sampled to its other face's size (a
                // display mesh's, the pin's `edge_h`) has nodes along the run the edge running
                // back along it has not.
                for &v in &of.ends {
                    if let Some(cut) = vertex_on(on, v, wire, zone) {
                        inside.push((on, cut));
                    }
                }
            }
        }
        if inside.len() > before {
            continue;
        }
        touching.extend(nodes_on(a, b, wire, vertices, zone));
        if let Some(at) = crossing(a, b) {
            // One proved to have no mend ends it, before any is proved to have one.
            if near(a, b, at, zone) {
                if !share(a, b, &mut cuts) {
                    return Ok(None);
                }
                continue;
            }
            crossings.push((a, b, at));
        }
    }
    for (a, b, at) in crossings {
        if !apart(a, b, zone, stop)? {
            if !share(a, b, &mut cuts) {
                return Ok(None);
            }
            continue;
        }
        // A straight edge is its chord already.
        for (seg, at) in [(a, at[0]), (b, at[1])] {
            if !seg.straight() {
                let Some(cut) = seg.cut(at) else {
                    return Ok(None);
                };
                cuts.push(cut);
            }
        }
    }
    cuts.extend(touching);
    if !inside.is_empty() {
        inside.sort_by(|a, b| a.1.order(&b.1));
        inside.dedup_by(|a, b| a.1.order(&b.1) == Ordering::Equal);
        if !runs_back(s, &inside) {
            return Ok(None);
        }
        cuts.extend(inside.iter().map(|(_, c)| *c));
    }
    Ok(Some(cuts))
}

/// How far off the line of a chord, as a fraction of its squared length times [`STRADDLE`], a
/// point is still on it (the pin's `tangle::on`).
const ON_LINE: f64 = 1e3;

/// The pin's `tangle::STRADDLE`: the fraction of a chord's squared length, times [`ON_LINE`],
/// within which a point lies on its line.
const STRADDLE: f64 = 1e-10;

/// The cuts that part two chords where a sample of one curve (not a vertex of the body: a vertex
/// on an edge is a touch, not a near miss) lies on the other's chord, strictly inside it, though
/// the chords do not cross: the chord it lies on is cut on its curve at the sample's projection
/// (the pin's `tangle::events`, its `end` events). Not where the chords end on one node (they
/// meet there and nowhere else), run along one line (a seam's two uses), or the sample is within
/// the zone of the chord's ends in space (a cut there would be a rounding from that node, and
/// the mesh would weld the two).
fn nodes_on(a: &Side<'_>, b: &Side<'_>, wire: &Mesh, vertices: usize, zone: Length) -> Vec<Cut> {
    if a.ends.iter().any(|e| b.ends.contains(e)) {
        return Vec::new();
    }
    let at = |i: u32| wire.positions.get(i as usize).copied();
    let mut out = Vec::new();
    for (x, y) in [(a, b), (b, a)] {
        if along(x.uv, y.uv) {
            continue;
        }
        for (&node, q) in y.ends.iter().zip(y.uv) {
            if node as usize >= vertices
                && let Some(f) = on(x.uv, q)
                && let Some(p) = at(node)
                && x.ends
                    .iter()
                    .all(|&e| at(e).is_some_and(|c| (c - p).length() > zone.mm()))
                && let Some(cut) = x.cut(f)
            {
                out.push(cut);
            }
        }
    }
    out
}

/// The fraction along the chord `ab` of the projection of `q`, where `q` lies on the chord,
/// within [`ON_LINE`] times [`STRADDLE`] of its squared length off its line, strictly between
/// its ends (the pin's `tangle::on`).
fn on([a, b]: [Point2; 2], q: Point2) -> Option<f64> {
    let (d, w) = (b - a, q - a);
    let len2 = d.x * d.x + d.y * d.y;
    if len2.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let off = (d.x * w.y - d.y * w.x).abs();
    let along = (d.x * w.x + d.y * w.y) / len2;
    (off <= ON_LINE * STRADDLE * len2 && 0.0 < along && along < 1.0).then_some(along)
}

/// Whether both ends of `other` lie on the line of `chord`, within [`on`]'s measure (the pin's
/// `tangle::along`).
fn along([a, b]: [Point2; 2], other: [Point2; 2]) -> bool {
    let d = b - a;
    let len2 = d.x * d.x + d.y * d.y;
    let off = |q: Point2| (d.x * (q.y - a.y) - d.y * (q.x - a.x)).abs();
    len2 > 0.0 && other.iter().all(|q| off(*q) <= ON_LINE * STRADDLE * len2)
}

/// The pairs of segments whose boxes, grown by `reach`, meet: a sweep in `x`.
fn close(s: &[Side<'_>], reach: f64) -> Vec<[usize; 2]> {
    let mut boxes: Vec<_> = s
        .iter()
        .enumerate()
        .map(|(i, g)| {
            let [a, b] = g.uv;
            let (lo, hi) = (a.x.min(b.x) - reach, a.x.max(b.x) + reach);
            (lo, hi, a.y.min(b.y) - reach, a.y.max(b.y) + reach, i)
        })
        .collect();
    boxes.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.4.cmp(&b.4)));
    let mut out = Vec::new();
    for (k, a) in boxes.iter().enumerate() {
        let after = boxes.get(k + 1..).unwrap_or_default();
        for b in after.iter().take_while(|b| b.0 <= a.1) {
            if a.2 <= b.3 && b.2 <= a.3 {
                out.push([a.4.min(b.4), a.4.max(b.4)]);
            }
        }
    }
    out
}

/// Where the chords of `a` and `b` cross, each's ends strictly on either side of the other's
/// line, by more than [`STRADDLE`] of the product of their lengths (the pin's `tangle::cross`),
/// as the fraction along each (rounded). An end within that of the other's line lies on it,
/// rounded across or not: a node of one curve exactly on another's chord, as where two curves
/// touching at a vertex along one tangent are sampled at the same turn from it (PF1786), is
/// [`nodes_on`]'s to cut, on that chord alone, not a crossing cut on both at the node.
fn crossing(a: &Side<'_>, b: &Side<'_>) -> Option<[f64; 2]> {
    let ([p, q], [r, t]) = (a.uv, b.uv);
    let least = STRADDLE * (q - p).length() * (t - r).length();
    // The side of `c` from the line `pq`: `Equal` within `least` of it, else exact.
    let side = |p: Point2, q: Point2, c: Point2| {
        if (q - p).cross(c - p).abs() <= least {
            Ordering::Equal
        } else {
            orient2d(p, q, c)
        }
    };
    let sides = |p, q, r, t| {
        let (l, m) = (side(p, q, r), side(p, q, t));
        l != Ordering::Equal && m != Ordering::Equal && l != m
    };
    if !(sides(p, q, r, t) && sides(r, t, p, q)) {
        return None;
    }
    let (d, e, w) = (q - p, t - r, r - p);
    let det = d.x * e.y - d.y * e.x;
    Some([(w.x * e.y - w.y * e.x) / det, (w.x * d.y - w.y * d.x) / det])
}

/// Whether a point of each piece of curve, found from where their chords cross (`at`), are
/// proved nearer than `zone`: then [`apart`] cannot hold, and its search to its full depth about
/// them is not made.
fn near(a: &Side<'_>, b: &Side<'_>, at: [f64; 2], zone: Length) -> bool {
    let start = |s: &Side<'_>, f: f64| s.over[0] + (s.over[1] - s.over[0]) * f;
    let (mut t, mut u) = (start(a, at[0]), start(b, at[1]));
    for _ in 0..MEET_STEPS {
        let inside = |s: &Side<'_>, t: f64| s.over[0] <= t && t <= s.over[1];
        if !(inside(a, t) && inside(b, u)) {
            return false;
        }
        let p = a.curve.point_over(Ivl::from(t));
        if (p - b.curve.point_over(Ivl::from(u))).norm().hi < zone.mm() {
            return true;
        }
        // Newton's step to where the tangents pass nearest.
        let (j, k) = (
            a.curve.jet::<1>(t, Approach::Above),
            b.curve.jet::<1>(u, Approach::Above),
        );
        let (d, e, w) = (j.d[0], k.d[0], k.point - j.point);
        let (dd, de, ee) = (d.dot(d), d.dot(e), e.dot(e));
        let det = dd * ee - de * de;
        t += (w.dot(d) * ee - w.dot(e) * de) / det;
        u += (w.dot(d) * de - w.dot(e) * dd) / det;
    }
    false
}

/// Whether the two pieces of curve are proved at least `zone` apart.
fn apart(a: &Side<'_>, b: &Side<'_>, zone: Length, stop: &Stop) -> Result<bool, TessError> {
    let over = |s: &Side<'_>| Extent1d::new(s.over[0], s.over[1]);
    let (Some(x), Some(y)) = (over(a), over(b)) else {
        return Ok(false);
    };
    // Only a stop ends the proof in an error.
    a.curve
        .proved_apart(x, b.curve, y, zone, stop)
        .map_err(|_| TessError::Cancelled)
}

/// The cut putting the vertex `v` into the straight segment `on`: proved within `zone` of its
/// curve, and not within it of either end.
fn vertex_on(on: &Side<'_>, v: u32, wire: &Mesh, zone: Length) -> Option<Cut> {
    let Curve::Line(line) = on.curve else {
        return None;
    };
    let at = |i: u32| wire.positions.get(i as usize).copied();
    if on.ends.contains(&v) {
        return None;
    }
    let p = at(v)?;
    for end in on.ends {
        if (at(end)? - p).length() <= zone.mm() {
            return None;
        }
    }
    let [lo, hi] = on.over;
    let at = (line.closest(p).at - lo) / (hi - lo);
    let t = lo + (hi - lo) * at;
    // Plainly past the zone: no bound on it is within.
    if (on.curve.point(t) - p).length() > 2.0 * zone.mm() {
        return None;
    }
    let off = off(on.curve, t, p);
    (0.0 < at && at < 1.0 && off <= zone.mm()).then_some(Cut {
        line: on.line,
        segment: on.segment,
        at,
        vertex: Some((v, off)),
    })
}

/// A bound on the distance from `p` to the curve's point at `t`.
fn off(curve: &Curve, t: f64, p: Point3) -> f64 {
    let c = curve.point_over(Ivl::from(t));
    (c - Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)))
        .norm()
        .hi
}

/// Whether each vertex of `inside` (sorted) put into its segment makes a side there that
/// another straight edge of the boundary `s` has too, run the other way round the face.
fn runs_back(s: &[Side<'_>], inside: &[(&Side<'_>, Cut)]) -> bool {
    // Every straight side with the vertices in, as the face runs it, by its edge.
    let mut sides = Vec::new();
    let mut made = Vec::new();
    for g in s.iter().filter(|g| g.straight()) {
        let mut push = |p: u32, q: u32| {
            let side = match g.sense {
                Sense::Forward => (p, q),
                Sense::Reversed => (q, p),
            };
            sides.push((side, g.line));
            (side, g.line)
        };
        let mut from = g.ends[0];
        let mut before = None;
        for (_, c) in inside
            .iter()
            .filter(|(_, c)| (c.line, c.segment) == (g.line, g.segment))
        {
            let Some((v, _)) = c.vertex else { continue };
            let side = push(from, v);
            if let Some(b) = before.replace(side) {
                made.push([b, side]);
            }
            from = v;
        }
        let side = push(from, g.ends[1]);
        if let Some(b) = before {
            made.push([b, side]);
        }
    }
    sides.sort_unstable();
    let back = |((p, q), line): &((u32, u32), usize)| {
        let k = sides.partition_point(|s| s.0 < (*q, *p));
        let here = sides.iter().skip(k).take_while(|s| s.0 == (*q, *p));
        here.filter(|s| s.1 != *line).count() == 1
    };
    made.iter().all(|[a, b]| back(a) || back(b))
}

/// The cut putting into the segment `on` the node of the face's loops `rings` nearest its
/// chord, the pin's `touch`: within `chord` of it, strictly between its ends, not on its edge's
/// polyline already, and not turning part of its own loop inside out ([`inside_out`]). The two
/// edges then share the node, and the boundary passes it twice (a pinch) instead of crossing
/// itself; the node's distance from `on`'s curve is added to the polyline's chord.
fn pinch(on: &Side<'_>, rings: &[Ring], wire: &Mesh, chord: f64) -> Option<Cut> {
    let own = &wire.edges.get(on.line)?.points;
    let at = |i: u32| wire.positions.get(i as usize).copied();
    let [p, q] = [at(on.ends[0])?, at(on.ends[1])?];
    let d = q - p;
    let len2 = d.dot(d);
    if len2.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let mut best: Option<(f64, f64, u32)> = None;
    for (l, ring) in rings.iter().enumerate() {
        for (k, &(i, _)) in ring.iter().enumerate() {
            let c = at(i)?;
            if own.contains(&i) || c == p || c == q {
                continue;
            }
            let w = c - p;
            let f = w.dot(d) / len2;
            let t = on.over[0] + f * (on.over[1] - on.over[0]);
            let off = d.cross(w).length() / d.length();
            let inside = |t: f64| on.over[0].min(on.over[1]) < t && t < on.over[0].max(on.over[1]);
            if !(0.0 < f && f < 1.0 && inside(t) && off <= chord)
                || best.is_some_and(|(o, _, _)| o <= off)
            {
                continue;
            }
            if l == on.ring && inside_out(ring, wire, on.from, k, chord) {
                continue;
            }
            best = Some((off, f, i));
        }
    }
    let (_, at, i) = best?;
    let t = on.over[0] + at * (on.over[1] - on.over[0]);
    let off = off(on.curve, t, *wire.positions.get(i as usize)?);
    Some(Cut {
        line: on.line,
        segment: on.segment,
        at,
        vertex: Some((i, off)),
    })
}

/// Whether pinching `ring` at its node `k` and a new node on its chord from node `at` turns
/// either part inside out by more than `tol`: a part wound in the face's places against the
/// loop, more than `tol` across in space (twice its area, Newell's, over its length).
fn inside_out(ring: &Ring, wire: &Mesh, at: usize, k: usize, tol: f64) -> bool {
    let m = ring.len();
    if m < 3 {
        return false;
    }
    // Twice the signed area in the face's places, twice the area in space, and the length in
    // space of the ring's nodes from `from` round to `to`.
    let part = |from: usize, to: usize| -> (f64, f64, f64) {
        let ids: Vec<usize> = (0..m)
            .map(|s| (from + s) % m)
            .take_while({
                let mut done = false;
                move |&i| !core::mem::replace(&mut done, i == to % m)
            })
            .collect();
        let uv: Vec<Point2> = ids
            .iter()
            .filter_map(|&i| ring.get(i).map(|r| r.1))
            .collect();
        let next = uv.iter().cycle().skip(1);
        let area = uv
            .iter()
            .zip(next)
            .fold(0.0, |a, (p, q)| a + (p.x * q.y - p.y * q.x));
        let pts: Vec<Vec3> = ids
            .iter()
            .filter_map(|&i| wire.positions.get(ring.get(i)?.0 as usize))
            .map(|p| *p - Point3::ORIGIN)
            .collect();
        let next = pts.iter().cycle().skip(1);
        let (newell, length) = pts
            .iter()
            .zip(next)
            .fold((Vec3::ZERO, 0.0), |(n, l), (p, q)| {
                (n + p.cross(*q), l + (*q - *p).length())
            });
        (area, newell.length(), length)
    };
    let (whole, _, _) = part(0, m - 1);
    [part(at + 1, k), part(k, at)]
        .into_iter()
        .any(|(area, twice, length)| area * whole < 0.0 && twice > tol * length)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::Document;
    use scx_num::budget::Budget;
    use scx_record::{Limits, read_text};

    use super::*;
    use crate::face::lines_of;
    use crate::grid::Grids;
    use crate::spec::TessSpec;
    use crate::wire::wire;

    /// Cuts that never part the chords: a fixed number of rounds, and then no mend.
    #[test]
    fn rounds_of_cuts_end_at_their_limit() {
        let text = include_str!("../tests/data/rounds_nearer_than_their_chords.txt");
        let b = read_text(text, &Document::default(), Limits::default()).unwrap();
        let bx = b.bounding_box().unwrap();
        let chord = Length::from_mm(0.005 * (bx.max() - bx.min()).length());
        let spec = TessSpec::new(chord, b.resolution()).unwrap();
        let mut on = wire(
            &b,
            &spec,
            &Grids::new(&b),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let line_of = lines_of(&b, &on.0);
        let ids: Vec<FaceId> = b.faces().map(Face::id).collect();
        let reach = Reach::of(&spec);
        let mut rounds = 0;
        let idle = |_: &mut (Mesh, Vec<Vec<f64>>), cuts: &[Cut]| {
            assert!(!cuts.is_empty());
            rounds += 1;
            Ok(())
        };
        let must = ids.iter().copied().find(|&id| {
            let face = b.face(id).unwrap();
            plane_of(face)
                .and_then(|_| segments(&b, &on, &line_of, face))
                .and_then(|(s, r)| {
                    faults(&s, &r, &on.0, b.vertices().len(), reach, &Stop::new()).unwrap()
                })
                .is_some_and(|cuts| !cuts.is_empty())
        });
        assert!(must.is_some());
        let (on, l) = (&mut on, &line_of);
        assert!(!repair(&b, reach, &ids, must, on, l, idle, &Stop::new()).unwrap());
        assert_eq!(rounds, MEND_ROUNDS);
    }

    /// Chords that cross: of edges that cross, a common point is found, so no search for a
    /// distance between them is made and the face has no mend; of edges that do not, none is.
    /// Either way round, on planar faces and on the round whose rail crosses an upright, placed
    /// by its pcurves.
    #[test]
    fn a_crossing_of_edges_is_told_from_one_of_chords() {
        let rail = include_str!("../tests/data/wrong_rail_crosses_an_upright.txt");
        for (text, cross) in [
            (include_str!("../tests/data/wrong_loops_cross.txt"), true),
            (
                include_str!("../tests/data/wrong_loop_crosses_itself.txt"),
                true,
            ),
            (rail, true),
            (
                include_str!("../tests/data/rounds_nearer_than_their_chords.txt"),
                false,
            ),
        ] {
            let b = read_text(text, &Document::default(), Limits::default()).unwrap();
            let bx = b.bounding_box().unwrap();
            let chord = Length::from_mm(0.005 * (bx.max() - bx.min()).length());
            let spec = TessSpec::new(chord, b.resolution()).unwrap();
            let on = wire(
                &b,
                &spec,
                &Grids::new(&b),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let line_of = lines_of(&b, &on.0);
            let zone = spec.resolution().zone();
            let reach = Reach::of(&spec);
            let (mut seen, mut curved) = (0, 0);
            for face in b.faces() {
                let (mut s, rings) = segments(&b, &on, &line_of, face).unwrap();
                // Each side runs from its place in its loop's ring to the next.
                for g in &s {
                    let ring = &rings[g.ring];
                    let [p, q] = match g.sense {
                        Sense::Forward => g.ends,
                        Sense::Reversed => [g.ends[1], g.ends[0]],
                    };
                    assert_eq!(ring[g.from].0, p);
                    assert_eq!(ring[(g.from + 1) % ring.len()].0, q);
                }
                let before = seen;
                for [i, j] in close(&s, zone.mm()) {
                    for [i, j] in [[i, j], [j, i]] {
                        let (p, q) = (s.get(i).unwrap(), s.get(j).unwrap());
                        let Some(at) = crossing(p, q) else { continue };
                        seen += 1;
                        assert_eq!(near(p, q, at, zone), cross);
                        assert_eq!(apart(p, q, zone, &Stop::new()).unwrap(), !cross);
                    }
                }
                if plane_of(face).is_none() {
                    curved += seen - before;
                }
                if seen > before {
                    for _ in 0..2 {
                        let n = b.vertices().len();
                        let cuts =
                            faults(&s, &rings, &on.0, n, reach.on(face), &Stop::new()).unwrap();
                        assert_eq!(cuts.is_none(), cross);
                        s.reverse();
                    }
                }
            }
            assert!(seen > 0);
            // The round's crossing is found in its own places.
            assert_eq!(curved > 0, core::ptr::eq(text, rail), "{curved}");
        }
    }

    /// The pin's `tangle::events` end events: a sample of one curve on the chord of another is
    /// put on that curve, at its projection; not a vertex of the body, a chord it ends, a chord
    /// along the same line, or a sample within the zone of the chord's end.
    #[test]
    fn a_sample_on_another_curves_chord_cuts_it_there() {
        let line =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let mut wire = Mesh::default();
        // Nodes 0 and 1 are vertices of the body; 2.. are samples.
        for x in [0.0, 2.0, 5.0, 1.0, 1.5, 0.5] {
            wire.positions.push(Point3::new(x, 0.0, 0.0));
        }
        let side = |line_no: usize, ends: [u32; 2], uv: [[f64; 2]; 2]| Side {
            line: line_no,
            segment: 0,
            ends,
            uv: uv.map(|p| Point2::new(p[0], p[1])),
            sense: Sense::Forward,
            curve: &line,
            over: [0.0, 1.0],
            ring: 0,
            from: 0,
        };
        let zone = Length::from_mm(1e-3);
        let a = side(0, [0, 1], [[0.0, 0.0], [2.0, 0.0]]);
        // Its sample 3 at (1, 0) is on `a`, strictly inside; its other end is off it.
        let b = side(1, [3, 4], [[1.0, 0.0], [1.5, 1.0]]);
        let cuts = nodes_on(&a, &b, &wire, 2, zone);
        assert_eq!(cuts.len(), 1);
        assert_eq!((cuts[0].line, cuts[0].segment, cuts[0].at), (0, 0, 0.5));
        assert_eq!(cuts[0].vertex, None);
        // The same either way round.
        assert_eq!(nodes_on(&b, &a, &wire, 2, zone), cuts);
        // A vertex of the body is a touch, not a near miss.
        assert_eq!(nodes_on(&a, &b, &wire, 4, zone), vec![]);
        // Chords that end on one node meet there and nowhere else.
        let c = side(2, [1, 3], [[2.0, 0.0], [1.0, 0.0]]);
        assert_eq!(nodes_on(&a, &c, &wire, 2, zone), vec![]);
        // A chord along the same line, as a seam's two uses are.
        let d = side(3, [5, 4], [[0.5, 0.0], [1.5, 0.0]]);
        assert_eq!(nodes_on(&a, &d, &wire, 2, zone), vec![]);
        // Off the line by more than the pin's measure.
        let off = side(5, [3, 4], [[1.0, 1e-6], [1.5, 1.0]]);
        assert_eq!(nodes_on(&a, &off, &wire, 2, zone), vec![]);
        // A sample within the zone of the chord's end in space would be welded to it.
        let mut near = wire.clone();
        near.positions[3] = Point3::new(1e-4, 0.0, 0.0);
        let e = side(4, [3, 4], [[1e-4, 0.0], [1.5, 1.0]]);
        assert_eq!(nodes_on(&a, &e, &near, 2, zone), vec![]);
    }

    /// The pin's `tangle::cross`: chords cross only where each one's ends lie either side of the
    /// other's line by more than [`STRADDLE`] of the product of their lengths. A sample of one
    /// curve rounded a hair across another's chord lies on it (PF1786: a circle touching
    /// another from inside, both sampled at the same turn from the touch), and is
    /// [`nodes_on`]'s, cut on that chord alone.
    #[test]
    fn a_node_rounded_across_a_chord_lies_on_it() {
        let line =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let mut wire = Mesh::default();
        for (x, y) in [(0.0, 0.0), (2.0, 0.0), (1.0, -1e-13), (1.0, 1.0)] {
            wire.positions.push(Point3::new(x, y, 0.0));
        }
        let side = |line_no: usize, ends: [u32; 2], uv: [[f64; 2]; 2]| Side {
            line: line_no,
            segment: 0,
            ends,
            uv: uv.map(|p| Point2::new(p[0], p[1])),
            sense: Sense::Forward,
            curve: &line,
            over: [0.0, 1.0],
            ring: 0,
            from: 0,
        };
        let a = side(0, [0, 1], [[0.0, 0.0], [2.0, 0.0]]);
        // Node 2 is 1e-13 below `a`, within its measure: no crossing, a node on the chord.
        let b = side(1, [3, 2], [[1.0, 1.0], [1.0, -1e-13]]);
        assert_eq!(crossing(&a, &b), None);
        assert_eq!(crossing(&b, &a), None);
        let cuts = nodes_on(&a, &b, &wire, 0, Length::from_mm(1e-5));
        assert_eq!(cuts.len(), 1);
        assert_eq!((cuts[0].line, cuts[0].segment), (0, 0));
        assert!((cuts[0].at - 0.5).abs() < 1e-12);
        // Past it, the chords cross, each cut where they do.
        let c = side(1, [3, 2], [[1.0, 1.0], [1.0, -1e-6]]);
        let at = crossing(&a, &c).unwrap();
        assert!((at[0] - 0.5).abs() < 1e-12 && at[1] > 0.999);
    }

    /// The pin's `inside_out`: a loop that runs out past its chord from `(0, 0)` to `(10, 0)` and
    /// back to a node below it, pinched there, leaves a part wound against the loop; 2 below
    /// is a part 16 wide over 18 long, inside out past a chord of 0.05, and 0.01 below one 0.08
    /// wide over 16, within it. The other part keeps the loop's winding.
    #[test]
    fn a_pinch_that_turns_a_part_inside_out_past_the_chord_is_not_made() {
        let ring = |below: f64, node: f64| -> (Ring, Mesh) {
            let at = [
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, -below),
                (2.0, -node),
                (2.0, 5.0),
            ]
            .into_iter()
            .chain([(0.0, 5.0)])
            .map(|(x, y)| Point2::new(x, y));
            let ring: Ring = (0..).zip(at).collect();
            let positions = ring
                .iter()
                .map(|(_, p)| Point3::new(p.x, p.y, 0.0))
                .collect();
            let wire = Mesh {
                positions,
                ..Mesh::default()
            };
            (ring, wire)
        };
        let ((far, far_at), (near, near_at)) = (ring(2.0, 0.1), ring(0.01, 0.001));
        assert!(inside_out(&far, &far_at, 0, 3, 0.05));
        assert!(!inside_out(&near, &near_at, 0, 3, 0.05));
        // Pinched at the loop's own next corner, nothing turns.
        assert!(!inside_out(&far, &far_at, 0, 2, 0.05));
    }

    /// The pin's `terminal_touch_keeps_a_strictly_interior_near_end_node`: another loop's node
    /// on a chord, 2^-20 of the way along from its start, is the one put in, at that fraction,
    /// whichever way the face runs the loops; within no chord at all, as it is on the chord.
    #[test]
    fn a_node_on_a_chord_near_its_end_is_put_in_strictly_inside() {
        use scx_brep::EdgeId;

        use crate::mesh::EdgePolyline;

        // 2^-20.
        let f = 1.0 / 1_048_576.0;
        let at = [(0.0, 0.0), (1.0, 0.0), (1.0, -1.0), (0.0, -1.0)]
            .into_iter()
            .chain([(f, 0.0), (f, 1.0), (-1.0, 1.0), (-1.0, 0.0)])
            .map(|(x, y)| Point2::new(x, y))
            .collect::<Vec<_>>();
        let wire = Mesh {
            positions: at.iter().map(|p| Point3::new(p.x, p.y, 0.0)).collect(),
            edges: vec![EdgePolyline {
                edge: crate::edge_index(EdgeId::from_raw(0)),
                points: vec![0, 1],
                chord: Length::from_mm(0.0),
            }],
            ..Mesh::default()
        };
        let line =
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        for (sense, order) in [
            (Sense::Forward, [[0, 1, 2, 3], [4, 5, 6, 7]]),
            (Sense::Reversed, [[1, 0, 3, 2], [5, 4, 7, 6]]),
        ] {
            let rings: Vec<Ring> = order
                .iter()
                .map(|r| r.iter().map(|&i| (i, at[i as usize])).collect())
                .collect();
            let side = Side {
                line: 0,
                segment: 0,
                ends: [0, 1],
                uv: [at[0], at[1]],
                sense,
                curve: &line,
                over: [0.0, 1.0],
                ring: 0,
                from: 0,
            };
            let cut = pinch(&side, &rings, &wire, 0.0).unwrap();
            assert_eq!((cut.line, cut.segment, cut.at), (0, 0, f));
            assert_eq!(cut.vertex.map(|v| v.0), Some(4));
        }
    }
}
