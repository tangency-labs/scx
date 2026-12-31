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
//!   segments are cut on their curves at the crossing (the pin's `untangle`), and one that
//!   crosses again in its middle ([`Place`]), at most [`MEND_ROUNDS`] times over. A pair is cut only where the two pieces of curve are proved
//!   at least the body's zone apart ([`Curve::proved_apart`]): edges that meet are pinched (a
//!   planar face) or refused, however fine their chords.
//! - **A run of no width.** One edge runs back along another within the zone: a straight one, its
//!   end vertex inside the other (a spike), or an arc, as where a hole goes on under another a hair
//!   to its side. Sampled apart, the strip between the two can come out inside out. Each node of
//!   either within the zone of the other goes into the other's polyline, so every face on that edge
//!   has it, both runs have the same nodes, and the shared run is two sides that bound nothing
//!   between them. Two edges in their right order the whole way, no node of either past the other's
//!   chord, bound a strip however thin, and get none. A run that ends where the edges part has a
//!   node there, a place within the zone with one past it right beside it. Only a node proved within the zone of the edge is
//!   put in, its distance is added to the polyline's chord, and only where the two runs are then
//!   one segment, once each way round the face: straight edges that only touch stay refused, others
//!   are a touch (below).
//! - **A touch.** On a planar face, two curves that meet where their chords cross (not proved
//!   apart) share the boundary node nearest the crossing chord, within the spec's chord of it
//!   (the pin's `snap_touches`): the boundary passes it twice. A node whose pinch would turn
//!   part of its loop inside out by more than the chord is not put in, so edges that cross at
//!   an angle stay refused. A curved face has no pinch: its node, off the surface, would have
//!   the faces on that edge meet otherwise than along it.
//! - **A rim that touches a line at its own vertex.** On a planar face a vertex of another loop
//!   lies inside a straight side, which has no point there and would be the side of a triangle
//!   of no height. Where that whole loop is proved on one side of the line, to within the zone,
//!   the vertex goes into the side's polyline, its distance added to the chord as a spike's: the
//!   boundary passes it twice, a pinch. So do the samples of an edge of the loop that lies along
//!   the side from end to end, as the rail between a contact and a seam just beside it.
//! - **A touch at a node.** On a planar face, a sample of one curve (not a vertex) lies within
//!   the zone, in space, of a node of another: one point of the body, as where two loops touch
//!   at one's seam vertex and the other is sampled there too. Two points a rounding apart, their
//!   chords cross beside them. The sample is made the node of lower index (a vertex before any
//!   sample), at the sample's own place: the boundary passes it twice, a pinch.
//! - **A sample on a chord.** A sample of one curve (not a vertex) lies on another's chord,
//!   strictly inside it, though the chords do not cross: the chord is cut on its curve at the
//!   sample's projection (the pin's `tangle::events`, its end events).
//!
//! What a face needs is read from the polylines of one round and put in for all faces at once,
//! so neither the faces' order nor the edges' changes it. A face with anything else amiss is
//! left as it is, and refused as it was.

use core::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, norm3_upper, round_down, round_up};
use scx_num::predicates::orient2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface};

use crate::error::{TessDefect, TessError};
use crate::face::LEAST_HEIGHT;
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
    /// The fraction of the segment's parameters to put it at, strictly inside; at 1, with a
    /// vertex, the segment's end, a sample, is that vertex (a touch at a node).
    pub(crate) at: f64,
    /// Which place of the segment that is, one name for it on every polyline that has the segment,
    /// whichever way it runs: its fraction from the end of lower index ([`from_low`]), as it was
    /// asked. Turned round twice, `at` may be another number.
    pub(crate) place: f64,
    /// The vertex to put there, with a bound on its distance from the curve at `at`; `None` for
    /// the curve's own point.
    pub(crate) vertex: Option<(u32, f64)>,
}

/// The fraction from the end of lower index of the place `at` of the segment from `p` to `q`.
pub(crate) fn from_low([p, q]: [u32; 2], at: f64) -> f64 {
    if p <= q { at } else { 1.0 - at }
}

impl Cut {
    pub(crate) fn order(&self, other: &Self) -> Ordering {
        (self.line, self.segment)
            .cmp(&(other.line, other.segment))
            .then(self.at.total_cmp(&other.at))
            .then(self.vertex.map(|v| v.0).cmp(&other.vertex.map(|v| v.0)))
    }
}

/// Where a chord that crosses another is cut.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Place {
    /// At the crossing, in the first round: it parts the two there at once.
    Crossing,
    /// In the middle, in every later round.
    ///
    /// Two curves that meet at both ends along one tangent (a mitre's ellipse and the next
    /// pipe's curve, PF7177) run nearer than their chords sag beside each end, and the chords
    /// cross a hundredth or two from their ends. Cut there, all but that hundredth is left as
    /// one chord, sagging as far and crossing again beside its new end: all [`MEND_ROUNDS`]
    /// went on it. The pin cuts so too, and refuses or fills such a face with holes.
    ///
    /// Why this ends: only chords whose curves are proved the zone apart are cut. Chords within
    /// half the zone of such curves cannot cross, and a halved chord sags about a quarter as
    /// far, so a chord off by `c` is parted in about `log4(2 c / zone)` rounds: 9 for a chord of
    /// 1 mm at a zone of 1e-5. Curves not proved apart are never cut here: a plane's take a
    /// common node ([`pinch`]), and a face with neither is refused as it was, in its first round.
    Middle,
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
    /// The piece from `p` to `q` of it, as the face runs it.
    fn way(&self, p: u32, q: u32) -> (u32, u32) {
        match self.sense {
            Sense::Forward => (p, q),
            Sense::Reversed => (q, p),
        }
    }

    /// Whether `c` is not on the face's side of it: a face lies on the left of its boundary.
    fn past(&self, c: Point2) -> bool {
        let [p, q] = self.uv;
        let (p, q) = match self.sense {
            Sense::Forward => (p, q),
            Sense::Reversed => (q, p),
        };
        orient2d(p, q, c) != Ordering::Greater
    }

    fn straight(&self) -> bool {
        matches!(self.curve, Curve::Line(_))
    }

    fn cut(&self, at: f64) -> Option<Cut> {
        (0.0 < at && at < 1.0).then_some(Cut {
            line: self.line,
            segment: self.segment,
            at,
            place: from_low(self.ends, at),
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
/// `ids`, sorted, by `put` ([`crate::face::cut_edges`], which answers whether it made any of the
/// cuts: with none made, the next round would find the same). Whether any changed; with `must`, not unless that face
/// has no fault left that is known.
pub(crate) fn repair(
    body: &Brep,
    reach: Reach,
    ids: &[FaceId],
    must: Option<FaceId>,
    on: &mut (Mesh, Vec<Vec<f64>>),
    line_of: &[usize],
    mut put: impl FnMut(&mut (Mesh, Vec<Vec<f64>>), &[Cut]) -> Result<bool, TessError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TessError> {
    let mut look: BTreeSet<FaceId> = ids.iter().copied().collect();
    let mut changed = false;
    for round in 0..=MEND_ROUNDS {
        let mut cuts = Vec::new();
        let place = if round == 0 {
            Place::Crossing
        } else {
            Place::Middle
        };
        // The refused face first: with no mend for it the rest is not looked at.
        let first = must.filter(|f| look.contains(f));
        let rest = look.iter().copied().filter(|f| Some(*f) != first);
        for id in first.into_iter().chain(rest) {
            stop.check()?;
            match found(body, reach, id, on, line_of, place, budget, stop)? {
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
        if !put(on, &cuts)? {
            break;
        }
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
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TessError> {
    faces.try_fold(false, |any, id| {
        if any {
            return Ok(true);
        }
        stop.check()?;
        let found = found(body, reach, id, on, line_of, Place::Crossing, budget, stop)?;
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
    place: Place,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Cut>>, TessError> {
    let Some(face) = body.face(id) else {
        return Ok(Some(Vec::new()));
    };
    let reach = reach.on(face);
    segments(body, on, line_of, face).map_or(Ok(None), |(s, rings)| {
        faults(
            &s,
            &rings,
            &on.0,
            body.vertices().len(),
            face,
            reach,
            place,
            budget,
            stop,
        )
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
    face: Face<'_>,
    reach: Reach,
    place: Place,
    budget: &mut Budget,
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
    let Some(runs) = runs(s, wire, zone, budget, stop)? else {
        return Ok(None);
    };
    let mut crossings = Vec::new();
    let mut touching = Vec::new();
    let mut looks = Looks::default();
    for pair in close(s, zone.mm()) {
        looks.one(budget, stop)?;
        let Some((a, b)) = pair.and_then(|[i, j]| s.get(i).zip(s.get(j))) else {
            continue;
        };
        if let Some(chord) = reach.chord {
            for (x, y) in [(a, b), (b, a)] {
                cuts.extend(same_node(x, y, wire, vertices, zone));
                cuts.extend(rim_on_line(
                    x, y, wire, vertices, face, zone, chord, budget, stop,
                )?);
            }
        }
        // A run along each other first: rounding, or the edges' own places, may have its two
        // sides cross.
        if runs.lines.contains(&pair_of(a.line, b.line)) {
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
                let at = match place {
                    Place::Crossing => at,
                    Place::Middle => 0.5,
                };
                let Some(cut) = seg.cut(at) else {
                    return Ok(None);
                };
                cuts.push(cut);
            }
        }
    }
    cuts.extend(touching);
    // A node a run puts into a segment is not put in again by a touch, at its chord's place.
    let name = |c: &Cut| c.vertex.map(|v| (c.line, c.segment, v.0));
    let named: BTreeSet<_> = runs.cuts.iter().filter_map(name).collect();
    cuts.retain(|c| name(c).is_none_or(|n| !named.contains(&n)));
    cuts.extend(runs.cuts);
    Ok(Some(cuts))
}

/// The cuts that give edges running along each other within the zone the same nodes, and the
/// pairs of polylines they are on.
#[derive(Debug, Default)]
struct Runs {
    cuts: Vec<Cut>,
    lines: BTreeSet<[usize; 2]>,
}

fn pair_of(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

/// The [`Runs`] of a face's boundary `s` (module doc): each node of one edge within the zone of
/// another goes into it where a side beside the node is then run back by the other; with all of
/// them in, a node where the two part. Of two edges not both straight, only where a node of one is
/// past the other or they share a side already: in their right order they bound a strip.
/// `None` where two straight edges only touch. A unit is paid for each segment before any is read,
/// for each pair of them near each other and for each side listed, and one each [`LOOKS`] bare looks
/// (the pairs the sweep turns away too), beside what the nearest places cost.
fn runs(
    s: &[Side<'_>],
    wire: &Mesh,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Runs>, TessError> {
    stop.check()?;
    budget.charge(s.len() as u64)?;
    let sag = |g: &Side<'_>| wire.edges.get(g.line).map_or(0.0, |l| l.chord.mm());
    let most = s.iter().map(sag).fold(0.0, f64::max);
    let mut inside: Vec<Put<'_, '_>> = Vec::new();
    let ways = sides(s, &[], wire, zone);
    let mut met: BTreeSet<[usize; 2]> = (ways.iter())
        .filter_map(|&w| Some(pair_of(w.1, back(&ways, w)?)))
        .collect();
    let mut looks = Looks::default();
    for pair in close(s, zone.mm() + most) {
        looks.one(budget, stop)?;
        let Some((a, b)) = pair.and_then(|[i, j]| s.get(i).zip(s.get(j))) else {
            continue;
        };
        if a.line == b.line {
            continue;
        }
        stop.check()?;
        budget.charge(1)?;
        for (on, of) in [(a, b), (b, a)] {
            // Its vertices, and its samples: an edge sampled to its other face's size (a
            // display mesh's, the pin's `edge_h`) has nodes along the run the edge running
            // back along it has not.
            for (&v, uv) in of.ends.iter().zip(of.uv) {
                if let Some(cut) = node_on(on, v, wire, zone, sag(on), budget, stop)? {
                    if on.past(uv) {
                        met.insert(pair_of(on.line, of.line));
                    }
                    inside.push(Put { on, of, cut });
                }
            }
        }
    }
    inside.retain(|p| {
        p.on.straight() && p.of.straight() || met.contains(&pair_of(p.on.line, p.of.line))
    });
    inside.sort_by(|a, b| a.cut.order(&b.cut).then(a.of.line.cmp(&b.of.line)));
    // Without one that only touches, another beside it may be one too.
    while !inside.is_empty() {
        stop.check()?;
        budget.charge((s.len() + inside.len()) as u64)?;
        let sides = sides(s, &inside, wire, zone);
        let ends = ends_of(&sides);
        let all = inside.len();
        let mut touch = false;
        let mut held = Vec::with_capacity(all);
        for p in inside {
            if runs_back(&sides, &ends, &p, &mut looks, budget, stop)? {
                held.push(p);
            } else {
                touch |= p.on.straight() && p.of.straight();
            }
        }
        inside = held;
        if touch {
            return Ok(None);
        }
        if inside.len() == all {
            break;
        }
    }
    let mut runs = Runs::default();
    if inside.is_empty() {
        runs.cuts = partings(s, wire, zone, budget, stop)?;
        return Ok(Some(runs));
    }
    runs.lines = inside
        .iter()
        .map(|p| pair_of(p.on.line, p.of.line))
        .collect();
    runs.cuts = inside.iter().map(|p| p.cut).collect();
    runs.cuts.dedup_by(|a, b| a.order(b) == Ordering::Equal);
    Ok(Some(runs))
}

/// A node of `of`'s edge to put into `on`.
struct Put<'s, 'b> {
    on: &'s Side<'b>,
    of: &'s Side<'b>,
    cut: Cut,
}

/// [`vertex_on`] for a node near the chord of `on`, no farther than its curve can be.
fn node_on(
    on: &Side<'_>,
    v: u32,
    wire: &Mesh,
    zone: Length,
    sag: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, TessError> {
    let at = |i: u32| wire.positions.get(i as usize).copied();
    let (Some(p), Some(a), Some(b)) = (at(v), at(on.ends[0]), at(on.ends[1])) else {
        return Ok(None);
    };
    if (scx_num::line::nearest_on_segment(p, a, b).0 - p).length() > sag + 2.0 * zone.mm() {
        return Ok(None);
    }
    vertex_on(on, v, wire, zone, budget, stop)
}

/// Where edges that share a side of the boundary `s`, run back, part beyond it: on the polyline
/// of lower index, in the segment past their last common node, a place within the zone of the other
/// edge with one past it right beside it: the only one where the edge leaves the other once, one of
/// them where it comes back. In the next round it is a node of the run, and the other edge gets it.
fn partings(
    s: &[Side<'_>],
    wire: &Mesh,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Cut>, TessError> {
    stop.check()?;
    budget.charge(s.len() as u64)?;
    let ways = sides(s, &[], wire, zone);
    let mut cuts = Vec::new();
    // The two polylines of each shared side.
    let mut shared = BTreeMap::new();
    for g in s {
        let own = (g.way(g.ends[0], g.ends[1]), g.line);
        if ways.binary_search(&own).is_ok()
            && let Some(of) = back(&ways, own)
        {
            shared.insert((g.line, g.segment), of);
        }
    }
    let over: BTreeMap<usize, (&Curve, [f64; 2])> = s.iter().fold(BTreeMap::new(), |mut m, g| {
        let all = m.entry(g.line).or_insert((g.curve, g.over));
        all.1 = [all.1[0].min(g.over[0]), all.1[1].max(g.over[1])];
        m
    });
    for g in s {
        if shared.contains_key(&(g.line, g.segment)) {
            continue;
        }
        let before = g
            .segment
            .checked_sub(1)
            .and_then(|k| shared.get(&(g.line, k)));
        let after = shared.get(&(g.line, g.segment + 1));
        // From the common node, and to the other end.
        for (of, from, to) in [(before, 0.0, 1.0), (after, 1.0, 0.0)] {
            let Some((curve, [lo, hi])) = of.filter(|&&of| g.line < of).and_then(|of| over.get(of))
            else {
                continue;
            };
            let Some(whole) = Extent1d::new(*lo, *hi) else {
                continue;
            };
            let point = |f: f64| g.curve.point((1.0 - f) * g.over[0] + f * g.over[1]);
            // Off the other edge by no more than the zone, less what the place is rounded by.
            let mut near = |f: f64| -> Result<bool, TessError> {
                // A line's nearest place is no search, which would ask the stop itself.
                stop.check()?;
                budget.charge(1)?;
                let p = point(f);
                let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
                let most = zone.mm() - scx_num::certified::gamma(64) * size;
                let t = foot(curve, p, whole, *lo, budget, stop)?;
                Ok(t.is_some_and(|t| off(curve, t.clamp(*lo, *hi), p) <= most))
            };
            if near(to)? || !near(from)? {
                continue;
            }
            let (mut within, mut past) = (from, to);
            loop {
                let mid = 0.5 * (within + past);
                // No place between them.
                if mid == within || mid == past {
                    break;
                }
                if near(mid)? {
                    within = mid;
                } else {
                    past = mid;
                }
            }
            let ends = g.ends.map(|i| wire.positions.get(i as usize).copied());
            let p = point(within);
            let beside = |e: Option<Point3>| e.is_none_or(|e| (e - p).length() <= zone.mm());
            if !ends.into_iter().any(beside) {
                cuts.extend(g.cut(within));
            }
        }
    }
    Ok(cuts)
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
/// the zone of the chord's ends in space (a cut there would be a rounding from that node, which
/// [`same_node`] makes the sample).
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

/// The cut putting a node of a rim into the straight side `on` it touches: the node `rim` starts
/// from, as the face runs it. A rim on a plane can be traced as a spline or split across edges,
/// and a seam a little round from the contact is still within the zone of the line (#644).
///
/// Only a node so near that the triangle over the side has no height ([`flat_over`]): any other
/// meshes as it is. A vertex, or a sample of an edge that lies along the side
/// from end to end (the rail between a contact and a seam 1e-4 mm on). Other samples are
/// [`nodes_on`]'s. The node is looked at first, then the whole rim is bounded: the two chords at
/// the node alone cannot rule out a secant between samples.
fn rim_on_line(
    on: &Side<'_>,
    rim: &Side<'_>,
    wire: &Mesh,
    vertices: usize,
    face: Face<'_>,
    zone: Length,
    chord: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, TessError> {
    let Curve::Line(line) = on.curve else {
        return Ok(None);
    };
    if on.line == rim.line || rim.straight() {
        return Ok(None);
    }
    let node = match rim.sense {
        Sense::Forward => rim.ends[0],
        Sense::Reversed => rim.ends[1],
    };
    if !flat_over(on, node, wire) {
        return Ok(None);
    }
    let Some(cut) = vertex_on(on, node, wire, zone, budget, stop)? else {
        return Ok(None);
    };
    if cut.vertex.is_none_or(|(_, off)| off > chord) {
        return Ok(None);
    }
    if node as usize >= vertices {
        let Some(own) = wire.edges.get(rim.line).map(|e| &e.points) else {
            return Ok(None);
        };
        for v in [own.first(), own.last()] {
            let Some(&v) = v else {
                return Ok(None);
            };
            if !on.ends.contains(&v) && vertex_on(on, v, wire, zone, budget, stop)?.is_none() {
                return Ok(None);
            }
        }
    }
    let Some(plane) = plane_of(face) else {
        return Ok(None);
    };
    // Heights are measured from the line beside the vertex: rounding grows with the distance.
    let Some(level) = wire
        .positions
        .get(node as usize)
        .and_then(|p| Level::of(on.curve, line.closest(*p).at, plane.frame().z().as_vec()))
    else {
        return Ok(None);
    };
    let mut pay = |units: u64| -> Result<(), TessError> {
        stop.check()?;
        Ok(budget.charge(units)?)
    };
    for k in 0..rim.ring {
        step(k, rim.ring, &mut pay)?;
    }
    let Some(ring) = face.loops().nth(rim.ring) else {
        return Ok(None);
    };
    let edge = |s: &Side<'_>| wire.edges.get(s.line).map(|e| e.edge.index());
    let (Some(of_rim), Some(of_line)) = (edge(rim), edge(on)) else {
        return Ok(None);
    };
    let uses = ring.uses().map(|u| {
        let shape = u.edge().shape();
        let is = |edge, sense| u.edge().id().index() == edge && u.sense() == sense;
        let told = Told {
            start: u.start().id(),
            curved: matches!(shape, EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_))),
            rim: is(of_rim, rim.sense),
            line: is(of_line, on.sense),
        };
        (shape, told)
    });
    let n = ring.uses().len();
    let Some(edges) = rim_part(n, uses, on.ring == rim.ring, &mut pay)? else {
        return Ok(None);
    };
    Ok(supported(edges.iter(), &level, zone, budget, stop)?.then_some(cut))
}

/// How many steps of a walk of a loop are paid for at once, with one look at the stop.
const BLOCK: usize = 64;

/// What takes the pay for the next steps: the budget, after a look at the stop.
type Pay<'p> = dyn FnMut(u64) -> Result<(), TessError> + 'p;

/// Pays for the next block of a walk of `n` steps where step `k` starts one.
fn step(k: usize, n: usize, pay: &mut Pay<'_>) -> Result<(), TessError> {
    if k.is_multiple_of(BLOCK) {
        pay(n.saturating_sub(k).min(BLOCK) as u64)?;
    }
    Ok(())
}

/// What the search for a rim reads of one use of a loop.
#[derive(Debug, Clone, Copy)]
struct Told<V> {
    /// The vertex it starts from.
    start: V,
    /// Whether its edge is on a curve other than a line.
    curved: bool,
    /// Whether it is the rim's side, and whether it is the line's.
    rim: bool,
    line: bool,
}

/// Uses next to one another in a loop, over its start too: `len` of them from use `from` on.
#[derive(Debug, Clone)]
struct Part<T> {
    own: Vec<T>,
    from: usize,
    len: usize,
}

impl<T: Copy> Part<T> {
    fn iter(&self) -> impl Iterator<Item = T> {
        let turn = self.own.iter().cycle().skip(self.from);
        turn.take(self.len).copied()
    }
}

/// The rim's edges among the `n` uses of a loop: the whole loop, or, where the line is in it too
/// (`shared`), the part [`round_from`] or else [`run_about`] gives. `None` where the shared loop
/// does not have both. Every use is paid for before it is read.
fn rim_part<T: Copy, V: Ord + Copy>(
    n: usize,
    uses: impl Iterator<Item = (T, Told<V>)>,
    shared: bool,
    pay: &mut Pay<'_>,
) -> Result<Option<Part<T>>, TessError> {
    let mut uses = uses;
    let (mut own, mut told) = (Vec::new(), Vec::new());
    let (mut at, mut line) = (None, None);
    for k in 0..n {
        step(k, n, pay)?;
        let Some((edge, u)) = uses.next() else {
            break;
        };
        own.push(edge);
        told.push(u);
        if u.rim && at.is_none() {
            at = Some(k);
        }
        if u.line && line.is_none() {
            line = Some(k);
        }
    }
    if !shared {
        let len = own.len();
        return Ok(Some(Part { own, from: 0, len }));
    }
    let (Some(at), Some(line)) = (at, line) else {
        return Ok(None);
    };
    let (from, len) = match round_from(&told, at, line, pay)? {
        Some(part) => part,
        None => run_about(&told, at, pay)?,
    };
    Ok(Some(Part { own, from, len }))
}

/// Whether the triangle over the side `on` with its tip at the node `v` has no height, as
/// [`crate::face`] reads a planar face's triangles ([`LEAST_HEIGHT`]).
fn flat_over(on: &Side<'_>, v: u32, wire: &Mesh) -> bool {
    let at = |i: u32| wire.positions.get(i as usize).copied();
    let (Some(p), Some(q), Some(c)) = (at(on.ends[0]), at(on.ends[1]), at(v)) else {
        return false;
    };
    let (side, tip, rest) = (q - p, c - q, p - c);
    let n = side.cross(tip);
    let longest = side.dot(side).max(tip.dot(tip)).max(rest.dot(rest));
    n.dot(n) <= LEAST_HEIGHT * LEAST_HEIGHT * longest * longest
}

/// The part of a loop that starts and ends at one vertex, runs through its use `at` and not
/// through `line`: the loop's uses there, `starts` the vertex each starts from. A rim that
/// touches a line at a vertex of both is one loop with it (a pinch), and its own seam, beside
/// that vertex, is still a vertex off the line (#644: a foot round 1e-4 mm from its contact).
/// The first of them and how many. `None` where the loop passes no vertex twice about `at`.
fn round_from<V: Ord + Copy>(
    uses: &[Told<V>],
    at: usize,
    line: usize,
    pay: &mut Pay<'_>,
) -> Result<Option<(usize, usize)>, TessError> {
    let n = uses.len();
    if at >= n || line >= n || at == line {
        return Ok(None);
    }
    // Every start after `at` up to the line's, by how far on it first comes.
    let ahead = (line + n - at) % n;
    let mut next = BTreeMap::new();
    for k in 1..=ahead {
        step(k - 1, ahead, pay)?;
        if let Some(u) = uses.get((at + k) % n) {
            next.entry(u.start).or_insert(k);
        }
    }
    for back in 0..n - ahead {
        step(back, n - ahead, pay)?;
        let from = (at + n - back) % n;
        if let Some(on) = uses.get(from).and_then(|u| next.get(&u.start)) {
            return Ok(Some((from, back + on)));
        }
    }
    Ok(None)
}

/// The run of curved uses about `at` in a loop no part of which closes there ([`round_from`]),
/// ended by the first straight use either way. It is the arc the line touches where two sides of
/// the face cut a round rim open. It is not the whole rim of a loop with straight pieces, and
/// nothing past its ends is bounded: what lies there is other edges of the face, whose own
/// chords the mesh reads. The first of the run and how many.
fn run_about<V>(
    uses: &[Told<V>],
    at: usize,
    pay: &mut Pay<'_>,
) -> Result<(usize, usize), TessError> {
    let n = uses.len();
    let curved = |k: usize| uses.get(k % n).is_some_and(|u| u.curved);
    let (mut ahead, mut back) = (0, 0);
    while ahead + 1 < n {
        step(ahead, n, pay)?;
        if !curved(at + ahead + 1) {
            break;
        }
        ahead += 1;
    }
    while ahead + back + 1 < n {
        step(back, n, pay)?;
        if !curved(at + n - back - 1) {
            break;
        }
        back += 1;
    }
    Ok(((at + n - back) % n, ahead + back + 1))
}

/// Where the heights of a rim over a line are measured from, as stored, and how far that is off
/// the line itself.
#[derive(Debug, Clone, Copy)]
struct Level {
    /// The line's point beside the rim's vertex.
    from: Point3,
    /// The line's perpendicular in the face's plane.
    axis: UnitVec3,
    /// A bound on how far `from` stands off the line along the true perpendicular.
    shift: f64,
    /// A bound on the length of `axis` less the true perpendicular: how much a height is off by
    /// for each millimetre between `from` and the point.
    turn: f64,
}

impl Level {
    /// The level of `line` at its parameter `t`, in the plane with normal `z`. Both errors are
    /// enclosed from the stored numbers: a line whose origin is 1e9 mm away has its points here
    /// rounded by 1e-7 mm, however small their own coordinates are. `None` where the line is
    /// nearer the plane's normal than the plane (30 degrees), where the perpendicular is not
    /// told well, or where a bound is not finite.
    fn of(line: &Curve, t: f64, z: Vec3) -> Option<Self> {
        let Curve::Line(l) = line else {
            return None;
        };
        let d = l.direction();
        let from = line.point(t);
        let axis = d.cross(z).normalized()?;
        let [dx, dy, dz, zx, zy, zz] = [d.x, d.y, d.z, z.x, z.y, z.z].map(Ivl::from);
        let true_axis = [dy * zz - dz * zy, dz * zx - dx * zz, dx * zy - dy * zx];
        let length = |v: [Ivl; 3]| (v[0].square() + v[1].square() + v[2].square()).sqrt();
        let long = length(true_axis);
        let clear = long.lo > (length([dx, dy, dz]) * length([zx, zy, zz])).hi * 0.5;
        if !clear {
            return None;
        }
        let a = axis.as_vec();
        let a = [a.x, a.y, a.z].map(Ivl::from);
        let mut off = [Ivl::from(0.0); 3];
        for ((o, c), a) in off.iter_mut().zip(true_axis).zip(a) {
            *o = c / long - a;
        }
        let turn = norm3_upper(off.map(Ivl::mag));
        let p = line.point_over(Ivl::from(t));
        let gap = [
            Ivl::from(from.x) - p.x,
            Ivl::from(from.y) - p.y,
            Ivl::from(from.z) - p.z,
        ];
        let along = a[0] * gap[0] + a[1] * gap[1] + a[2] * gap[2];
        let shift = (Ivl::from(along.mag())
            + Ivl::from(turn) * Ivl::from(norm3_upper(gap.map(Ivl::mag))))
        .hi;
        (turn.is_finite() && shift.is_finite()).then_some(Self {
            from,
            axis,
            shift,
            turn,
        })
    }

    /// A bound on how far a height measured here is off the height over the line, for points no
    /// farther than `far` from `from`.
    fn error(&self, far: f64) -> f64 {
        (Ivl::from(self.shift) + Ivl::from(self.turn) * Ivl::from(far)).hi
    }
}

/// Whether the rim of `edges` stays on one side of the line of `level`, within `zone`, and
/// reaches the line: its heights along the in-plane perpendicular. The bound covers all the trims
/// even when the seam is off the extremum, and what the heights are off by comes off the zone. An
/// undecided bound leaves the original refusal in place, and so does a straight edge of the rim
/// that lies along the line: two edges that run together are a spike's to mend, not a touch.
///
/// Each edge costs a unit and polls the stop, a spline what its heights cost besides; how far it
/// is from the foot is read off the same pieces.
fn supported<'a>(
    edges: impl Iterator<Item = &'a EdgeShape>,
    level: &Level,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TessError> {
    let z = zone.mm();
    let mut error = 0.0_f64;
    // How far the straight edge nearest to lying along the line gets from it.
    let mut runs = f64::INFINITY;
    let mut support = None;
    for edge in edges {
        budget.charge(1)?;
        stop.check()?;
        let EdgeShape::Curve { curve, interval } = edge else {
            return Ok(false);
        };
        let (from, axis) = (level.from, level.axis);
        let read = curve.heights_and_far_over(*interval, from, axis, z / 4.0, budget, stop);
        let (h, far) = match read {
            Ok(Some(read)) => read,
            Err(CurveError::Exhausted(x)) => return Err(x.into()),
            Err(CurveError::Stopped) => return Err(TessError::Cancelled),
            _ => return Ok(false),
        };
        let off = level.error(far);
        if !off.is_finite() {
            return Ok(false);
        }
        error = error.max(off);
        if matches!(curve, Curve::Line(_)) {
            let far = |h: Ivl| h.lo.max(-h.hi);
            runs = runs.min(far(h.least).max(far(h.most)));
        }
        support = Some(support.map_or(h, |a: scx_curve::HeightReach| a.hull(h)));
    }
    let near = round_down(z - error);
    let past = round_up(z + error);
    if runs <= past {
        return Ok(false);
    }
    let touches = |h: Ivl| h.lo >= -near && h.hi <= near;
    Ok(support.is_some_and(|h| {
        (touches(h.least) && h.most.lo > past) || (touches(h.most) && h.least.hi < -past)
    }))
}

/// The cut making the sample `y` ends at (not a vertex) the node of `x`, another polyline,
/// within the zone of it in space and of lower index, at the sample's place: a touch at a node
/// (module doc). Its distance from `y`'s curve there is added to the polyline's chord.
fn same_node(
    x: &Side<'_>,
    y: &Side<'_>,
    wire: &Mesh,
    vertices: usize,
    zone: Length,
) -> Option<Cut> {
    let q = y.ends[1];
    if (q as usize) < vertices || x.line == y.line || x.ends.contains(&q) {
        return None;
    }
    let at = |i: u32| wire.positions.get(i as usize).copied();
    let p = at(q)?;
    let e = x
        .ends
        .into_iter()
        .filter(|&e| e < q)
        .find(|&e| at(e).is_some_and(|c| (c - p).length() <= zone.mm()))?;
    Some(Cut {
        line: y.line,
        segment: y.segment,
        at: 1.0,
        place: from_low(y.ends, 1.0),
        vertex: Some((e, off(y.curve, y.over[1], at(e)?))),
    })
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

/// The pairs of segments whose boxes, grown by `reach`, meet: a sweep in `x`, one pair at a time,
/// `None` for one it compares that is apart in `y`, so that its reader can pay for that too.
fn close(s: &[Side<'_>], reach: f64) -> impl Iterator<Item = Option<[usize; 2]>> + use<> {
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
    let (mut k, mut next) = (0, 1);
    core::iter::from_fn(move || {
        loop {
            let a = boxes.get(k)?;
            if let Some(b) = boxes.get(next).filter(|b| b.0 <= a.1) {
                next += 1;
                let meet = a.2 <= b.3 && b.2 <= a.3;
                return Some(meet.then(|| [a.4.min(b.4), a.4.max(b.4)]));
            }
            k += 1;
            next = k + 1;
        }
    })
}

/// The bare looks a unit pays for.
const LOOKS: usize = 64;

/// Pays for bare looks at records in blocks: a unit before each [`LOOKS`]th, the stop asked with it.
#[derive(Debug, Default)]
struct Looks(usize);

impl Looks {
    fn one(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), TessError> {
        if self.0.is_multiple_of(LOOKS) {
            stop.check()?;
            budget.charge(1)?;
        }
        self.0 += 1;
        Ok(())
    }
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

/// The cut putting the node `v` into the segment `on`: proved within `zone` of its
/// curve, and not within it of either end.
fn vertex_on(
    on: &Side<'_>,
    v: u32,
    wire: &Mesh,
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, TessError> {
    let at = |i: u32| wire.positions.get(i as usize).copied();
    if on.ends.contains(&v) {
        return Ok(None);
    }
    let Some(p) = at(v) else {
        return Ok(None);
    };
    for end in on.ends {
        if at(end).is_none_or(|e| (e - p).length() <= zone.mm()) {
            return Ok(None);
        }
    }
    let [lo, hi] = on.over;
    let Some(over) = Extent1d::new(lo, hi) else {
        return Ok(None);
    };
    let Some(foot) = foot(on.curve, p, over, lo + (hi - lo) * 0.5, budget, stop)? else {
        return Ok(None);
    };
    let at = (foot - lo) / (hi - lo);
    let t = lo + (hi - lo) * at;
    // Plainly past the zone: no bound on it is within.
    if (on.curve.point(t) - p).length() > 2.0 * zone.mm() {
        return Ok(None);
    }
    let off = off(on.curve, t, p);
    Ok((0.0 < at && at < 1.0 && off <= zone.mm()).then_some(Cut {
        line: on.line,
        segment: on.segment,
        at,
        place: from_low(on.ends, at),
        vertex: Some((v, off)),
    }))
}

/// The parameter of `curve`'s point nearest `p`: on a line anywhere on it, on any other curve
/// over the piece `over`, a spline's from `start`. `None` where none is found.
fn foot(
    curve: &Curve,
    p: Point3,
    over: Extent1d,
    start: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TessError> {
    if let Curve::Line(line) = curve {
        return Ok(Some(line.closest(p).at));
    }
    match curve.point_near(p, &over, start, budget, stop) {
        Ok(t) => Ok(t),
        Err(CurveError::Exhausted(x)) => Err(x.into()),
        Err(CurveError::Stopped) => Err(TessError::Cancelled),
        // A curve with no inversion has no node put in, as before.
        Err(_) => Ok(None),
    }
}

/// A bound on the distance from `p` to the curve's point at `t`.
fn off(curve: &Curve, t: f64, p: Point3) -> f64 {
    let c = curve.point_over(Ivl::from(t));
    (c - Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)))
        .norm()
        .hi
}

/// A side as the face runs it, and its polyline.
type Way = ((u32, u32), usize);

/// The sides of the boundary `s` that are their edges, with the nodes `inside` (sorted) put in,
/// sorted: not one of a curved edge from a node a pinch put in from past the zone.
fn sides(s: &[Side<'_>], inside: &[Put<'_, '_>], wire: &Mesh, zone: Length) -> Vec<Way> {
    let mut out = Vec::with_capacity(s.len() + inside.len());
    for g in s {
        let k = inside.partition_point(|p| (p.cut.line, p.cut.segment) < (g.line, g.segment));
        let own = inside.iter().skip(k);
        let own = own.take_while(|p| (p.cut.line, p.cut.segment) == (g.line, g.segment));
        let on = |k: usize| {
            let (Some(&i), Some(&t)) = (g.ends.get(k), g.over.get(k)) else {
                return false;
            };
            let p = wire.positions.get(i as usize);
            g.straight() || p.is_some_and(|p| (g.curve.point(t) - *p).length() <= zone.mm())
        };
        let mut from = (g.ends[0], on(0));
        let nodes = own.filter_map(|p| p.cut.vertex.map(|v| (v.0, true)));
        for to in nodes.chain([(g.ends[1], on(1))]) {
            // The same node, near two segments of the other edge.
            if from.0 != to.0 && from.1 && to.1 {
                out.push((g.way(from.0, to.0), g.line));
            }
            from = to;
        }
    }
    out.sort_unstable();
    out
}

/// The other polyline whose side runs `way` back, where one side alone does.
fn back(sides: &[Way], ((p, q), line): Way) -> Option<usize> {
    let k = sides.partition_point(|s| s.0 < (q, p));
    let here = sides.iter().skip(k).take_while(|s| s.0 == (q, p));
    let mut other = here.map(|s| s.1).filter(|l| *l != line);
    other.next().filter(|_| other.next().is_none())
}

/// The ends of the `sides`, by polyline and node: where in `sides` each side is, at both its nodes.
fn ends_of(sides: &[Way]) -> Vec<(usize, u32, usize)> {
    let of = |(k, &((p, q), line)): (usize, &Way)| [(line, p, k), (line, q, k)];
    let mut out: Vec<_> = sides.iter().enumerate().flat_map(of).collect();
    out.sort_unstable();
    out
}

/// Whether the node `put` makes a side of its segment, before it or after it, that the
/// boundary's `sides` have on another edge too, run the other way round the face. `ends` are
/// theirs ([`ends_of`]). A look for the node and one for each side at it.
fn runs_back(
    sides: &[Way],
    ends: &[(usize, u32, usize)],
    put: &Put<'_, '_>,
    looks: &mut Looks,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, TessError> {
    looks.one(budget, stop)?;
    let Some((v, _)) = put.cut.vertex else {
        return Ok(false);
    };
    // The node's sides on its new polyline: each starts from it or ends at it.
    let line = put.on.line;
    let k = ends.partition_point(|e| (e.0, e.1) < (line, v));
    let here = ends.iter().skip(k).take_while(|e| (e.0, e.1) == (line, v));
    for &(_, _, side) in here {
        looks.one(budget, stop)?;
        if sides.get(side).is_some_and(|w| back(sides, *w).is_some()) {
            return Ok(true);
        }
    }
    Ok(false)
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
        place: from_low(on.ends, at),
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
    use scx_record::{Limits, read_text};

    use super::*;
    use crate::face::lines_of;
    use crate::grid::Grids;
    use crate::spec::TessSpec;
    use crate::wire::wire;

    /// The same rim as a circle and a rational spline. Its seam at the line
    /// does not by itself prove a touch: a secant can pass through it too.
    #[test]
    fn a_supporting_line_is_decided_over_the_whole_rim() {
        use scx_curve::Circle;
        use scx_num::frame::Frame;

        let zone = Length::from_mm(1e-5);
        let interval = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let circle =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(6.0), Sense::Forward).unwrap());
        let spline = Curve::Nurbs(std::sync::Arc::new(circle.nurbs_over(interval).unwrap()));
        for curve in [circle, spline] {
            let spline = matches!(curve, Curve::Nurbs(_));
            let pi = core::f64::consts::PI;
            let halves = [(0.0, pi), (pi, 2.0 * pi)].map(|(a, b)| EdgeShape::Curve {
                curve: curve.clone(),
                interval: Extent1d::new(a, b).unwrap(),
            });
            let at = |x, axis, budget: &mut Budget| {
                let level = level(Point3::new(x, 0.0, 0.0), axis);
                supported(halves.iter(), &level, zone, budget, &Stop::new())
            };
            for sign in [-1.0, 1.0] {
                let x = Vec3::new(sign, 0.0, 0.0).normalized().unwrap();
                let mut b = Budget::unlimited();
                assert!(at(6.0, x, &mut b).unwrap());
                assert!(!at(6.0001, x, &mut b).unwrap());
                assert!(!at(5.9999, x, &mut b).unwrap());
                let tilted = Vec3::new(sign, 0.01, 0.0).normalized().unwrap();
                assert!(!at(6.0, tilted, &mut b).unwrap());
                // Keep the seam at (6, 0) and turn the tangent instead.
                let (s, c) = scx_num::fmath::sin_cos(0.001_f64.to_radians());
                let axis = Vec3::new(sign * c, s, 0.0).normalized().unwrap();
                assert!(at(6.0 / c, axis, &mut b).unwrap());
                // a circle's heights are closed forms: each edge still costs its unit
                for units in 0..2 {
                    assert!(matches!(
                        at(6.0, x, &mut Budget::new(units)),
                        Err(TessError::Exhausted { .. })
                    ));
                }
                assert_eq!(at(6.0, x, &mut Budget::new(2)).is_ok(), !spline);
            }
        }
    }

    /// The level of the line through `from` square to `axis` in the plane of x and y.
    fn level(from: Point3, axis: UnitVec3) -> Level {
        let line = scx_curve::Line::new(from, Vec3::Z.cross(axis.as_vec())).unwrap();
        Level::of(&Curve::Line(line), 0.0, Vec3::Z).unwrap()
    }

    /// The heights are over the line as stored. One whose origin is 1.2e9 mm away has its points
    /// at the rim rounded by up to 1e-7 mm: a rim that dips 9.98e-6 below the rounded foot is
    /// 1.0016e-5 below the line, past the zone (t2's review 1357U). The same direction from an
    /// origin at the foot is within it, and past it where that origin is as far off as the first
    /// line runs. A rim that touches is found on both, whichever way the line runs and on whichever
    /// side the rim is.
    #[test]
    fn a_far_origins_rounding_is_taken_off_the_zone() {
        use scx_curve::{Circle, Line};
        use scx_num::frame::Frame;

        let zone = Length::from_mm(1e-5);
        let d = Vec3::new(1.0, 0.7, 0.0);
        let u = d.normalized().unwrap().as_vec();
        let n = d.cross(Vec3::Z).normalized().unwrap().as_vec();
        let far = Point3::new(-1e9, -7e8, 0.0);
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let ask = |origin: Point3, t: f64, way: f64, side: f64, dip: f64| {
            let b = 1.0 - dip;
            let c = Point3::new(0.0, 0.0, 0.0) + n * (side * b) + u * (1.0 - b * b).sqrt();
            let frame = Frame::new(c, Vec3::Z, Point3::new(0.0, 0.0, 0.0) - c).unwrap();
            let circle = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
            let rim = [EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
            }];
            let line = Curve::Line(Line::new(origin, d * way).unwrap());
            let level = Level::of(&line, t * way, Vec3::Z).unwrap();
            assert!((level.from - at(0.0, 0.0)).length() < 1e-6);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            (
                supported(rim.iter(), &level, zone, &mut budget, &stop).unwrap(),
                level,
            )
        };
        let (dips, level) = ask(far, 1e9, 1.0, 1.0, 9.98e-6);
        assert!(!dips, "{level:?}");
        assert!(
            level.shift > 4.44e-8 / 1.49_f64.sqrt() && level.shift < 1e-6,
            "{level:?}"
        );
        assert!(ask(at(0.0, 0.0), 0.0, 1.0, 1.0, 9.98e-6).0);
        assert!(!ask(at(0.0, -4.4408920985e-8), 0.0, 1.0, 1.0, 9.98e-6).0);
        for way in [1.0, -1.0] {
            for side in [1.0, -1.0] {
                assert!(ask(far, 1e9, way, side, 0.0).0, "{way} {side}");
                assert!(ask(at(0.0, 0.0), 0.0, way, side, 0.0).0, "{way} {side}");
                assert!(!ask(far, 1e9, way, side, 2e-5).0, "{way} {side}");
            }
        }
        // a line that stands on the plane has no perpendicular in it
        let up = Curve::Line(Line::new(at(0.0, 0.0), Vec3::new(1e-9, 0.0, 1.0)).unwrap());
        assert!(Level::of(&up, 0.0, Vec3::Z).is_none());
    }

    /// A rim that is one rational spline of 500 spans: what its heights cost is all that is asked
    /// for besides its own unit, as how far it reaches is read off the same pieces. A unit less
    /// runs out, and a stop is seen.
    #[test]
    fn a_dense_spline_rim_is_read_once() {
        use scx_nurbs::{KnotVector, NurbsCurve};

        let n = 500_u32;
        let points: Vec<[f64; 3]> = (0..=n)
            .map(|k| f64::from(k % n) * core::f64::consts::TAU / f64::from(n))
            .map(|a| {
                let (s, c) = scx_num::fmath::sin_cos(a);
                [6.0 * c, 6.0 * s, 0.0]
            })
            .collect();
        let weights = (0..=n).map(|k| f64::from(1 + k % 2)).collect();
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(f64::from));
        knots.push(f64::from(n));
        let knots = KnotVector::new(1, knots).unwrap();
        let rim = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let curve = Curve::Nurbs(std::sync::Arc::new(rim));
        let over = Extent1d::new(0.0, f64::from(n)).unwrap();
        let zone = Length::from_mm(1e-5);
        let axis = Vec3::X.normalized().unwrap();
        let level = level(Point3::new(6.0, 1.0, 0.0), axis);
        let mut alone = Budget::unlimited();
        let (from, axis) = (level.from, level.axis);
        let tol = zone.mm() / 4.0;
        curve
            .heights_over(over, from, axis, tol, &mut alone, &Stop::new())
            .unwrap()
            .unwrap();
        assert!(alone.used() >= u64::from(n), "{}", alone.used());
        let edge = [EdgeShape::Curve {
            curve,
            interval: over,
        }];
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = supported(edge.iter(), &level, zone, &mut budget, stop);
            (got, budget.used())
        };
        let whole = alone.used() + 1;
        assert_eq!(ask(whole, &Stop::new()), (Ok(true), whole));
        for limit in [0, 1, whole / 2, whole - 1] {
            let (got, _) = ask(limit, &Stop::new());
            assert!(matches!(got, Err(TessError::Exhausted { .. })), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(ask(whole, &stop).0, Err(TessError::Cancelled));
    }

    /// Uses starting at `starts`, straight where `straight` says.
    fn told(starts: &[u32], straight: &[usize]) -> Vec<Told<u32>> {
        let use_at = |(k, &start): (usize, &u32)| Told {
            start,
            curved: !straight.contains(&k),
            rim: false,
            line: false,
        };
        starts.iter().enumerate().map(use_at).collect()
    }

    /// The part of a loop a pinch closes, whichever way round the line and the rim come.
    #[test]
    fn a_pinched_loops_part_is_the_one_without_the_line() {
        let part = |starts: &[u32], at, line| {
            round_from(&told(starts, &[]), at, line, &mut |_| Ok(())).unwrap()
        };
        // a square 0 1 2 3 whose side from 1 is met at 7 by a rim 7 8 9
        let starts = [0, 1, 7, 8, 9, 7, 2, 3];
        for (at, line) in [(3, 5), (3, 1), (4, 5), (2, 1)] {
            assert_eq!(part(&starts, at, line), Some((2, 3)));
        }
        // the loop told from another start
        let starts = [9, 7, 2, 3, 0, 1, 7, 8];
        assert_eq!(part(&starts, 7, 1), Some((6, 3)));
        assert_eq!(part(&starts, 0, 5), Some((6, 3)));
        assert_eq!(part(&[0, 1, 2, 3], 1, 3), None);
        assert_eq!(part(&starts, 1, 1), None);
    }

    /// The curved run about a use, over the loop's start and where all of it is curved.
    #[test]
    fn the_run_about_a_use_ends_at_straight_sides() {
        let run = |n: u32, at, straight: &[usize]| {
            let starts: Vec<u32> = (0..n).collect();
            run_about(&told(&starts, straight), at, &mut |_| Ok(())).unwrap()
        };
        assert_eq!(run(6, 5, &[2, 3]), (4, 4));
        assert_eq!(run(6, 1, &[2, 3]), (4, 4));
        assert_eq!(run(3, 1, &[]).1, 3);
        assert_eq!(run(4, 2, &[0, 1, 2, 3]), (2, 1));
    }

    /// A long loop is paid for before it is read, whether it is the line's own, closes at the rim's
    /// vertex, is cut open, or has no rim in it: a short grant runs out in it, and a stop set
    /// while it is read ends it at the next block.
    #[test]
    fn a_long_loop_is_paid_for_and_can_be_stopped_while_it_is_read() {
        let n = 40 * BLOCK;
        let ask = |kind: &str, limit: u64, stop_after: usize| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let (mut paid, mut read) = (0, 0);
            let uses = (0..n).inspect(|_| read += 1).map(|k| {
                let start = if kind == "closed" && k == n - 1 { 1 } else { k };
                let use_at = Told {
                    start,
                    curved: k != 0,
                    rim: k == n / 2 && kind != "missed",
                    line: k == 0,
                };
                (k, use_at)
            });
            let got = rim_part(n, uses, kind != "own", &mut |units| {
                stop.check()?;
                budget.charge(units)?;
                paid += 1;
                if paid == stop_after {
                    stop.set();
                }
                Ok(())
            });
            (got, budget.used(), read)
        };
        for (kind, len) in [
            ("own", Some(n)),
            ("closed", Some(n - 2)),
            ("open", Some(n - 1)),
            ("missed", None),
        ] {
            let (got, whole, _) = ask(kind, u64::MAX, usize::MAX);
            let got: Option<Vec<usize>> = got.unwrap().map(|p| p.iter().collect());
            assert_eq!(got.as_ref().map(Vec::len), len, "{kind}");
            // each next to the last, the rim's among them
            for w in got.iter().flat_map(|p| p.windows(2)) {
                assert_eq!((w[0] + 1) % n, w[1], "{kind}");
            }
            assert!(got.is_none_or(|p| p.contains(&(n / 2))), "{kind}");
            assert!(whole >= n as u64, "{kind}: {whole}");
            for limit in [0, 1, 65, n as u64 / 2, whole - 1] {
                let (got, used, read) = ask(kind, limit, usize::MAX);
                assert!(
                    matches!(got, Err(TessError::Exhausted { .. })),
                    "{kind} {limit}"
                );
                assert!(used <= limit + BLOCK as u64, "{kind} {limit}: {used}");
                assert!(read as u64 <= limit, "{kind} {limit}: {read} read");
            }
            assert!(ask(kind, whole, usize::MAX).0.is_ok(), "{kind}");
            for after in [1, 3, 20, 41] {
                let blocks = whole.div_ceil(BLOCK as u64);
                if after as u64 >= blocks {
                    continue;
                }
                let (got, used, read) = ask(kind, u64::MAX, after);
                assert_eq!(got.err(), Some(TessError::Cancelled), "{kind} {after}");
                assert!(used <= (after * BLOCK) as u64, "{kind} {after}: {used}");
                assert!(read <= after * BLOCK, "{kind} {after}: {read} read");
            }
        }
    }

    /// A rim of arcs and straight sides, as a rounded slot's: the line its end arcs touch
    /// supports it, the line one of its sides lies along does not (two edges that run together),
    /// nor does the line through its middle. A stop is seen before the first edge.
    #[test]
    fn a_line_beside_a_slots_rim_supports_it_only_at_its_ends() {
        use scx_curve::{Circle, Line};
        use scx_num::frame::Frame;

        let half = core::f64::consts::FRAC_PI_2;
        let at = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let end = |x: f64, a: f64, b: f64| {
            let f = Frame::new(at(x, 0.0), Vec3::Z, Vec3::X).unwrap();
            EdgeShape::Curve {
                curve: Curve::Circle(Circle::new(f, Length::from_mm(5.0), Sense::Forward).unwrap()),
                interval: Extent1d::new(a, b).unwrap(),
            }
        };
        let side = |y: f64| EdgeShape::Curve {
            curve: Curve::Line(Line::new(at(-4.0, y), Vec3::X).unwrap()),
            interval: Extent1d::new(0.0, 8.0).unwrap(),
        };
        let rim = [
            end(4.0, -half, 0.0),
            end(4.0, 0.0, half),
            side(5.0),
            end(-4.0, half, 3.0 * half),
            side(-5.0),
        ];
        let ask = |from, axis: Vec3, stop: &Stop| {
            let (axis, zone) = (axis.normalized().unwrap(), Length::from_mm(1e-5));
            let level = level(from, axis);
            supported(rim.iter(), &level, zone, &mut Budget::unlimited(), stop)
        };
        let go = Stop::new();
        for sign in [-1.0, 1.0] {
            assert!(ask(at(9.0, 1.0), Vec3::X * sign, &go).unwrap());
            assert!(ask(at(-9.0, 1.0), Vec3::X * sign, &go).unwrap());
            assert!(!ask(at(1.0, 5.0), Vec3::Y * sign, &go).unwrap());
            assert!(!ask(at(4.0, 0.0), Vec3::X * sign, &go).unwrap());
        }
        go.set();
        assert_eq!(ask(at(9.0, 1.0), Vec3::X, &go), Err(TessError::Cancelled));
    }

    /// `on` with the middle sample of its last edge with samples inside it dropped. On
    /// `rounds_nearer_than_their_chords` that is a rail of the second round, whose chord across
    /// the gap then sags past the first round's rail, as the closed-form counts before PF4652
    /// left them. The pin's halving counts sample both rounds' rails on one dyadic grid, whose
    /// chords cross at no chord between 0.002 and 0.035 of the body's size.
    fn coarsened(mut on: (Mesh, Vec<Vec<f64>>)) -> (Mesh, Vec<Vec<f64>>) {
        let last = (0..on.1.len())
            .rev()
            .find(|&l| on.1.get(l).is_some_and(|t| !t.is_empty()));
        if let Some(l) = last {
            let t = on.1.get_mut(l).unwrap();
            let m = t.len() / 2;
            t.remove(m);
            on.0.edges.get_mut(l).unwrap().points.remove(m + 1);
        }
        on
    }

    /// Cuts that never part the chords: a fixed number of rounds, and then no mend.
    #[test]
    fn rounds_of_cuts_end_at_their_limit() {
        let text = include_str!("../tests/data/rounds_nearer_than_their_chords.txt");
        let b = read_text(text, &Document::default(), Limits::default()).unwrap();
        let bx = b.bounding_box().unwrap();
        let chord = Length::from_mm(0.005 * (bx.max() - bx.min()).length());
        let spec = TessSpec::new(chord, b.resolution()).unwrap();
        let mut on = coarsened(
            wire(
                &b,
                &spec,
                &Grids::new(&b),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap(),
        );
        let line_of = lines_of(&b, &on.0);
        let ids: Vec<FaceId> = b.faces().map(Face::id).collect();
        let reach = Reach::of(&spec);
        let mut rounds = 0;
        let idle = |_: &mut (Mesh, Vec<Vec<f64>>), cuts: &[Cut]| {
            assert!(!cuts.is_empty());
            rounds += 1;
            Ok(true)
        };
        let must = ids.iter().copied().find(|&id| {
            let face = b.face(id).unwrap();
            plane_of(face)
                .and_then(|_| segments(&b, &on, &line_of, face))
                .and_then(|(s, r)| {
                    faults(
                        &s,
                        &r,
                        &on.0,
                        b.vertices().len(),
                        face,
                        reach,
                        Place::Crossing,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap()
                })
                .is_some_and(|cuts| !cuts.is_empty())
        });
        assert!(must.is_some());
        let (on, l) = (&mut on, &line_of);
        assert!(
            !repair(
                &b,
                reach,
                &ids,
                must,
                on,
                l,
                idle,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .unwrap()
        );
        assert_eq!(rounds, MEND_ROUNDS);
    }

    /// Straight segments one over the other, 1 apart, all as wide: none is near another, and each pair
    /// is compared. That is paid for as it is done, on lines of their own and on one line alike.
    #[test]
    fn pairs_the_sweep_turns_away_are_paid_for() {
        let n = 2000_u32;
        let mut wire = Mesh::default();
        let along = Vec3::new(1.0, 0.0, 0.0);
        let mut lines = Vec::new();
        for i in 0..n {
            let y = f64::from(i);
            wire.positions
                .extend([Point3::new(0.0, y, 0.0), Point3::new(1.0, y, 0.0)]);
            let line = scx_curve::Line::new(Point3::new(0.0, y, 0.0), along).unwrap();
            lines.push(Curve::Line(line));
        }
        let zone = Length::from_mm(1e-5);
        let pairs = u64::from(n) * u64::from(n - 1) / 2;
        for of in [1, 0] {
            let s: Vec<Side<'_>> = (0..n)
                .zip(&lines)
                .map(|(i, curve)| Side {
                    line: (i * of) as usize,
                    segment: i as usize,
                    ends: [2 * i, 2 * i + 1],
                    uv: [0.0, 1.0].map(|x| Point2::new(x, f64::from(i))),
                    sense: Sense::Forward,
                    curve,
                    over: [0.0, 1.0],
                    ring: 0,
                    from: i as usize,
                })
                .collect();
            let run = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                (runs(&s, &wire, zone, &mut budget, stop), budget.used())
            };
            let stop = Stop::new();
            let (found, work) = run(u64::MAX, &stop);
            assert!(found.unwrap().unwrap().cuts.is_empty());
            let least = pairs / LOOKS as u64;
            assert!((least..least + 4 * u64::from(n)).contains(&work), "{work}");
            assert!(run(work, &stop).0.is_ok());
            // before anything is read, and in the sweep, no farther than the block after
            for limit in [0, u64::from(n) - 1, u64::from(n), least / 2, work - 1] {
                let (short, used) = run(limit, &stop);
                assert!(
                    matches!(short, Err(TessError::Exhausted { .. })),
                    "{short:?}"
                );
                assert!(used <= limit + u64::from(n), "{used} of {limit}");
            }
            let asked = Stop::new();
            asked.set();
            assert!(matches!(run(work, &asked).0, Err(TessError::Cancelled)));
        }
    }

    /// Two straight edges back along each other, their nodes half a step apart: each gets the
    /// other's, and twice the nodes are twice the work.
    #[test]
    fn a_long_run_costs_what_it_has_nodes() {
        let along = Vec3::new(1.0, 0.0, 0.0);
        let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, along).unwrap());
        let run = |k: u32| {
            let far = f64::from(k);
            let whole: Vec<f64> = (0..=k).map(f64::from).collect();
            let mut half = vec![0.0];
            half.extend((0..k).map(|i| f64::from(i) + 0.5));
            half.push(far);
            let mut wire = Mesh::default();
            let mut s = Vec::new();
            for (l, at) in [&whole, &half].into_iter().enumerate() {
                let node = |x: f64, wire: &mut Mesh| {
                    let p = Point3::new(x, 0.0, 0.0);
                    // the vertices are both edges'
                    let ends = l == 1 && (x == 0.0 || x == far);
                    if ends {
                        return if x == 0.0 { 0 } else { k };
                    }
                    wire.positions.push(p);
                    wire.positions.len() as u32 - 1
                };
                let ids: Vec<u32> = at.iter().map(|x| node(*x, &mut wire)).collect();
                for (i, (x, id)) in at.windows(2).zip(ids.windows(2)).enumerate() {
                    s.push(Side {
                        line: l,
                        segment: i,
                        ends: [id[0], id[1]],
                        uv: [x[0], x[1]].map(|x| Point2::new(x, 0.0)),
                        sense: [Sense::Forward, Sense::Reversed][l],
                        curve: &line,
                        over: [x[0], x[1]],
                        ring: 0,
                        from: i,
                    });
                }
            }
            let mut budget = Budget::unlimited();
            let found = runs(&s, &wire, Length::from_mm(1e-5), &mut budget, &Stop::new());
            let found = found.unwrap().unwrap();
            assert_eq!(found.lines, BTreeSet::from([[0, 1]]));
            assert_eq!(found.cuts.len(), 2 * k as usize - 1);
            budget.used()
        };
        let (one, two) = (run(400), run(800));
        assert!(two <= 2 * one + 16, "{one} and {two}");
    }

    /// Chords that cross: of edges that cross, a common point is found, so no search for a
    /// distance between them is made and the face has no mend; of edges that do not, none is.
    /// Either way round, on planar faces and on the round whose rail crosses an upright, placed
    /// by its pcurves.
    #[test]
    fn a_crossing_of_edges_is_told_from_one_of_chords() {
        let rail = include_str!("../tests/data/wrong_rail_crosses_an_upright.txt");
        let rounds = include_str!("../tests/data/rounds_nearer_than_their_chords.txt");
        for (text, cross) in [
            (include_str!("../tests/data/wrong_loops_cross.txt"), true),
            (
                include_str!("../tests/data/wrong_loop_crosses_itself.txt"),
                true,
            ),
            (rail, true),
            (rounds, false),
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
            // The rounds' rails sampled off the halving grid, so their chords cross.
            let on = if core::ptr::eq(text, rounds) {
                coarsened(on)
            } else {
                on
            };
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
                for [i, j] in close(&s, zone.mm()).flatten() {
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
                        for place in [Place::Crossing, Place::Middle] {
                            let reach = reach.on(face);
                            let cuts = faults(
                                &s,
                                &rings,
                                &on.0,
                                n,
                                face,
                                reach,
                                place,
                                &mut Budget::unlimited(),
                                &Stop::new(),
                            )
                            .unwrap();
                            assert_eq!(cuts.is_none(), cross);
                            // A chord that crosses again is halved.
                            let halved = cuts.is_some_and(|c| c.iter().all(|c| c.at == 0.5));
                            assert_eq!(halved, !cross && place == Place::Middle);
                        }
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
