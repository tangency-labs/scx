// Written for solidcorex. Apache-2.0.
//! The parting of a touch (row `PF741`, the pin's `vertex_fans::split_moved_face_pinches`):
//! where walls of a body touch along an edge or at a vertex and a replacement moves one off
//! the other, the one edge and vertex cannot stand for both walls any more.
//!
//! [`replace_open`](crate::replace::replace_open) runs the replacement on the body as it is
//! first. A vertex two fans of faces share is one point of all their new surfaces when the
//! replacement places it (a face sliding along two pins that touch), and the touch stays:
//! that is the pin's `walls_meet`. Only a replacement refused at a touch has it parted, so a
//! body without one, or whose touch holds, is replaced as before.
//!
//! - **Edges.** An edge of four fins or more on a replaced face becomes one edge for each
//!   pair of them. The fins stand in radial order, material and void in turn between them. A
//!   wall that draws back leaves the material on each side of the touch whole, so the fins
//!   are paired across their material; one that moves out leaves the voids whole (two holes
//!   that touch, one made smaller). How the walls move is the sum of their moves at the
//!   edge's middle, along their outward normals.
//! - **Vertices.** Each is split into one for each fan of faces: the edge ends there, joined
//!   through the corners of the faces they bound. A face whose loops pass the vertex more
//!   than once, not at a seam's end, has no say in that (its corners may join either way),
//!   and its loops are joined again within each fan: one loop through the vertex twice
//!   becomes two, where they are loops the face can have (the pin's `cut_pinched_loop`
//!   orientation test, [`keeps_pinch`]); two lobes of the face meeting there keep their one
//!   loop, and the face joins its fans as any face does.
//!
//! The split changes no geometry but one: a corner left to planes that all stay is put where they
//! meet, which the touch had it off by up to the resolution ([`left_corner`]). The replacement then moves each side on its own, and every
//! face that held a parted vertex is proved to bound a region ([`Judge::Proved`]): walls that
//! stand within the zone of each other still, or cross, are refused.
//!
//! [`Judge::Proved`]: crate::replace::Judge::Proved
//!
//! A touch that parts into two bodies, or whose sides meet as one (walls moved into each
//! other), is not parted here: the replacement's own refusal stands.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Event};
use scx_brep::{
    Absent, Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, Fin, LoopRecord,
    Origin, UseGeom, VertexId, VertexRecord,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::Turning;
use crate::replace::left_corner;
use crate::runs_on::Meter;

/// What a parting asks before each step: a unit for each record it looks at, the stop with each payment.
pub(crate) type Pay<'a> = dyn FnMut(usize) -> Result<(), LocalError> + 'a;

/// Why nothing was parted.
pub(crate) enum Kept {
    /// There is no such touch, or it does not part.
    Unparted,
    /// The stop or the spent budget: nothing is known of the body.
    Halted(LocalError),
}

impl From<LocalError> for Kept {
    fn from(e: LocalError) -> Self {
        Self::Halted(e)
    }
}

/// `None` as [`Kept::Unparted`].
trait OrKept<T> {
    fn or_kept(self) -> Result<T, Kept>;
}

impl<T> OrKept<T> for Option<T> {
    fn or_kept(self) -> Result<T, Kept> {
        self.ok_or(Kept::Unparted)
    }
}

/// `made`, with a body that is not parted as `None`.
pub(crate) fn halted<T>(made: Result<T, Kept>) -> Result<Option<T>, LocalError> {
    match made {
        Ok(made) => Ok(Some(made)),
        Err(Kept::Unparted) => Ok(None),
        Err(Kept::Halted(e)) => Err(e),
    }
}

/// [`Curve::stored_len`] of an edge's curve.
pub(crate) fn stored(shape: &EdgeShape) -> usize {
    match shape {
        EdgeShape::Curve { curve, .. } => curve.stored_len(),
        EdgeShape::Collapsed => 1,
    }
}

/// [`scx_curve::Curve2::stored_len`] of a use's trim curve.
pub(crate) fn stored_uv(geom: &UseGeom) -> usize {
    match geom {
        UseGeom::Pcurve { curve, .. } => curve.stored_len(),
        UseGeom::Point(_) => 1,
    }
}

/// How many ids are looked up between two payments ([`touching_edges`]).
const IDS: usize = 1024;

/// The edges `body` touches itself along, those of more than two fins, in id order. Every id ever given
/// to an edge is a unit of `budget`, those of edges that are gone too, paid before it is looked up.
///
/// # Errors
///
/// [`LocalError::Stopped`], and the spent budget.
pub fn touching_edges(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, LocalError> {
    let mut meter = Meter::new(budget, stop);
    let slots = body.edge_slots();
    let mut found = Vec::new();
    for from in (0..slots).step_by(IDS) {
        let to = slots.min(from + IDS);
        meter.spend(to - from)?;
        found.extend(
            (from..to)
                .filter_map(|i| body.edge(EdgeId::from_raw(u32::try_from(i).ok()?)))
                .filter(|e| e.fins().len() > 2)
                .map(scx_brep::Edge::id),
        );
    }
    Ok(found)
}

/// A body with the touches of its replaced faces parted.
pub(crate) struct Parted {
    /// The body, its geometry as it was but for the corners put on their planes.
    pub(crate) body: Brep,
    /// How it came from the one it was made of.
    pub(crate) changes: Changes,
    /// The faces that hold two vertices parted from one.
    pub(crate) shared: BTreeSet<FaceId>,
}

/// One end of an edge: the edge, and whether it is the start (`0`) or the end (`1`).
pub(crate) type End = (EdgeId, usize);

/// A face's uses while its loops are joined again: which use follows each.
pub(crate) struct Ring {
    uses: Vec<EdgeUse>,
    /// The edge each use was on.
    was: Vec<EdgeId>,
    next: Vec<usize>,
    /// The loop each use came from.
    from: Vec<usize>,
    /// Each use's place in that loop.
    at: Vec<usize>,
    /// A use of the piece that is the outer loop, where an outer loop cut in two was read
    /// as one outer and one inner piece ([`keeps_pinch`]).
    outer: Option<usize>,
    cut: bool,
    /// How many uses each loop has.
    sizes: Vec<usize>,
    /// The uses' segments, read once, where a pinch asks for them.
    outline: Outline,
}

/// A face's uses as segments ([`crate::loops::use_pieces`]).
enum Outline {
    /// No pinch asked yet.
    Unasked,
    /// A use has no such reading.
    None,
    /// By loop and use.
    Read(Vec<Vec<Vec<scx_planar::Segment>>>),
}

/// The end of its edge a use starts (`true`) or stops at.
const fn end_of(u: &EdgeUse, start: bool) -> End {
    let first = matches!(u.sense, Sense::Forward) == start;
    (u.edge, if first { 0 } else { 1 })
}

/// What stays whole where a touch along an edge is parted: the fins are paired across it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Whole {
    /// The material on each side of the touch.
    Material,
    /// The voids on each side of the touch.
    Voids,
}

/// What stays whole at `e` as the faces' surfaces become `new` (module docs). `None` where the walls
/// do not move clear of the zone: each wall has two fins here, so the sum is twice the gap between
/// them, and `xsect` is two zones.
fn stays_whole(
    body: &Brep,
    e: EdgeId,
    new: &BTreeMap<FaceId, Surface>,
    cx: &Cx<'_>,
) -> Option<Whole> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let s = interval.mid();
    let at = curve.point(s);
    let mut grows = 0.0;
    for u in edge.uses() {
        let f = u.face().id();
        let (Some(to), UseGeom::Pcurve { curve: pc, .. }) = (new.get(&f), u.geom()) else {
            continue;
        };
        let n = u
            .face()
            .surface()
            .normal(pc.point(s), [Approach::Above; 2])?
            .as_vec()
            * out_side(body, f).ok()??;
        let foot = to
            .invert(at, None, None, &mut cx.budget(), cx.stop)
            .ok()?
            .foot()
            .at;
        grows += (to.point(foot) - at).dot(n);
    }
    if grows.abs() <= body.resolution().xsect().mm() {
        return None;
    }
    Some(if grows < 0.0 {
        Whole::Material
    } else {
        Whole::Voids
    })
}

/// The pairs of `e`'s fins that stay together with `whole` left whole, one for each edge it parts
/// into (module docs).
fn pairs(body: &Brep, e: EdgeId, whole: Whole) -> Option<Vec<[Fin; 2]>> {
    let edge = body.edge(e)?;
    let fins: Vec<Fin> = edge.fins().collect();
    body.fins_across(&fins, whole == Whole::Material)
}

/// `body` with every edge it touches itself along parted, the voids on each side of it left whole:
/// two holes that touch come apart as two holes, each with walls of its own along the line, and a hole
/// that touches the outside with it. What it came from is in the changes: every face keeps its id, and
/// so does one of the edges an edge becomes. No geometry changes, so the walls still stand on each
/// other: this is a working copy to read or to take one hole out of, not a result. `None` where the body
/// touches itself along no edge, or one does not part (module docs).
///
/// It is the pin's `split_pinched_loops`, which its shell runs on a working copy before the offset
/// (solidcraft#22791), read at an edge.
///
/// Paid out of `budget`: the edges' ids ([`touching_edges`]), and for a body that touches itself what is
/// looked at of the faces at the touches, and the copy.
///
/// # Errors
///
/// [`LocalError::Stopped`] and the spent budget, which say nothing of the body's touches.
pub fn touches_apart(
    body: &Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, Changes)>, LocalError> {
    let touching = touching_edges(body, budget, cx.stop)?;
    if touching.is_empty() {
        return Ok(None);
    }
    let mut meter = Meter::new(budget, cx.stop);
    let pay: &mut Pay<'_> = &mut |units| meter.spend(units);
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in touching.iter().filter_map(|&e| body.edge(e)) {
        pay(e.fins().len())?;
        faces.extend(e.fins().map(|f| f.face));
    }
    let whole = |_| Some(Whole::Voids);
    let Some(laid) = halted(lay(body, &faces, None, whole, pay, cx))? else {
        return Ok(None);
    };
    let parted = halted(finished(body, laid, pay, cx))?;
    Ok(parted.map(|p| (p.body, p.changes)))
}

/// `body` with the touches parted that a replacement of its faces by `new` takes apart;
/// `None` where it has none, or none that parts (module docs).
///
/// # Errors
///
/// The stop or the budget's exhaustion. What the parting costs is noted in the scratch, on either way out: the
/// touches' own walks and the copy, the corners left to planes that stay as they are put on them, and the check.
// perf: where a replaced face is to stand at a touch ([`stays_whole`]) is on a budget of its own, not noted.
pub(crate) fn part(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    only: Option<&BTreeSet<VertexId>>,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, LocalError> {
    let mut budget = cx.budget();
    let made = part_paid(body, new, only, &mut Meter::new(&mut budget, cx.stop), cx);
    cx.scratch.note_charged(budget.used());
    halted(made)
}

/// [`part`] on `meter`.
fn part_paid(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    only: Option<&BTreeSet<VertexId>>,
    meter: &mut Meter<'_>,
    cx: &Cx<'_>,
) -> Result<Parted, Kept> {
    let faces = new.keys().copied().collect();
    let whole = |e| stays_whole(body, e, new, cx);
    let pay = &mut |units| meter.spend(units);
    let mut laid = lay(body, &faces, only, whole, pay, cx)?;
    left_corner::put(body, &mut laid.draft, &laid.split, &laid.ends, new, meter)?;
    finished(body, laid, &mut |units| meter.spend(units), cx)
}

/// A body parted at its touches, and not finished yet.
struct Laid {
    draft: Draft,
    /// For each vertex parted, it and those made from it.
    split: Vec<Vec<VertexId>>,
    /// The ends of every edge at them.
    ends: BTreeMap<EdgeId, [VertexId; 2]>,
    /// As [`Parted::shared`].
    shared: BTreeSet<FaceId>,
}

/// Every id of `body`, what a copy of it goes through.
pub(crate) fn slots(body: &Brep) -> usize {
    body.face_slots() + body.edge_slots() + body.vertex_slots()
}

/// `body` parted at the touches of `faces`, each vertex still where the touch was, `whole` what stays whole at
/// an edge.
fn lay(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    only: Option<&BTreeSet<VertexId>>,
    whole: impl Fn(EdgeId) -> Option<Whole>,
    pay: &mut Pay<'_>,
    cx: &Cx<'_>,
) -> Result<Laid, Kept> {
    let mut touching: BTreeSet<EdgeId> = BTreeSet::new();
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    for &f in faces {
        for u in body.face(f).or_kept()?.uses() {
            pay(1)?;
            at.insert(u.start().id());
            if u.edge().fins().len() > 2 {
                touching.insert(u.record().edge);
            }
        }
    }
    // The edge each use is on, and the ends of every edge at the vertices.
    let mut on: BTreeMap<(FaceId, EdgeId, bool), EdgeId> = BTreeMap::new();
    let mut ends: BTreeMap<EdgeId, [VertexId; 2]> = BTreeMap::new();
    if touching.is_empty() {
        at = passed_twice(body, &at).or_kept()?;
        if let Some(only) = only {
            at.retain(|v| only.contains(v));
        }
        if at.is_empty() {
            return Err(Kept::Unparted);
        }
    } else if only.is_some() {
        // Walls touching along an edge are parted only where the replacement is refused.
        return Err(Kept::Unparted);
    } else {
        at.clear();
    }
    pay(slots(body))?;
    let mut draft = body.edit();
    for &e in &touching {
        let geom = body.edge(e).or_kept()?.geometry();
        at.extend(geom.ends);
        let paired = pairs(body, e, whole(e).or_kept()?).or_kept()?;
        pay(2 * paired.len())?;
        for (i, pair) in paired.into_iter().enumerate() {
            let id = if i == 0 {
                e
            } else {
                let mut piece = EdgeGeom::new(geom.shape.clone(), geom.ends);
                piece.accuracy.clone_from(&geom.accuracy);
                let id = draft.add_edge(piece).ok().or_kept()?;
                draft.derive(id, Origin::Edge(e)).ok().or_kept()?;
                id
            };
            ends.insert(id, geom.ends);
            for fin in pair {
                on.insert((fin.face, e, fin.sense == Sense::Forward), id);
            }
        }
    }
    let mut rings: BTreeMap<FaceId, Ring> = BTreeMap::new();
    for &v in &at {
        for e in body.vertex(v).or_kept()?.edges() {
            pay(1 + e.fins().len())?;
            ends.entry(e.id()).or_insert_with(|| e.geometry().ends);
            for fin in e.fins() {
                if let std::collections::btree_map::Entry::Vacant(slot) = rings.entry(fin.face) {
                    let face = body.face(fin.face).or_kept()?;
                    let loops = &face.record().loops;
                    pay(loops.len())?;
                    for lp in loops {
                        pay(lp.uses.len())?;
                    }
                    slot.insert(Ring::of(face.record(), fin.face, &on));
                }
            }
        }
    }
    let stands = AtVertices::of(&ends, &rings, pay)?;
    // The vertices one was parted into, and which of those each vertex is of.
    let mut split: Vec<Vec<VertexId>> = Vec::new();
    let mut of: BTreeMap<VertexId, usize> = BTreeMap::new();
    for &v in &at {
        let fans = fans(body, v, &stands, &mut rings, true, pay)?;
        if fans.len() < 2 {
            continue;
        }
        let mut made = vec![v];
        made.extend(
            split_ends(body, &mut draft, v, &fans, &mut ends)
                .ok()
                .or_kept()?,
        );
        of.extend(made.iter().map(|&w| (w, split.len())));
        split.push(made);
    }
    if split.is_empty() {
        return Err(Kept::Unparted);
    }
    pay(ends.len())?;
    write_ends(&mut draft, &ends).or_kept()?;
    let mut shared = BTreeSet::new();
    for (&f, ring) in &rings {
        // the first vertex the face holds of each parted one
        let mut held: BTreeMap<usize, VertexId> = BTreeMap::new();
        pay(2 * ring.uses.len())?;
        for u in &ring.uses {
            let (e, k) = end_of(u, true);
            let Some(&w) = ends.get(&e).and_then(|at| at.get(k)) else {
                continue;
            };
            if let Some(&i) = of.get(&w)
                && *held.entry(i).or_insert(w) != w
            {
                shared.insert(f);
            }
        }
        if ring.cut && ring.outer.is_none() {
            // the widest piece is read from the edges' boxes
            for &e in &ring.was {
                pay(stored(body.edge(e).or_kept()?.shape()))?;
            }
        }
        ring.write(body, &mut draft, f).or_kept()?;
    }
    if shared.is_empty() {
        return Err(Kept::Unparted);
    }
    // A parted vertex where an edge runs on into another of the same curve between the same
    // faces is no corner any more: the touch's other fan left it (a round's tangent edge on a
    // shell's open face that a hole or boss touched, the pin's #17892). The two are one edge,
    // as the body would have had without the touch, so a step across it closes at its ends.
    let mut meeting: BTreeMap<VertexId, BTreeSet<EdgeId>> = BTreeMap::new();
    pay(ends.len())?;
    for (&e, at) in &ends {
        for &w in at {
            meeting.entry(w).or_default().insert(e);
        }
    }
    for &w in split.iter().flatten() {
        pay(1)?;
        let Some(at) = meeting.get(&w).filter(|at| at.len() == 2) else {
            continue;
        };
        // the curves are compared, and by the join again
        for e in at.iter().filter_map(|&e| body.edge(e)) {
            pay(e.fins().len())?;
            pay(2 * stored(e.shape()))?;
        }
        if let Some([kept, gone]) = runs_on(body, &ends, at) {
            // The join looks for the vertex's edges among all of the draft's, those the parting added
            // too, compares the two edges' trim curves and writes the loops of their faces anew.
            pay(draft.edge_slots())?;
            for u in body.edge(gone).or_kept()?.uses() {
                let ring = rings.get(&u.face().id()).or_kept()?;
                pay(2 * ring.uses.len())?;
            }
            for e in [kept, gone] {
                for u in body.edge(e).or_kept()?.uses() {
                    // each of a pair's trims is asked whether it serves the other
                    pay(2 * stored_uv(u.geom()))?;
                }
            }
            draft
                .join_edges_at(w, &BTreeSet::new(), cx.doc)
                .ok()
                .or_kept()?;
            let joined = draft.edge(kept).or_kept()?.ends();
            for v in ends.remove(&gone).into_iter().flatten() {
                let at = meeting.entry(v).or_default();
                at.remove(&gone);
                at.insert(kept);
            }
            meeting.remove(&w);
            ends.insert(kept, joined);
        }
    }
    Ok(Laid {
        draft,
        split,
        ends,
        shared,
    })
}

/// `laid`, parted from `body`, made a body and checked.
fn finished(body: &Brep, laid: Laid, pay: &mut Pay<'_>, cx: &Cx<'_>) -> Result<Parted, Kept> {
    let Laid {
        draft,
        split,
        shared,
        ..
    } = laid;
    // the slots of the body, and the edges and vertices the parting added
    let vertices: usize = split.iter().map(|made| made.len() - 1).sum();
    pay(slots(body) + draft.edge_slots() - body.edge_slots() + vertices)?;
    // The copy is checked shell by shell: every face of a shell that changed is measured round its
    // loops, along its trims and its edges' curves, those of the faces that stay as they were too.
    for f in body.faces() {
        for u in f.uses() {
            pay(stored_uv(u.geom()) + stored(u.edge().shape()))?;
        }
    }
    cx.trace.event(Event::Phase("touches parted: joined"));
    // perf: the check itself hears no stop, so one set in it is answered when it is done.
    let made = draft.finish(cx.doc);
    cx.trace.event(Event::Phase("touches parted: checked"));
    pay(0)?;
    let (body, changes) = made.ok().or_kept()?;
    Ok(Parted {
        body,
        changes,
        shared,
    })
}

/// What stands at each vertex of a parting, read once for all of them: the edge ends there, and by face
/// the uses that stop there (ring indices). Parting one vertex moves nothing at another.
pub(crate) struct AtVertices {
    ends: BTreeMap<VertexId, Vec<End>>,
    passes: BTreeMap<VertexId, Vec<(FaceId, Vec<usize>)>>,
}

impl AtVertices {
    pub(crate) fn of(
        ends: &BTreeMap<EdgeId, [VertexId; 2]>,
        rings: &BTreeMap<FaceId, Ring>,
        pay: &mut Pay<'_>,
    ) -> Result<Self, LocalError> {
        let mut made = Self {
            ends: BTreeMap::new(),
            passes: BTreeMap::new(),
        };
        pay(ends.len())?;
        for (&e, at) in ends {
            for (k, &v) in at.iter().enumerate() {
                made.ends.entry(v).or_default().push((e, k));
            }
        }
        for (&f, ring) in rings {
            pay(ring.uses.len())?;
            for (i, u) in ring.uses.iter().enumerate() {
                let (e, k) = end_of(u, false);
                let Some(&v) = ends.get(&e).and_then(|at| at.get(k)) else {
                    continue;
                };
                let of = made.passes.entry(v).or_default();
                match of.last_mut() {
                    Some((g, passes)) if *g == f => passes.push(i),
                    _ => of.push((f, vec![i])),
                }
            }
        }
        Ok(made)
    }
}

/// The two edges `at` a vertex, where there are exactly two, on one curve (the curves' own `==`) and
/// between the same faces: one edge run on through it ([`Draft::join_edges_at`]); `None` otherwise.
fn runs_on(
    body: &Brep,
    ends: &BTreeMap<EdgeId, [VertexId; 2]>,
    at: &BTreeSet<EdgeId>,
) -> Option<[EdgeId; 2]> {
    if at.len() != 2 {
        return None;
    }
    let (a, b) = (*at.first()?, *at.last()?);
    let (ea, eb) = (body.edge(a)?, body.edge(b)?);
    let curve = |e: &scx_brep::Edge<'_>| match &e.geometry().shape {
        EdgeShape::Curve { curve, .. } => Some(curve.clone()),
        EdgeShape::Collapsed => None,
    };
    let faces = |e: &scx_brep::Edge<'_>| {
        let mut f: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        f.sort_unstable();
        f
    };
    (ends.get(&a)? != ends.get(&b)? && curve(&ea)? == curve(&eb)? && faces(&ea) == faces(&eb))
        .then_some([a.min(b), a.max(b)])
}

/// Those of `at` that a face passes more than once, not at a seam's end: no other holds two
/// fans a face shares.
fn passed_twice(body: &Brep, at: &BTreeSet<VertexId>) -> Option<BTreeSet<VertexId>> {
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for &v in at {
        let v = body.vertex(v)?;
        // Each pass takes two edge ends of its own.
        let ends = v
            .edges()
            .map(|e| e.geometry().ends.iter().filter(|&&w| w == v.id()).count());
        if ends.sum::<usize>() < 4 {
            continue;
        }
        for e in v.edges() {
            faces.extend(e.fins().map(|f| f.face));
        }
    }
    let mut twice = BTreeSet::new();
    let mut starts: Vec<VertexId> = Vec::new();
    for f in faces {
        let face = body.face(f)?;
        starts.clear();
        starts.extend(
            face.uses()
                .filter(|u| u.edge().fins().filter(|g| g.face == f).count() == 1)
                .map(|u| u.start().id()),
        );
        starts.sort_unstable();
        twice.extend(
            starts
                .windows(2)
                .filter_map(|w| (w.first() == w.last()).then(|| w.first().copied())?)
                .filter(|v| at.contains(v)),
        );
    }
    Some(twice)
}

/// The fans of faces at `v`, each the edge ends they hold (module docs), the first edge's
/// first, read from what `stands` there. The loops of a face that passes `v` in more than one of them
/// are joined again within each. Not parted where such a face's passes do not pair up in a fan.
///
/// A cone's tip is no such place: its face stops at the tip's collapsed edge and goes on from
/// it, two passes about one corner. With `cut` false no loop is cut: every corner of a face
/// joins the edge ends beside it, as the face's own sector there does.
pub(crate) fn fans(
    body: &Brep,
    v: VertexId,
    stands: &AtVertices,
    rings: &mut BTreeMap<FaceId, Ring>,
    cut: bool,
    pay: &mut Pay<'_>,
) -> Result<Vec<Vec<End>>, Kept> {
    let all: &[End] = stands.ends.get(&v).map_or(&[], Vec::as_slice);
    pay(1 + all.len())?;
    let place: BTreeMap<End, usize> = all.iter().enumerate().map(|(i, &end)| (end, i)).collect();
    let mut fan: Vec<usize> = (0..all.len()).collect();
    let mut join = |a: End, b: End, pay: &mut Pay<'_>| -> Result<(), Kept> {
        let of = |end: End| fan.get(*place.get(&end)?).copied();
        let (a, b) = (of(a).or_kept()?, of(b).or_kept()?);
        if a != b {
            pay(fan.len())?;
            for f in &mut fan {
                if *f == a.max(b) {
                    *f = a.min(b);
                }
            }
        }
        Ok(())
    };
    // Each face's passes through the vertex: a use that stops there and the one after it.
    let mut pinched: Vec<(FaceId, &[usize])> = Vec::new();
    for (f, passes) in stands.passes.get(&v).into_iter().flatten() {
        let ring = rings.get_mut(f).or_kept()?;
        pay(passes.len())?;
        let mut met: BTreeSet<End> = BTreeSet::new();
        let mut seam = false;
        for &i in passes {
            let (a, b) = ring.pass(i).or_kept()?;
            // A seam's end is an edge end the face meets twice.
            seam |= !met.insert(end_of(a, false));
            seam |= !met.insert(end_of(b, true));
        }
        // the passes that stop at a collapsed edge's end only turn about the tip it stands at
        let tips = passes
            .iter()
            .filter_map(|&i| body.edge(ring.uses.get(i)?.edge))
            .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
            .count();
        if cut && passes.len() > tips + 1 && !seam {
            // perf: a loop that passes twice is gone through once whole and once in its two pieces, so a
            // row of n holes that touch, one loop of the cap, takes n x n; the outline is read once.
            if let Some(size) = ring.one_loop_twice(passes) {
                pay(2 * size)?;
            }
            if !keeps_pinch(body, *f, ring, passes, pay)? {
                pinched.push((*f, passes));
                continue;
            }
        }
        for &i in passes {
            let (a, b) = ring.pass(i).or_kept()?;
            join(end_of(a, false), end_of(b, true), pay)?;
        }
    }
    let fan_of = |end: End| fan.get(*place.get(&end)?).copied();
    for (f, passes) in pinched {
        let ring = rings.get_mut(&f).or_kept()?;
        let mut into: BTreeMap<usize, usize> = BTreeMap::new();
        let mut out: BTreeMap<usize, usize> = BTreeMap::new();
        for &i in passes {
            let to = *ring.next.get(i).or_kept()?;
            let (a, b) = ring.pass(i).or_kept()?;
            let a = fan_of(end_of(a, false)).or_kept()?;
            let b = fan_of(end_of(b, true)).or_kept()?;
            if into.insert(a, i).is_some() || out.insert(b, to).is_some() {
                return Err(Kept::Unparted);
            }
        }
        if !into.keys().eq(out.keys()) {
            return Err(Kept::Unparted);
        }
        for (i, to) in into.into_values().zip(out.into_values()) {
            let next = ring.next.get_mut(i).or_kept()?;
            ring.cut |= *next != to;
            *next = to;
        }
    }
    let mut by: BTreeMap<usize, Vec<End>> = BTreeMap::new();
    for (&end, &f) in all.iter().zip(&fan) {
        by.entry(f).or_default().push(end);
    }
    Ok(by.into_values().collect())
}

/// [`keeps_pinch`]'s reading of a pinch: the turning of the whole loop and of its two pieces,
/// and the pieces (ring indices).
struct Read {
    turns: [Turning; 3],
    pieces: [Vec<usize>; 2],
}

/// Whether face `f`'s loop through the vertex twice (its passes `passes`, ring indices) is
/// left as it is, not cut there: the pin's `cut_pinched_loop` orientation test. A loop cut in
/// two is one the face can have only where an outer loop comes apart into one outer and one
/// inner loop, or an inner loop into two inner ones, read from the turning of the two pieces
/// in the face's plane or uv against the loop's own ([`crate::loops::use_pieces`]). Two
/// outer pieces (two lobes of the face meeting at the point), or pieces read whose turning
/// the bound does not decide, keep the pinch: the face's corners there are joined as any
/// face's, so the vertex parts only where the other faces part it. Pieces not read are cut. Where an outer loop is cut, the outer piece is
/// noted in `ring` for [`Ring::write`]. Passes of two loops (already apart) and a vertex
/// passed three times or more are cut as before.
///
/// The outline is paid as it is read, and each turning by the segments it goes through.
fn keeps_pinch(
    body: &Brep,
    f: FaceId,
    ring: &mut Ring,
    passes: &[usize],
    pay: &mut Pay<'_>,
) -> Result<bool, LocalError> {
    let &[p, q] = passes else {
        return Ok(false);
    };
    let (Some(&l), Some(&lq)) = (ring.from.get(p), ring.from.get(q)) else {
        return Ok(false);
    };
    if l != lq {
        return Ok(false);
    }
    let zone = body.resolution().zone().mm();
    if matches!(ring.outline, Outline::Unasked) {
        ring.outline = match body.face(f) {
            None => Outline::None,
            Some(face) => {
                crate::loops::use_pieces(face, zone, pay)?.map_or(Outline::None, Outline::Read)
            }
        };
    }
    let ring_read = &*ring;
    // The piece after pass `a` up to and including pass `b`.
    let piece = |a: usize, b: usize| -> Option<Vec<usize>> {
        let mut out = Vec::new();
        let mut i = *ring_read.next.get(a)?;
        loop {
            out.push(i);
            if i == b {
                return Some(out);
            }
            if out.len() > ring_read.uses.len() {
                return None;
            }
            i = *ring_read.next.get(i)?;
        }
    };
    let mut read = || -> Result<Option<Read>, LocalError> {
        let Outline::Read(pieces) = &ring_read.outline else {
            return Ok(None);
        };
        let (Some(one), Some(other)) = (piece(p, q), piece(q, p)) else {
            return Ok(None);
        };
        let segs = |ix: &[usize]| -> Option<Vec<&Vec<scx_planar::Segment>>> {
            ix.iter()
                .map(|&i| {
                    pieces
                        .get(*ring_read.from.get(i)?)?
                        .get(*ring_read.at.get(i)?)
                })
                .collect()
        };
        let whole: Vec<usize> = one.iter().chain(&other).copied().collect();
        let mut turns = [Turning::Undecided; 3];
        for (turn, ix) in turns.iter_mut().zip([&whole, &one, &other]) {
            let Some(segs) = segs(ix) else {
                return Ok(None);
            };
            let Some(read) = crate::loops::chain_turning(&segs, zone, pay)? else {
                return Ok(None);
            };
            *turn = read;
        }
        Ok(Some(Read {
            turns,
            pieces: [one, other],
        }))
    };
    // Pieces scx cannot read (a pcurve of another kind, a piece that does not close in uv
    // across a seam) are cut as before: the pin reads their uv trim curves where scx has no
    // segments, so leaving them would refuse what the pin cuts.
    let Some(Read {
        turns,
        pieces: [one, other],
    }) = read()?
    else {
        return Ok(false);
    };
    // Read but not decided: the pin's `Unknown`, kept.
    if turns.contains(&Turning::Undecided) {
        return Ok(true);
    }
    let [whole, a, b] = turns;
    // The record's first loop is the outer one, and of its pieces where it was cut at
    // another vertex, the one noted outer; an outer loop turns as `outer`.
    let is_outer = l == 0
        && ring
            .outer
            .is_none_or(|o| one.contains(&o) || other.contains(&o));
    let outer = match (is_outer, whole) {
        (true, t) => t,
        (false, Turning::Left) => Turning::Right,
        (false, _) => Turning::Left,
    };
    if !is_outer {
        return Ok(!(a != outer && b != outer));
    }
    if a == b {
        return Ok(true);
    }
    ring.outer = if a == outer {
        one.first()
    } else {
        other.first()
    }
    .copied();
    Ok(false)
}

/// A vertex of its own at `v` for each fan past the first, made from it with its point and
/// accuracy, and the fan's edge ends in `ends` moved onto it: the new vertices, in fan order.
pub(crate) fn split_ends(
    body: &Brep,
    draft: &mut Draft,
    v: VertexId,
    fans: &[Vec<End>],
    ends: &mut BTreeMap<EdgeId, [VertexId; 2]>,
) -> Result<Vec<VertexId>, LocalDefect> {
    let absent = |entity| LocalDefect::Absent(Absent { entity });
    let was = body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let mut made = Vec::new();
    for fan in fans.iter().skip(1) {
        let mut record = VertexRecord::new(was.point());
        record.accuracy.clone_from(&was.record().accuracy);
        let w = draft.add_vertex(record).map_err(LocalDefect::Full)?;
        draft
            .derive(w, Origin::Vertex(v))
            .map_err(|_| absent(w.into()))?;
        for &(e, k) in fan {
            if let Some(slot) = ends.get_mut(&e).and_then(|at| at.get_mut(k)) {
                *slot = w;
            }
        }
        made.push(w);
    }
    Ok(made)
}

/// `ends` written to the draft's edges where they changed. `None` where an edge is not the
/// draft's.
pub(crate) fn write_ends(draft: &mut Draft, ends: &BTreeMap<EdgeId, [VertexId; 2]>) -> Option<()> {
    for (&e, &to) in ends {
        if draft.edge(e)?.geometry().ends != to {
            draft.edge_mut(e)?.ends = to;
        }
    }
    Some(())
}

impl Ring {
    /// The uses of `face`, each on the edge `on` puts it.
    pub(crate) fn of(
        face: &scx_brep::FaceRecord,
        id: FaceId,
        on: &BTreeMap<(FaceId, EdgeId, bool), EdgeId>,
    ) -> Self {
        let mut ring = Self {
            uses: Vec::new(),
            was: Vec::new(),
            next: Vec::new(),
            from: Vec::new(),
            at: Vec::new(),
            outer: None,
            cut: false,
            sizes: face.loops.iter().map(|lp| lp.uses.len()).collect(),
            outline: Outline::Unasked,
        };
        for (l, lp) in face.loops.iter().enumerate() {
            let first = ring.uses.len();
            for (i, u) in lp.uses.iter().enumerate() {
                let mut u = u.clone();
                ring.was.push(u.edge);
                if let Some(&e) = on.get(&(id, u.edge, u.sense == Sense::Forward)) {
                    ring.cut |= e != u.edge;
                    u.edge = e;
                }
                ring.uses.push(u);
                ring.next.push(first + (i + 1) % lp.uses.len());
                ring.from.push(l);
                ring.at.push(i);
            }
        }
        ring
    }

    /// The use at `i` and the one after it.
    fn pass(&self, i: usize) -> Option<(&EdgeUse, &EdgeUse)> {
        Some((self.uses.get(i)?, self.uses.get(*self.next.get(i)?)?))
    }

    /// How many uses the loop has that `passes` are two of, `None` for any others ([`keeps_pinch`] reads
    /// no other).
    fn one_loop_twice(&self, passes: &[usize]) -> Option<usize> {
        let &[p, q] = passes else {
            return None;
        };
        let l = self.from.get(p)?;
        (self.from.get(q)? == l).then(|| self.sizes.get(*l).copied())?
    }

    /// Writes the loops to `face` where they changed, the outer one first: of the pieces of
    /// an outer loop cut up, the one [`keeps_pinch`] read as outer, else the widest. `None`
    /// where a face not on a plane has its first loop cut up and no piece read as outer.
    pub(crate) fn write(&self, body: &Brep, draft: &mut Draft, face: FaceId) -> Option<()> {
        if !self.cut {
            return Some(());
        }
        let mut seen = vec![false; self.uses.len()];
        let mut loops: Vec<(usize, Vec<usize>)> = Vec::new();
        for first in 0..self.uses.len() {
            let mut lp = Vec::new();
            let mut i = first;
            while !std::mem::replace(seen.get_mut(i)?, true) {
                lp.push(i);
                i = *self.next.get(i)?;
            }
            if !lp.is_empty() {
                loops.push((*self.from.get(first)?, lp));
            }
        }
        let outer = loops.iter().filter(|(l, _)| *l == 0).count();
        let read = self
            .outer
            .and_then(|o| loops.iter().take(outer).position(|(_, lp)| lp.contains(&o)));
        if let Some(k) = read.filter(|_| outer > 1) {
            loops.swap(0, k);
        } else if outer > 1 {
            if !matches!(body.face(face)?.surface(), Surface::Plane(_)) {
                return None;
            }
            let width = |lp: &[usize]| -> Option<f64> {
                let mut whole: Option<scx_num::extent3d::Extent3d> = None;
                for &i in lp {
                    let b = body.edge(*self.was.get(i)?)?.bounding_box()?;
                    whole = Some(whole.map_or(b, |w| w.union(b)));
                }
                whole.map(|w| w.min().distance(w.max()))
            };
            let mut widest = (0, f64::NEG_INFINITY);
            for (k, (_, lp)) in loops.iter().take(outer).enumerate() {
                let w = width(lp)?;
                if w > widest.1 {
                    widest = (k, w);
                }
            }
            loops.swap(0, widest.0);
        }
        let mut record = Vec::with_capacity(loops.len());
        for (_, lp) in loops {
            let uses: Option<Vec<EdgeUse>> =
                lp.iter().map(|&i| self.uses.get(i).cloned()).collect();
            record.push(LoopRecord::new(uses?));
        }
        draft.edit_face(face, |r| r.loops = record)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::error::ErrorKind;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Plane;

    use super::*;

    /// A block with a leaning bar through one wall, whose corner touches the wall's lower edge, their one
    /// vertex a third of the resolution off the bar's planes; and the floor's plane two resolutions down.
    fn touched() -> (Brep, BTreeMap<FaceId, Surface>) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut block = |at: Point3, x: Vec3, z: Vec3, size: [f64; 3]| {
            let at = Frame::new(at, z, x).unwrap();
            let made = scx_make::block(&at, size.map(Length::from_mm), cx);
            made.unwrap().body
        };
        let (sin, cos) = (fmath::sin(1.2), fmath::cos(1.2));
        let (along, up) = (Vec3::new(cos, 0.0, sin), Vec3::new(-sin, 0.0, cos));
        let base = block(Point3::new(0.0, 0.0, 1.0), Vec3::X, Vec3::Z, [20.0; 3]);
        let bar = block(Point3::new(9.0, 9.0, 1.0), along, up, [7.0, 15.0, 3.0]);
        let touch = boolean(&base, &bar, BooleanOp::Union, cx).unwrap().body;
        let mut draft = touch.edit();
        let at = Point3::new(9.0, 20.0, 1.0);
        let shared = (touch.vertices())
            .find(|v| v.point().distance(at) < 1e-6)
            .unwrap();
        assert_eq!(shared.edges().count(), 5);
        draft.vertex_mut(shared.id()).unwrap().point.z -= 3e-6;
        let body = draft.finish(&doc).unwrap().0;
        let floor = (body.faces())
            .find(|f| f.uses().all(|u| u.start().point().z < 1.1))
            .unwrap()
            .id();
        let down = Frame::new(Point3::new(0.0, 0.0, 1.0 - 2e-5), -Vec3::Z, Vec3::X).unwrap();
        let new = BTreeMap::from([(floor, Surface::Plane(Plane::new(down)))]);
        (body, new)
    }

    /// A stop, or a grant that does not reach, while the corners are put on their planes is the answer, and
    /// not a body with no touch, which would let another route go on.
    #[test]
    fn a_halt_at_the_corners_is_no_missing_touch() {
        let (body, new) = touched();
        let doc = Document::default();
        let run = |grant: u64, stop: &Stop| {
            let settings = Settings::new().with_budget(grant);
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let made = part(&body, &new, None, cx).map(|p| p.is_some());
            (made, scratch.charged())
        };
        let (made, all) = run(u64::MAX, &Stop::new());
        assert_eq!(made, Ok(true));
        assert!(all > 0);
        assert_eq!(run(all, &Stop::new()), (Ok(true), all));
        for grant in 0..all {
            let (short, _) = run(grant, &Stop::new());
            assert_eq!(
                short.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{grant} units"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(run(u64::MAX, &stop).0, Err(LocalError::Stopped));
    }
}
