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

use scx_brep::op::Cx;
use scx_brep::{
    Absent, Brep, Changes, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceSide, Fin,
    LoopRecord, Origin, UseGeom, VertexId, VertexRecord,
};
use scx_num::frame::Sense;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError};
use crate::loops::Turning;
use crate::replace::left_corner;
use crate::runs_on::Meter;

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
}

/// The end of its edge a use starts (`true`) or stops at.
const fn end_of(u: &EdgeUse, start: bool) -> End {
    let first = matches!(u.sense, Sense::Forward) == start;
    (u.edge, if first { 0 } else { 1 })
}

/// The pairs of `e`'s fins that stay together, one for each edge it parts into (module docs),
/// as the faces' surfaces become `new`. `None` where the walls do not move clear of the zone:
/// each wall has two fins here, so the sum is twice the gap between them, and `xsect` is two
/// zones.
fn pairs(
    body: &Brep,
    e: EdgeId,
    new: &BTreeMap<FaceId, Surface>,
    cx: &Cx<'_>,
) -> Option<Vec<[Fin; 2]>> {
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
    let fins: Vec<Fin> = edge.fins().collect();
    across(body, &fins, grows < 0.0)
}

/// The `fins` of one edge, in radial order, paired across their material sectors, or across
/// their voids. `None` where the two do not take turns about the edge.
pub(crate) fn across(body: &Brep, fins: &[Fin], material: bool) -> Option<Vec<[Fin; 2]>> {
    let mut out = Vec::new();
    for (i, &fin) in fins.iter().enumerate() {
        let next = *fins.get((i + 1) % fins.len())?;
        // The sector a fin turns into: a forward use's front, a reversed use's back.
        let side = match fin.sense {
            Sense::Forward => FaceSide::Front,
            Sense::Reversed => FaceSide::Back,
        };
        if body.face(fin.face)?.shell(side).region().is_solid() == material {
            out.push([fin, next]);
        }
    }
    let whole: BTreeSet<_> = out
        .iter()
        .flatten()
        .map(|f| (f.face, f.sense == Sense::Forward))
        .collect();
    (2 * out.len() == fins.len() && whole.len() == fins.len()).then_some(out)
}

/// `body` with the touches parted that a replacement of its faces by `new` takes apart;
/// `None` where it has none, or none that parts (module docs).
///
/// # Errors
///
/// The stop or the budget's exhaustion, while the corners left to planes that stay are put on them. What
/// that costs is noted in the scratch, on either way out.
pub(crate) fn part(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    only: Option<&BTreeSet<VertexId>>,
    cx: &mut Cx<'_>,
) -> Result<Option<Parted>, LocalError> {
    let Some(mut laid) = lay(body, new, only, cx) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    let put = left_corner::put(
        body,
        &mut laid.draft,
        &laid.split,
        &laid.ends,
        new,
        &mut Meter::new(&mut budget, cx.stop),
    );
    cx.scratch.note_charged(budget.used());
    put?;
    let Ok((body, changes)) = laid.draft.finish(cx.doc) else {
        return Ok(None);
    };
    Ok(Some(Parted {
        body,
        changes,
        shared: laid.shared,
    }))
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

/// [`part`], each vertex still where the touch was.
fn lay(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    only: Option<&BTreeSet<VertexId>>,
    cx: &Cx<'_>,
) -> Option<Laid> {
    let mut touching: BTreeSet<EdgeId> = BTreeSet::new();
    let mut at: BTreeSet<VertexId> = BTreeSet::new();
    for &f in new.keys() {
        for u in body.face(f)?.uses() {
            at.insert(u.start().id());
            if u.edge().fins().len() > 2 {
                touching.insert(u.record().edge);
            }
        }
    }
    let mut draft = None;
    // The edge each use is on, and the ends of every edge at the vertices.
    let mut on: BTreeMap<(FaceId, EdgeId, bool), EdgeId> = BTreeMap::new();
    let mut ends: BTreeMap<EdgeId, [VertexId; 2]> = BTreeMap::new();
    if touching.is_empty() {
        at = passed_twice(body, &at)?;
        if let Some(only) = only {
            at.retain(|v| only.contains(v));
        }
        if at.is_empty() {
            return None;
        }
    } else if only.is_some() {
        // Walls touching along an edge are parted only where the replacement is refused.
        return None;
    } else {
        at.clear();
    }
    for &e in &touching {
        let geom = body.edge(e)?.geometry();
        at.extend(geom.ends);
        for (i, pair) in pairs(body, e, new, cx)?.into_iter().enumerate() {
            let id = if i == 0 {
                e
            } else {
                let draft = draft.get_or_insert_with(|| body.edit());
                let mut piece = EdgeGeom::new(geom.shape.clone(), geom.ends);
                piece.accuracy.clone_from(&geom.accuracy);
                let id = draft.add_edge(piece).ok()?;
                draft.derive(id, Origin::Edge(e)).ok()?;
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
        for e in body.vertex(v)?.edges() {
            ends.entry(e.id()).or_insert_with(|| e.geometry().ends);
            for fin in e.fins() {
                if let std::collections::btree_map::Entry::Vacant(slot) = rings.entry(fin.face) {
                    slot.insert(Ring::of(body.face(fin.face)?.record(), fin.face, &on));
                }
            }
        }
    }
    let mut split: Vec<Vec<VertexId>> = Vec::new();
    for &v in &at {
        let fans = fans(body, v, &ends, &mut rings, true)?;
        if fans.len() < 2 {
            continue;
        }
        let draft = draft.get_or_insert_with(|| body.edit());
        let mut made = vec![v];
        made.extend(split_ends(body, draft, v, &fans, &mut ends).ok()?);
        split.push(made);
    }
    if split.is_empty() {
        return None;
    }
    let mut draft = draft?;
    write_ends(&mut draft, &ends)?;
    let mut shared = BTreeSet::new();
    for (&f, ring) in &rings {
        let held: BTreeSet<VertexId> = ring
            .uses
            .iter()
            .filter_map(|u| {
                let (e, k) = end_of(u, true);
                ends.get(&e)?.get(k).copied()
            })
            .collect();
        if split
            .iter()
            .any(|s| s.iter().filter(|w| held.contains(w)).count() > 1)
        {
            shared.insert(f);
        }
        ring.write(body, &mut draft, f)?;
    }
    if shared.is_empty() {
        return None;
    }
    // A parted vertex where an edge runs on into another of the same curve between the same
    // faces is no corner any more: the touch's other fan left it (a round's tangent edge on a
    // shell's open face that a hole or boss touched, the pin's #17892). The two are one edge,
    // as the body would have had without the touch, so a step across it closes at its ends.
    for &w in split.iter().flatten() {
        if let Some([kept, gone]) = runs_on(body, &ends, w) {
            draft.join_edges_at(w, &BTreeSet::new(), cx.doc).ok()?;
            let joined = draft.edge(kept)?.ends();
            ends.remove(&gone);
            ends.insert(kept, joined);
        }
    }
    Some(Laid {
        draft,
        split,
        ends,
        shared,
    })
}

/// The two edges of `ends` that end at `w`, where there are exactly two, on one curve (the
/// curves' own `==`) and between the same faces: one edge run on through `w`
/// ([`Draft::join_edges_at`]); `None` otherwise.
fn runs_on(
    body: &Brep,
    ends: &BTreeMap<EdgeId, [VertexId; 2]>,
    w: VertexId,
) -> Option<[EdgeId; 2]> {
    let at: Vec<EdgeId> = ends
        .iter()
        .filter(|(_, v)| v.contains(&w))
        .map(|(&e, _)| e)
        .collect();
    let [a, b] = at[..] else {
        return None;
    };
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
/// first. The loops of a face that passes `v` in more than one of them are joined again
/// within each. `None` where such a face's passes do not pair up in a fan.
///
/// A cone's tip is no such place: its face stops at the tip's collapsed edge and goes on from
/// it, two passes about one corner. With `cut` false no loop is cut: every corner of a face
/// joins the edge ends beside it, as the face's own sector there does.
pub(crate) fn fans(
    body: &Brep,
    v: VertexId,
    ends: &BTreeMap<EdgeId, [VertexId; 2]>,
    rings: &mut BTreeMap<FaceId, Ring>,
    cut: bool,
) -> Option<Vec<Vec<End>>> {
    let all: Vec<End> = ends
        .iter()
        .flat_map(|(&e, at)| [(e, 0), (e, 1)].into_iter().zip(at))
        .filter(|&(_, &w)| w == v)
        .map(|(end, _)| end)
        .collect();
    let mut fan: Vec<usize> = (0..all.len()).collect();
    // in order, as the map gave them
    let find = |end: End| all.binary_search(&end).ok();
    let mut join = |a: End, b: End| -> Option<()> {
        let (a, b) = (*fan.get(find(a)?)?, *fan.get(find(b)?)?);
        if a == b {
            return Some(());
        }
        for f in &mut fan {
            if *f == a.max(b) {
                *f = a.min(b);
            }
        }
        Some(())
    };
    // Each face's passes through the vertex: a use that stops there and the one after it.
    let mut pinched: Vec<(FaceId, Vec<usize>)> = Vec::new();
    for (&f, ring) in rings.iter_mut() {
        let passes = ring.passes(v, ends);
        let mut met: BTreeSet<End> = BTreeSet::new();
        let mut seam = false;
        for &i in &passes {
            let (a, b) = (ring.uses.get(i)?, ring.uses.get(*ring.next.get(i)?)?);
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
        if cut && passes.len() > tips + 1 && !seam && !keeps_pinch(body, f, ring, &passes) {
            pinched.push((f, passes));
            continue;
        }
        for i in passes {
            let (a, b) = (ring.uses.get(i)?, ring.uses.get(*ring.next.get(i)?)?);
            join(end_of(a, false), end_of(b, true))?;
        }
    }
    let fan_of = |end: End| fan.get(find(end)?).copied();
    for (f, passes) in pinched {
        let ring = rings.get_mut(&f)?;
        let mut into: BTreeMap<usize, usize> = BTreeMap::new();
        let mut out: BTreeMap<usize, usize> = BTreeMap::new();
        for &i in &passes {
            let to = *ring.next.get(i)?;
            let a = fan_of(end_of(ring.uses.get(i)?, false))?;
            let b = fan_of(end_of(ring.uses.get(to)?, true))?;
            if into.insert(a, i).is_some() || out.insert(b, to).is_some() {
                return None;
            }
        }
        if !into.keys().eq(out.keys()) {
            return None;
        }
        for (i, to) in into.into_values().zip(out.into_values()) {
            let next = ring.next.get_mut(i)?;
            ring.cut |= *next != to;
            *next = to;
        }
    }
    let mut by: BTreeMap<usize, Vec<End>> = BTreeMap::new();
    for (&end, &f) in all.iter().zip(&fan) {
        by.entry(f).or_default().push(end);
    }
    Some(by.into_values().collect())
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
/// [`keeps_pinch`]'s reading of a pinch: the turning of the whole loop and of its two pieces,
/// and the pieces (ring indices).
struct Read {
    turns: [Turning; 3],
    pieces: [Vec<usize>; 2],
}

fn keeps_pinch(body: &Brep, f: FaceId, ring: &mut Ring, passes: &[usize]) -> bool {
    let &[p, q] = passes else {
        return false;
    };
    let (Some(&l), Some(&lq)) = (ring.from.get(p), ring.from.get(q)) else {
        return false;
    };
    if l != lq {
        return false;
    }
    // The piece after pass `a` up to and including pass `b`.
    let piece = |a: usize, b: usize| -> Option<Vec<usize>> {
        let mut out = Vec::new();
        let mut i = *ring.next.get(a)?;
        loop {
            out.push(i);
            if i == b {
                return Some(out);
            }
            if out.len() > ring.uses.len() {
                return None;
            }
            i = *ring.next.get(i)?;
        }
    };
    let zone = body.resolution().zone().mm();
    let read = || -> Option<Read> {
        let face = body.face(f)?;
        let pieces = crate::loops::use_pieces(face, zone)?;
        let (one, other) = (piece(p, q)?, piece(q, p)?);
        let segs = |ix: &[usize]| -> Option<Vec<&Vec<scx_planar::Segment>>> {
            ix.iter()
                .map(|&i| pieces.get(*ring.from.get(i)?)?.get(*ring.at.get(i)?))
                .collect()
        };
        let whole: Vec<usize> = one.iter().chain(&other).copied().collect();
        let whole = crate::loops::chain_turning(segs(&whole)?, zone)?;
        let a = crate::loops::chain_turning(segs(&one)?, zone)?;
        let b = crate::loops::chain_turning(segs(&other)?, zone)?;
        Some(Read {
            turns: [whole, a, b],
            pieces: [one, other],
        })
    };
    // Pieces scx cannot read (a pcurve of another kind, a piece that does not close in uv
    // across a seam) are cut as before: the pin reads their uv trim curves where scx has no
    // segments, so leaving them would refuse what the pin cuts.
    let Some(Read {
        turns,
        pieces: [one, other],
    }) = read()
    else {
        return false;
    };
    // Read but not decided: the pin's `Unknown`, kept.
    if turns.contains(&Turning::Undecided) {
        return true;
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
        return !(a != outer && b != outer);
    }
    if a == b {
        return true;
    }
    ring.outer = if a == outer {
        one.first()
    } else {
        other.first()
    }
    .copied();
    false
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

    /// The uses that stop at `v`.
    fn passes(&self, v: VertexId, ends: &BTreeMap<EdgeId, [VertexId; 2]>) -> Vec<usize> {
        let stops = |u: &EdgeUse| {
            let (e, k) = end_of(u, false);
            ends.get(&e).and_then(|at| at.get(k)) == Some(&v)
        };
        self.uses
            .iter()
            .enumerate()
            .filter(|(_, u)| stops(u))
            .map(|(i, _)| i)
            .collect()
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
