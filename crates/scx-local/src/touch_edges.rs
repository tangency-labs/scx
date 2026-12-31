// Written for solidcorex. Apache-2.0.
//! An edge along which the body touches itself split into one edge for each side of the touch,
//! and such edges joined again (scx#1346): what [`crate::split_vertex_fans`] and
//! [`crate::join_vertex_fans`] do at a point, along an edge.
//!
//! Two blocks that touch along an edge share it, an edge of four faces, and its ends. An
//! operation on one block that reads what stands at such an end meets the other block's edges
//! there too.
//!
//! - [`split_touching_edge`]: the fins stand in radial order, material and void in turn between
//!   them. They are paired across the one or the other ([`TouchSide`]), each pair gets an edge of
//!   its own on the same curve, and the edge's ends are split by their fans of faces, as
//!   [`crate::split_vertex_fans`] splits them, but no face's loop is cut: an end where a face
//!   holds the sides together (the foot of two posts on one plate) stays one vertex, on both
//!   edges. Where the split parts a shell, each piece gets its own.
//!   The edge is left as it is where the two faces of a pair do not face one shell on their
//!   other side: a pair of its own would make one space of two. So it is where the two faces of
//!   a pair leave it the same way (the floor and the bore that touches it from above, on one
//!   side of the line): what lies between them closes to nothing at the edge.
//! - [`join_touching_edges`]: the inverse, after an operation that may have shortened or split
//!   the edges on either side. The edges lie on one curve; each is cut where another ends, and
//!   the pieces over one stretch become one edge, its fins in radial order
//!   ([`scx_brep::Draft::order_fins`]). A stretch only one side still has keeps its two faces.
//!
//! Neither changes any geometry.

use core::ops::Range;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Absent, Brep, Changes, Document, Draft, Edge, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity,
    FaceId, FaceRecord, FaceSide, Fin, Origin, ShellId, UseGeom, VertexId,
};
use scx_curve::{Curve, enclosure_units};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::Approach;

use crate::error::{LocalDefect, LocalError};
use crate::fans::FanRefusal;
use crate::part::{AtVertices, Pay, Ring, fans, halted, split_ends, write_ends};
use crate::remove::NoItems;
use crate::runs_on::Meter;

/// The sine of the angle up to which two faces leave an edge the same way.
const SAME_WAY: f64 = 1e-6;

/// What stays whole on each side of a touch along an edge when it is split.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TouchSide {
    /// The material: two blocks that touch come apart.
    Material,
    /// The space: two pockets that touch come apart.
    Void,
}

/// The body with an edge split along a touch.
#[derive(Debug, Clone)]
pub struct TouchSplit {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The edges the touch is now, one a side, the edge given first.
    pub edges: Vec<EdgeId>,
    /// The vertices made at the edge's ends.
    pub made: Vec<VertexId>,
}

/// Runs `f` on a budget of its own, whose work is noted however `f` ends: what it made, and the work.
fn paid<T>(
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Pay<'_>) -> Result<T, LocalError>,
) -> Result<(T, u64), LocalError> {
    let mut budget = cx.budget();
    let mut meter = Meter::new(&mut budget, cx.stop);
    let made = f(&mut |items| meter.spend(items));
    let used = budget.used();
    cx.scratch.note_charged(used);
    made.map(|made| (made, used))
}

/// The entities of `body` and the uses of its loops, paid for as they are counted: what an edit of
/// it, the sorting of its shells or its finish may read.
pub(crate) fn whole(body: &Brep, pay: &mut Pay<'_>) -> Result<usize, LocalError> {
    let mut n = body.edges().len() + body.vertices().len();
    pay(1)?;
    for block in blocks(body.face_slots()) {
        pay(block.len())?;
        for f in block.filter_map(|i| body.face(FaceId::from_raw(i))) {
            n += 1 + uses(f.record(), pay)?;
        }
    }
    Ok(n)
}

/// The items a walk reads from one payment, and poll of the stop, to the next.
const BLOCK: usize = 256;

/// The slots of a table in blocks of [`BLOCK`], each to be paid for before it is read: a slot left empty
/// is read as any other, and a body may have many more of them than entities.
pub(crate) fn blocks(slots: usize) -> impl Iterator<Item = Range<u32>> {
    let end = u32::try_from(slots).unwrap_or(u32::MAX);
    let block = move |from: u32| from..end.min(from.saturating_add(BLOCK as u32));
    (0..end).step_by(BLOCK).map(block)
}

/// The uses of a face's loops, the loops paid for as they are read.
fn uses(face: &FaceRecord, pay: &mut Pay<'_>) -> Result<usize, LocalError> {
    let mut n = 0;
    for loops in face.loops.chunks(BLOCK) {
        pay(loops.len())?;
        n += loops.iter().map(|l| l.uses.len()).sum::<usize>();
    }
    Ok(n)
}

/// `edge` of `body`, an edge of four faces or more, split into one for each pair of its fins
/// across `side` (module docs), built in `body.edit()`. `None` where it is left as it is: an edge
/// of two faces, or one whose sides do not come apart.
///
/// Every walk is paid for before it is made, and polls the stop; the work is in the report, and
/// noted in the scratch however the split ends.
///
/// # Errors
///
/// - [`LocalError::Stopped`]; the budget's exhaustion, of that kind.
/// - [`LocalDefect`]: a table run out of ids, or a split body that did not finish.
pub fn split_touching_edge(
    body: &Brep,
    edge: EdgeId,
    side: TouchSide,
    cx: &mut Cx<'_>,
) -> Result<Option<TouchSplit>, LocalError> {
    split_for(body, edge, (side, None), cx)
}

/// [`split_touching_edge`], where the pair of uses that holds `kept` keeps `edge` and every other
/// pair gets an edge made from it. Which pair keeps it otherwise hangs on the order the uses are held in.
///
/// A face that holds the sides together at an end of the edge (the plate two posts stand on) has its loop
/// cut in two there, as [`crate::split_vertex_fans`] cuts it, so that each side has a corner of its own.
/// `None` too where `kept` is no use of the edge.
///
/// # Errors
///
/// As [`split_touching_edge`].
pub fn split_touching_edge_keeping(
    body: &Brep,
    edge: EdgeId,
    side: TouchSide,
    kept: Fin,
    cx: &mut Cx<'_>,
) -> Result<Option<TouchSplit>, LocalError> {
    split_for(body, edge, (side, Some(kept)), cx)
}

fn split_for(
    body: &Brep,
    edge: EdgeId,
    how: (TouchSide, Option<Fin>),
    cx: &mut Cx<'_>,
) -> Result<Option<TouchSplit>, LocalError> {
    let doc = *cx.doc;
    let (made, work) = paid(cx, |pay| parted(body, edge, how, doc, pay))?;
    Ok(made.map(|p| TouchSplit {
        done: Done::new(p.body, p.changes, Report::empty(work)),
        edges: p.edges,
        made: p.made,
    }))
}

/// What [`parted`] made.
#[derive(Debug)]
struct Parted {
    body: Brep,
    changes: Changes,
    edges: Vec<EdgeId>,
    made: Vec<VertexId>,
}

/// [`split_touching_edge`] on the caller's `pay`, the pair of the use given keeping `edge`.
fn parted(
    body: &Brep,
    edge: EdgeId,
    (side, kept): (TouchSide, Option<Fin>),
    doc: Document,
    pay: &mut Pay<'_>,
) -> Result<Option<Parted>, LocalError> {
    pay(1)?;
    let Some(e) = body.edge(edge) else {
        return Ok(None);
    };
    let geom = e.geometry();
    if e.fins().len() < 4 || !matches!(geom.shape, EdgeShape::Curve { .. }) {
        return Ok(None);
    }
    // read below: their sectors, the shells beside a pair, and their ways off the edge
    pay(3 * e.fins().len())?;
    let fins: Vec<Fin> = e.fins().collect();
    let Some(mut pairs) = body.fins_across(&fins, side == TouchSide::Material) else {
        return Ok(None);
    };
    if let Some(kept) = kept {
        let Some(first) = pairs.iter().position(|p| p.contains(&kept)) else {
            return Ok(None);
        };
        pairs.rotate_left(first);
    }
    if !pairs.iter().all(|&[a, b]| closes(body, a, b)) || !opens(body, e, &pairs, pay)? {
        return Ok(None);
    }
    let all = whole(body, pay)?;
    pay(all)?;
    let mut draft = body.edit();
    let mut edges = Vec::with_capacity(pairs.len());
    // the edge each use is on, and the ends of every edge at the vertices
    let mut on: BTreeMap<(FaceId, EdgeId, bool), EdgeId> = BTreeMap::new();
    let mut ends: BTreeMap<EdgeId, [VertexId; 2]> = BTreeMap::new();
    for (i, pair) in pairs.into_iter().enumerate() {
        pay(1)?;
        let id = if i == 0 {
            edge
        } else {
            let mut piece = EdgeGeom::new(geom.shape.clone(), geom.ends);
            piece.accuracy.clone_from(&geom.accuracy);
            let id = draft.add_edge(piece).map_err(LocalDefect::Full)?;
            draft
                .derive(id, Origin::Edge(edge))
                .map_err(|_| absent(id))?;
            id
        };
        ends.insert(id, geom.ends);
        for fin in pair {
            on.insert((fin.face, edge, fin.sense == Sense::Forward), id);
        }
        edges.push(id);
    }
    let at: BTreeSet<VertexId> = geom.ends.into_iter().collect();
    let mut rings: BTreeMap<FaceId, Ring> = BTreeMap::new();
    // the uses of the faces read
    let mut turned = 0;
    for &v in &at {
        for e in body.vertex(v).ok_or_else(|| absent(v))?.edges() {
            pay(1 + e.fins().len())?;
            ends.entry(e.id()).or_insert_with(|| e.geometry().ends);
            for fin in e.fins() {
                if let std::collections::btree_map::Entry::Vacant(slot) = rings.entry(fin.face) {
                    let face = body.face(fin.face).ok_or_else(|| absent(fin.face))?;
                    let n = uses(face.record(), pay)?;
                    pay(n)?;
                    turned += n;
                    slot.insert(Ring::of(face.record(), fin.face, &on));
                }
            }
        }
    }
    let mut made = Vec::new();
    let stands = AtVertices::of(&ends, &rings, pay)?;
    for &v in &at {
        let Some(fans) = halted(fans(body, v, &stands, &mut rings, kept.is_some(), pay))? else {
            return Ok(None);
        };
        made.extend(split_ends(body, &mut draft, v, &fans, &mut ends)?);
    }
    pay(ends.len() + turned)?;
    write_ends(&mut draft, &ends).ok_or_else(|| absent(edge))?;
    for (&f, ring) in &rings {
        if ring.write(body, &mut draft, f).is_none() {
            return Ok(None);
        }
    }
    let shells: BTreeSet<ShellId> = fins
        .iter()
        .filter_map(|f| body.face(f.face))
        .flat_map(|f| f.record().sides)
        .collect();
    pay(all)?;
    draft.split_shells(&shells).map_err(|e| match e {
        scx_brep::OpenError::Full(x) => LocalDefect::Full(x),
        scx_brep::OpenError::Absent(x) => LocalDefect::Absent(x),
    })?;
    pay(all)?;
    let (body, changes) = draft
        .finish(&doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Some(Parted {
        body,
        changes,
        edges,
        made,
    }))
}

/// `edges` of `body`, on one curve, joined where they run over one stretch of it (module docs),
/// built in `body.edit()`. `None` where no two of them do.
///
/// Two ends are one place where the curve between them is proved no longer than the resolution's
/// zone, and so is a run of more, first to last. Ends that follow one another that closely over a
/// longer run, and an edge no longer than the zone, are refused: nothing says which is which. So are
/// ends of one place whose vertices are stored further apart than the zone and the kept one's accuracy
/// (far from the origin, a point's rounding is that large), and ends that their distance does not prove
/// apart where the curve has 64 knots or more between them, counting repetitions.
///
/// Every walk is paid for before it is made, and polls the stop; the work is in the report, and
/// noted in the scratch however the join ends.
///
/// # Errors
///
/// - [`FanRefusal::Curves`] (as [`crate::LocalRefusal::Fans`]) for edges not all on one curve.
/// - [`FanRefusal::ShareEdge`] where two ends to be joined bound one edge.
/// - [`FanRefusal::Order`] where the faces' order about the joined edge, or the ends' along the
///   curve, is not proved, or parts two spaces the join would make one.
/// - [`LocalError::Stopped`]; the budget's exhaustion, of that kind; [`LocalDefect`]: a cut not
///   made, or a joined body that did not finish.
pub fn join_touching_edges(
    body: &Brep,
    edges: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<NoItems>>, LocalError> {
    let doc = *cx.doc;
    let (made, work) = paid(cx, |pay| joined(body, edges, doc, pay))?;
    Ok(made.map(|(body, changes)| Done::new(body, changes, Report::empty(work))))
}

/// [`join_touching_edges`] on the caller's `pay`.
fn joined(
    body: &Brep,
    edges: &[EdgeId],
    doc: Document,
    pay: &mut Pay<'_>,
) -> Result<Option<(Brep, Changes)>, LocalError> {
    pay(1 + edges.len())?;
    let zone = body.resolution().zone().mm();
    let mut spans: Vec<(EdgeId, Extent1d)> = Vec::new();
    let mut on: Option<&Curve> = None;
    for &e in edges.iter().collect::<BTreeSet<_>>() {
        let EdgeShape::Curve { curve, interval } =
            &body.edge(e).ok_or_else(|| absent(e))?.geometry().shape
        else {
            return Err(FanRefusal::Curves.into());
        };
        if !same_curve(on.get_or_insert(curve), curve, pay)? {
            return Err(FanRefusal::Curves.into());
        }
        spans.push((e, *interval));
    }
    let Some(curve) = on.filter(|_| spans.len() > 1) else {
        return Ok(None);
    };
    let intervals: Vec<Extent1d> = spans.iter().map(|s| s.1).collect();
    let marks = marks(curve, &intervals, zone, pay)?;
    let all = whole(body, pay)?;
    pay(all)?;
    let mut draft = body.edit();
    // the edges over each stretch from a mark to the next, and the vertices at each mark
    let mut over: Vec<Vec<EdgeId>> = vec![Vec::new(); marks.at.len()];
    let mut at: Vec<BTreeSet<VertexId>> = vec![BTreeSet::new(); marks.at.len()];
    let mut added: Vec<EdgeId> = Vec::new();
    for (&(e, _), &[from, to]) in spans.iter().zip(&marks.of) {
        let cuts = marks.at.get(from + 1..to).ok_or(FanRefusal::Order)?;
        pay(1)?;
        if !cuts.is_empty() {
            // a cut writes the loops of the edge's faces again
            let mut held = 0;
            for f in draft.edge(e).ok_or_else(|| absent(e))?.fins() {
                if let Some(x) = draft.face(f.face) {
                    held += uses(x.record(), pay)?;
                }
            }
            pay(held + 4 * cuts.len())?;
        }
        let made = draft
            .split_edge_at(e, cuts)
            .map_err(|_| LocalDefect::Absent(Absent { entity: e.into() }))?;
        // a piece for every stretch from `from` to `to`, no more and no fewer
        if made.len() != cuts.len() {
            return Err(FanRefusal::Order.into());
        }
        added.extend(made.iter().map(|&(_, piece)| piece));
        let pieces = core::iter::once(e).chain(made.iter().map(|&(_, piece)| piece));
        for (k, piece) in (from..to).zip(pieces) {
            let ends = draft
                .edge(piece)
                .ok_or_else(|| absent(piece))?
                .geometry()
                .ends;
            if let Some(on) = over.get_mut(k) {
                on.push(piece);
            }
            for (k, v) in [(k, ends[0]), (k + 1, ends[1])] {
                if let Some(at) = at.get_mut(k) {
                    at.insert(v);
                }
            }
        }
    }
    // only the ends of a stretch that is joined are one vertex
    pay(marks.at.len())?;
    let joined: Vec<(usize, Vec<EdgeId>)> = (over.into_iter().enumerate())
        .filter(|(_, on)| on.len() > 1)
        .collect();
    if joined.is_empty() {
        return Ok(None);
    }
    let marks: BTreeSet<usize> = joined.iter().flat_map(|&(k, _)| [k, k + 1]).collect();
    let mut star: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &k in &marks {
        for &v in at.get(k).into_iter().flatten() {
            pay(1)?;
            star.insert(v, Vec::new());
        }
    }
    stars(&draft, body.edge_slots(), &added, &mut star, pay)?;
    let mut to: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    for k in marks {
        // a closed curve's two ends are two marks at one vertex
        let mut all = BTreeSet::new();
        for &v in at.get(k).into_iter().flatten() {
            all.insert(root(v, &to, pay)?);
        }
        let mut all = all.into_iter();
        let Some(kept) = all.next() else { continue };
        for gone in all {
            pay(1)?;
            if !holds(&draft, kept, gone, zone).ok_or_else(|| absent(gone))? {
                return Err(FanRefusal::Order.into());
            }
            join_vertices(&mut draft, gone, kept, &mut star, pay)?;
            to.insert(gone, kept);
        }
    }
    let on: Vec<Vec<EdgeId>> = joined.into_iter().map(|(_, on)| on).collect();
    join_edges(&mut draft, &on, pay)?;
    for &kept in on.iter().filter_map(|on| on.first()) {
        pay(draft.edge(kept).map_or(1, |e| 1 + e.fins().len()))?;
        draft
            .order_fins(kept, zone)
            .map_err(|_| FanRefusal::Order)?;
    }
    one_shell(&mut draft, body.face_slots(), &on, pay)?;
    pay(all)?;
    let made = draft
        .finish(&doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Some(made))
}

/// The edges at each vertex `star` names, from one walk: a draft keeps none. They are looked for in the
/// first `slots` of `draft`'s, those of the body it was made from, and among the `added` since.
fn stars(
    draft: &Draft,
    slots: usize,
    added: &[EdgeId],
    star: &mut BTreeMap<VertexId, Vec<EdgeId>>,
    pay: &mut Pay<'_>,
) -> Result<(), LocalError> {
    let mut read = |e: EdgeId| {
        let Some(e) = draft.edge(e) else { return };
        let [from, to] = e.geometry().ends;
        for v in [Some(from), Some(to).filter(|&to| to != from)] {
            if let Some(star) = v.and_then(|v| star.get_mut(&v)) {
                star.push(e.id());
            }
        }
    };
    for block in blocks(slots) {
        pay(block.len())?;
        block.map(EdgeId::from_raw).for_each(&mut read);
    }
    for block in added.chunks(BLOCK) {
        pay(block.len())?;
        block.iter().copied().for_each(&mut read);
    }
    Ok(())
}

/// The places along a curve where edges on it start and stop.
#[derive(Debug, PartialEq)]
struct Marks {
    /// The parameter of each, ascending: the first of those that are one place.
    at: Vec<f64>,
    /// The places each edge starts and stops at, the first before the second.
    of: Vec<[usize; 2]>,
}

/// The [`Marks`] of the edges over `spans` of `curve`.
///
/// # Errors
///
/// [`FanRefusal::Order`] where parameters follow one another within the `zone` over a run that is
/// longer, an edge starts and stops at one place, or the length between two is not decided.
fn marks(
    curve: &Curve,
    spans: &[Extent1d],
    zone: f64,
    pay: &mut Pay<'_>,
) -> Result<Marks, LocalError> {
    let n = 2 * spans.len();
    pay(n.saturating_mul(n.max(1).ilog2() as usize + 1))?;
    // each end with the edge it is of
    let mut all: Vec<(f64, usize, usize)> = (spans.iter().enumerate())
        .flat_map(|(i, s)| [(s.min(), i, 0), (s.max(), i, 1)])
        .collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
    let mut at: Vec<f64> = Vec::new();
    let mut of = vec![[0; 2]; spans.len()];
    let mut before: Option<f64> = None;
    for (t, i, k) in all {
        match (before, at.last()) {
            (Some(b), Some(&first)) if one_place(curve, [b, t], zone, pay)? => {
                if first < b && !one_place(curve, [first, t], zone, pay)? {
                    return Err(FanRefusal::Order.into());
                }
            }
            _ => at.push(t),
        }
        before = Some(t);
        if let Some(slot) = of.get_mut(i).and_then(|of| of.get_mut(k)) {
            *slot = at.len() - 1;
        }
    }
    if of.iter().any(|[from, to]| from >= to) {
        return Err(FanRefusal::Order.into());
    }
    Ok(Marks { at, of })
}

/// The pieces a length may be read in before it is not decided.
const PIECES: usize = 64;

/// Whether `curve` from `a` to `b` is no longer than `zone`: a curve that comes back to where it
/// was is not. Both answers are proved: longer by the enclosures of the two points, or either by the
/// length. An undecided length is an error ([`FanRefusal::Order`]), and so are [`PIECES`] interior knots or
/// more, counting repetitions, where the two points do not prove it: they are counted and not read.
fn one_place(
    curve: &Curve,
    [a, b]: [f64; 2],
    zone: f64,
    pay: &mut Pay<'_>,
) -> Result<bool, LocalError> {
    let each = usize::try_from(enclosure_units(curve)).unwrap_or(usize::MAX);
    pay(each.saturating_mul(2))?;
    let Some(range) = Extent1d::new(a, b).filter(|_| a < b) else {
        return Ok(true);
    };
    if apart(curve, [a, b]) > zone {
        return Ok(false);
    }
    if let Curve::Nurbs(n) = curve {
        let knots = n.knots();
        let from = knots.partition_point(|&t| t <= a);
        if knots.partition_point(|&t| t < b).saturating_sub(from) >= PIECES {
            return Err(FanRefusal::Order.into());
        }
    }
    pay(PIECES)?;
    match curve.length_at_most(range, zone, PIECES) {
        Ok(Some(within)) => Ok(within),
        Ok(None) | Err(_) => Err(FanRefusal::Order.into()),
    }
}

/// A proved lower bound of the distance between two points of `curve`; 0 where they have no finite
/// enclosure.
fn apart(curve: &Curve, at: [f64; 2]) -> f64 {
    let [p, q] = at.map(|t| curve.point_over(Ivl::from(t)));
    let far = ((p.x - q.x).square() + (p.y - q.y).square() + (p.z - q.z).square()).sqrt();
    if far.lo.is_finite() { far.lo } else { 0.0 }
}

/// Whether two edges' curves are one: the holder they share, or every number of theirs, paid for in
/// blocks of [`BLOCK`] before they are read.
fn same_curve(a: &Curve, b: &Curve, pay: &mut Pay<'_>) -> Result<bool, LocalError> {
    pay(1)?;
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (a, b) else {
        return Ok(a == b);
    };
    if Arc::ptr_eq(a, b) {
        return Ok(true);
    }
    Ok(a.degree() == b.degree()
        && same(a.knots(), b.knots(), pay)?
        && same(a.points(), b.points(), pay)?
        && same_of(a.weights(), b.weights(), pay)?
        && same_of(a.weighted_points(), b.weighted_points(), pay)?)
}

/// [`same`] of two lists a curve may not have.
fn same_of<T: PartialEq>(
    a: Option<&[T]>,
    b: Option<&[T]>,
    pay: &mut Pay<'_>,
) -> Result<bool, LocalError> {
    match (a, b) {
        (Some(a), Some(b)) => same(a, b, pay),
        (a, b) => Ok(a.is_none() && b.is_none()),
    }
}

/// Whether two lists are equal, paid for in blocks of [`BLOCK`] before they are read.
fn same<T: PartialEq>(a: &[T], b: &[T], pay: &mut Pay<'_>) -> Result<bool, LocalError> {
    if a.len() != b.len() {
        return Ok(false);
    }
    for (a, b) in a.chunks(BLOCK).zip(b.chunks(BLOCK)) {
        pay(a.len())?;
        if a != b {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `gone` stands within the `zone` of `kept`, or within its recorded accuracy: what ends at the
/// one may end at the other. `None` where one is not in the draft.
fn holds(draft: &Draft, kept: VertexId, gone: VertexId, zone: f64) -> Option<bool> {
    let (kept, gone) = (draft.vertex(kept)?, draft.vertex(gone)?);
    let reach = kept.accuracy().map_or(0.0, |r| r.acc.length().mm());
    Some(kept.point().distance(gone.point()) <= reach.max(zone))
}

/// What `id` became by the merges `to`, each of which names what it was merged into.
fn root<I: Copy + Ord>(mut id: I, to: &BTreeMap<I, I>, pay: &mut Pay<'_>) -> Result<I, LocalError> {
    pay(1)?;
    while let Some(&next) = to.get(&id) {
        pay(1)?;
        id = next;
    }
    Ok(id)
}

/// Moves the edge ends at `gone` onto `kept` and merges the two, and the edges that `star` has at them.
fn join_vertices(
    draft: &mut Draft,
    gone: VertexId,
    kept: VertexId,
    star: &mut BTreeMap<VertexId, Vec<EdgeId>>,
    pay: &mut Pay<'_>,
) -> Result<(), LocalError> {
    let moved = star.remove(&gone).unwrap_or_default();
    let mut at: Vec<(EdgeId, [VertexId; 2])> = Vec::new();
    for &e in &moved {
        pay(1)?;
        at.push((e, draft.edge(e).ok_or_else(|| absent(e))?.geometry().ends));
    }
    if at.iter().any(|(_, ends)| ends.contains(&kept)) {
        return Err(FanRefusal::ShareEdge.into());
    }
    for (e, ends) in at {
        draft.edge_mut(e).ok_or_else(|| absent(e))?.ends =
            ends.map(|v| if v == gone { kept } else { v });
    }
    star.entry(kept).or_default().extend(moved);
    draft.merge_vertex(gone, kept).ok_or_else(|| absent(gone))?;
    Ok(())
}

/// Moves the uses of the edges over each stretch of `on` onto the first of them and merges them
/// into it, every face written once. The kept edge records the larger accuracy.
fn join_edges(draft: &mut Draft, on: &[Vec<EdgeId>], pay: &mut Pay<'_>) -> Result<(), LocalError> {
    // the edge each gone one becomes, over its stretch, and the faces on any of them
    let mut into: BTreeMap<EdgeId, (EdgeId, Extent1d)> = BTreeMap::new();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    let reach = |r: &scx_num::cert::Recorded| r.acc.length().mm();
    for on in on {
        let Some((&kept, rest)) = on.split_first() else {
            continue;
        };
        for &gone in rest {
            let lost = {
                let e = draft.edge(gone).ok_or_else(|| absent(gone))?;
                pay(1 + e.fins().len())?;
                faces.extend(e.fins().map(|f| f.face));
                e.geometry().accuracy.clone()
            };
            let geom = draft.edge_mut(kept).ok_or_else(|| absent(kept))?;
            let EdgeShape::Curve { interval: span, .. } = geom.shape else {
                return Err(FanRefusal::Curves.into());
            };
            if let Some(r) = lost
                && geom
                    .accuracy
                    .as_deref()
                    .is_none_or(|k| reach(k) < reach(&r))
            {
                geom.accuracy = Some(r);
            }
            into.insert(gone, (kept, span));
        }
    }
    for f in faces {
        let held = match draft.face(f) {
            Some(x) => uses(x.record(), pay)?,
            None => 0,
        };
        pay(1 + held)?;
        draft
            .edit_face(f, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                    if let Some(&(kept, span)) = into.get(&u.edge) {
                        u.edge = kept;
                        if let UseGeom::Pcurve { interval, .. } = &mut u.geom {
                            *interval = span;
                        }
                    }
                }
            })
            .ok_or_else(|| absent(f))?;
    }
    for (gone, (kept, _)) in into {
        pay(1)?;
        draft.merge_edge(gone, kept).ok_or_else(|| absent(gone))?;
    }
    Ok(())
}

/// Makes the shells that meet between two neighbouring fins of the first edge of each stretch of
/// `on` one: the shells of two sides that stood apart and touch again. The body's faces, in its `slots`,
/// are walked once, and only where two shells meet.
fn one_shell(
    draft: &mut Draft,
    slots: usize,
    on: &[Vec<EdgeId>],
    pay: &mut Pay<'_>,
) -> Result<(), LocalError> {
    let mut to: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    for &edge in on.iter().filter_map(|on| on.first()) {
        let e = draft.edge(edge).ok_or_else(|| absent(edge))?;
        pay(e.fins().len())?;
        let fins: Vec<Fin> = e.fins().collect();
        for (a, b) in fins.iter().zip(fins.iter().cycle().skip(1)) {
            let side = |f: FaceId, s: FaceSide| {
                let record = draft.face(f)?.record();
                Some(record.side(s))
            };
            let (Some(kept), Some(gone)) = (
                side(a.face, after(a.sense)),
                side(b.face, after(b.sense).other()),
            ) else {
                return Err(absent(edge).into());
            };
            let (kept, gone) = (root(kept, &to, pay)?, root(gone, &to, pay)?);
            if kept == gone {
                continue;
            }
            let region = |s: ShellId| draft.shell(s).map(|s| s.record().region);
            if region(kept) != region(gone) {
                return Err(FanRefusal::Order.into());
            }
            to.insert(gone, kept);
        }
    }
    if to.is_empty() {
        return Ok(());
    }
    let mut faces: Vec<FaceId> = Vec::new();
    for block in blocks(slots) {
        pay(block.len())?;
        for f in block.filter_map(|i| draft.face(FaceId::from_raw(i))) {
            if f.record().sides.iter().any(|s| to.contains_key(s)) {
                faces.push(f.id());
            }
        }
    }
    for f in faces {
        for s in &mut draft.face_mut(f).ok_or_else(|| absent(f))?.sides {
            *s = root(*s, &to, pay)?;
        }
    }
    for &gone in to.keys() {
        let kept = root(gone, &to, pay)?;
        let was = draft.remove_shell(gone).ok_or_else(|| absent(gone))?;
        pay(was.wires.len() + was.lone_vertices.len())?;
        let now = draft.shell_mut(kept).ok_or_else(|| absent(kept))?;
        now.wires.extend(was.wires);
        now.lone_vertices.extend(was.lone_vertices);
    }
    Ok(())
}

/// Whether `a` and `b`, a pair with one sector between them, face one shell on their other side
/// too, as the two faces of an edge do.
fn closes(body: &Brep, a: Fin, b: Fin) -> bool {
    let side = |f: Fin, s: FaceSide| body.face(f.face).map(|x| x.record().side(s));
    side(b, after(b.sense)) == side(a, after(a.sense).other())
}

/// Whether the two faces of each of `pairs` leave `edge` two ways. A face not read is taken not to.
///
/// Read at the edge's middle alone: faces that leave it one way there and two ways elsewhere keep
/// the edge whole, and faces that close on each other only away from the middle are not seen.
///
/// The outlines searched for the edge's uses are paid for loop by loop.
fn opens(
    body: &Brep,
    edge: Edge<'_>,
    pairs: &[[Fin; 2]],
    pay: &mut Pay<'_>,
) -> Result<bool, LocalError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(false);
    };
    let at = interval.mid();
    let Some(along) = curve.tangent_dir(at, Approach::Above) else {
        return Ok(false);
    };
    for &[a, b] in pairs {
        let mut ways = [None; 2];
        for (way, fin) in ways.iter_mut().zip([a, b]) {
            *way = way_off(body, edge.id(), fin, (at, along.as_vec()), pay)?;
        }
        let [Some(a), Some(b)] = ways else {
            return Ok(false);
        };
        if a.dot(b) > 0.0 && a.cross(b).length() <= SAME_WAY {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The way the face of `fin` leaves `edge` at its place `at`, where the edge runs `along`. `None` where
/// it is not read.
fn way_off(
    body: &Brep,
    edge: EdgeId,
    fin: Fin,
    (at, along): (f64, Vec3),
    pay: &mut Pay<'_>,
) -> Result<Option<Vec3>, LocalError> {
    let Some(face) = body.face(fin.face) else {
        return Ok(None);
    };
    for l in &face.record().loops {
        pay(1 + l.uses.len())?;
        let of = |u: &&EdgeUse| u.edge == edge && u.sense == fin.sense;
        let Some(u) = l.uses.iter().find(of) else {
            continue;
        };
        let UseGeom::Pcurve { curve: on, .. } = &u.geom else {
            return Ok(None);
        };
        let up = face.surface().normal(on.point(at), [Approach::Above; 2]);
        let way = up.and_then(|up| (up.as_vec().cross(along) * u.sense.sign()).normalized());
        return Ok(way.map(UnitVec3::as_vec));
    }
    Ok(None)
}

/// The side of its face a fin's sector is on, turning counter-clockwise about the edge.
const fn after(sense: Sense) -> FaceSide {
    match sense {
        Sense::Forward => FaceSide::Front,
        Sense::Reversed => FaceSide::Back,
    }
}

/// The entity a draft or body read does not hold.
fn absent(entity: impl Into<Entity>) -> LocalDefect {
    LocalDefect::Absent(Absent {
        entity: entity.into(),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::EntityKind;
    use scx_brep::op::PlainCx;
    use scx_curve::Line;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;
    use crate::error::LocalRefusal;

    const ZONE: f64 = 1e-5;

    #[allow(clippy::unnecessary_wraps)] // the shape `Pay` asks
    fn free(_: usize) -> Result<(), LocalError> {
        Ok(())
    }

    fn over(ends: &[[f64; 2]]) -> Vec<Extent1d> {
        (ends.iter())
            .map(|&[a, b]| Extent1d::new(a, b).unwrap())
            .collect()
    }

    /// The marks of `ends` on a line a unit of which is `unit` mm long.
    fn on_line(ends: &[[f64; 2]], unit: f64) -> Result<Marks, LocalError> {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X * unit).unwrap());
        marks(&line, &over(ends), ZONE, &mut free)
    }

    /// The scalar cubic of the given poles, along x.
    fn cubic(poles: [f64; 4]) -> Curve {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = poles.map(|x| [x, 0.0, 0.0]).to_vec();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn not_proved<T: core::fmt::Debug>(got: Result<T, LocalError>) {
        let want = LocalError::Refused(LocalRefusal::Fans(FanRefusal::Order));
        assert_eq!(got.unwrap_err(), want);
    }

    #[test]
    fn an_end_keeps_the_place_it_was_sorted_into() {
        // 5e-6 apart, one place: the end past it is not taken for another
        let got = on_line(&[[0.0, 1.0], [0.0, 0.25], [0.250_005, 1.0]], 1.0).unwrap();
        assert_eq!(got.at, [0.0, 0.25, 1.0]);
        assert_eq!(got.of, [[0, 2], [0, 1], [1, 2]]);
        // 2e-5 apart, two
        let got = on_line(&[[0.0, 1.0], [0.0, 0.25], [0.250_02, 1.0]], 1.0).unwrap();
        assert_eq!(got.of, [[0, 3], [0, 1], [2, 3]]);
    }

    #[test]
    fn a_run_longer_than_the_zone_and_an_edge_within_it_are_not_told_apart() {
        // each within the zone of the next, the last not of the first
        not_proved(on_line(
            &[[0.0, 0.25], [0.250_009, 1.0], [0.250_011, 1.0]],
            1.0,
        ));
        not_proved(on_line(&[[0.0, 1.0], [0.5, 0.500_005]], 1.0));
    }

    #[test]
    fn places_are_told_apart_in_mm_not_in_the_parameter() {
        // a unit of 0.001 mm: 0.009 of it is within the zone, 0.02 is not
        let got = on_line(&[[0.0, 1.0], [0.0, 0.25], [0.259, 1.0]], 1e-3).unwrap();
        assert_eq!(got.of, [[0, 2], [0, 1], [1, 2]]);
        let got = on_line(&[[0.0, 1.0], [0.0, 0.25], [0.27, 1.0]], 1e-3).unwrap();
        assert_eq!(got.of, [[0, 3], [0, 1], [2, 3]]);
        // one of 1000 mm: 5e-6 of it is 0.005 mm
        let got = on_line(&[[0.0, 1.0], [0.0, 0.25], [0.250_005, 1.0]], 1e3).unwrap();
        assert_eq!(got.of, [[0, 3], [0, 1], [2, 3]]);
    }

    #[test]
    fn a_curve_that_comes_back_is_not_one_place() {
        // both ends and the middle at 0, and 0.28125 away a quarter along
        let back = cubic([0.0, 1.0, -1.0, 0.0]);
        for t in [0.0, 0.5, 1.0] {
            assert!(back.point(t).distance(Point3::ORIGIN) < 1e-15);
        }
        assert!((back.point(0.25).x - 0.281_25).abs() < 1e-15);
        let got = marks(&back, &over(&[[0.0, 1.0], [0.0, 0.5]]), ZONE, &mut free).unwrap();
        assert_eq!(got.of, [[0, 2], [0, 1]]);
        // the same curve, small enough to be within the zone everywhere
        let small = cubic([0.0, 1e-6, -1e-6, 0.0]);
        not_proved(marks(&small, &over(&[[0.0, 1.0]]), ZONE, &mut free));
    }

    /// A line of `spans` spans from 0 to `long` along x, with the pole before the last `off` across.
    fn polyline(spans: usize, long: f64, off: f64) -> Curve {
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(|k| k as f64 / spans as f64));
        knots.push(1.0);
        let mut points: Vec<[f64; 3]> = (0..=spans)
            .map(|k| [long * k as f64 / spans as f64, 0.0, 0.0])
            .collect();
        points[spans - 1][1] = off;
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// What `f` pays in all, and at the most at once.
    fn bill<T>(f: impl FnOnce(&mut Pay<'_>) -> T) -> (T, usize, usize) {
        let (mut sum, mut most) = (0, 0);
        let got = f(&mut |n| {
            sum += n;
            most = most.max(n);
            Ok(())
        });
        (got, sum, most)
    }

    #[test]
    fn two_curves_are_compared_in_paid_blocks() {
        for spans in [8, 4096, 65_536] {
            let one = polyline(spans, 1.0, 0.0);
            let (got, sum, _) = bill(|pay| same_curve(&one, &one.clone(), pay));
            assert_eq!((got.unwrap(), sum), (true, 1), "a shared holder");
            // equal, every knot and pole is paid for; a miss at the last pole but one may leave out the
            // block after it, which is of one pole
            for (off, want) in [(0.0, true), (1e-12, false)] {
                let two = polyline(spans, 1.0, off);
                let (got, sum, most) = bill(|pay| same_curve(&one, &two, pay));
                assert_eq!(got.unwrap(), want);
                let all = 1 + (spans + 3) + (spans + 1);
                assert!(sum == all || (!want && sum == all - 1), "{sum} of {all}");
                assert!(most <= BLOCK, "{most}");
            }
        }
    }

    #[test]
    fn a_dense_curve_is_measured_only_where_its_spans_are_few() {
        // 5e-6 long: within the zone, but only 8 spans are read
        let range = [0.0, 1.0];
        let read = |spans, long| {
            let c = polyline(spans, long, 0.0);
            let (got, sum, _) = bill(|pay| one_place(&c, range, ZONE, pay));
            (got, sum)
        };
        let (got, sum) = read(8, 5e-6);
        assert_eq!((got.unwrap(), sum), (true, 2 + PIECES));
        for spans in [4096, 16_384] {
            let (got, sum) = read(spans, 5e-6);
            not_proved(got);
            assert_eq!(sum, 2);
            // a long one is told by its ends, however dense
            let (got, sum) = read(spans, 1.0);
            assert_eq!((got.unwrap(), sum), (false, 2));
        }
    }

    /// Two unit blocks that share the line `x = y = 1`, and that edge.
    fn two_blocks() -> (Brep, EdgeId) {
        let doc = Document::default();
        let block = |x: f64| {
            let at = Frame::new(Point3::new(x, x, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [Length::from_mm(1.0); 3], &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let mut plain = PlainCx::new();
        let body = boolean(
            &block(0.0),
            &block(1.0),
            BooleanOp::Union,
            &mut plain.cx(&doc),
        )
        .unwrap()
        .body;
        let line = body.edges().find(|e| e.fins().len() == 4).unwrap().id();
        (body, line)
    }

    /// `f` asked with a stop that comes before each of its payments in turn: every one of them ends
    /// it, and nothing is made. What it makes unstopped is given back.
    fn stopped_everywhere<T>(f: impl Fn(&mut Pay<'_>) -> Result<Option<T>, LocalError>) -> T {
        let mut asked = 0;
        let made = f(&mut |_| {
            asked += 1;
            Ok(())
        });
        assert!(asked > 10, "{asked}");
        for k in 0..asked {
            let mut left = k;
            let got = f(&mut |_| {
                if left == 0 {
                    return Err(LocalError::Stopped);
                }
                left -= 1;
                Ok(())
            });
            assert!(matches!(got, Err(LocalError::Stopped)), "{k} of {asked}");
        }
        made.unwrap().unwrap()
    }

    /// `body` with `holes` empty slots of each kind after its own.
    fn sparse(body: &Brep, holes: u32) -> Brep {
        let mut draft = body.edit();
        for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
            draft.skip(kind, holes).unwrap();
        }
        draft.finish(&Document::default()).unwrap().0
    }

    /// `f`, a walk that ends in `holes` empty slots: what it pays, a block at a time; a grant one short of
    /// it, and a stop at the last block or halfway through them, end it.
    fn paid_through_holes(
        holes: u32,
        slots: usize,
        f: impl Fn(&mut Pay<'_>) -> Result<(), LocalError>,
    ) {
        let mut asked: Vec<usize> = Vec::new();
        let got = f(&mut |n| {
            asked.push(n);
            Ok(())
        });
        assert!(got.is_ok());
        assert!(asked.iter().all(|&n| n <= BLOCK), "{holes}: {asked:?}");
        let all: usize = asked.iter().sum();
        assert!(all >= slots, "{holes}: {all} for {slots}");
        for last in [asked.len() - 1, asked.len() / 2] {
            let mut left = last;
            let got = f(&mut |_| {
                let on = left > 0;
                left = left.saturating_sub(1);
                on.then_some(()).ok_or(LocalError::Stopped)
            });
            assert!(matches!(got, Err(LocalError::Stopped)), "{holes}");
        }
        let mut budget = scx_num::budget::Budget::new(all as u64 - 1);
        let stop = scx_num::budget::Stop::new();
        let mut meter = Meter::new(&mut budget, &stop);
        let short = f(&mut |n| meter.spend(n));
        let kind = short.unwrap_err().kind();
        assert_eq!(kind, scx_num::error::ErrorKind::Exhausted, "{holes}");
    }

    #[test]
    fn the_empty_slots_of_a_sparse_body_are_paid_for_before_they_are_read() {
        let dense = two_blocks().0;
        for holes in [0, 8192, 65_536] {
            let body = sparse(&dense, holes);
            assert_eq!(body.edges().len(), dense.edges().len());
            assert_eq!(body.edge_slots(), dense.edge_slots() + holes as usize);
            let n = whole(&body, &mut free).unwrap();
            assert_eq!(n, whole(&dense, &mut free).unwrap());
            paid_through_holes(holes, body.face_slots(), |pay| whole(&body, pay).map(drop));

            // no edge at a vertex the body has not, and one cut since the edit found with the others
            let mut draft = body.edit();
            let e = body.edges().next().unwrap();
            let EdgeShape::Curve { interval, .. } = e.shape() else {
                panic!("a line");
            };
            let made = draft.split_edge_at(e.id(), &[interval.mid()]).unwrap();
            let added: Vec<EdgeId> = made.iter().map(|m| m.1).collect();
            let slots = body.edge_slots();
            let none = VertexId::from_raw(u32::MAX);
            paid_through_holes(holes, slots + 1, |pay| {
                let mut star = BTreeMap::from([(none, Vec::new())]);
                let got = stars(&draft, slots, &added, &mut star, pay);
                assert!(star[&none].is_empty());
                got
            });
            let ends = draft.edge(added[0]).unwrap().geometry().ends;
            let mut star: BTreeMap<_, _> = ends.map(|v| (v, Vec::new())).into();
            stars(&draft, slots, &added, &mut star, &mut free).unwrap();
            for (&v, star) in &star {
                let want: Vec<EdgeId> = (draft.vertex(v).unwrap().edges()).map(Edge::id).collect();
                assert_eq!(*star, want, "{holes}");
            }
        }
    }

    /// The split and the join of a sparse body, stopped at every payment: those for the holes too.
    #[test]
    fn a_sparse_body_is_split_and_joined_as_a_dense_one() {
        let (dense, line) = two_blocks();
        let body = sparse(&dense, 8192);
        let doc = Document::default();
        let split =
            stopped_everywhere(|pay| parted(&body, line, (TouchSide::Material, None), doc, pay));
        let (back, _) = stopped_everywhere(|pay| joined(&split.body, &split.edges, doc, pay));
        assert_eq!(back.edges().len(), dense.edges().len());
        assert_eq!(back.vertices().len(), dense.vertices().len());
    }

    #[test]
    fn a_stop_at_any_payment_ends_the_split_and_the_join() {
        let (body, line) = two_blocks();
        let doc = Document::default();
        let split =
            stopped_everywhere(|pay| parted(&body, line, (TouchSide::Material, None), doc, pay));
        let (back, _) = stopped_everywhere(|pay| joined(&split.body, &split.edges, doc, pay));
        assert_eq!(back.edges().len(), body.edges().len());
    }
}
