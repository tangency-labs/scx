// Written for solidcorex. Apache-2.0.
//! A blend that takes everything a boss, a post or a peg stands on (row `PF8065`), refused by name
//! ([`KeepError::SupportTaken`]).
//!
//! A blend takes a corner off a solid or fills one; but for a cavity it opens (below) it does not part the
//! solid. Where it takes the whole
//! of what a feature stands on, though, the feature is left as a piece of its own beside the part. The
//! pin counts the solids of a strip's blend and refuses it so (`ChamferUnderBoss`, or as too large).
//!
//! **What is asked.** Each solid of the result is a piece of a solid of the body given, and no two are
//! pieces of one. Which it can be of is read from its record: a face that kept its id is that face and
//! what a merge joined to it, a new one is of its origins, and the solid it is of is in all of them.
//! Where that leaves several, the vertices the piece kept are asked in turn until one is left: they break a
//! tie, and are not held against what the faces told or against each other after that. The blend is refused where the pieces cannot
//! each have a solid of their own (a matching): two pieces of one solid came apart, whatever became of
//! the others and however many solids there are.
//!
//! **A cavity opened** (row `PF12823`). A blend wide enough to break into a cavity, closed or open at a
//! side, all the way round what lies over it leaves that, the lid, as a solid of its own. That is the blend
//! asked for, and it is built. The two are told apart by the side of the blend a piece is on. A lid was
//! joined through the cavity's walls, which the blend cut across: it and the rest are both behind the blend,
//! and the face made along one picked edge has a part on each. A feature that stood on what was taken is
//! before it: it has nothing of that face. So pieces that share a picked edge's blend are read as one
//! ([`Piece::behind`]). A blend of the feature's own rim is on the feature alone and joins it to nothing.
//!
//! Undecided is a piece with a blend that no other piece shares, of an edge between it and another piece: one
//! of the edge's faces is not on it and is on the other. So is each part of a neck cut from two sides by the
//! blends of two edges. Two such pieces of one solid are read as behind the blend and built. The blend of a
//! concave edge, which fills, tells nothing.
//!
//! **What is not told.** A piece whose record names no solid, or solids that contradict each other, can
//! be of any: it only counts against how many there are. So where one solid came apart, another went, and
//! the record leaves both pieces open, that is not seen. No point or volume is read.
//!
//! Solids that were loose before, and one of them that the blend does not reach, each hold their own
//! faces alone and are not concerned; nor is a feature still held elsewhere, being one solid with
//! the part.
//!
//! perf: PF8065: a result of one solid has its regions counted and no more; one of several has each of its
//! faces' sides and origins read once, and the vertices of the pieces that these leave open.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeId, Face, FaceId, FaceSide, Origin, RegionId, VertexId};
use scx_num::budget::{Budget, Stop};

use crate::error::PlanError;
use crate::keep_features::KeepError;
use crate::past_wall::{Pay, pay_blocks};
use crate::plan::{Bend, Character, character};
use crate::{BlendAsk, Blended, InsertError};

/// The most regions a body is read for its solids with nothing paid: a few, so that a blend of one solid
/// costs nothing here.
const FEW: usize = 8;

/// The size, in mm, a picked edge's fold is read at: a pick is sharp, only its side is asked.
const SCALE: f64 = 1.0;

/// The solids of the body given that a piece can be of, by their numbers.
#[derive(Clone, Debug, PartialEq)]
enum Of {
    /// Nothing read names one.
    Open,
    /// Two things read name solids that have none in common: no solid is told.
    Torn,
    /// One of these.
    One(BTreeSet<usize>),
}

impl Of {
    /// Something of the piece is of one of `told`, where that names any.
    fn narrow(&mut self, told: BTreeSet<usize>) {
        if told.is_empty() {
            return;
        }
        match self {
            Self::Open => *self = Self::One(told),
            Self::Torn => {}
            Self::One(of) => {
                of.retain(|r| told.contains(r));
                if of.is_empty() {
                    *self = Self::Torn;
                }
            }
        }
    }

    /// Whether more could tell which it is.
    fn is_loose(&self) -> bool {
        match self {
            Self::Open => true,
            Self::Torn => false,
            Self::One(of) => of.len() > 1,
        }
    }
}

/// A solid of the result.
#[derive(Clone, Debug)]
struct Piece {
    of: Of,
    /// The body's faces it holds something of.
    faces: BTreeSet<FaceId>,
    /// The picked edges, not concave, that the blend made a face of it along.
    behind: BTreeSet<EdgeId>,
    /// Whether the blend made a face of it.
    made: bool,
}

/// The solid on one side of `f`; `None` where neither side is solid, or both are.
fn solid_of(f: Face<'_>) -> Option<RegionId> {
    let on = |side| Some(f.shell(side).region()).filter(|r| r.is_solid() && !r.is_outside());
    match (on(FaceSide::Front), on(FaceSide::Back)) {
        (Some(r), None) | (None, Some(r)) => Some(r.id()),
        _ => None,
    }
}

/// Refuses `done`, the blend of `asks` on `body`, where a solid of the body came apart (module docs).
/// `spent` is the work done on the blend before. The work done here.
///
/// # Errors
///
/// [`InsertError::Kept`] naming the feature left loose and the face it stood on; a spent budget and a
/// stop.
pub(crate) fn refused(
    body: &Brep,
    asks: &[BlendAsk],
    done: &Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<u64, InsertError> {
    let out = &done.done.body;
    if out.region_slots() <= FEW && out.lumps().count() < 2 {
        return Ok(0);
    }
    let mut budget = cx.budget();
    budget.record(spent);
    let why = concave(body, done, &mut budget, cx.stop).and_then(|fills| {
        why(body, asks, (done, &fills), &mut |units| {
            cx.stop.check()?;
            budget.charge(units as u64).map_err(InsertError::Exhausted)
        })
    });
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    why?.map_or(Ok(work), Err)
}

/// The picked edges `done` made faces along that are concave, whose blend fills. One that cannot be read is
/// none of them.
fn concave(
    body: &Brep,
    done: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut read = BTreeSet::new();
    let mut out = BTreeSet::new();
    for m in &done.made {
        stop.check()?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let e = m.edge();
        if !read.insert(e) || body.edge(e).is_none() {
            continue;
        }
        match character(body, e, SCALE, budget, stop) {
            Ok(Character::Sharp(Bend::Concave)) => {
                out.insert(e);
            }
            Err(cause @ (PlanError::Exhausted(_) | PlanError::Stopped)) => {
                return Err(InsertError::Plan(cause));
            }
            Ok(_) | Err(_) => {}
        }
    }
    Ok(out)
}

/// The refusal of `done`, a blend of several solids, the edges `fills` of its picks filled; `None` where
/// none came apart.
fn why(
    body: &Brep,
    asks: &[BlendAsk],
    (done, fills): (&Blended, &BTreeSet<EdgeId>),
    pay: &mut Pay<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let out = &done.done.body;
    let at = solids(out, pay)?;
    if at.len() < 2 {
        return Ok(None);
    }
    let made = made_faces(done, pay)?;
    let given = solids(body, pay)?;
    let mut pieces = pieces(body, (out, &at), &done.done.changes, (&made, &given), pay)?;
    for m in &done.made {
        pay(1)?;
        if !fills.contains(&m.edge())
            && let Some(k) = (out.face(m.face()).and_then(solid_of)).and_then(|r| at.get(&r))
            && let Some(piece) = pieces.get_mut(*k)
        {
            piece.behind.insert(m.edge());
        }
    }
    let pieces = joined(body, pieces, pay)?;
    let Some([loose, part]) = apart(pieces, given.len(), pay)? else {
        return Ok(None);
    };
    // a pick's own face is what the feature stands on, though all that is left of it is the
    // feature's foot
    let picks = faces_of_picks(body, asks, pay)?;
    pay_blocks(loose.len(), pay)?;
    let own: Vec<FaceId> = (loose.difference(&part).copied())
        .filter(|f| !picks.contains(f))
        .collect();
    let feature = if own.is_empty() {
        loose.into_iter().collect()
    } else {
        own
    };
    taken(body, &picks, feature, pay)
}

/// The faces the blend `done` made, its rounds' and its fills' ([`crate::room::new_faces`]), each face and
/// each corner paid for before it is read, one without a fill too.
fn made_faces(done: &Blended, pay: &mut Pay<'_>) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for m in &done.made {
        pay(1)?;
        out.insert(m.face());
    }
    for c in &done.corners {
        pay(1)?;
        if c.is_filled() {
            pay_blocks(c.faces().len(), pay)?;
            out.extend(c.faces());
        }
    }
    Ok(out)
}

/// The solids of `b` by their numbers: a unit for each region it has or has had, void or not.
fn solids(b: &Brep, pay: &mut Pay<'_>) -> Result<BTreeMap<RegionId, usize>, InsertError> {
    pay_blocks(b.region_slots(), pay)?;
    let mut out = BTreeMap::new();
    for r in b.lumps() {
        out.insert(r, out.len());
    }
    Ok(out)
}

/// The solids `at` of `out`, a result `changes` lead to from `body`, and what each can be of among `given`,
/// `body`'s solids. `made` are the blend's own faces.
fn pieces(
    body: &Brep,
    (out, at): (&Brep, &BTreeMap<RegionId, usize>),
    changes: &Changes,
    (made, given): (&BTreeSet<FaceId>, &BTreeMap<RegionId, usize>),
    pay: &mut Pay<'_>,
) -> Result<Vec<Piece>, InsertError> {
    let mut pieces = vec![
        Piece {
            of: Of::Open,
            faces: BTreeSet::new(),
            behind: BTreeSet::new(),
            made: false,
        };
        at.len()
    ];
    let number = |f: FaceId| {
        body.face(f)
            .and_then(solid_of)
            .and_then(|r| given.get(&r).copied())
    };
    pay_blocks(out.face_slots().saturating_sub(out.faces().len()), pay)?;
    for f in out.faces() {
        pay(1)?;
        let Some(piece) = (solid_of(f).and_then(|r| at.get(&r))).and_then(|&k| pieces.get_mut(k))
        else {
            continue;
        };
        piece.made |= made.contains(&f.id());
        let mut from = Vec::new();
        crate::past_wall::given(changes, f.id(), &mut from, pay)?;
        // a new face with no origin keeps nothing
        piece
            .faces
            .extend(from.iter().filter(|&&w| body.face(w).is_some()));
        piece
            .of
            .narrow(from.into_iter().filter_map(number).collect());
    }
    if !pieces.iter().any(|p| p.of.is_loose()) {
        return Ok(pieces);
    }
    // the first read of a vertex's edges finds them all
    body.read_stars_by(&mut *pay)?;
    // what each vertex tells, read once; it tells it to every piece it is on
    let mut told: BTreeMap<VertexId, BTreeSet<usize>> = BTreeMap::new();
    let mut seen: BTreeSet<(usize, VertexId)> = BTreeSet::new();
    for f in out.faces() {
        pay(1)?;
        let Some(&k) = solid_of(f).and_then(|r| at.get(&r)) else {
            continue;
        };
        let Some(piece) = pieces.get_mut(k) else {
            continue;
        };
        for v in f.uses().flat_map(|u| u.edge().ends()) {
            if !piece.of.is_loose() {
                break;
            }
            pay(1)?;
            if !seen.insert((k, v)) {
                continue;
            }
            let Some(w) = kept_vertex(changes, v).and_then(|w| body.vertex(w)) else {
                continue;
            };
            let of = match told.entry(w.id()) {
                Entry::Occupied(o) => o.into_mut(),
                Entry::Vacant(o) => {
                    let mut of = BTreeSet::new();
                    for e in w.edges() {
                        pay_blocks(1 + e.fins().len(), pay)?;
                        of.extend(e.fins().filter_map(|x| number(x.face)));
                    }
                    o.insert(of)
                }
            };
            pay_blocks(of.len(), pay)?;
            piece.of.narrow(of.clone());
        }
    }
    Ok(pieces)
}

/// The vertex of the body given that the vertex `v` of a result is: itself where it kept its id and took
/// in no other, else the one it is a piece of; none where that is not one.
fn kept_vertex(changes: &Changes, v: VertexId) -> Option<VertexId> {
    let merged = &changes.vertices.merged;
    if merged.binary_search_by_key(&v, |m| m.survivor).is_ok() {
        return None;
    }
    match changes.vertices.origins(v) {
        None => Some(v),
        Some(from) => match *from.as_slice() {
            [Origin::Vertex(w)] => Some(w),
            _ => None,
        },
    }
}

/// The `pieces` with those a blend parted behind itself read as one (module docs): the ones that share a
/// picked edge's blend, and the ones of one solid that each have the blend of an edge between them and
/// another piece.
fn joined(body: &Brep, pieces: Vec<Piece>, pay: &mut Pay<'_>) -> Result<Vec<Piece>, InsertError> {
    // the pieces with each picked edge's blend, and those with a part of each face
    let mut blends: BTreeMap<EdgeId, BTreeSet<usize>> = BTreeMap::new();
    let mut holders: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    for (k, p) in pieces.iter().enumerate() {
        pay_blocks(1 + p.behind.len() + p.faces.len(), pay)?;
        for &e in &p.behind {
            blends.entry(e).or_default().insert(k);
        }
        for &f in &p.faces {
            holders.entry(f).or_default().insert(k);
        }
    }
    let mut groups: Vec<BTreeSet<usize>> = Vec::new();
    // by solid, the pieces with a blend of an edge that lay between them and another piece
    let mut parted: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for (&e, on) in &blends {
        pay_blocks(on.len(), pay)?;
        if on.len() > 1 {
            groups.push(on.clone());
        }
        let Some(e) = body.edge(e) else { continue };
        for x in e.fins() {
            // the pieces with this blend that have nothing of a face of its edge that another piece has
            pay_blocks(1 + on.len(), pay)?;
            let Some(with) = holders.get(&x.face) else {
                continue;
            };
            for &k in on.difference(with) {
                if let Some(Of::One(of)) = pieces.get(k).map(|p| &p.of)
                    && let (1, Some(&solid)) = (of.len(), of.first())
                {
                    parted.entry(solid).or_default().insert(k);
                }
            }
        }
    }
    groups.extend(parted.into_values());
    // each piece's group, by its first piece
    let mut first: Vec<usize> = (0..pieces.len()).collect();
    for group in groups {
        pay_blocks(first.len(), pay)?;
        let of: BTreeSet<usize> = (group.iter())
            .filter_map(|&k| first.get(k).copied())
            .collect();
        if let Some(&to) = of.first() {
            for f in first.iter_mut().filter(|f| of.contains(f)) {
                *f = to;
            }
        }
    }
    let mut out: BTreeMap<usize, Piece> = BTreeMap::new();
    for (p, to) in pieces.into_iter().zip(first) {
        match out.entry(to) {
            Entry::Vacant(o) => {
                o.insert(p);
            }
            Entry::Occupied(o) => {
                let all = o.into_mut();
                all.of = match (all.of.clone(), p.of) {
                    (Of::Open, of) | (of, Of::Open) => of,
                    (Of::Torn, _) | (_, Of::Torn) => Of::Torn,
                    (Of::One(a), Of::One(b)) => {
                        let mut of = Of::One(a);
                        of.narrow(b);
                        of
                    }
                };
                all.faces.extend(p.faces);
                all.behind.extend(p.behind);
                all.made |= p.made;
            }
        }
    }
    Ok(out.into_values().collect())
}

/// The faces of a loose piece and those of the part it came off, where the `pieces` cannot each be of a
/// solid of their own among `solids`: the pieces that then share too few solids, the part last, as it has
/// the blend's faces, and the most of its own. Which are named does not hang on the pieces' order.
fn apart(
    mut pieces: Vec<Piece>,
    solids: usize,
    pay: &mut Pay<'_>,
) -> Result<Option<[BTreeSet<FaceId>; 2]>, InsertError> {
    for p in &pieces {
        pay_blocks(1 + p.faces.len(), pay)?;
    }
    pieces.sort_by(|a, b| {
        let key = |p: &Piece| (p.made, p.faces.len());
        key(a).cmp(&key(b)).then_with(|| a.faces.cmp(&b.faces))
    });
    let ends = |of: &BTreeSet<usize>| {
        let faces = |k: &usize| pieces.get(*k).map(|p| p.faces.clone());
        let part = (of.len() > 1).then(|| of.last().and_then(faces)).flatten();
        Some([of.first().and_then(faces)?, part.unwrap_or_default()])
    };
    // the piece each solid is given to, and the solid each piece has
    let mut owner: BTreeMap<usize, usize> = BTreeMap::new();
    let mut has: BTreeMap<usize, usize> = BTreeMap::new();
    for (k, piece) in pieces.iter().enumerate() {
        let Of::One(_) = piece.of else { continue };
        // the solids reached from this piece, each with the piece it was reached from
        let mut from: BTreeMap<usize, usize> = BTreeMap::new();
        let mut asked = BTreeSet::from([k]);
        let mut todo = VecDeque::from([k]);
        let mut free = None;
        'search: while let Some(p) = todo.pop_front() {
            let Some(Of::One(of)) = pieces.get(p).map(|p| &p.of) else {
                continue;
            };
            for &r in of {
                pay(1)?;
                if from.contains_key(&r) {
                    continue;
                }
                from.insert(r, p);
                match owner.get(&r) {
                    None => {
                        free = Some(r);
                        break 'search;
                    }
                    Some(&q) => {
                        asked.insert(q);
                        todo.push_back(q);
                    }
                }
            }
        }
        let Some(mut r) = free else {
            return Ok(ends(&asked));
        };
        // each piece on the way hands its solid on
        while let Some(&p) = from.get(&r) {
            pay(1)?;
            owner.insert(r, p);
            match has.insert(p, r) {
                Some(had) => r = had,
                None => break,
            }
        }
    }
    if pieces.len() <= solids {
        return Ok(None);
    }
    // more pieces than solids, and none of them told: those that are open
    let open = |p: &Piece| !matches!(&p.of, Of::One(of) if of.len() == 1);
    let open: BTreeSet<usize> = (pieces.iter().enumerate())
        .filter(|(_, p)| open(p))
        .map(|(k, _)| k)
        .collect();
    Ok(ends(&open))
}

/// The faces the picks of `asks` lie between.
fn faces_of_picks(
    body: &Brep,
    asks: &[BlendAsk],
    pay: &mut Pay<'_>,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut out = BTreeSet::new();
    for &e in asks.iter().flat_map(|a| &a.edges) {
        pay(1)?;
        let Some(e) = body.edge(e) else { continue };
        pay_blocks(e.fins().len(), pay)?;
        out.extend(e.fins().map(|f| f.face));
    }
    Ok(out)
}

/// The refusal of a blend between the faces `picks` of `body`, which takes all that `feature` stands
/// on. The face it stands on is one across its foot: a pick's, where one of those is. `None` for no
/// pick with a face, which no blend is asked with.
fn taken(
    body: &Brep,
    picks: &BTreeSet<FaceId>,
    feature: Vec<FaceId>,
    pay: &mut Pay<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let own: BTreeSet<FaceId> = feature.iter().copied().collect();
    let mut under: BTreeSet<FaceId> = BTreeSet::new();
    for &f in &feature {
        pay(1)?;
        let Some(f) = body.face(f) else { continue };
        for u in f.uses() {
            let e = u.edge();
            pay_blocks(1 + e.fins().len(), pay)?;
            under.extend(e.fins().map(|x| x.face).filter(|f| !own.contains(f)));
        }
    }
    let support = under
        .intersection(picks)
        .next()
        .or_else(|| under.first())
        .copied();
    // a loose piece of the blend's own faces alone has no face of the body: a pick's names it
    let face = support
        .or_else(|| feature.first().copied())
        .or_else(|| picks.first().copied());
    Ok(face.map(|face| InsertError::Kept {
        face,
        cause: KeepError::SupportTaken { support, feature },
    }))
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};

    use super::*;

    fn block([x, y, z]: [f64; 3], size: [f64; 3]) -> Brep {
        let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let doc = Document::default();
        let mut plain = PlainCx::new();
        scx_make::block(&at, size.map(Length::from_mm), &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    fn both(a: &Brep, b: &Brep, how: BooleanOp) -> (Brep, Changes) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let done = boolean(a, b, how, &mut plain.cx(&doc)).unwrap();
        // the cut's own faces have no origin in the body, as a blend's have none
        let changes = crate::keep_features::operand_origins(done.changes, |_| Vec::new());
        (done.body, changes)
    }

    fn came_apart(body: &Brep, tools: &Brep) -> (usize, bool) {
        let (out, changes) = both(body, tools, BooleanOp::Subtract);
        let pay: &mut Pay<'_> = &mut |_| Ok(());
        let given = solids(body, pay).unwrap();
        let at = solids(&out, pay).unwrap();
        let own = BTreeSet::new();
        let read = pieces(body, (&out, &at), &changes, (&own, &given), pay).unwrap();
        let told = apart(read, given.len(), pay).unwrap();
        (out.lumps().count(), told.is_some())
    }

    /// Each solid is judged by itself: a bar cut in two came apart, also where the block beside it goes in
    /// the same step and the number of solids stays; a bar and a block that each lose an end did not.
    #[test]
    fn a_solid_is_judged_whatever_becomes_of_another() {
        let bar = block([0.0; 3], [12.0, 2.0, 2.0]);
        let other = block([0.0, 5.0, 0.0], [3.0, 2.0, 2.0]);
        let two = both(&bar, &other, BooleanOp::Union).0;
        assert_eq!(two.lumps().count(), 2);
        let middle = block([5.0, -1.0, -1.0], [2.0, 4.0, 4.0]);
        let all = block([-1.0, 4.0, -1.0], [5.0, 4.0, 4.0]);
        let ends = block([-1.0, -1.0, -1.0], [2.0, 9.0, 4.0]);
        assert_eq!(came_apart(&two, &middle), (3, true));
        let and_gone = both(&middle, &all, BooleanOp::Union).0;
        assert_eq!(came_apart(&two, &and_gone), (2, true));
        assert_eq!(came_apart(&two, &ends), (2, false));
        assert_eq!(came_apart(&bar, &middle), (2, true));
    }

    /// Pieces that can be of the solids `of`, an empty list for one that nothing tells, each with a face
    /// of its own number.
    fn told(of: &[&[usize]], solids: usize) -> Option<[BTreeSet<FaceId>; 2]> {
        let list = of.iter().enumerate().map(|(k, of)| {
            let mut can = Of::Open;
            can.narrow(of.iter().copied().collect());
            Piece {
                of: can,
                faces: BTreeSet::from([FaceId::from_raw(u32::try_from(k).unwrap())]),
                behind: BTreeSet::new(),
                made: false,
            }
        });
        let list: Vec<Piece> = list.collect();
        let mut turned = list.clone();
        turned.reverse();
        let got = apart(list, solids, &mut |_| Ok(())).unwrap();
        let back = apart(turned, solids, &mut |_| Ok(())).unwrap();
        assert_eq!(got, back, "the order of the pieces");
        got
    }

    /// Two pieces of one solid came apart though the pieces are no more than the solids; pieces that
    /// can each have one did not. A piece that nothing tells counts only against how many there are.
    #[test]
    fn a_solid_in_two_pieces_is_told_whatever_the_numbers_are() {
        let (a, b, c) = (0, 1, 2);
        let faces = |k: [u32; 2]| k.map(|k| BTreeSet::from([FaceId::from_raw(k)]));
        assert_eq!(told(&[&[a], &[a], &[a, b, c]], 3), Some(faces([0, 1])));
        assert_eq!(told(&[&[a], &[b], &[a, b, c]], 3), None);
        assert_eq!(told(&[&[a, b], &[b, c], &[a, c]], 3), None);
        assert!(told(&[&[a, b], &[a, b], &[a, b], &[c]], 4).is_some());
        assert_eq!(told(&[&[a, b], &[a], &[b, c]], 3), None);
        assert_eq!(told(&[&[a], &[]], 2), None);
        assert!(told(&[&[a], &[b], &[]], 2).is_some());
    }

    /// What contradicts itself tells no solid, and nothing read after that makes it tell one.
    #[test]
    fn a_contradiction_tells_nothing() {
        let mut of = Of::Open;
        of.narrow(BTreeSet::from([0, 1]));
        of.narrow(BTreeSet::new());
        assert_eq!(of, Of::One(BTreeSet::from([0, 1])));
        of.narrow(BTreeSet::from([2]));
        of.narrow(BTreeSet::from([0]));
        assert_eq!(of, Of::Torn);
    }

    /// A vertex that two pieces share tells both what it is of, whichever is read first: here nothing else
    /// tells one of them, and the other has a second vertex of the same solid.
    #[test]
    fn a_shared_vertex_tells_every_piece_it_is_on() {
        let one = block([0.0; 3], [1.0; 3]);
        let apart_ = |x: f64| both(&one, &block([x; 3], [1.0; 3]), BooleanOp::Union).0;
        let (body, out) = (apart_(5.0), apart_(1.0));
        assert_eq!((body.lumps().count(), out.lumps().count()), (2, 2));
        let near = |b: &Brep, x: f64| {
            let at = |v: &scx_brep::Vertex<'_>| (v.point() - Point3::new(x, x, x)).length() < 1e-9;
            let found: Vec<VertexId> = b.vertices().filter(at).map(scx_brep::Vertex::id).collect();
            assert_eq!(found.len(), 1);
            found[0]
        };
        let shared = near(&out, 1.0);
        for second in [0.0, 2.0] {
            let own = near(&out, second);
            let mut changes = Changes::default();
            let free = || scx_brep::Origins::new(vec![Origin::Free]);
            changes.faces.created = out.faces().map(|f| (f.id(), free())).collect();
            let tells = |v: VertexId| match v {
                v if v == shared => scx_brep::Origins::new(vec![Origin::Vertex(near(&body, 0.0))]),
                v if v == own => scx_brep::Origins::new(vec![Origin::Vertex(near(&body, 1.0))]),
                _ => free(),
            };
            changes.vertices.created = out.vertices().map(|v| (v.id(), tells(v.id()))).collect();
            let pay: &mut Pay<'_> = &mut |_| Ok(());
            let (given, at) = (solids(&body, pay).unwrap(), solids(&out, pay).unwrap());
            let none = BTreeSet::new();
            let read = pieces(&body, (&out, &at), &changes, (&none, &given), pay).unwrap();
            assert_eq!(read[0].of, read[1].of, "{second}");
            assert!(
                matches!(&read[0].of, Of::One(of) if of.len() == 1),
                "{read:?}"
            );
            assert!(apart(read, given.len(), pay).unwrap().is_some());
        }
    }

    /// One solid with four hundred hollows is read for its regions, which are paid for.
    #[test]
    fn the_regions_of_one_solid_are_paid_for() {
        let mut body = block([0.0; 3], [45.0, 45.0, 3.0]);
        let mut holes = block([1.0, 1.0, 1.0], [1.0; 3]);
        for k in 1..400_u32 {
            let (x, y) = (1.0 + 2.0 * f64::from(k % 20), 1.0 + 2.0 * f64::from(k / 20));
            holes = both(&holes, &block([x, y, 1.0], [1.0; 3]), BooleanOp::Union).0;
        }
        body = both(&body, &holes, BooleanOp::Subtract).0;
        assert_eq!(body.lumps().count(), 1);
        let mut budget = Budget::unlimited();
        let read = solids(&body, &mut |n| {
            budget.charge(n as u64).map_err(InsertError::Exhausted)
        });
        assert_eq!(read.unwrap().len(), 1);
        assert!(budget.used() > 400, "{}", budget.used());
        let mut short = Budget::new(400);
        let read = solids(&body, &mut |n| {
            short.charge(n as u64).map_err(InsertError::Exhausted)
        });
        assert!(matches!(read, Err(InsertError::Exhausted(_))));
    }

    /// The rest and the lid have one edge's blend between them and are read as one; a boss that lost its foot
    /// has none of it, and is told beside them and alone, also with a blend of its own rim. Two pieces with a
    /// blend each, of edges that lay between the two, are read as one too. In both orders.
    #[test]
    fn pieces_behind_one_blend_are_read_as_one() {
        let body = both(
            &block([0.0; 3], [9.0, 9.0, 4.0]),
            &block([3.0, 3.0, 4.0], [2.0; 3]),
            BooleanOp::Union,
        )
        .0;
        // the edge that holds the point, and its faces
        let edge = |at: [f64; 3]| {
            let at = Point3::new(at[0], at[1], at[2]);
            let e = body.edges().find(|e| {
                let [a, b] = [e.start().point(), e.end().point()];
                ((a - at).length() + (at - b).length() - (a - b).length()).abs() < 1e-9
            });
            let e = e.unwrap();
            let faces: Vec<FaceId> = e.fins().map(|x| x.face).collect();
            assert_eq!(faces.len(), 2);
            (e.id(), faces)
        };
        let (low, sides) = edge([4.0, 0.0, 4.0]);
        let (other, others) = edge([4.0, 9.0, 4.0]);
        let (rim, tops) = edge([4.0, 3.0, 6.0]);
        let piece = |behind: &[EdgeId], faces: &[FaceId]| Piece {
            of: Of::One(BTreeSet::from([0])),
            faces: faces.iter().copied().collect(),
            behind: behind.iter().copied().collect(),
            made: !behind.is_empty(),
        };
        let pay: &mut Pay<'_> = &mut |_| Ok(());
        let rest = piece(&[low], &sides[..1]);
        let lid = piece(&[low], &sides[1..]);
        let boss = piece(&[], &tops);
        let rimmed = piece(&[rim], &tops);
        let top = others.iter().find(|f| sides.contains(f)).copied().unwrap();
        let neck = piece(&[other], &[top]);
        let walls: Vec<FaceId> = (sides.iter().chain(&others).copied())
            .filter(|&f| f != top)
            .collect();
        let foot = piece(&[low], &walls);
        // a part flush with the feature: a face of the feature's own rim is on it too
        let flush = piece(&[low], &[sides[0], sides[1], tops[0]]);
        for (all, loose) in [
            (vec![&rest, &lid], None),
            (vec![&rest, &lid, &boss], Some(&boss)),
            (vec![&rest, &lid, &rimmed], Some(&rimmed)),
            (vec![&rest, &boss], Some(&boss)),
            (vec![&rest, &rimmed], Some(&rimmed)),
            (vec![&flush, &rimmed], Some(&rimmed)),
            (vec![&lid, &flush, &rimmed], Some(&rimmed)),
            (vec![&foot, &neck], None),
        ] {
            for back in [false, true] {
                let mut all: Vec<Piece> = all.iter().map(|&p| p.clone()).collect();
                if back {
                    all.reverse();
                }
                let read = joined(&body, all, pay).unwrap();
                let told = apart(read, 1, pay).unwrap();
                let named = told.map(|both| both.contains(&boss.faces));
                assert_eq!(named, loose.map(|_| true), "{loose:?}, {back}");
            }
        }
    }

    /// Two hundred solids beside the part cost a few steps for each of their faces, and a part cut in two
    /// among them is still told. A budget that is short of the read, and a stop at any step of it down to
    /// the naming, end it.
    #[test]
    fn many_solids_are_read_in_steps_that_are_paid() {
        let bar = block([0.0; 3], [12.0, 2.0, 2.0]);
        let mut body = bar;
        let mut row = block([0.0, 10.0, 0.0], [1.0; 3]);
        for k in 1..200_u32 {
            let one = block([2.0 * f64::from(k), 10.0, 0.0], [1.0; 3]);
            row = both(&row, &one, BooleanOp::Union).0;
        }
        body = both(&body, &row, BooleanOp::Union).0;
        let (out, changes) = both(
            &body,
            &block([5.0, -1.0, -1.0], [2.0, 4.0, 4.0]),
            BooleanOp::Subtract,
        );
        let read = |pay: &mut Pay<'_>| {
            let given = solids(&body, pay)?;
            let at = solids(&out, pay)?;
            let own = BTreeSet::new();
            let read = pieces(&body, (&out, &at), &changes, (&own, &given), pay)?;
            let Some([loose, _]) = apart(read, given.len(), pay)? else {
                return Ok(None);
            };
            taken(&body, &BTreeSet::new(), loose.into_iter().collect(), pay)
        };
        let mut calls = 0;
        let mut budget = Budget::unlimited();
        let why = read(&mut |n| {
            calls += 1;
            budget.charge(n as u64).map_err(InsertError::Exhausted)
        });
        assert!(matches!(why, Ok(Some(InsertError::Kept { .. }))), "{why:?}");
        assert!(budget.used() < 20 * 1206, "{} units", budget.used());
        let mut short = Budget::new(budget.used() - 1);
        let why = read(&mut |n| short.charge(n as u64).map_err(InsertError::Exhausted));
        assert!(matches!(why, Err(InsertError::Exhausted(_))), "{why:?}");
        for last in [1, calls / 2, calls - 1] {
            let (stop, mut done) = (Stop::new(), 0);
            let why = read(&mut |_| {
                stop.check()?;
                done += 1;
                if done == last {
                    stop.set();
                }
                Ok(())
            });
            assert!(matches!(why, Err(InsertError::Stopped)), "{last}: {why:?}");
            assert_eq!(done, last);
        }
    }

    /// A post with a foot of 160 sides: the naming of what it stands on pays for every side it reads, so
    /// a budget for its faces alone is too small, and a stop within it ends it.
    #[test]
    fn a_long_foot_is_paid_for_by_its_sides() {
        const SIDES: u32 = 160;
        let corners = (0..SIDES).map(|k| {
            let (sin, cos) =
                fmath::sin_cos(f64::from(k) * core::f64::consts::TAU / f64::from(SIDES));
            Point2::new(5.0 + 2.0 * cos, 5.0 + 2.0 * sin)
        });
        let corners: Vec<Point2> = corners.collect();
        let outer = (corners.iter())
            .zip(corners.iter().cycle().skip(1))
            .map(|(&start, &end)| Segment::Line { start, end })
            .collect();
        let doc = Document::default();
        let at = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::ZERO, Length::from_mm(3.0));
        let mut plain = PlainCx::new();
        let post = scx_make::extrude(&region, &at, span, &mut plain.cx(&doc)).unwrap();
        let plate = block([0.0; 3], [10.0, 10.0, 1.0]);
        let body = both(&plate, &post.body, BooleanOp::Union).0;
        let feature: Vec<FaceId> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.edge().start().point().z > 1.5))
            .map(Face::id)
            .collect();
        assert_eq!(feature.len(), 161);
        // four edges of each side and those of the end, each with its two faces
        let sides = 161 + 3 * (4 * 160 + 160);
        let run = |limit: u64| {
            let mut budget = Budget::new(limit);
            let mut calls = 0;
            let why = taken(&body, &BTreeSet::new(), feature.clone(), &mut |n| {
                calls += 1;
                budget.charge(n as u64).map_err(InsertError::Exhausted)
            });
            (why, budget.used(), calls)
        };
        let (why, used, calls) = run(1_000_000);
        assert!(matches!(why, Ok(Some(InsertError::Kept { .. }))), "{why:?}");
        assert_eq!(used, sides);
        assert!(calls > 800, "{calls}");
        assert!(matches!(run(sides - 1).0, Err(InsertError::Exhausted(_))));
        assert!(matches!(run(2 * 161).0, Err(InsertError::Exhausted(_))));
        let stop = Stop::new();
        let mut done = 0;
        let why = taken(&body, &BTreeSet::new(), feature.clone(), &mut |_| {
            stop.check()?;
            done += 1;
            if done == 700 {
                stop.set();
            }
            Ok(())
        });
        assert!(matches!(why, Err(InsertError::Stopped)), "{why:?}");
        assert_eq!(done, 700);
    }

    /// The check goes on with what the blend left of its allowance, and what it did is noted on every
    /// way out.
    #[test]
    fn the_check_is_paid_from_what_the_blend_left() {
        use scx_brep::op::{NoTrace, Scratch, Settings};
        let body = both(
            &block([0.0; 3], [6.0; 3]),
            &block([20.0, 0.0, 0.0], [2.0; 3]),
            BooleanOp::Union,
        )
        .0;
        let edge = body
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    p.x.abs() + p.y.abs() < 1e-9
                })
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: crate::Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let doc = Document::default();
        let done = crate::blend_with(
            &body,
            std::slice::from_ref(&ask),
            &crate::BlendOptions::default(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let run = |limit: u64, spent: u64| {
            let settings = Settings::new().with_budget(limit);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = refused(&body, std::slice::from_ref(&ask), &done, spent, cx);
            (got, scratch.charged())
        };
        let (work, noted) = run(1_000_000, 0);
        let work = work.unwrap();
        assert!(work > 12, "{work}");
        assert_eq!(noted, work);
        assert!(run(900 + work, 900).0.is_ok());
        let (short, noted) = run(900 + work - 1, 900);
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        assert!(noted > 0);
    }
}
