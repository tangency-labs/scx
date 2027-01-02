// Written for solidcorex. Apache-2.0.
//! Where a move of planes has to be made in stages, because something closes on the way
//! (row PF8509).
//!
//! Four walls 6 apart that each move by 4 pass their opposites both ways across. The raw offset
//! turns the hole's outline inside out twice, so it winds as a hole 2 x 2 does, and the positive
//! fill rule leaves that hole. The hole closed at 3, and what comes after is no hole at all.
//!
//! **What goes wrong.** While the raw offset does not touch itself it bounds the body and winds
//! one inside and zero outside. Where two parts of it have met and gone on, it winds two or more,
//! or less than zero, and the fill rule still reads that rightly: stock over stock is stock, a gap
//! in a gap is open. It reads it wrongly only once another face crosses such a place, for the
//! winding then counts a surface that is gone. A face on such a place met something before (its
//! first *contact*), and to cross it is to meet that face: a second contact, of the same loop.
//! And only where something has turned round, for without that every place is crossed as each face
//! alone crosses it.
//!
//! **Where it applies.** Only where the whole body grows or shrinks, faces that look the same way by
//! the same distance (`super::grows`), and for a shell where a strip closes (below): all its faces but the
//! open ones go by the wall. What a gap that closes leaves is then nothing, for good. Where faces
//! go by distances of their own a stage would give a face that is only passed, a void's floor under a
//! floor pushed down, a place of its own to go on from.
//! A body walled outward with a face that stands is one that only grows, too (`super::in_stages`, row
//! PF11527).
//!
//! **So** the move is made in one go where no loop has two contacts that matter to each other, and
//! is otherwise split (`join.rs`, `staged`) between the first one and the second, the body cleaned
//! there, and the rest made on that body. Contacts at one moment are one, as a slot's two walls
//! meet at all their corners, unless the same part closes in two directions at once
//! ([`turns_twice`]: a square hole closing to a line; [`rings`]: walls that go round, three or more, with nothing to
//! show at their ends). Then the split is that moment itself: there the closed part has no width left.
//!
//! **A strip that closes** is read wrongly from its first contact on ([`Part::strip`], #2899): the end of a wall
//! between one wall that stands in and one that stands out, as two slots that cross at an angle leave it
//! beside a corner. The move is split where it closes, and where a face's neck does between a corner that stands into
//! it and an edge of the other kind ([`necks`]). There a corner of four faces may be left, on the
//! floor of the slot that ended the strip, and it parts by the two wedges at it (`super::wedges`).
//!
//! An edge may be such an end in both its faces, where a slot leans: then the two walls at it either pass each
//! other and the edge is there again on their far side, as a rib's, or they join and it is gone
//! (`super::ends_join`). A corner may also come to stand on the rim of a face, and goes on from there on its own
//! (`super::tip_on_rim`).
//!
//! What none of these sees would leave a face of the result that looks the other way from the one that moved there.
//! No such result of a move of the whole body, or inward, is given (`Soup::faces_on`): the move is refused by
//! name. Beside a face that stands in a body walled outward, such a face may be right, and it is given.
//!
//! **The contacts are exact events.** Every corner is the meet of three planes that keep their
//! directions, so it goes on a straight line, evenly, and every edge keeps its direction. A corner
//! meets a plane, and an edge a line, where a linear function of the part of the move is zero.
//! Nothing is read at points of the result.
use std::collections::BTreeMap;

use scx_brep::FaceId;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;

use super::{SQUARE, Src, from_segment, get, spend, wind};
use crate::error::OffsetError;

impl Step {
    /// Whether an edge that is `of` in its two faces ends a strip: a step in one of them does, and one in the
    /// outlines of both where the walls join. A step in the walls over both ends one where the walls join by the one
    /// face and not by the other. Where they join by both, as leaning walls have it, the edge makes way for the one the
    /// two walls meet in, as edges of any body do, and the raw offset has that right.
    fn ends_strip(of: [Self; 2]) -> bool {
        match of {
            [Self::No, Self::No] => false,
            [Self::Outline { .. }, Self::Outline { joins }] => joins,
            [Self::Over { joins: a }, Self::Over { joins: b }] => a != b,
            _ => true,
        }
    }
}

/// One loop of a raw face on its way: its corners before the move and after it. The face starts
/// on `n . x = h` and moves by `d`.
#[derive(Debug, Clone)]
pub(super) struct Swept {
    pub src: Src,
    pub n: Vec3,
    pub h: f64,
    pub d: f64,
    pub from: Vec<Vec3>,
    pub to: Vec<Vec3>,
    /// Whether the edge from each corner to the next is a step.
    pub steps: Vec<Step>,
}

/// Whether an edge is a step in a face, the walls at its two ends both on their way ([`Part::strip`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Step {
    /// It is none, or a wall stands.
    No,
    /// Its two neighbours in the loop are on either side of it. Whether the walls there join where it has no length
    /// left, should it be a step in the outline of its other face too (`super::ends_join`).
    Outline { joins: bool },
    /// The outline has no step there, but the walls over the face have one: a neighbour is an edge of the other kind,
    /// beside which the wall goes the other way.
    Over { joins: bool },
}

impl Swept {
    /// The ways of the edge from the corner `i` to the next, the same from either side.
    fn edge(&self, i: usize) -> [Way; 2] {
        let (a, b) = (self.corner(i).key(), self.corner(i + 1).key());
        if a < b { [a, b] } else { [b, a] }
    }

    fn corner(&self, i: usize) -> Track {
        let i = i % self.from.len().max(1);
        let from = get(&self.from, i, Vec3::ZERO);
        Track {
            from,
            to: get(&self.to, i, from),
        }
    }
}

/// How the move is to be made.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Split {
    /// In one go.
    Whole,
    /// As far as this part of it first.
    At(f64),
    /// Two contacts lie too close together to tell which is first, or a strip closes where no body can
    /// be cleaned ([`Part::told`]).
    Unordered,
}

/// Contacts nearer than the zone are one, and ones this many zones apart leave room for a split:
/// what the split leaves on either side is then several zones wide.
pub(super) const APART: f64 = 16.0;
/// How many times as far as the faces a corner may go that the body is cleaned at: a wall leaning by a ten
/// thousandth to the edge it ends, where a zone is a tenth of a millimetre along it.
const FLEET: f64 = 1e4;
/// Where between two contacts the move is split. Anywhere will do; a plain fraction would meet
/// other faces of a body of round measures.
pub(crate) const BETWEEN: f64 = 0.618;

/// The bits of a corner's way, by which the loops that share it know it.
type Way = [u64; 6];

/// What some loops share, and which.
type Shared<T> = (T, Vec<usize>);

/// A corner's way.
#[derive(Debug, Clone, Copy)]
struct Track {
    from: Vec3,
    to: Vec3,
}

impl Track {
    fn at(&self, s: f64) -> Vec3 {
        self.from + (self.to - self.from) * s
    }

    fn key(&self) -> Way {
        let (a, b) = (self.from, self.to);
        [a.x, a.y, a.z, b.x, b.y, b.z].map(f64::to_bits)
    }
}

/// The box round a set of ways.
#[derive(Debug, Clone, Copy)]
struct Reach {
    lo: Vec3,
    hi: Vec3,
}

impl Reach {
    fn of(tracks: impl IntoIterator<Item = Track>, pad: f64) -> Self {
        let mut lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = -lo;
        for p in tracks.into_iter().flat_map(|t| [t.from, t.to]) {
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        let pad = Vec3::new(pad, pad, pad);
        Self {
            lo: lo - pad,
            hi: hi + pad,
        }
    }

    fn meets(&self, o: &Self) -> bool {
        self.lo.y <= o.hi.y
            && o.lo.y <= self.hi.y
            && self.lo.z <= o.hi.z
            && o.lo.z <= self.hi.z
            && self.lo.x <= o.hi.x
            && o.lo.x <= self.hi.x
    }
}

/// A corner of the raw offset, or an edge, and the loops it is on.
struct Part {
    ends: [Track; 2],
    /// An edge's direction, zero for a corner.
    along: Vec3,
    loops: Vec<usize>,
    reach: Reach,
    /// Whether it is the end of a strip between a wall that stands in and one that stands out (#2899): a
    /// step in one of its two faces, and in the other, the strip, both neighbours lead the same way.
    /// Where it has no length left the one wall ends the other and the strip is gone, but the raw offset
    /// goes on to count it, with what lies between it and the two walls. A step in both its faces has two
    /// ways to go on: the two walls pass each other as a rib's do, and the edge is there on the other side
    /// of them, or they join and it is gone. The second is an end of a strip too: the edge of a leaning slot
    /// that stands a little out of another's side.
    strip: bool,
}

impl Part {
    /// The part of the move at which this edge has no length left, where it turns round.
    fn turns(&self, tol: f64) -> Option<f64> {
        let [a, b] = self.ends;
        let was = (b.from - a.from).dot(self.along);
        let is = (b.to - a.to).dot(self.along);
        passes(was, is, tol)
    }

    /// Whether the body can be cleaned where this strip closes, at the part `at` of a move by `far`: the
    /// faces have gone more than [`APART`] zones, and its corners go no more than [`FLEET`] times as far as
    /// they do. A wall that is nearly level with the strip's end takes the corner along so fast that a
    /// zone's play in it is a length of the body.
    fn told(&self, at: f64, far: f64, tol: f64) -> bool {
        let slow = |t: &Track| (t.to - t.from).length() <= FLEET * far;
        at * far > APART * tol && self.ends.iter().all(slow)
    }
}

/// Two parts of the raw offset met on the way.
struct Contact {
    /// The part of the move at which they met.
    s: f64,
    /// The loops that met.
    loops: Vec<usize>,
}

/// What closes on the way of a move, where a strip does ([`strips_close`]).
#[derive(Debug)]
pub(crate) struct Closing {
    /// Whether each strip that closes does so where the body can be cleaned ([`Part::told`]).
    pub told: bool,
    /// Where the two corners of each such strip's end stand before the move.
    pub ends: Vec<[Vec3; 2]>,
    /// The part of the move within which two moments are one: a zone's length at the pace of the faces.
    one: f64,
    /// For a face and one beside it, when the edges between them turn round, and when those do that
    /// follow on them at either end in the first face's loop.
    beside: BTreeMap<(FaceId, FaceId), Turns>,
}

/// The first turn of the edges two faces share, and of the ones next to them in one face's loop.
#[derive(Debug, Clone, Copy)]
struct Turns {
    shared: f64,
    next: f64,
}

impl Closing {
    /// Whether the face `f` closes between the two `between` while each of those still has the wall that `f`
    /// stands on at its whole height: neither an edge they share with `f` nor one next to it in their own loops
    /// turns round before the ends of `f` do. Ones that turn together with them do not turn before.
    pub fn outlived(&self, f: FaceId, between: [FaceId; 2]) -> bool {
        let of = |a, b| self.beside.get(&(a, b));
        let [Some(x), Some(y)] = between.map(|n| of(f, n)) else {
            return false;
        };
        let ends = x.next.min(y.next);
        ends.is_finite()
            && between.iter().all(|&n| {
                of(n, f).is_some_and(|t| t.shared > ends + self.one && t.next >= ends - self.one)
            })
    }
}

/// What closes on the way of `swept` where a strip does ([`Part::strip`]); `None` where none closes, or one so near the
/// end of the move that what comes after it is too short to be read.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(super) fn strips_close(
    swept: &[Swept],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Closing>, OffsetError> {
    for face in swept {
        spend(budget, stop, face.from.len())?;
    }
    let far = swept.iter().map(|l| l.d.abs()).fold(0.0, f64::max);
    let one = tol / far;
    let (mut told, mut ends) = (true, Vec::new());
    for e in parts(swept, tol).1.into_iter().filter(|e| e.strip) {
        if let Some(at) = e.turns(tol) {
            if 1.0 - at <= APART * one {
                return Ok(None);
            }
            told &= e.told(at, far, tol);
            ends.push(e.ends.map(|t| t.from));
        }
    }
    if ends.is_empty() {
        return Ok(None);
    }
    Ok(Some(Closing {
        told,
        ends,
        one,
        beside: beside(swept, tol, budget, stop)?,
    }))
}

/// When the edges of `swept` turn round, by the two faces at each ([`Closing::beside`]). An edge of no length
/// before the move, as a corner that parts has, is passed over.
fn beside(
    swept: &[Swept],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<(FaceId, FaceId), Turns>, OffsetError> {
    // Each edge's faces by where it was, and each loop's edges, with when they turn.
    let mut at: BTreeMap<[Way; 2], Vec<FaceId>> = BTreeMap::new();
    let mut loops = Vec::with_capacity(swept.len());
    for face in swept {
        spend(budget, stop, face.from.len())?;
        let Src::Face(f) = face.src else { continue };
        let mut edges = Vec::with_capacity(face.from.len());
        for i in 0..face.from.len() {
            let (a, b) = (face.corner(i), face.corner(i + 1));
            let was = b.from - a.from;
            if was.length() <= tol {
                continue;
            }
            let is = (b.to - a.to).dot(was) / was.length();
            let turns = passes(was.length(), is, tol).unwrap_or(f64::INFINITY);
            let key = face.edge(i);
            at.entry(key).or_default().push(f);
            edges.push((key, turns));
        }
        loops.push((f, edges));
    }
    let mut out: BTreeMap<(FaceId, FaceId), Turns> = BTreeMap::new();
    for (f, edges) in &loops {
        spend(budget, stop, edges.len())?;
        let k = edges.len();
        for (i, (key, shared)) in edges.iter().enumerate() {
            let next =
                [(i + k - 1) % k, (i + 1) % k].map(|j| edges.get(j).map_or(f64::INFINITY, |e| e.1));
            let next = next[0].min(next[1]);
            let Some([a, b]) = at.get(key).map(Vec::as_slice) else {
                continue;
            };
            let other = if a == f { *b } else { *a };
            let own = out.entry((*f, other)).or_insert(Turns {
                shared: f64::INFINITY,
                next: f64::INFINITY,
            });
            own.shared = own.shared.min(*shared);
            own.next = own.next.min(next);
        }
    }
    Ok(out)
}

/// How the move of `swept` is to be made (module docs), split at the part `between` of the way
/// from one contact to the next.
///
/// # Errors
///
/// [`OffsetError::Exhausted`]; [`OffsetError::Stopped`].
pub(super) fn split(
    swept: &[Swept],
    between: f64,
    upright: bool,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Split, OffsetError> {
    let (corners, edges) = parts(swept, tol);
    let mut turned: Vec<(f64, &Part)> = edges
        .iter()
        .filter_map(|e| e.turns(tol).map(|s| (s, e)))
        .collect();
    turned.sort_by(|a, b| a.0.total_cmp(&b.0));
    let fastest = corners
        .iter()
        .map(|c| c.ends[0].to - c.ends[0].from)
        .fold(0.0, |m: f64, v| m.max(v.length()));
    if fastest <= tol {
        return Ok(Split::Whole);
    }
    let mut met = on_faces(swept, &corners, tol, budget, stop)?;
    met.extend(across(&edges, tol, budget, stop)?);
    met.sort_by(|a, b| a.s.total_cmp(&b.s));
    spend(budget, stop, met.len())?;
    let one = tol / fastest;
    let far = swept.iter().map(|l| l.d.abs()).fold(0.0, f64::max);
    // The loops that have met something at an earlier moment, and which hang together by that.
    let mut before: Vec<bool> = vec![false; swept.len()];
    let mut hangs: Vec<usize> = (0..swept.len()).collect();
    // Where each loop first has an edge turned round.
    let mut turns: Vec<f64> = vec![f64::INFINITY; swept.len()];
    for (s, e) in &turned {
        for &l in &e.loops {
            if let Some(t) = turns.get_mut(l) {
                *t = t.min(*s);
            }
        }
    }
    // The loops at each edge, for the edges beside a corner that meets something.
    let mut sides: BTreeMap<[Way; 2], Vec<usize>> = BTreeMap::new();
    if upright && !met.is_empty() {
        for (l, face) in swept.iter().enumerate() {
            spend(budget, stop, face.from.len())?;
            for i in 0..face.from.len() {
                sides.entry(face.edge(i)).or_default().push(l);
            }
        }
    }
    let mut last = 0.0;
    for group in met.chunk_by(|a, b| b.s - a.s <= one) {
        let (Some(start), Some(end)) = (group.first(), group.last()) else {
            continue;
        };
        let mut again = false;
        for c in group {
            let Some(to) = c.loops.first().map(|&l| get(&hangs, l, l)) else {
                continue;
            };
            spend(budget, stop, swept.len() / 8 + 1)?;
            let with: Vec<usize> = c.loops.iter().map(|&l| get(&hangs, l, l)).collect();
            for h in hangs.iter_mut().filter(|h| with.contains(h)) {
                *h = to;
            }
            // Whether anything of what hangs together has turned round. Without that every place is
            // crossed as each face alone crosses it, and one go gives each its place.
            let round = hangs
                .iter()
                .zip(&turns)
                .any(|(&h, &t)| h == to && t <= end.s + one);
            again |= round && c.loops.iter().any(|&l| get(&before, l, false));
        }
        if again {
            return Ok(if start.s - last < APART * one {
                Split::Unordered
            } else {
                Split::At(last + (start.s - last) * between)
            });
        }
        let from = turned.partition_point(|e| e.0 < start.s - one);
        let to = turned.partition_point(|e| e.0 <= end.s + one);
        let now = turned.get(from..to).unwrap_or_default();
        let now: Vec<&Part> = now.iter().map(|e| e.1).collect();
        let at = 0.5 * (start.s + end.s);
        let here: Vec<&Part> = edges
            .iter()
            .filter(|e| {
                group
                    .iter()
                    .any(|c| e.loops.iter().any(|l| c.loops.contains(l)))
            })
            .collect();
        spend(budget, stop, edges.len())?;
        let mut strips = now.iter().filter(|e| e.strip).peekable();
        let strip = strips.peek().is_some();
        if !strips.all(|e| e.told(at, far, tol)) {
            return Ok(Split::Unordered);
        }
        let neck = upright && necks(swept, group, &sides, at, tol, budget, stop)?;
        if neck && at * far <= APART * tol {
            return Ok(Split::Unordered);
        }
        if strip
            || neck
            || turns_twice(swept, &edges, &now, at, tol, budget, stop)?
            || rings(swept, &here, &now, at, tol, budget, stop)?
        {
            return Ok(if end.s - start.s > one {
                Split::Unordered
            } else {
                Split::At(at)
            });
        }
        for l in group.iter().flat_map(|c| c.loops.iter().copied()) {
            if let Some(b) = before.get_mut(l) {
                *b = true;
            }
        }
        last = end.s;
    }
    Ok(Split::Whole)
}

/// Whether something is turned inside out in two directions at one moment, `turned` the edges
/// whose two corners come together and pass then.
///
/// Such edges hang together at their corners, as the outline of a square hole's mouth does,
/// however the faces round it are split. In one direction the part winds as stock over stock (or
/// as nothing in the open) and is read rightly. In two it winds as it did before. In three, all of a
/// closed piece's faces with it, it is inside out again and read rightly; a pit or a bump on a face
/// that goes on would come out on the face's other side.
///
/// Where the edges are not a whole outline two corners may only be passing each other
/// ([`corners_pass`]).
fn turns_twice(
    swept: &[Swept],
    edges: &[Part],
    turned: &[&Part],
    at: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    // Each corner with a name for the part it hangs together with.
    let mut hangs: BTreeMap<Way, usize> = BTreeMap::new();
    for (i, e) in turned.iter().enumerate() {
        spend(budget, stop, hangs.len() + 1)?;
        let ends = e.ends.map(|t| t.key());
        let with = ends.map(|k| hangs.get(&k).copied().unwrap_or(i));
        for of in hangs.values_mut().filter(|of| with.contains(of)) {
            *of = i;
        }
        hangs.extend(ends.map(|k| (k, i)));
    }
    let part = |t: Track| hangs.get(&t.key()).copied();
    let mut ways: BTreeMap<usize, Vec<Vec3>> = BTreeMap::new();
    for e in turned {
        if let Some(p) = part(e.ends[0]) {
            ways.entry(p).or_default().push(e.along);
        }
    }
    for (p, ways) in ways {
        let Some(&a) = ways.first() else { continue };
        let Some(b) = ways
            .iter()
            .map(|w| a.cross(*w))
            .find(|b| b.length() > SQUARE)
        else {
            continue;
        };
        if ways.iter().all(|w| w.dot(b).abs() <= SQUARE) {
            let here = |t: Track| part(t) == Some(p);
            spend(budget, stop, edges.len() + swept.len())?;
            if !corners_pass(swept, edges, b * (1.0 / b.length()), at, tol, here) {
                return Ok(true);
            }
            continue;
        }
        spend(budget, stop, swept.len())?;
        for face in swept.chunk_by(|a, b| a.src == b.src) {
            let corners = || {
                face.iter()
                    .flat_map(|l| (0..l.from.len()).map(|i| part(l.corner(i)) == Some(p)))
            };
            if corners().any(|c| c) && !corners().all(|c| c) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether something closes round about at the part `at` of the move, `here` the edges of what meets
/// then and `turned` those that turn round.
///
/// The faces that come together at a place are looked at as they were just before, each cut down to
/// what of it comes there. Together they are a piece of the skin, and its kind is told by counting:
/// corners less edges plus faces is one for a sheet, two for the skin of a whole piece, and nought or
/// less for a ring. A sheet folds over there and stock lies over stock, which is read rightly, and a
/// whole piece comes out inside out. A ring is the skin of a neck or of a hole's walls: all of
/// it passes through the place and winds after as it did before, though it has closed. How many
/// walls there are, how they lean and how they are split does not matter.
///
/// The places are those where an edge turns round and, for walls that come onto one line along a
/// length, one for each stretch of the line with the same walls: such a ring need show nothing at
/// its ends.
fn rings(
    swept: &[Swept],
    here: &[&Part],
    turned: &[&Part],
    at: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let near = 4.0 * tol;
    let mut places: Vec<Vec3> = Vec::new();
    for p in turned.iter().map(|e| e.ends[0].at(at)) {
        spend(budget, stop, places.len() / 8 + 1)?;
        if places.iter().all(|q| (*q - p).length() > near) {
            places.push(p);
        }
    }
    let long: Vec<(&Part, Vec3)> = here
        .iter()
        .map(|&e| (e, e.ends[1].at(at) - e.ends[0].at(at)))
        .filter(|(_, run)| run.length() > near)
        .collect();
    let mut taken = vec![false; long.len()];
    for (i, (e, _)) in long.iter().enumerate() {
        if get(&taken, i, true) {
            continue;
        }
        spend(budget, stop, long.len() / 8 + 1)?;
        let base = e.ends[0].at(at);
        let mut cuts = Vec::new();
        for ((f, _), taken) in long.iter().zip(&mut taken) {
            let ends = f.ends.map(|t| t.at(at) - base);
            let aside = |v: Vec3| (v - e.along * v.dot(e.along)).length();
            if e.along.cross(f.along).length() <= SQUARE && ends.iter().all(|&v| aside(v) <= near) {
                *taken = true;
                cuts.extend(ends.map(|v| v.dot(e.along)));
            }
        }
        // Two flat walls are no ring.
        if cuts.len() < 6 {
            continue;
        }
        cuts.sort_by(f64::total_cmp);
        let stretches = cuts.iter().zip(cuts.iter().skip(1));
        let wide = stretches.filter(|(a, b)| *b - *a > 2.0 * near);
        places.extend(wide.map(|(a, b)| base + e.along * (0.5 * (a + b))));
    }
    for q in places {
        spend(budget, stop, swept.len())?;
        if ring_at(swept, q, at, near, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What of a face's outline comes to a place, as it was before: its corners there, measured from the
/// place, and the way to the next one beyond at either end. A whole loop has no ends.
struct Visit {
    corners: Vec<Vec3>,
    ends: Option<[Vec3; 2]>,
    /// Which corners and edges those are.
    ways: Vec<Way>,
    edges: Vec<[Way; 2]>,
}

impl Visit {
    /// Each straight run with its direction.
    fn runs(&self, far: f64) -> Vec<(Vec3, Vec3)> {
        let mut at = self.corners.clone();
        if let (Some([a, b]), Some(&p), Some(&q)) =
            (self.ends, self.corners.first(), self.corners.last())
        {
            at.insert(0, p + a * far);
            at.push(q + b * far);
        } else {
            at.extend(self.corners.first().copied());
        }
        at.iter().copied().zip(at.iter().skip(1).copied()).collect()
    }

    /// Whether `p` is on the side of this outline its face is on, the face looking along `n`.
    fn holds(&self, p: Vec3, n: Vec3, far: f64) -> bool {
        let runs = self.runs(far);
        let off = |&(a, b): &(Vec3, Vec3)| {
            let (near, _) =
                scx_num::line::nearest_on_segment(p.to_point(), a.to_point(), b.to_point());
            p - near.to_vec()
        };
        let least = runs
            .iter()
            .map(|r| off(r).length())
            .fold(f64::INFINITY, f64::min);
        // At a corner both runs are as near, and the two together tell.
        let side = |r: &(Vec3, Vec3)| {
            let l = (r.1 - r.0).length();
            if l > 0.0 {
                n.cross(r.1 - r.0).dot(off(r)) / l
            } else {
                0.0
            }
        };
        let nearest = runs
            .iter()
            .filter(|r| off(r).length() <= least * (1.0 + 1e-9));
        nearest.map(side).sum::<f64>() > 0.0
    }

    /// Whether this is a whole loop round a hole of its face, which looks along `n`.
    fn is_hole(&self, n: Vec3) -> bool {
        let runs = self.runs(0.0).into_iter();
        self.ends.is_none()
            && runs
                .map(|(a, b)| a.cross(b))
                .fold(Vec3::ZERO, |s, v| s + v)
                .dot(n)
                < 0.0
    }
}

/// The visits of the loop `l` to the place `q`, reached at the part `at` of the move.
fn visits(l: &Swept, q: Vec3, at: f64, near: f64) -> Vec<Visit> {
    let mut corners: Vec<Track> = (0..l.from.len()).map(|i| l.corner(i)).collect();
    corners.dedup_by_key(|c| c.key());
    while corners.len() > 1 && corners.first().map(Track::key) == corners.last().map(Track::key) {
        corners.pop();
    }
    let k = corners.len();
    let there = |i: usize| (corner_of(&corners, i).at(at) - q).length() <= near;
    // Where a corner was, from where it comes to.
    let was = |i: usize| {
        let c = corner_of(&corners, i);
        c.from - c.at(at)
    };
    let edge = |i: usize| {
        let (a, b) = (
            corner_of(&corners, i).key(),
            corner_of(&corners, i + 1).key(),
        );
        if a < b { [a, b] } else { [b, a] }
    };
    let beyond = |i: usize| {
        let v = corner_of(&corners, i).at(at) - q;
        v * (1.0 / v.length())
    };
    if k == 0 {
        return Vec::new();
    }
    if (0..k).all(there) {
        return vec![Visit {
            corners: (0..k).map(was).collect(),
            ends: None,
            ways: corners.iter().map(Track::key).collect(),
            edges: (0..k).map(edge).collect(),
        }];
    }
    let mut out = Vec::new();
    for i in (0..k).filter(|&i| !there(i)) {
        let run = (1..k).take_while(|j| there(i + j)).count();
        if run > 0 {
            out.push(Visit {
                corners: (1..=run).map(|j| was(i + j)).collect(),
                ends: Some([beyond(i), beyond(i + run + 1)]),
                ways: (1..=run)
                    .map(|j| corner_of(&corners, i + j).key())
                    .collect(),
                edges: (0..=run).map(|j| edge(i + j)).collect(),
            });
            continue;
        }
        let (a, b) = (
            corner_of(&corners, i).at(at) - q,
            corner_of(&corners, i + 1).at(at) - q,
        );
        let along = b - a;
        let long = along.length();
        if long <= near {
            continue;
        }
        let along = along * (1.0 / long);
        let aside = |v: Vec3| v - along * v.dot(along);
        if aside(a).length() <= near && a.dot(along) < 0.0 && b.dot(along) > 0.0 {
            out.push(Visit {
                corners: vec![aside(was(i))],
                ends: Some([-along, along]),
                ways: Vec::new(),
                edges: vec![edge(i)],
            });
        }
    }
    out
}

/// The corner `i` of a loop, counted round.
fn corner_of(corners: &[Track], i: usize) -> Track {
    let none = Track {
        from: Vec3::ZERO,
        to: Vec3::ZERO,
    };
    get(corners, i % corners.len().max(1), none)
}

/// Whether the faces that come to `q` at the part `at` of the move are a ring there ([`rings`]).
fn ring_at(
    swept: &[Swept],
    q: Vec3,
    at: f64,
    near: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    // The parts of faces there: the count of each, and which hang together.
    let mut count: Vec<i32> = Vec::new();
    let mut hangs: Vec<usize> = Vec::new();
    let mut ways: BTreeMap<Way, Vec<usize>> = BTreeMap::new();
    let mut edges: BTreeMap<[Way; 2], Vec<usize>> = BTreeMap::new();
    for face in swept.chunk_by(|a, b| a.src == b.src) {
        let Some(me) = face.first() else { continue };
        if (me.n.dot(q) - me.h - me.d * at).abs() > near {
            continue;
        }
        spend(budget, stop, face.iter().map(|l| l.from.len()).sum())?;
        let seen: Vec<Visit> = face.iter().flat_map(|l| visits(l, q, at, near)).collect();
        spend(budget, stop, seen.len() * seen.len())?;
        let size = seen
            .iter()
            .flat_map(|v| &v.corners)
            .fold(0.0, |m: f64, c| m.max(c.length()));
        let far = 64.0 * size;
        // Two outlines bound one part of the face where every outline has both on the same side.
        let mut parts: Vec<(Vec<bool>, usize)> = Vec::new();
        for (i, v) in seen.iter().enumerate() {
            let p = get(&v.corners, 0, Vec3::ZERO);
            let sides: Vec<bool> = seen
                .iter()
                .enumerate()
                .map(|(k, o)| k == i || o.holds(p, me.n, far))
                .collect();
            let of = if let Some(part) = parts.iter().find(|part| part.0 == sides) {
                part.1
            } else {
                let new = count.len();
                count.push(1);
                hangs.push(new);
                parts.push((sides, new));
                new
            };
            // A hole in it takes one away.
            if v.is_hole(me.n)
                && let Some(c) = count.get_mut(of)
            {
                *c -= 1;
            }
            for &w in &v.ways {
                ways.entry(w).or_default().push(of);
            }
            for &e in &v.edges {
                edges.entry(e).or_default().push(of);
            }
        }
    }
    let all = ways
        .values()
        .map(|on| (1, on))
        .chain(edges.values().map(|on| (-1, on)));
    for (by, on) in all {
        let Some(&first) = on.first() else { continue };
        spend(budget, stop, hangs.len())?;
        if let Some(c) = count.get_mut(first) {
            *c += by;
        }
        let to = get(&hangs, first, first);
        let with: Vec<usize> = on.iter().map(|&p| get(&hangs, p, p)).collect();
        for h in hangs.iter_mut().filter(|h| with.contains(h)) {
            *h = to;
        }
    }
    let mut sums: BTreeMap<usize, i32> = BTreeMap::new();
    for (h, c) in hangs.iter().zip(&count) {
        *sums.entry(*h).or_insert(0) += c;
    }
    Ok(sums.values().any(|&c| c <= 0))
}

/// Whether the edges that turn round square to `along` at the part `at` of the move, at the corners
/// `here`, are those of two corners of the stock passing each other, and nothing closes there.
///
/// Two chambers that meet along an overlap come apart so: each has its corner, and the outline of
/// the opening between them turns round on the faces across its ends. Told only where every edge
/// there runs along `along` or square to it, so that beside the place all is a prism. There a gap
/// or a piece closes only where a wall does, between two of its edges that run side by side.
fn corners_pass(
    swept: &[Swept],
    edges: &[Part],
    along: Vec3,
    at: f64,
    tol: f64,
    here: impl Fn(Track) -> bool,
) -> bool {
    let mut place = None;
    for e in edges {
        let Some(&end) = e.ends.iter().find(|&&t| here(t)) else {
            continue;
        };
        place = Some(end.at(at));
        let runs = e.along.dot(along).abs();
        if runs > SQUARE && e.along.cross(along).length() > SQUARE {
            return false;
        }
    }
    let Some(place) = place else { return false };
    let aside = |p: Vec3| (p - along * p.dot(along)).length();
    let near = 4.0 * tol;
    for l in swept {
        let corners = || (0..l.from.len()).map(|i| l.corner(i));
        if corners().all(&here) {
            return false;
        }
        if l.n.dot(along).abs() > SQUARE {
            continue;
        }
        // The wall's edges along the prism that come to the place, each with its two ends.
        let beside: Vec<[Track; 2]> = corners()
            .zip((1..=l.from.len()).map(|i| l.corner(i)))
            .map(|(a, b)| [a, b])
            .filter(|[a, b]| {
                let runs = b.at(at) - a.at(at);
                runs.length() > tol && aside(runs) <= near && aside(a.at(at) - place) <= near
            })
            .collect();
        for (i, a) in beside.iter().enumerate() {
            for b in beside.get(i + 1..).unwrap_or_default() {
                let span = |e: &[Track; 2]| {
                    let [p, q] = e.map(|t| t.at(at).dot(along));
                    (p.min(q), p.max(q))
                };
                let (a, b) = (span(a), span(b));
                if a.1.min(b.1) - a.0.max(b.0) > near {
                    return false;
                }
            }
        }
    }
    true
}

/// An edge of the raw offset: its two corners, and what it is in the last two faces read.
type Ends = ([Track; 2], [Step; 2]);

/// The corners and the edges of the raw offset, each once.
fn parts(swept: &[Swept], tol: f64) -> (Vec<Part>, Vec<Part>) {
    let mut corners: BTreeMap<Way, Shared<Track>> = BTreeMap::new();
    let mut edges: BTreeMap<[Way; 2], Shared<Ends>> = BTreeMap::new();
    for (l, face) in swept.iter().enumerate() {
        for i in 0..face.from.len() {
            let (a, b) = (face.corner(i), face.corner(i + 1));
            let (ka, kb) = (a.key(), b.key());
            let on = &mut corners.entry(ka).or_insert((a, Vec::new())).1;
            if on.last() != Some(&l) {
                on.push(l);
            }
            if ka != kb {
                let key = if ka < kb { [ka, kb] } else { [kb, ka] };
                let (it, on) = edges
                    .entry(key)
                    .or_insert((([a, b], [Step::No; 2]), Vec::new()));
                let [_, first] = it.1;
                it.1 = [first, get(&face.steps, i, Step::No)];
                on.push(l);
            }
        }
    }
    let corners = corners.into_values().map(|(t, loops)| Part {
        ends: [t, t],
        along: Vec3::ZERO,
        loops,
        reach: Reach::of([t], tol),
        strip: false,
    });
    let edges = edges.into_values().filter_map(|((ends, steps), loops)| {
        let [a, b] = ends;
        let (was, is) = (b.from - a.from, b.to - a.to);
        let long = if was.length() > tol { was } else { is };
        (long.length() > tol).then(|| Part {
            ends,
            along: long * (1.0 / long.length()),
            loops,
            reach: Reach::of(ends, tol),
            strip: Step::ends_strip(steps),
        })
    });
    (corners.collect(), edges.collect())
}

/// The part of the move at which a function that goes evenly from `was` to `is` is zero, where it
/// does not start or end there.
fn passes(was: f64, is: f64, tol: f64) -> Option<f64> {
    let through = (was > tol && is < -tol) || (was < -tol && is > tol);
    through.then(|| was / (was - is))
}

/// Whether a contact of `group`, at the part `at` of the move, closes a neck of a face: a corner that stands into
/// the face, as a slot that ends on it cuts, comes to an edge of the face on its other side, the edges at the
/// corner raised and that one hollow, or the other way round. The face goes in two there, and past it the
/// two walls at the neck's sides join as at a strip's end ([`Part::strip`]), which the raw offset, whose face still
/// goes round the corner, reads as stock outside of both. With edges of one kind the neck is a rib's, and its two walls
/// pass each other. It is the same whether the neck's sides are parallel or open from the corner on, as those of a slot
/// with a leaning wall do. `sides` are the loops at each edge.
fn necks(
    swept: &[Swept],
    group: &[Contact],
    sides: &BTreeMap<[Way; 2], Vec<usize>>,
    at: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    // The normal of the face over the edge `i` of the loop `l`.
    let over = |l: usize, i: usize| -> Option<Vec3> {
        let on = sides
            .get(&swept.get(l)?.edge(i))?
            .iter()
            .find(|&&o| o != l)?;
        Some(swept.get(*on)?.n)
    };
    // Whether the edge `i` of the loop `l` is raised, the stock inside it.
    let raised = |l: usize, i: usize| -> Option<bool> {
        let me = swept.get(l)?;
        let along = me.corner(i + 1).from - me.corner(i).from;
        let rises = over(l, i)?.dot(me.n.cross(along).normalized()?.as_vec());
        (rises.abs() > SQUARE).then_some(rises < 0.0)
    };
    let mut seen: Vec<usize> = group.iter().flat_map(|c| c.loops.iter().copied()).collect();
    seen.sort_unstable();
    seen.dedup();
    for l in seen {
        let Some(me) = swept.get(l) else { continue };
        spend(budget, stop, me.from.len())?;
        // A corner is in the loop twice where it does not part.
        let edges: Vec<usize> = (0..me.from.len())
            .filter(|&i| me.edge(i)[0] != me.edge(i)[1])
            .collect();
        let Some(&last) = edges.last() else { continue };
        let beside = std::iter::once(last).chain(edges.iter().copied());
        for (before, &i) in beside.zip(&edges) {
            let (a, q, b) = (me.corner(before), me.corner(i), me.corner(i + 1));
            let turn = (q.from - a.from).cross(b.from - q.from).dot(me.n);
            if turn >= 0.0 {
                continue;
            }
            let (Some(x), Some(y)) = (raised(l, before), raised(l, i)) else {
                continue;
            };
            if x != y {
                continue;
            }
            spend(budget, stop, edges.len())?;
            let p = q.at(at);
            for &j in edges.iter().filter(|&&j| j != i && j != before) {
                let (c, d) = (me.corner(j).at(at), me.corner(j + 1).at(at));
                let Some(way) = (d - c).normalized() else {
                    continue;
                };
                let along = (p - c).dot(way.as_vec());
                let off = (p - c - way.as_vec() * along).length();
                // where the corner is within `tol` of the moment it meets the edge, on either side of it
                if off <= 2.0 * tol
                    && along > tol
                    && along < (d - c).length() - tol
                    && raised(l, j) == Some(!x)
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Where corners meet faces.
fn on_faces(
    swept: &[Swept],
    corners: &[Part],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, OffsetError> {
    let mut met = Vec::new();
    let mut from = 0;
    for face in swept.chunk_by(|a, b| a.src == b.src) {
        let base = from;
        from += face.len();
        let Some(me) = face.first() else { continue };
        spend(budget, stop, corners.len() / 8 + 1)?;
        let tracks = face
            .iter()
            .flat_map(|l| (0..l.from.len()).map(|i| l.corner(i)));
        let reach = Reach::of(tracks, tol);
        for c in corners.iter().filter(|c| c.reach.meets(&reach)) {
            let way = c.ends[0];
            let was = me.n.dot(way.from) - me.h;
            let is = me.n.dot(way.to) - me.h - me.d;
            let Some(s) = passes(was, is, tol) else {
                continue;
            };
            spend(budget, stop, face.iter().map(|l| l.from.len()).sum())?;
            let on = holding(face, me.n, way.at(s), s, tol);
            if !on.is_empty() {
                let on = on.into_iter().map(|l| base + l);
                let loops = on.chain(c.loops.iter().copied()).collect();
                met.push(Contact { s, loops });
            }
        }
    }
    Ok(met)
}

/// Which loops of `face` hold `p`, a point of its plane, at the part `s` of the move: the ones
/// it is on, else every one where it is inside the face, else none.
fn holding(face: &[Swept], n: Vec3, p: Vec3, s: f64, tol: f64) -> Vec<usize> {
    let hint = if n.x.abs() < 0.6 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let Some(frame) = Frame::new(p.to_point(), n, hint) else {
        return (0..face.len()).collect();
    };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let here = Point2::new(0.0, 0.0);
    let (mut on, mut round) = (Vec::new(), 0);
    for (k, l) in face.iter().enumerate() {
        let at: Vec<Point2> = (0..l.from.len())
            .map(|i| {
                let q = l.corner(i).at(s) - p;
                Point2::new(q.dot(x), q.dot(y))
            })
            .collect();
        let near = |i: usize| -> Vec2 {
            from_segment(here, get(&at, i, here), get(&at, (i + 1) % at.len(), here))
        };
        if (0..at.len()).any(|i| near(i).length() <= tol) {
            on.push(k);
        }
        round += wind(&at, here);
    }
    if on.is_empty() && round != 0 {
        on = (0..face.len()).collect();
    }
    on
}

/// Where edges meet edges across.
fn across(
    edges: &[Part],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, OffsetError> {
    let mut order: Vec<&Part> = edges.iter().collect();
    order.sort_by(|a, b| a.reach.lo.x.total_cmp(&b.reach.lo.x));
    let mut met = Vec::new();
    for (i, a) in order.iter().enumerate() {
        let after = order.get(i + 1..).unwrap_or_default();
        let near = after.partition_point(|b| b.reach.lo.x <= a.reach.hi.x);
        spend(budget, stop, near / 8 + 1)?;
        for b in after.iter().take(near) {
            if !a.reach.meets(&b.reach) {
                continue;
            }
            let n = a.along.cross(b.along);
            let size = n.length();
            if size <= SQUARE {
                continue;
            }
            let n = n * (1.0 / size);
            let gap = |s: f64| b.ends[0].at(s) - a.ends[0].at(s);
            let Some(s) = passes(n.dot(gap(0.0)), n.dot(gap(1.0)), tol) else {
                continue;
            };
            // How far along each edge the two lines meet, then.
            let g = gap(s);
            let on = |e: &Part, t: f64| {
                let end = (e.ends[1].at(s) - e.ends[0].at(s)).dot(e.along);
                t >= end.min(0.0) - tol && t <= end.max(0.0) + tol
            };
            let ta = g.cross(b.along).dot(n) / size;
            let tb = g.cross(a.along).dot(n) / size;
            if on(a, ta) && on(b, tb) {
                let loops = a.loops.iter().chain(&b.loops).copied().collect();
                met.push(Contact { s, loops });
            }
        }
    }
    Ok(met)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, FaceId};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;

    use super::*;
    use crate::join::staged;
    use crate::planar::{Planar, planar_offset};

    /// Whole numbers in a row that tells nothing, the same every time.
    struct Row(u64);

    impl Row {
        fn below(&mut self, n: u64) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            f64::from(u32::try_from((self.0 >> 33) % n).unwrap())
        }
    }

    /// Whether the move was split, and what it made: the volume, the lumps and the faces.
    type Made = (bool, Option<(f64, usize, usize)>);

    fn made(b: &Brep, asks: &[(FaceId, Length)], between: f64) -> Made {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let budget = &mut Budget::unlimited();
        let (split, body) = match planar_offset(b, asks, Some(between), budget, cx) {
            Ok(Some(Planar::Closes { at })) => {
                let done = staged(b, asks, at, between, budget, cx);
                (true, done.ok().map(|d| d.body))
            }
            Ok(Some(Planar::Solid(built))) => (false, Some(built.body)),
            _ => (false, None),
        };
        let read = |b: Brep| {
            let to = scx_mass::RelAccuracy::new(1e-10).unwrap();
            let v = scx_mass::volume(&b, to, &mut Scratch::new(), budget, &stop).unwrap();
            (v.value, b.lumps().count(), b.faces().count())
        };
        (split, body.map(read))
    }

    /// The corner of a slot that passes the side of another closes a strip as the walls go in, and the stages read the move.
    /// As the same walls go out, or a wall is put round two bars that cross so, they do not.
    #[test]
    fn a_strip_is_asked_for_only_as_the_walls_go_in() {
        let doc = Document::default();
        let plain = &mut scx_brep::op::PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = |mid: [f64; 3], turn: f64, size: [f64; 3], cx: &mut scx_brep::op::Cx<'_>| {
            let (s, c) = scx_num::fmath::sincosd(turn);
            let (l, w) = (0.5 * size[0], 0.5 * size[1]);
            let at = Point3::new(mid[0] - c * l + s * w, mid[1] - s * l - c * w, mid[2]);
            let at = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
            let size = size.map(Length::from_mm);
            scx_make::block(&at, size, cx).unwrap().body
        };
        let pair = [(16.0, 25.0, 22.0, 9.0, 90.0), (18.0, 22.0, 26.0, 3.0, 60.0)];
        let [a, b] = pair.map(|(x, y, l, w, turn)| block([x, y, 0.0], turn, [l, w, 20.0], cx));
        let bars = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let mut slots = block([20.0, 25.0, 0.0], 0.0, [40.0, 50.0, 20.0], cx);
        for (x, y, l, w, turn) in pair {
            let tool = block([x, y, -1.0], turn, [l, w, 22.0], cx);
            slots = boolean(&slots, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let closes = |body: &Brep, by: f64| {
            let by = Length::from_mm(by);
            let asks: Vec<(FaceId, Length)> = body.faces().map(|f| (f.id(), by)).collect();
            let budget = &mut Budget::unlimited();
            let closing = crate::planar::strips_close(body, &asks, budget, &Stop::new());
            closing.unwrap().is_some()
        };
        assert!(closes(&slots, -1.0), "the slots, in");
        assert!(!closes(&slots, 1.0), "the slots, out");
        assert!(!closes(&bars, 1.0), "the bars, out");
    }

    /// Whether a strip closes is asked on the caller's work: one unit less than it takes, and any grant below, ends out of
    /// work and not with no answer, and a stop set before ends it at once. Four times the slots take less than sixteen times the
    /// work.
    #[test]
    fn whether_a_strip_closes_is_paid_for() {
        let doc = Document::default();
        let cx = &mut scx_brep::op::PlainCx::new();
        let mut cost = |n: u32| {
            let cx = &mut cx.cx(&doc);
            let block = |at: Point3, turn: f64, size: [f64; 3], cx: &mut scx_brep::op::Cx<'_>| {
                let (s, c) = scx_num::fmath::sincosd(turn);
                let at = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
                let size = size.map(Length::from_mm);
                scx_make::block(&at, size, cx).unwrap().body
            };
            let corner = Point3::new(0.0, 0.0, 0.0);
            let mut b = block(corner, 0.0, [40.0 * f64::from(n), 50.0, 20.0], cx);
            for i in 0..n {
                // the corner of the first slot is 0.13 past the side of the second
                for (x, y, long, wide, turn) in
                    [(16.0, 25.0, 22.0, 9.0, 90.0), (18.0, 22.0, 26.0, 3.0, 60.0)]
                {
                    let (s, c) = scx_num::fmath::sincosd(turn);
                    let (l, w) = (0.5 * long, 0.5 * wide);
                    let x = x + 40.0 * f64::from(i);
                    let at = Point3::new(x - c * l + s * w, y - s * l - c * w, -1.0);
                    let tool = block(at, turn, [long, wide, 22.0], cx);
                    b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
                }
            }
            let asks: Vec<(FaceId, Length)> =
                b.faces().map(|f| (f.id(), Length::from_mm(-1.0))).collect();
            let ask = |grant: u64, stop: &Stop| {
                let mut budget = Budget::new(grant);
                let found = crate::planar::strips_close(&b, &asks, &mut budget, stop);
                (found.map(|c| c.is_some()), budget.used())
            };
            let go = Stop::new();
            let (found, whole) = ask(u64::MAX, &go);
            assert!(found.unwrap(), "{n}");
            assert!(ask(whole, &go).0.unwrap(), "{n}");
            let step = usize::try_from(whole / 200 + 1).unwrap();
            for grant in (0..whole).step_by(step).chain([whole - 1]) {
                let e = ask(grant, &go).0.unwrap_err();
                assert!(matches!(e, OffsetError::Exhausted), "{grant}: {e:?}");
            }
            let halt = Stop::new();
            halt.set();
            assert!(matches!(ask(whole, &halt), (Err(OffsetError::Stopped), _)));
            whole
        };
        let (few, many) = (cost(1), cost(4));
        assert!(many < 16 * few, "{few} {many}");
    }

    /// Pits of random boxes in a cube, and bodies of them, every face moved, by one distance or by
    /// another along each axis: what is made does not depend on where between two contacts the
    /// move is split. An answer that did would be wrong by one of the two at least.
    #[test]
    fn where_a_move_is_split_does_not_show() {
        let doc = Document::default();
        let cx = &mut scx_brep::op::PlainCx::new();
        let block = |lo: [f64; 3], size: [f64; 3], cx: &mut scx_brep::op::Cx<'_>| {
            let at = Point3::new(lo[0], lo[1], lo[2]);
            let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let mut splits = 0;
        for seed in 0..60 {
            let cx = &mut cx.cx(&doc);
            let mut row = Row(seed * 7919 + 13);
            for _ in 0..40 {
                row.below(2);
            }
            let pit = seed % 2 == 0;
            let mut boxes = Vec::new();
            for _ in 0..3 {
                let size = [0; 3].map(|_| 2. + row.below(9));
                let lo = size.map(|w| 3. + row.below(14 - w as u64));
                boxes.push(block(lo, size, cx));
            }
            let (mut b, op) = if pit {
                (block([0.; 3], [20.; 3], cx), BooleanOp::Subtract)
            } else {
                (boxes.remove(0), BooleanOp::Union)
            };
            for tool in &boxes {
                b = boolean(&b, tool, op, cx).unwrap().body;
            }
            for by in [[2., 2., 2.], [3., 1., 2.], [1., 1.5, 2.5]] {
                let out = if pit { 1. } else { -1. };
                let asks: Vec<(FaceId, Length)> = b
                    .faces()
                    .map(|f| {
                        let ps: Vec<Point3> = f.uses().map(|u| u.start().point()).collect();
                        let level = |r: fn(&Point3) -> f64| {
                            ps.iter().all(|p| (r(p) - r(&ps[0])).abs() < 1e-9)
                        };
                        let axis = if level(|p| p.x) {
                            0
                        } else if level(|p| p.y) {
                            1
                        } else {
                            2
                        };
                        (f.id(), Length::from_mm(out * by[axis]))
                    })
                    .collect();
                let (split, is) = made(&b, &asks, BETWEEN);
                splits += usize::from(split);
                for between in [0.31, 0.5, 0.83] {
                    let other = made(&b, &asks, between);
                    let same = match (is, other.1) {
                        (Some(a), Some(b)) => (a.0 - b.0).abs() < 1e-6 && (a.1, a.2) == (b.1, b.2),
                        (a, b) => a.is_none() && b.is_none(),
                    };
                    assert!(
                        same && split == other.0,
                        "seed {seed} by {by:?} split at {between}: {is:?}, {other:?}"
                    );
                }
            }
        }
        assert!(splits > 20, "only {splits} moves were split");
    }

    /// Holes that close one after another: the report holds the work of every stage and of every
    /// search for where to split, those of a stage split again too, and the checks. By hand, on one
    /// budget.
    #[test]
    fn the_work_of_every_stage_is_reported() {
        use scx_brep::op::{Cx, Done, Report};
        type Built = crate::planar::Made;
        let doc = Document::default();
        let plain = &mut scx_brep::op::PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = |lo: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
            let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(Length::from_mm), cx)
                .unwrap()
                .body
        };
        let mut b = block([0.; 3], [60., 20., 10.], cx);
        for (x, w) in [(10., 2.), (22., 4.), (36., 6.), (50., 8.)] {
            let hole = block([x, 6., -1.], [w, w, 12.], cx);
            b = boolean(&b, &hole, BooleanOp::Subtract, cx).unwrap().body;
        }
        let all = |b: &Brep, d: f64| -> Vec<(FaceId, Length)> {
            b.faces().map(|f| (f.id(), Length::from_mm(d))).collect()
        };
        // Each stage's body is checked on the same budget, and what closed in it named: a hole that closes just
        // where the stage ends is looked at for what is left of it.
        let checked =
            |from: &Brep, asks: &[_], built: Built, total: &mut Budget, cx: &mut Cx<'_>| {
                let mut b = built.body;
                cx.metered(total, |cx| crate::join::gate(&mut b, cx))
                    .unwrap();
                let done = Done::new(b, built.changes, Report::empty(0));
                crate::used_up::closures(from, asks, &done, total, cx.stop).unwrap();
                done.body
            };
        let total = &mut Budget::unlimited();
        let (mut body, mut left, mut splits) = (b.clone(), 5., 0);
        loop {
            let now = all(&body, left);
            match planar_offset(&body, &now, Some(BETWEEN), total, cx).unwrap() {
                Some(Planar::Closes { at }) => {
                    let now = all(&body, left * at);
                    let made = planar_offset(&body, &now, Some(BETWEEN), total, cx).unwrap();
                    let Some(Planar::Solid(built)) = made else {
                        panic!("a stage is split again")
                    };
                    body = checked(&body, &now, *built, total, cx);
                    (left, splits) = (left * (1. - at), splits + 1);
                }
                Some(Planar::Solid(built)) => {
                    checked(&body, &now, *built, total, cx);
                    break;
                }
                _ => panic!("refused"),
            }
        }
        assert!(splits > 2, "{splits}");
        let own = &mut Budget::unlimited();
        let asks = all(&b, 5.);
        let Ok(Some(Planar::Closes { at })) = planar_offset(&b, &asks, Some(BETWEEN), own, cx)
        else {
            panic!("nothing closes")
        };
        let done = staged(&b, &asks, at, BETWEEN, own, cx).unwrap();
        // Nothing else to say but which faces were used up.
        let mut report = done.report;
        assert!(!report.closed.is_empty());
        report.closed.clear();
        assert_eq!(report, Report::empty(total.used()));
    }
}
