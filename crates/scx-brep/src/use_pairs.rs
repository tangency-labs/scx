// Written for solidcorex. Apache-2.0.
//! Which uses of an edge belong together (scx#3250): [`UsePairs`] reads a body once and then gives any
//! edge's pairs of uses. It changes nothing, and it does not check the body.
//!
//! Where a body touches itself, or two blocks touch, along an edge, more than two faces share it. Its
//! uses are kept in order round it, and each face knows on which side the material lies, so the edge can
//! be read as one edge for each pair of faces, as a kernel with two faces an edge would hold it.
//!
//! - **In a solid** each wedge of material round the edge is a pair. The wedges are taken for each piece
//!   of material by itself. Where a face would be in two pairs of one piece, that piece's uses are paired
//!   across the space between its wedges instead, as long as no face is then in two pairs; else they stay
//!   paired across the material.
//! - **In a sheet** two uses are a pair and every other one stands alone. The two are those whose faces
//!   run on into each other the straightest: the through plate of a T. They are read at the edge's middle
//!   and near both its ends and nowhere else. They have to be the same two at all three places, and
//!   straighter than any other two by more than the directions' uncertainty. Three sheets at even angles
//!   or a cross have no such two: [`EdgePairs::Tied`]. A piece of a divided edge is judged by itself, so where the angles between the
//!   faces change along the edge a piece may have a pair that the whole edge has not.
//! - **An edge of two uses** is one pair, also where its faces are tangent; an edge of one use, one
//!   single; an edge without a use has none.
//!
//! **A piece of material** is what holds together through more than an edge or a vertex. Two blocks that
//! only touch are two pieces, though one region and one shell. It is told by walls: face sides that bound
//! one wedge of material at an edge are of one piece. At one edge that is exact: wedges of one piece have
//! walls that join. The walls of a cavity that touch the outside along no edge join none of the outer
//! walls, and are given as a piece of their own.
//!
//! **An order that is not certain.** Three uses or more are paired by their order round the edge, which
//! has to be shown right by the faces' directions there, or by their bends where two leave it the same way
//! ([`crate::radial_tie`]). Where neither tells them apart the answer is [`EdgePairs::Uncertain`]. An
//! order shown right by an estimate counts, and [`UsePairs::owed`] says what proof it owes.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find::{join, root};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;

use crate::brep::Brep;
use crate::check::after;
use crate::check::radial::{Found, Right, found_right, ways};
use crate::draft::TIED;
use crate::id::{EdgeId, FaceId};
use crate::need::Unsettled;
use crate::record::{FaceSide, Fin};

/// Where a sheet's straightest two are read, as fractions of the edge: its middle and near both ends.
const PLACES: [f64; 3] = [0.5, 0.01, 0.99];

/// The table slots, uses or pairs of faces read from one payment, and look at the stop, to the next.
const BLOCK: usize = 256;

/// A piece of material, named by the lowest of the face sides that bound it.
///
/// Two are equal exactly where the walls are of one piece ([module](self)). The name is local to its body.
/// It stands for face sides that join, not for a solid: the walls of a cavity can have a name of their
/// own, so the names are no count of solids and don't say what lies in what. A saved body keeps its ids, so
/// the name is the same when it is read back. An operation or [`Brep::compact`] may number the faces anew
/// and so name the same piece by another; which uses share a piece does not change with the numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub struct Piece {
    /// The face.
    pub face: FaceId,
    /// Its side the piece lies on.
    pub side: FaceSide,
}

/// What lies between the two uses of a pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Across {
    /// A wedge of the piece's material.
    Material,
    /// The space between two wedges of one piece, which may hold a wedge of another.
    Space,
    /// Nothing that tells: the faces have no material on either side.
    Sheet,
    /// The faces have material on both sides, as a wall between two cells has.
    Inside,
}

/// Uses of an edge that belong together.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct UsePair {
    /// A use. Of two with material or space between them, the one that comes first counter-clockwise
    /// about the edge; of a sheet's two, either.
    pub first: Fin,
    /// The use that belongs to it, or `None` where it stands alone.
    pub second: Option<Fin>,
    /// What lies between them; for a use alone, what lies beside its face.
    pub across: Across,
    /// The piece of material both bound. `None` in a sheet, between cells, and where the uncertain order
    /// at some other edge leaves open what the piece holds.
    pub piece: Option<Piece>,
}

/// An edge's pairs of uses, or why it has none and then all its uses, each once, by their faces' ids and
/// of one face the forward one first: a caller can still go through them. A match on it needs an arm for
/// answers yet to come.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum EdgePairs {
    /// Every use of the edge once, in a pair or alone. The list is a set: its order means nothing.
    Pairs(Vec<UsePair>),
    /// The order of the faces round `edge` is not certain: two of them leave it the same way and bend
    /// alike, or one cannot be read. It is the edge asked about, or another at which the order decides
    /// whether two of this edge's wedges are one piece.
    Uncertain {
        /// The edge.
        edge: EdgeId,
        /// The uses of the edge asked about.
        uses: Vec<Fin>,
    },
    /// A sheet's edge of three uses or more at which no two faces run on into each other straighter than
    /// any other two at its middle and near both its ends, or not the same two at all three places.
    Tied {
        /// The edge's uses.
        uses: Vec<Fin>,
    },
    /// Material and space do not take turns round the edge: a sheet's face ends on a solid there, or cells
    /// share a wall. No rule says which uses belong together.
    Mixed {
        /// The edge's uses.
        uses: Vec<Fin>,
    },
}

/// The order round an edge of more than two uses.
#[derive(Debug, Clone, Copy)]
enum Around {
    Uncertain,
    /// The places among the fins of the two that are a pair; `None` in a solid, and in a sheet with no
    /// such two.
    Certain(Option<[usize; 2]>),
}

/// A body read for the pairs of its edges' uses ([module](self)): one walk over the body, then any edge.
#[derive(Debug, Clone)]
pub struct UsePairs<'a> {
    body: &'a Brep,
    /// For each face side, two a face, the lowest of its piece's.
    piece: Vec<usize>,
    /// The pieces that an edge of uncertain order may make one: for each piece, the group's lowest and
    /// such an edge.
    perhaps: BTreeMap<usize, (usize, EdgeId)>,
    around: BTreeMap<EdgeId, Around>,
    owed: Option<Owed>,
}

const fn slot(face: FaceId, side: FaceSide) -> usize {
    2 * face.index() + side as usize
}

/// Pays for so much work before it is done, and looks at the stop.
type Pay<'a> = dyn FnMut(usize) -> Result<(), Unsettled> + 'a;

/// Pays from `budget`, and ends once `stop` is set.
fn pay_from(budget: &mut Budget, stop: &Stop) -> impl FnMut(usize) -> Result<(), Unsettled> {
    move |work| {
        stop.check().map_err(|_| Unsettled::Stopped)?;
        budget.charge(work as u64).map_err(Unsettled::Exhausted)
    }
}

impl Brep {
    /// `fins`, uses of one edge in radial order, each paired with the next across the material between
    /// them, or across the space. `None` where material and space do not take turns about the edge.
    ///
    /// It trusts the order it is given, and takes the fins of one piece of material as well as all of the
    /// edge's. [`UsePairs`] is the choice where the order has to be checked and the pieces told apart.
    #[must_use]
    pub fn fins_across(&self, fins: &[Fin], material: bool) -> Option<Vec<[Fin; 2]>> {
        let mut out = Vec::new();
        for (i, &fin) in fins.iter().enumerate() {
            let next = *fins.get((i + 1) % fins.len())?;
            // the sector a fin turns into: a forward use's front, a reversed use's back
            if self.solid_at(fin.face, after(fin.sense))? == material {
                out.push([fin, next]);
            }
        }
        let whole: BTreeSet<_> = (out.iter().flatten())
            .map(|f| slot(f.face, after(f.sense)))
            .collect();
        (2 * out.len() == fins.len() && whole.len() == fins.len()).then_some(out)
    }

    fn solid_at(&self, face: FaceId, side: FaceSide) -> Option<bool> {
        Some(self.face(face)?.shell(side).region().is_solid())
    }
}

impl<'a> UsePairs<'a> {
    /// Reads `body`: its edges, and round each of more than two uses the faces.
    ///
    /// # Errors
    ///
    /// [`Unsettled`] when the budget runs out or `stop` is set.
    pub fn read(body: &'a Brep, budget: &mut Budget, stop: &Stop) -> Result<Self, Unsettled> {
        Self::paid(body, &mut pay_from(budget, stop))
    }

    /// [`Self::read`] on the caller's `pay`.
    fn paid(body: &'a Brep, pay: &mut Pay<'_>) -> Result<Self, Unsettled> {
        let sides = 2 * body.face_slots();
        pay(1 + sides.div_ceil(BLOCK))?;
        let mut piece: Vec<usize> = (0..sides).collect();
        let mut around = BTreeMap::new();
        let mut unsure: Vec<(EdgeId, Vec<usize>)> = Vec::new();
        let mut owed = None;
        for i in 0..body.edge_slots() {
            if i % BLOCK == 0 {
                pay(1)?;
            }
            let Some(edge) = u32::try_from(i).ok().map(EdgeId::from_raw) else {
                continue;
            };
            let Some(e) = body.edge(edge) else {
                continue;
            };
            pay(1 + e.fins().len())?;
            let fins: Vec<Fin> = e.fins().collect();
            if fins.len() > 2 {
                let found = body.around(edge, &fins, &mut owed, pay)?;
                around.insert(edge, found);
                if matches!(found, Around::Uncertain) {
                    let bound = (fins.iter())
                        .flat_map(|f| FaceSide::BOTH.map(|s| (f.face, s)))
                        .filter(|&(f, s)| body.solid_at(f, s) == Some(true))
                        .map(|(f, s)| slot(f, s));
                    unsure.push((edge, bound.collect()));
                    continue;
                }
            }
            for (fin, next) in fins.iter().zip(fins.iter().cycle().skip(1)) {
                let side = after(fin.sense);
                if fins.len() > 1 && body.solid_at(fin.face, side) == Some(true) {
                    let other = after(next.sense).other();
                    join(&mut piece, slot(fin.face, side), slot(next.face, other));
                }
            }
        }
        pay(sides.div_ceil(BLOCK))?;
        for i in 0..sides {
            let least = root(&mut piece, i);
            if let Some(p) = piece.get_mut(i) {
                *p = least;
            }
        }
        let perhaps = perhaps_one(&piece, &unsure, pay)?;
        Ok(Self {
            body,
            piece,
            perhaps,
            around,
            owed,
        })
    }

    /// The proof owed where the order round some edge of the body was found right by an estimate only.
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        self.owed
    }

    /// The pairs of `edge`'s uses; `None` for an edge the body does not have.
    ///
    /// Each call makes the lists it gives anew: for `k` uses, up to `O(k log k)` work and `O(k)` space.
    /// Ask once an edge, not once a use.
    #[must_use]
    pub fn of(&self, edge: EdgeId) -> Option<EdgePairs> {
        let fins: Vec<Fin> = self.body.edge(edge)?.fins().collect();
        Some(match *fins.as_slice() {
            [] => EdgePairs::Pairs(Vec::new()),
            [a] => EdgePairs::Pairs(vec![self.held(a, None)]),
            [a, b] => {
                // the use whose face turns into the material first
                let turned = self.solid(a, true) != Some(true) && self.solid(b, true) == Some(true);
                let (a, b) = if turned { (b, a) } else { (a, b) };
                EdgePairs::Pairs(vec![self.held(a, Some(b))])
            }
            _ => match self.around.get(&edge) {
                Some(&Around::Certain(sheet)) => self.shared(&fins, sheet),
                _ => EdgePairs::Uncertain {
                    edge,
                    uses: listed(&fins),
                },
            },
        })
    }

    /// Whether there is material beside a fin's face, on the side it turns into counter-clockwise about
    /// the edge (`after`) or the side it comes from.
    fn solid(&self, fin: Fin, after: bool) -> Option<bool> {
        self.body.solid_at(fin.face, side(fin, after))
    }

    /// The piece of material on that side of a fin's face, by its lowest slot.
    fn piece_at(&self, fin: Fin, after: bool) -> Option<usize> {
        self.piece.get(slot(fin.face, side(fin, after))).copied()
    }

    /// A piece's name, where what it holds is certain.
    fn name(&self, piece: usize) -> Option<Piece> {
        if self.perhaps.contains_key(&piece) {
            return None;
        }
        let face = FaceId::from_raw(u32::try_from(piece / 2).ok()?);
        let side = FaceSide::BOTH
            .into_iter()
            .find(|&s| slot(face, s) == piece)?;
        Some(Piece { face, side })
    }

    /// One use alone or an edge's only two, by what lies beside the first one's face.
    fn held(&self, first: Fin, second: Option<Fin>) -> UsePair {
        let (across, at) = match [true, false].map(|x| self.solid(first, x) == Some(true)) {
            [true, true] => (Across::Inside, None),
            [false, false] => (Across::Sheet, None),
            [x, _] => (Across::Material, self.piece_at(first, x)),
        };
        UsePair {
            first,
            second,
            across,
            piece: at.and_then(|p| self.name(p)),
        }
    }

    /// The pairs of more than two uses in a certain order ([module](self)).
    fn shared(&self, fins: &[Fin], sheet: Option<[usize; 2]>) -> EdgePairs {
        let mixed = || EdgePairs::Mixed { uses: listed(fins) };
        let beside = |x: bool| fins.iter().map(move |&f| self.solid(f, x) == Some(true));
        if !beside(true).chain(beside(false)).any(|solid| solid) {
            let Some([a, b]) = sheet else {
                return EdgePairs::Tied { uses: listed(fins) };
            };
            let mut out = Vec::with_capacity(fins.len() - 1);
            for (i, &f) in fins.iter().enumerate() {
                if i == a {
                    out.push(self.held(f, fins.get(b).copied()));
                } else if i != b {
                    out.push(self.held(f, None));
                }
            }
            return EdgePairs::Pairs(out);
        }
        // each face with material on one side, and material and space by turns
        if beside(true).zip(beside(false)).any(|(a, b)| a == b)
            || self.body.fins_across(fins, true).is_none()
        {
            return mixed();
        }
        // each piece's uses, in their order round the edge
        let mut pieces: BTreeMap<usize, Vec<Fin>> = BTreeMap::new();
        for &f in fins {
            let Some(p) = self.piece_at(f, self.solid(f, true) == Some(true)) else {
                return mixed();
            };
            pieces.entry(p).or_default().push(f);
        }
        let mut groups = BTreeSet::new();
        for p in pieces.keys() {
            if let Some(&(group, edge)) = self.perhaps.get(p)
                && !groups.insert(group)
            {
                return EdgePairs::Uncertain {
                    edge,
                    uses: listed(fins),
                };
            }
        }
        let mut out = Vec::with_capacity(fins.len() / 2);
        for (piece, held) in pieces {
            let Some(mut pairs) = self.body.fins_across(&held, true) else {
                return mixed();
            };
            let mut across = Across::Material;
            if !once(&pairs)
                && let Some(over) = self.body.fins_across(&held, false).filter(|p| once(p))
            {
                (pairs, across) = (over, Across::Space);
            }
            let piece = self.name(piece);
            out.extend(pairs.into_iter().map(|[first, second]| UsePair {
                first,
                second: Some(second),
                across,
                piece,
            }));
        }
        EdgePairs::Pairs(out)
    }
}

/// The pieces, by the lowest slot of each in `piece`, that an edge of uncertain order may make one with
/// another ([`UsePairs::perhaps`]); `unsure` holds such edges with the face sides that bound material there.
fn perhaps_one(
    piece: &[usize],
    unsure: &[(EdgeId, Vec<usize>)],
    pay: &mut Pay<'_>,
) -> Result<BTreeMap<usize, (usize, EdgeId)>, Unsettled> {
    let mut perhaps = BTreeMap::new();
    if unsure.is_empty() {
        return Ok(perhaps);
    }
    pay(piece.len().div_ceil(BLOCK))?;
    let mut group = piece.to_vec();
    for (_, bound) in unsure {
        pay(bound.len())?;
        for w in bound.windows(2) {
            if let [a, b] = *w {
                join(&mut group, a, b);
            }
        }
    }
    for (edge, bound) in unsure {
        pay(bound.len())?;
        let pieces: BTreeSet<usize> = (bound.iter())
            .filter_map(|&s| piece.get(s).copied())
            .collect();
        if pieces.len() > 1 {
            for p in pieces {
                let whole = root(&mut group, p);
                perhaps.entry(p).or_insert((whole, *edge));
            }
        }
    }
    Ok(perhaps)
}

/// The side of its face a fin turns into, or comes from.
const fn side(fin: Fin, into: bool) -> FaceSide {
    let side = after(fin.sense);
    if into { side } else { side.other() }
}

/// An edge's uses by their faces' ids, of one face the forward one first.
fn listed(fins: &[Fin]) -> Vec<Fin> {
    let mut uses = fins.to_vec();
    uses.sort_by_key(|f| (f.face, matches!(f.sense, Sense::Reversed)));
    uses
}

/// Whether no face is in two of `pairs`.
fn once(pairs: &[[Fin; 2]]) -> bool {
    let mut seen = BTreeSet::new();
    (pairs.iter()).all(|&[a, b]| seen.insert(a.face) && (a.face == b.face || seen.insert(b.face)))
}

impl Brep {
    /// Reads the order round an edge of more than two uses, each reading of its faces paid for first.
    fn around(
        &self,
        edge: EdgeId,
        fins: &[Fin],
        owed: &mut Option<Owed>,
        pay: &mut Pay<'_>,
    ) -> Result<Around, Unsettled> {
        let uses: Vec<Found<'_>> = (fins.iter())
            .map(|&fin| self.found(edge, fin, pay))
            .collect::<Result<_, _>>()?;
        let (t, res) = (self.tables(), self.resolution());
        let Some(Right(found)) = found_right(t, res, edge, &uses, pay)? else {
            return Ok(Around::Uncertain);
        };
        *owed = owed.or(found);
        let sheet = (fins.iter())
            .flat_map(|f| FaceSide::BOTH.map(|s| self.solid_at(f.face, s)))
            .all(|solid| solid == Some(false));
        if !sheet {
            return Ok(Around::Certain(None));
        }
        let mut two = [None; 3];
        for (two, at) in two.iter_mut().zip(PLACES) {
            if let Some(ways) = ways(t, res, edge, &uses, at, pay)? {
                *two = straightest(&ways, pay)?;
            }
        }
        let [middle, low, high] = two;
        Ok(Around::Certain(
            middle.filter(|_| middle == low && middle == high),
        ))
    }

    /// The use behind `fin`, its face's loops paid for block by block as they are searched.
    fn found(&self, edge: EdgeId, fin: Fin, pay: &mut Pay<'_>) -> Result<Found<'_>, Unsettled> {
        let Some(face) = self.face(fin.face) else {
            return Ok(None);
        };
        let face = face.record();
        for l in &face.loops {
            pay(1)?;
            for uses in l.uses.chunks(BLOCK) {
                pay(1)?;
                let mut uses = uses.iter();
                if let Some(u) = uses.find(|u| u.edge == edge && u.sense == fin.sense) {
                    return Ok(Some((face, u)));
                }
            }
        }
        Ok(None)
    }
}

/// The places of the two of `ways`, each a unit direction and how far off it may be, that are most nearly
/// opposite; `None` where another two may be as nearly. Each block of pairs is paid for before it is read.
fn straightest(ways: &[(Vec3, f64)], pay: &mut Pay<'_>) -> Result<Option<[usize; 2]>, Unsettled> {
    let mut left = 0;
    let mut best: Option<([usize; 2], f64, f64)> = None;
    let mut next = f64::INFINITY;
    // how far each two are from opposite, and how far off that may be
    for (i, &(a, da)) in ways.iter().enumerate() {
        for (j, &(b, db)) in ways.iter().enumerate().skip(i + 1) {
            if left == 0 {
                pay(1)?;
                left = BLOCK;
            }
            left -= 1;
            let (bent, off) = ((a + b).length(), TIED + da + db);
            if best.is_none_or(|(_, least, _)| bent < least) {
                next = next.min(best.map_or(f64::INFINITY, |(_, bent, off)| bent - off));
                best = Some(([i, j], bent, off));
            } else {
                next = next.min(bent - off);
            }
        }
    }
    Ok(best
        .filter(|&(_, bent, off)| bent + off < next)
        .map(|(two, ..)| two))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::document::Document;
    use crate::draft::Draft;
    use crate::id::RegionId;
    use crate::record::{
        EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, ShellRecord, UseGeom, VertexRecord,
    };
    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::{Plane, Surface};

    /// Pieces 0, 2, 5 and 7 of eight face sides. One edge of uncertain order bounds 0 and 2, another 2 and
    /// 5: the three may be one, and each names an edge that says so. A third bounds 7 alone, which changes
    /// nothing.
    #[test]
    fn pieces_that_meet_at_an_edge_of_uncertain_order_may_be_one() {
        let piece = [0, 0, 2, 2, 2, 5, 5, 7];
        let [a, b, c] = [11, 12, 13].map(EdgeId::from_raw);
        let unsure = [(a, vec![1, 3]), (b, vec![4, 6]), (c, vec![7, 7])];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let found = perhaps_one(&piece, &unsure, &mut pay_from(&mut budget, &stop)).unwrap();
        let want = BTreeMap::from([(0, (0, a)), (2, (0, a)), (5, (0, b))]);
        assert_eq!(found, want);
        let mut short = Budget::new(budget.used() - 1);
        let short = perhaps_one(&piece, &unsure, &mut pay_from(&mut short, &stop));
        assert!(matches!(short, Err(Unsettled::Exhausted(_))));
    }

    /// `n` square sheets on the `z` axis, a degree or less from one to the next and from 0 to 180 degrees
    /// in all, and their shared edge: the first and the last are the straightest two.
    fn fan(n: u32) -> (Brep, EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let up = Vec3::new(0.0, 0.0, 1.0);
        let vertex = |d: &mut Draft, p| d.add_vertex(VertexRecord::new(p)).unwrap();
        let line = |d: &mut Draft, [a, b]: [Point3; 2], ends| {
            let curve = Curve::Line(Line::new(a, b - a).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap()
        };
        let foot = [Point3::ORIGIN, Point3::ORIGIN + up];
        let at = foot.map(|p| vertex(&mut d, p));
        let axis = line(&mut d, foot, at);
        for i in 0..n {
            let turn = core::f64::consts::PI * f64::from(i) / f64::from(n - 1);
            let (sin, cos) = scx_num::fmath::sin_cos(turn);
            let out = Vec3::new(cos, sin, 0.0);
            let far = foot.map(|p| p + out);
            let to = far.map(|p| vertex(&mut d, p));
            let uses = [
                axis,
                line(&mut d, [foot[1], far[1]], [at[1], to[1]]),
                line(&mut d, [far[1], far[0]], [to[1], to[0]]),
                line(&mut d, [far[0], foot[0]], [to[0], at[0]]),
            ]
            .map(|e| EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN)));
            let frame = Frame::new(foot[0], up.cross(out), up).unwrap();
            let on = Surface::Plane(Plane::new(frame));
            let loops = vec![LoopRecord::new(uses.to_vec())];
            let f = d
                .add_face(FaceRecord::new(on, [shell, shell], loops))
                .unwrap();
            d.write_pcurves(f, &doc).unwrap();
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, axis)
    }

    /// A stop set during the search for a crowded sheet edge's straightest two ends it at the next look,
    /// not more than a block of pairs later, and is no tie.
    #[test]
    fn a_stop_among_the_pairs_of_a_crowded_sheet_edge_ends_the_reading() {
        let (body, axis) = fan(200);
        let fins: Vec<Fin> = body.edge(axis).unwrap().fins().collect();
        let mut looks = 0;
        let read = |at: Option<usize>, looks: &mut usize| {
            let stop = Stop::new();
            *looks = 0;
            body.around(axis, &fins, &mut None, &mut |_| {
                *looks += 1;
                stop.check().map_err(|_| Unsettled::Stopped)?;
                if Some(*looks) == at {
                    stop.set();
                }
                Ok(())
            })
        };
        let found = read(None, &mut looks).unwrap();
        assert!(
            matches!(found, Around::Certain(Some([0, 199]))),
            "{found:?}"
        );
        // 19,900 pairs in blocks of 256 are the last looks of all
        let (all, blocks) = (looks, 19_900_usize.div_ceil(BLOCK));
        for before in [blocks - 1, blocks / 2, 1] {
            let got = read(Some(all - before), &mut looks);
            assert!(matches!(got, Err(Unsettled::Stopped)), "{got:?}");
            assert_eq!(looks, all - before + 1);
        }
    }
}
