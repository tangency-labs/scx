// Written for solidcorex. Apache-2.0.
//! Which sheets make each body, where several closed bodies stand flush against each other
//! (issue #3701). Two boxes, one on the other with their fronts in one plane, have four faces at the
//! line between the fronts, and two of them leave it alike: no radial order is proved, so the four
//! are no crowd ([`Build::crowds`]). Their other edges tell them apart. [`Build::bodies`] reads the
//! sheets of each body off them, and the stitch is then made of each body's sheets alone
//! ([`Build::bodies_of`]), each with its own edge and its own vertices there.
//!
//! 1. Sheets joined at an edge with one possible partner are of one body.
//! 2. At a line where more meet, a body with two edges there closes there by itself. Where two
//!    bodies have one each and the rest two, those two are one.
//! 3. Where that settles nothing more, two faces that lie on each other with the same outline are
//!    told apart by choice ([`Lines::twins`]): whichever body gets which, the bodies are the same
//!    within coincidence ([`Build::one_surface`]), or one way round is nearer by more. Each face
//!    goes to the body whose edges are proved the nearer ones all along its own ([`nearer`]), and
//!    where its edges lie on both to rounding, proved all along too, to the one it is turned as
//!    ([`Build::sided`]), so that a body gets its own face back. Lines that tell different ways, an
//!    edge nearer to one here and to the other there, or an edge between the two, are in doubt:
//!    nothing is chosen there. Only where the edges are in one place and the faces were turned over
//!    before does the order of the sheets settle it. One line is chosen at, and step 2 follows from it.
//!
//! A body inside another with an edge on one of its lines would be a cavity open to the outside there:
//! that is no solid, and the sheets are not told apart ([`Build::solid`]).
//!
//! It is all or nothing: every open edge must end with one partner in its own body, by faces that
//! do not leave it alike. Sheets that lie on each other, a T, or an edge left open anywhere give
//! `None`, and the stitch stands as it was.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{BodyqError, FaceGap, face_surface_gap};
use scx_brep::{Coincident, Entity, Face, FinOrderError, Operand};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::invert::Inversion;
use scx_num::units::{Length, Resolution};
use scx_surface::{Short, Surface, same_surface};

use super::nearer::{Nearer, nearer};
use super::{Crowd, Piece, SheetEdge, Test, foot, paired, share};
use crate::error::{StitchDefect, StitchError};
use crate::stitch::Build;

fn lost() -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

/// The bodies the sheets make, by each sheet's place.
#[derive(Debug, Clone)]
pub(crate) struct Flush {
    /// The body it is of, named by one of its sheets.
    pub(crate) of: Vec<usize>,
    /// Whether its body has an edge on a line with another's.
    pub(crate) meets: Vec<bool>,
}

/// The lines more than two edges lie on, and the sheets joined so far.
struct Lines {
    /// Each line's pieces, ascending.
    lines: Vec<Vec<usize>>,
    /// The sheets joined, as [`union_find`] keeps them.
    joined: Vec<usize>,
}

impl Lines {
    /// The pieces of the line `n`, paid for before they are read.
    fn line(&self, n: usize, budget: &mut Budget) -> Result<Vec<usize>, StitchError> {
        let line = self.lines.get(n).ok_or_else(lost)?;
        budget.charge(line.len() as u64)?;
        Ok(line.clone())
    }

    /// The pieces of `line` whose body has no other there; `None` where a body has three or more.
    fn single(
        &mut self,
        line: &[usize],
        sheet: impl Fn(usize) -> Option<usize>,
    ) -> Option<Vec<usize>> {
        let mut by: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &k in line {
            let body = union_find::root(&mut self.joined, sheet(k)?);
            by.entry(body).or_default().push(k);
        }
        if by.values().any(|ks| ks.len() > 2) {
            return None;
        }
        let mut out: Vec<usize> = by
            .into_values()
            .filter(|ks| ks.len() == 1)
            .flatten()
            .collect();
        out.sort_unstable();
        Some(out)
    }

    /// Whether the sheets `a` and `b`, neither joined to another yet, have their open edges on the
    /// same lines: one outline.
    fn twins(&mut self, a: usize, b: usize, sheet: impl Fn(usize) -> Option<usize>) -> bool {
        for s in [a, b] {
            let root = union_find::root(&mut self.joined, s);
            let mates =
                (0..self.joined.len()).filter(|&t| union_find::root(&mut self.joined, t) == root);
            if mates.count() != 1 {
                return false;
            }
        }
        let on = |s: usize| -> BTreeSet<usize> {
            let lines = self.lines.iter().enumerate();
            lines
                .filter(|(_, l)| l.iter().any(|&k| sheet(k) == Some(s)))
                .map(|(n, _)| n)
                .collect()
        };
        on(a) == on(b)
    }
}

impl Build<'_> {
    /// The bodies the sheets make (see the module), two or more in all; `None` where the sheets do
    /// not come apart so, and where every line is a crowd already.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn bodies(
        &self,
        maybe: &BTreeMap<usize, Vec<usize>>,
        tests: &[(usize, usize, Test, f64)],
        crowds: &[Crowd],
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Flush>, StitchError> {
        stop.check()?;
        let members: usize = crowds.iter().map(|c| c.order.len()).sum();
        budget.charge((members + maybe.len() + tests.len()) as u64)?;
        let crowded: BTreeSet<usize> = crowds
            .iter()
            .flat_map(|c| c.order.iter().copied())
            .collect();
        let unclear = |(k, v): (&usize, &Vec<usize>)| v.len() > 1 && !crowded.contains(k);
        if !maybe.iter().any(unclear) || tests.iter().any(|t| matches!(t.2, Test::Open(..))) {
            return Ok(None);
        }
        let edge = |k: usize| pieces.get(k).and_then(|p| edges.get(p.edge));
        let sheet = |k: usize| edge(k).map(|e| e.sheet);
        budget.charge((self.sheets.len() + tests.len()) as u64)?;
        let mut all = Lines {
            lines: Vec::new(),
            joined: (0..self.sheets.len()).collect(),
        };
        for k in 0..pieces.len() {
            stop.check()?;
            let e = edge(k).ok_or_else(lost)?;
            let partners = maybe.get(&k).map_or(&[][..], Vec::as_slice);
            budget.charge(1 + partners.len() as u64)?;
            // A sheet's inner edge is closed already. One on another's inner edge (the seams of two
            // walls that lie on each other) joins nothing where they come to be of two bodies.
            if e.fins == 2
                && partners
                    .iter()
                    .all(|&j| edge(j).is_some_and(|e| e.fins == 2))
            {
                continue;
            }
            if e.fins != 1 || partners.is_empty() {
                return Ok(None);
            }
            let mut line: Vec<usize> = partners.to_vec();
            line.push(k);
            line.sort_unstable();
            line.dedup();
            // every piece there a partner of all the others, and of nothing else
            let whole = line
                .iter()
                .all(|m| maybe.get(m).is_some_and(|v| v.len() + 1 == line.len()));
            if !whole || !line.len().is_multiple_of(2) {
                return Ok(None);
            }
            if let &[a, b] = line.as_slice() {
                let (a, b) = (sheet(a).ok_or_else(lost)?, sheet(b).ok_or_else(lost)?);
                union_find::join(&mut all.joined, a, b);
            } else if line.first() == Some(&k) {
                all.lines.push(line);
            }
        }
        let within: BTreeSet<(usize, usize)> = tests
            .iter()
            .filter(|t| matches!(t.2, Test::Within(_)))
            .map(|t| paired(t.0, t.1))
            .collect();
        let mut alike = Alike {
            of: BTreeMap::new(),
            one: BTreeMap::new(),
            within,
            zone,
            mine: Budget::new(share(budget, 2)),
        };
        // Each round joins two bodies or more, or is the last.
        loop {
            let (mut moved, mut choice) = (false, None);
            for n in 0..all.lines.len() {
                stop.check()?;
                let line = all.line(n, budget)?;
                let Some(single) = all.single(&line, sheet) else {
                    return Ok(None);
                };
                match *single.as_slice() {
                    [a, b] => {
                        let (a, b) = (sheet(a).ok_or_else(lost)?, sheet(b).ok_or_else(lost)?);
                        union_find::join(&mut all.joined, a, b);
                        moved = true;
                    }
                    [a, b, c, d] if choice.is_none() => {
                        let mut met = Vec::new();
                        for [x, y, p, q] in [
                            [a, b, c, d],
                            [a, c, b, d],
                            [a, d, b, c],
                            [b, c, a, d],
                            [b, d, a, c],
                            [c, d, a, b],
                        ] {
                            if self.alike(&mut alike, (x, y), edges, pieces, budget, stop)? {
                                met.push([x, y, p, q]);
                            }
                        }
                        if let &[[x, y, p, q]] = met.as_slice() {
                            let (sx, sy) = (sheet(x).ok_or_else(lost)?, sheet(y).ok_or_else(lost)?);
                            // the look for one outline reads every sheet and every line
                            budget.charge((all.joined.len() + pieces.len()) as u64)?;
                            if all.twins(sx, sy, sheet) {
                                let other = [p, q].map(|k| sheet(k).unwrap_or(usize::MAX));
                                let told = self.sided(
                                    &mut all,
                                    &mut alike,
                                    ([sx, sy], other),
                                    (edges, pieces),
                                    budget,
                                    stop,
                                )?;
                                // told by more than coincidence, or the same bodies within it
                                // whichever is taken
                                if let Some((sided, clear)) = told
                                    && (clear
                                        || self.one_surface(&mut alike, (sx, sy), budget, stop)?)
                                {
                                    choice = Some(if sided {
                                        [[sx, p], [sy, q]]
                                    } else {
                                        [[sx, q], [sy, p]]
                                    });
                                }
                            }
                        }
                    }
                    _ => {}
                }
            }
            if moved {
                continue;
            }
            let Some(pairs) = choice else {
                break;
            };
            for [s, k] in pairs {
                union_find::join(&mut all.joined, s, sheet(k).ok_or_else(lost)?);
            }
        }
        // Every body has two edges at each of its lines, whose faces do not lie on each other.
        let mut met = BTreeSet::new();
        for line in std::mem::take(&mut all.lines) {
            stop.check()?;
            budget.charge((line.len() * line.len()) as u64)?;
            for &k in &line {
                met.insert(union_find::root(
                    &mut all.joined,
                    sheet(k).ok_or_else(lost)?,
                ));
            }
            if all.single(&line, sheet).is_none_or(|s| !s.is_empty()) {
                return Ok(None);
            }
            for (n, &i) in line.iter().enumerate() {
                for &j in line.iter().skip(n + 1) {
                    let [a, b] = [i, j].map(sheet);
                    let (a, b) = (a.ok_or_else(lost)?, b.ok_or_else(lost)?);
                    let one = union_find::root(&mut all.joined, a)
                        == union_find::root(&mut all.joined, b);
                    if one && self.alike(&mut alike, (i, j), edges, pieces, budget, stop)? {
                        return Ok(None);
                    }
                }
            }
        }
        budget.charge(all.joined.len() as u64)?;
        let of: Vec<usize> = (0..all.joined.len())
            .map(|s| union_find::root(&mut all.joined, s))
            .collect();
        let meets = of.iter().map(|b| met.contains(b)).collect();
        let several = of.iter().any(|b| of.first() != Some(b));
        Ok(several.then_some(Flush { of, meets }))
    }

    /// Whether the faces at the pieces `i` and `j` of one line leave it alike to second order, or
    /// are not read to leave it apart: what [`Build::crowds`] proves no order of.
    fn alike(
        &self,
        known: &mut Alike,
        (i, j): (usize, usize),
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        if let Some(&a) = known.of.get(&paired(i, j)) {
            return Ok(a);
        }
        let piece = |k: usize| {
            let p = pieces.get(k).ok_or_else(lost)?;
            Ok::<_, StitchError>((edges.get(p.edge).ok_or_else(lost)?, p))
        };
        let (keep, gone) = (piece(i)?, piece(j)?);
        let mid = keep.1.interval.mid();
        let at = keep.0.curve.point(mid);
        let on = foot(
            gone.0.curve,
            at,
            &gone.1.interval,
            &mut known.mine,
            budget,
            stop,
        )?;
        let read = match (on, self.against(keep, gone)) {
            (Ok(Inversion::Inside(f)), Ok(against)) if known.within.contains(&paired(i, j)) => {
                let ways = [
                    Coincident::new(keep.1.at, mid),
                    Coincident::new(gone.1.at, f.at).against(against),
                ];
                match self.draft.radial_order_across(&ways, known.zone) {
                    // an order that rests on an estimate is not proved
                    Ok(order) => order.owed.is_some(),
                    Err(FinOrderError::Tied { .. } | FinOrderError::Still { .. }) => true,
                    Err(_) => return Err(lost()),
                }
            }
            _ => true,
        };
        known.of.insert(paired(i, j), read);
        Ok(read)
    }

    /// Whether the sheets `a` and `b` are one face each and lie on each other within coincidence,
    /// all over: an analytic pair by its parameters, any other by the proved gap of each face
    /// from the other's surface.
    // perf: the proved gap is asked only of two faces with one outline that are not equal analytic
    // surfaces, once for each pair
    fn one_surface(
        &self,
        known: &mut Alike,
        (a, b): (usize, usize),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        if let Some(&one) = known.one.get(&paired(a, b)) {
            return Ok(one);
        }
        let mut pay = |units: usize| {
            stop.check()?;
            budget.charge(units as u64)?;
            Ok::<_, StitchError>(())
        };
        // a sheet's empty slots are passed over one by one
        for s in [a, b] {
            pay(1 + self.sheets.get(s).map_or(0, |b| b.face_slots()))?;
        }
        let face = |s: usize| {
            let body = *self.sheets.get(s)?;
            let mut faces = body.faces();
            faces
                .next()
                .filter(|_| faces.next().is_none())
                .map(|f| (body, f))
        };
        let (Some((ba, fa)), Some((bb, fb))) = (face(a), face(b)) else {
            return Ok(false);
        };
        let boxes = [fa.bounding_box(), fb.bounding_box()];
        let (Some(zone), [Some(xa), Some(xb)]) =
            (Resolution::new(Length::from_mm(known.zone)), boxes)
        else {
            return Ok(false);
        };
        let mut one = same_numbers(fa, fb, &xa.union(xb), zone, &mut pay)?;
        if !one {
            one = true;
            for (s, body, f, to) in [(a, ba, fa, fb), (b, bb, fb, fa)] {
                let near = Length::from_mm(known.zone);
                let gap = face_surface_gap(body, f.id(), None, to.surface(), near, budget, stop);
                one = match gap {
                    Ok(FaceGap::Bounded { .. }) => one,
                    Ok(FaceGap::Undecided {
                        why: Short::Exhausted(e),
                        ..
                    }) => return Err(e.into()),
                    Ok(FaceGap::Undecided {
                        why: Short::Stopped,
                        ..
                    })
                    | Err(BodyqError::Cancelled) => return Err(StitchError::Cancelled),
                    Err(BodyqError::Exhausted { limit }) => {
                        return Err(StitchError::Exhausted { limit });
                    }
                    Err(BodyqError::Defect(_)) => {
                        return Err(StitchError::Defect(StitchDefect::Query {
                            operand: Operand::from_raw(s as u32),
                            at: Entity::Face(f.id()),
                        }));
                    }
                    // proved apart, or not proved one: the line stays open
                    Ok(_) | Err(_) => false,
                };
                if !one {
                    break;
                }
            }
        }
        known.one.insert(paired(a, b), one);
        Ok(one)
    }

    /// Which of two bodies each of two faces with one outline goes to: whether the sheet
    /// `twins[0]` goes to the body of the sheet `other[0]` and `twins[1]` to the other's, rather
    /// than the other way round, and whether the distances alone tell it, by more than coincidence
    /// at every line. `None` where it is in doubt.
    ///
    /// Only the lines that have an edge of all four count, each by itself ([`nearer`]). One
    /// that tells the way decides it, and no other may tell the opposite or be in doubt. Only where
    /// the edges of all four are proved in one place at every such line, the faces are told by the side they
    /// have their material on, and where that says nothing, faces turned over before, the first
    /// goes to the first.
    fn sided(
        &self,
        all: &mut Lines,
        known: &mut Alike,
        (twins, other): ([usize; 2], [usize; 2]),
        (edges, pieces): (&[SheetEdge<'_>], &[Piece]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(bool, bool)>, StitchError> {
        let sheet = |k: usize| {
            pieces
                .get(k)
                .and_then(|p| edges.get(p.edge))
                .map(|e| e.sheet)
        };
        let bodies = other.map(|s| union_find::root(&mut all.joined, s));
        // The way the lines tell, and whether each tells it by more than coincidence.
        let (mut way, mut clear) = (None, true);
        // By how many more lines the faces are turned against each other in the way asked for.
        let mut turned = 0_i64;
        for n in 0..all.lines.len() {
            stop.check()?;
            let line = all.line(n, budget)?;
            let mut at = [None; 4];
            for &k in &line {
                let s = sheet(k).ok_or_else(lost)?;
                let root = union_find::root(&mut all.joined, s);
                let place = twins
                    .iter()
                    .position(|&t| t == s)
                    .or_else(|| bodies.iter().position(|&b| b == root).map(|p| p + 2));
                if let Some(slot) = place.and_then(|p| at.get_mut(p)) {
                    *slot = Some(k);
                }
            }
            let [Some(x), Some(y), Some(p), Some(q)] = at else {
                continue;
            };
            let mut by = 0.0;
            for (twin, own, others) in [(x, p, q), (y, q, p)] {
                let part = |k: usize| {
                    let p = pieces.get(k).ok_or_else(lost)?;
                    let e = edges.get(p.edge).ok_or_else(lost)?;
                    Ok::<_, StitchError>((e.curve, &p.interval))
                };
                let to = [part(own)?, part(others)?];
                match nearer(part(twin)?, to, &mut known.mine, budget, stop)? {
                    Nearer::First(d) if way != Some(false) => (way, by) = (Some(true), by + d),
                    Nearer::Second(d) if way != Some(true) => (way, by) = (Some(false), by + d),
                    Nearer::Alike => {}
                    Nearer::First(_) | Nearer::Second(_) | Nearer::Doubt => return Ok(None),
                }
            }
            clear &= by > known.zone;
            for (i, j, sign) in [(x, p, 1), (y, q, 1), (x, q, -1), (y, p, -1)] {
                turned += i64::from(sign) * i64::from(!self.facing(i, j, edges, pieces)?);
            }
        }
        Ok(Some(match way {
            Some(first) => (first, clear),
            None => (turned <= 0, false),
        }))
    }

    /// Whether the faces at the pieces `i` and `j` of one line have their material on one side when
    /// the two are one edge.
    fn facing(
        &self,
        i: usize,
        j: usize,
        edges: &[SheetEdge<'_>],
        pieces: &[Piece],
    ) -> Result<bool, StitchError> {
        let piece = |k: usize| {
            let p = pieces.get(k).ok_or_else(lost)?;
            Ok::<_, StitchError>((edges.get(p.edge).ok_or_else(lost)?, p))
        };
        let sense = |p: &Piece| {
            let edge = self.draft.edge(p.at).ok_or_else(lost)?;
            let fin = edge.fins().next().ok_or_else(lost)?;
            Ok::<_, StitchError>(fin.sense)
        };
        // the lesser first, so that a pair reads the same whichever way it is asked
        let (keep, gone) = (piece(i.min(j))?, piece(i.max(j))?);
        Ok((sense(keep.1)? == sense(gone.1)?) == self.against(keep, gone)?)
    }

    /// Whether the draft's face `f` is of a body that has an edge on a line with another's.
    pub(crate) fn at_a_line(&self, f: scx_brep::FaceId) -> bool {
        let sheet = self.name_face(f).0.index();
        self.bodies_of
            .is_some_and(|b| b.meets.get(sheet) == Some(&true))
    }

    /// Whether the sheets `a` and `b` may be joined: of one body, where the bodies are known.
    pub(crate) fn one_body(&self, a: usize, b: usize) -> bool {
        self.bodies_of
            .is_none_or(|f| f.of.get(a).is_some_and(|x| f.of.get(b) == Some(x)))
    }
}

/// Whether the faces `a` and `b` lie on one surface by the numbers stored for the two: the same
/// ones, or two of one analytic kind within `zone` over `over`. `pay` is asked before each read.
///
/// Two splines that are not the same numbers are left to the proved gap. Any other pair is read
/// once more, by its kind, and paid for as much again.
fn same_numbers(
    a: Face<'_>,
    b: Face<'_>,
    over: &Extent3d,
    zone: Resolution,
    pay: &mut impl FnMut(usize) -> Result<(), StitchError>,
) -> Result<bool, StitchError> {
    let mut read = 0;
    let same = a.same_surface_by(b, |units| {
        pay(units)?;
        read += units;
        Ok::<_, StitchError>(())
    })?;
    if same
        || matches!(
            (a.surface(), b.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
        )
    {
        return Ok(same);
    }
    pay(1 + read)?;
    Ok(same_surface(a.surface(), b.surface(), over, zone))
}

/// The pairs of pieces read by [`Build::alike`], and what it reads them with.
struct Alike {
    of: BTreeMap<(usize, usize), bool>,
    /// The sheets read by [`Build::one_surface`].
    one: BTreeMap<(usize, usize), bool>,
    /// The pairs proved within coincidence.
    within: BTreeSet<(usize, usize)>,
    zone: f64,
    mine: Budget,
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_brep::{Brep, Document};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_testkit::bodies::made;

    use super::*;

    /// A box's face on a flat net of `n` by 2 points, and the box itself.
    fn on_a_net(n: usize) -> (Brep, Brep) {
        let doc = Document::default();
        let sizes = [20.0, 20.0, 10.0].map(Length::from_mm);
        let body = made::block(&Frame::WORLD, sizes, &doc).unwrap().body;
        let f = body.faces().next().unwrap();
        let over = f.uv_box().unwrap();
        let [(u0, u1), (v0, v1)] =
            [over.x_interval(), over.y_interval()].map(|i| (i.min() - 1.0, i.max() + 1.0));
        let u: Vec<f64> = (0..n)
            .map(|k| u0 + (u1 - u0) * k as f64 / (n - 1) as f64)
            .collect();
        let points = u
            .iter()
            .flat_map(|&u| [v0, v1].map(|v| f.surface().point(Point2::new(u, v)).to_array()))
            .collect();
        // each end twice
        let mut knots = vec![u0];
        knots.extend(&u);
        knots.push(u1);
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![v0, v0, v1, v1]).unwrap(),
            Net::new(n, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let mut d = body.edit();
        d.edit_face(f.id(), |r| r.surface = Surface::Nurbs(Arc::new(net)));
        (d.finish(&doc).unwrap().0, body)
    }

    /// The numbers of a long net are paid for before they are read, a thousand units at the most at
    /// a time, and a stop between two of them ends the reading there. A net and its plane are read
    /// once more by their kinds, for as much again.
    #[test]
    fn a_long_net_is_paid_for_as_it_is_read() {
        let all = |n: usize| {
            let (net, plain) = on_a_net(n);
            let (a, b) = (net.faces().next().unwrap(), plain.faces().next().unwrap());
            let over = a.bounding_box().unwrap();
            let read = |pay: &mut dyn FnMut(usize) -> Result<(), StitchError>| {
                same_numbers(a, b, &over, Resolution::DEFAULT, &mut |n| pay(n))
            };
            let mut asked = Vec::new();
            let same = read(&mut |n| {
                asked.push(n);
                Ok(())
            });
            assert!(!same.unwrap());
            let units: usize = asked.iter().sum();
            for (limit, enough) in [(units, true), (units - 1, false), (units / 3, false)] {
                let mut budget = Budget::new(limit as u64);
                let got = read(&mut |n| Ok(budget.charge(n as u64)?));
                assert_eq!(got.is_ok(), enough, "{n}: {limit} of {units}");
                assert!(enough || matches!(got, Err(StitchError::Exhausted { .. })));
            }
            for after in 0..asked.len() {
                let (stop, mut calls) = (Stop::new(), 0);
                let got = read(&mut |_| {
                    calls += 1;
                    if calls > after {
                        stop.set();
                    }
                    Ok(stop.check()?)
                });
                assert!(matches!(got, Err(StitchError::Cancelled)), "{n}: {after}");
                assert_eq!(calls, after + 1, "{n}");
            }
            (units, asked.len())
        };
        let ((few, _), (many, times)) = (all(4096), all(16384));
        assert!(3 * few < many && many < 5 * few, "{few} {many}");
        assert!(times > 3, "{times}");
    }
}
