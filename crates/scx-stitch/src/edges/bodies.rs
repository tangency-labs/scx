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
//!    told apart by choice ([`Lines::twins`]): whichever body gets which, the bodies are the same. One
//!    line is chosen at, and step 2 follows from it.
//!
//! A body inside another with an edge on one of its lines would be a cavity open to the outside there:
//! that is no solid, and the sheets are not told apart ([`Build::solid`]).
//!
//! It is all or nothing: every open edge must end with one partner in its own body, by faces that
//! do not leave it alike. Sheets that lie on each other, a T, or an edge left open anywhere give
//! `None`, and the stitch stands as it was.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::{Coincident, FinOrderError};
use scx_num::budget::{Budget, Stop};
use scx_num::invert::Inversion;
use scx_surface::Surface;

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
        let mut all = Lines {
            lines: Vec::new(),
            joined: (0..self.sheets.len()).collect(),
        };
        for k in 0..pieces.len() {
            stop.check()?;
            let e = edge(k).ok_or_else(lost)?;
            let partners = maybe.get(&k).map_or(&[][..], Vec::as_slice);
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
            within,
            zone,
            mine: Budget::new(share(budget, 2)),
        };
        // Each round joins two bodies or more, or is the last.
        loop {
            let (mut moved, mut choice) = (false, None);
            for n in 0..all.lines.len() {
                stop.check()?;
                let line = all.lines.get(n).cloned().ok_or_else(lost)?;
                budget.charge(line.len() as u64)?;
                let Some(single) = all.single(&line, sheet) else {
                    return Ok(None);
                };
                match single.as_slice() {
                    &[a, b] => {
                        let (a, b) = (sheet(a).ok_or_else(lost)?, sheet(b).ok_or_else(lost)?);
                        union_find::join(&mut all.joined, a, b);
                        moved = true;
                    }
                    &[a, b, c, d] if choice.is_none() => {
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
                            if self.one_surface(sx, sy) && all.twins(sx, sy, sheet) {
                                choice = Some([[sx, p], [sy, q]]);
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
                    Ok(_) => false,
                    Err(FinOrderError::Tied { .. } | FinOrderError::Still { .. }) => true,
                    Err(_) => return Err(lost()),
                }
            }
            _ => true,
        };
        known.of.insert(paired(i, j), read);
        Ok(read)
    }

    /// Whether the sheets `a` and `b` are one face each, on one surface where they leave a line
    /// alike to second order: two planes, cylinders, cones or spheres, which that fixes, or one
    /// surface to the bit.
    fn one_surface(&self, a: usize, b: usize) -> bool {
        let face = |s: usize| {
            let mut faces = self.sheets.get(s)?.faces();
            faces.next().filter(|_| faces.next().is_none())
        };
        let (Some(a), Some(b)) = (face(a), face(b)) else {
            return false;
        };
        a.same_surface(b)
            || matches!(
                (a.surface(), b.surface()),
                (Surface::Plane(_), Surface::Plane(_))
                    | (Surface::Cylinder(_), Surface::Cylinder(_))
                    | (Surface::Cone(_), Surface::Cone(_))
                    | (Surface::Sphere(_), Surface::Sphere(_))
            )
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

/// The pairs of pieces read by [`Build::alike`], and what it reads them with.
struct Alike {
    of: BTreeMap<(usize, usize), bool>,
    /// The pairs proved within coincidence.
    within: BTreeSet<(usize, usize)>,
    zone: f64,
    mine: Budget,
}
