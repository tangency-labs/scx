// Written for solidcorex. Apache-2.0.
//! Which way sheets face across an edge of three or more of them (row `PF7242`), for a result
//! left as sheets: sheets proved to run on smoothly into each other there face one way.
//!
//! Such an edge has no parity to read: of three sheets that meet along a line no choice of
//! sides suits every two. Two of them that continue each other as one smooth sheet would, the
//! halves of a floor with a rib standing on their joint, are still one sheet to the user, and
//! an offset of the body must move both one way.
//!
//! - **Partners.** Two faces at the edge proved to run on into each other and into no other
//!   ([`scx_bodyq::partners`], the rule `scx-offset`'s thicken reads such an edge by too). A pair
//!   not proved is no pair, and nothing is sampled. A cross has two pairs.
//! - **Sets.** What turns is a whole set of faces joined across edges of two fins, whose
//!   relative sides those edges fix ([`Build::face_one_way`]). A set's vote, the smaller side
//!   turned over, chooses its overall side only where no partner does.
//! - **Which side** ([`Build::kept`]). Each group of sets linked by partners is solved once, from
//!   the sides the sheets were given with, before anything is turned: of the sheets with a
//!   partner in the group the first given keeps its side, and every other set follows. First
//!   in the group, not at each edge: of two edges on one floor in three strips, the middle strip
//!   may be the first at one and still follow the strip past the other. The number of faces does
//!   not count, so splitting a face turns nothing, and no face's id is read.
//! - **Left to the vote.** A set that closes on itself is not turned by a partner, for its sides
//!   are its inside and outside; nor is one that had to be gathered in parts, whose folded edges
//!   hold the parts against each other. Where the links of a group contradict each other, or
//!   what must keep its side does not agree, the group has the sides its sets' votes give: that
//!   is no fault of the body.
//!
//! The senses are read from the joined draft, whose faces are turned only after the solve: the
//! edge then has one curve with every face's pcurve on it, which sheets whose own edges run
//! apart or at another pace do not give before.
//!
//! The pin has no such edge to read: it joins two of the three (docs/12
//! `three-sheets-on-one-edge-joins-two`) and turns the later of those.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_bodyq::{AtEdge, BodyqError, Partner, partners};
use scx_brep::{Draft, EdgeShape, FaceId, UseGeom};
use scx_num::budget::{Budget, Stop};

use crate::edges::share;
use crate::error::{StitchDefect, StitchError};
use crate::stitch::Build;

/// A connected set of sheet faces, across edges of two fins.
pub(crate) struct FaceSet {
    pub(crate) faces: Vec<FaceId>,
    /// One labelling took it all; otherwise it was gathered in parts.
    pub(crate) whole: bool,
}

/// Two partners at an edge, their sets (perhaps one), and whether they face apart as the sets'
/// votes leave them.
struct Link {
    faces: [FaceId; 2],
    sets: [usize; 2],
    apart: bool,
}

fn lost() -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

impl Build<'_> {
    /// Changes `turn`, the faces the vote of each of `sets` turns over, so that each group of
    /// sets linked by partners faces as its first given sheet with a partner does (module
    /// docs).
    ///
    /// # Errors
    ///
    /// [`StitchError::Exhausted`] when `budget` runs out and [`StitchError::Cancelled`] when
    /// `stop` is set. A pair whose own share runs out is left open, not an error.
    pub(crate) fn run_on(
        &self,
        sets: &[FaceSet],
        turn: &mut BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let links = self.links(sets, turn, budget, stop)?;
        let mut next: BTreeMap<usize, Vec<&Link>> = BTreeMap::new();
        for l in &links {
            for k in l.sets {
                next.entry(k).or_default().push(l);
            }
        }
        let mut seen: BTreeSet<usize> = BTreeSet::new();
        let mut flips = Vec::new();
        for &seed in next.keys() {
            if seen.contains(&seed) {
                continue;
            }
            // Whether each set of the group is turned from its vote where the seed is not.
            let mut group = BTreeMap::from([(seed, false)]);
            let mut queue = VecDeque::from([seed]);
            let mut agrees = true;
            while let Some(k) = queue.pop_front() {
                let mine = group.get(&k).copied().ok_or_else(lost)?;
                for l in next.get(&k).into_iter().flatten() {
                    let [a, b] = l.sets;
                    let other = if a == k { b } else { a };
                    let want = mine ^ l.apart;
                    if let Some(&has) = group.get(&other) {
                        agrees &= has == want;
                    } else {
                        group.insert(other, want);
                        queue.push_back(other);
                    }
                }
            }
            seen.extend(group.keys());
            if agrees && let Some(side) = self.kept(sets, &links, &group, turn)? {
                flips.extend(group.iter().filter(|&(_, &g)| g != side).map(|(&k, _)| k));
            }
        }
        for k in flips {
            for &f in &sets.get(k).ok_or_else(lost)?.faces {
                if !turn.remove(&f) {
                    turn.insert(f);
                }
            }
        }
        Ok(())
    }

    /// The sets of `group` (as it tells the two sides apart) that keep their vote: those that
    /// leave the first given sheet with a partner on the side it was given, every set that
    /// may not turn among them. `None` where these do not agree, the first sheet's own faces
    /// included. The one place that chooses.
    fn kept(
        &self,
        sets: &[FaceSet],
        links: &[Link],
        group: &BTreeMap<usize, bool>,
        turn: &BTreeSet<FaceId>,
    ) -> Result<Option<bool>, StitchError> {
        let partners = || {
            links
                .iter()
                .flat_map(|l| l.sets.into_iter().zip(l.faces))
                .filter_map(|(k, f)| Some((*group.get(&k)?, f, self.name_face(f).0)))
        };
        let first = partners().map(|(_, _, given)| given).min();
        // A face its vote turns is back on its given side where its set is turned from the vote.
        let mut sides: Vec<bool> = partners()
            .filter(|&(_, _, given)| Some(given) == first)
            .map(|(g, f, _)| g ^ turn.contains(&f))
            .collect();
        for (&k, &g) in group {
            let set = sets.get(k).ok_or_else(lost)?;
            if !set.whole || closed(&self.draft, set)? {
                sides.push(g);
            }
        }
        let side = sides.first().copied();
        Ok(side.filter(|s| sides.iter().all(|x| x == s)))
    }

    /// The partners at the draft's edges of more than two fins, all of
    /// them sheet faces'. Nothing is turned yet: `turn` is what the votes would turn.
    fn links(
        &self,
        sets: &[FaceSet],
        turn: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Link>, StitchError> {
        let d = &self.draft;
        let many: Vec<_> = d.edges().filter(|e| e.fins().len() > 2).collect();
        if many.is_empty() {
            return Ok(Vec::new());
        }
        let set_of: BTreeMap<FaceId, usize> = sets
            .iter()
            .enumerate()
            .flat_map(|(k, s)| s.faces.iter().map(move |&f| (f, k)))
            .collect();
        // One more than the edges: a part of the budget is kept for what follows.
        let each = share(budget, many.len() + 1);
        let mut links = Vec::new();
        for e in many {
            stop.check()?;
            let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
                continue;
            };
            let uses = e.uses().collect::<Option<Vec<_>>>().ok_or_else(lost)?;
            // A solid's face at the edge: its sides are not for a sheet to follow.
            let Some(at) = uses
                .iter()
                .map(|u| set_of.get(&u.face().id()).copied())
                .collect::<Option<Vec<usize>>>()
            else {
                continue;
            };
            budget.charge(uses.len() as u64)?;
            let images: Vec<_> = uses
                .iter()
                .map(|u| match u.geom() {
                    UseGeom::Pcurve { curve, .. } => Some(curve.clone()),
                    UseGeom::Point(_) => None,
                })
                .collect();
            let on: Vec<AtEdge<'_>> = uses
                .iter()
                .zip(&images)
                .map(|(u, image)| AtEdge {
                    face: u.face().id(),
                    surface: u.face().surface(),
                    image: image.as_ref().map(|c| (c, u.sense())),
                    sense: u.sense(),
                })
                .collect();
            let read = partners(curve, *interval, &on, each, budget, stop);
            let partners = read.map_err(|e| match e {
                BodyqError::Cancelled => StitchError::Cancelled,
                BodyqError::Exhausted { limit } => StitchError::Exhausted { limit },
                _ => lost(),
            })?;
            for (i, of) in partners.iter().enumerate() {
                let &Partner::One(j) = of else {
                    continue;
                };
                if j < i {
                    continue;
                }
                let (Some(a), Some(b), Some(&sa), Some(&sb)) =
                    (uses.get(i), uses.get(j), at.get(i), at.get(j))
                else {
                    return Err(lost());
                };
                let faces = [a.face().id(), b.face().id()];
                let [ta, tb] = faces.map(|f| turn.contains(&f));
                links.push(Link {
                    faces,
                    sets: [sa, sb],
                    apart: (a.sense() == b.sense()) != (ta != tb),
                });
            }
        }
        Ok(links)
    }
}

/// Whether the set closes on itself: each curve edge of its faces has two or more of their
/// fins.
fn closed(d: &Draft, set: &FaceSet) -> Result<bool, StitchError> {
    let faces: BTreeSet<FaceId> = set.faces.iter().copied().collect();
    for &f in &set.faces {
        for u in d
            .face(f)
            .ok_or_else(lost)?
            .record()
            .loops
            .iter()
            .flat_map(|l| &l.uses)
        {
            let e = d.edge(u.edge).ok_or_else(lost)?;
            if matches!(e.shape(), Some(EdgeShape::Curve { .. }))
                && e.fins().filter(|x| faces.contains(&x.face)).count() < 2
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
