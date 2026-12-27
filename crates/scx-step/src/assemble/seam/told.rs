// Written for solidcorex. Apache-2.0.
//! Which way round a face's loops run, told by the faces of its shell further off (row PF8763).
//!
//! A rim on a sphere, and two rims round a torus, bound a face on either side: the way they run is
//! all that says which. Two faces of a closed shell run an edge they share against each other, so
//! a face whose loops are right tells the loops of the faces beside it, and those tell the next.
//! Flats, cylinders and cones tell on their own whether their loops agree with their sense
//! ([`Assembler::runs_right`]); the nearest of them that do settle the face, across any others
//! ([`Assembler::told_through`]). A rod bent through three torus faces has its middle one settled
//! so by the flats at its ends. Where they contradict each other, or the faces between do and none
//! of them tells, a band and a face of one whole circle are refused by name
//! ([`Neighbours::open`]): either side fits the file with a mistake in it. Where nothing
//! contradicts it a face is read as written.
//!
//! [`Neighbours::open`]: super::beside::Neighbours::open
//!
//! A ring of torus bands has no such face. Its bands lie on one torus and do not overlap, so they
//! go round it once together ([`Assembler::told_by_turns`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_curve::Curve;
use scx_num::frame::Sense;
use scx_surface::Surface;

use super::beside::{has_seam, one_surface};
use super::borne::{Doubt, Resting};
use super::slit::Ring;
use super::spline_outside::ball_like;
use super::{Lifted, Work, co, poles};
use crate::ShellRole;
use crate::assemble::{Assembler, FaceIn, Result, reversed};

/// The faces reached from one, each with whether its loops are right where the first's are.
struct Reached {
    faces: BTreeMap<usize, bool>,
    /// The first right face met that says that the first's loops are right, and that they are wrong.
    said: [Option<usize>; 2],
    /// Whether two of them, or one and a right face, run an edge the same way: one of the two has
    /// its loops wrong.
    contradicted: bool,
    /// Whether two ways to one face say different things of it, or a right face met may as well be
    /// turned over as a whole itself.
    torn: bool,
    /// What the right faces met rest on though the file contradicts them.
    doubts: Vec<Doubt>,
}

/// What [`Assembler::told_from_afar`] finds.
pub(super) struct Told {
    /// Whether each face told is the wrong way round.
    pub(super) wrong: BTreeMap<usize, bool>,
    /// The face that tells it, where one does.
    pub(super) by: BTreeMap<usize, usize>,
    /// The faces the file contradicts itself about, with nothing to say which side they are.
    pub(super) open: BTreeSet<usize>,
    /// What the faces told rest on though the file contradicts it.
    pub(super) resting: Resting,
}

/// The share of its torus the band left of the two rims `lifted` goes round, by the rims' middles
/// across the way they wind. The band the other way round has the rest.
fn share(surface: &Surface, lifted: &[Lifted]) -> Option<f64> {
    let [a, b] = lifted else { return None };
    let (k, way) = match (a.turns, b.turns) {
        // Left of a loop running `+u` is `+v`; left of one running `+v` is `-u`.
        ([s, 0], [t, 0]) if s.abs() == 1 && t == -s => (0, s),
        ([0, s], [0, t]) if s.abs() == 1 && t == -s => (1, -s),
        _ => return None,
    };
    let domain = surface.domain();
    let period = if k == 0 {
        domain.v.period()
    } else {
        domain.u.period()
    }?;
    let middle = |l: &Lifted| {
        let (sum, n) = l
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .fold((0.0, 0.0), |(s, n), &p| (s + co(p, 1 - k), n + 1.0));
        sum / n
    };
    let way = if way > 0 { 1.0 } else { -1.0 };
    Some(((middle(b) - middle(a)) * way).rem_euclid(period) / period)
}

impl Assembler<'_> {
    /// The faces whose loops the faces beside them do not settle but others further off do, each
    /// with whether they are the wrong way round: faces of one rim on a sphere, by
    /// [`Self::told_through`], and faces between two rims round a torus, by that or else by
    /// [`Self::told_by_turns`]. As the file has the faces: none is turned here.
    pub(super) fn told_from_afar(&self, work: &mut Work<'_>) -> Result<Told> {
        let bands: BTreeMap<usize, f64> = self
            .faces
            .iter()
            .enumerate()
            .filter(|(_, f)| {
                matches!(&f.surface, Surface::Torus(t) if t.pole().is_none())
                    && f.loops.len() == 2
                    && self.sided(f)
            })
            .filter_map(|(fi, f)| Some((fi, self.band_share(f, work)?)))
            .collect();
        let (mut wrong, mut open) = (BTreeMap::new(), BTreeSet::new());
        let (mut by, mut resting) = (BTreeMap::new(), Resting::default());
        work.charge(self.faces.len() + self.neighbours.edges())?;
        let (contradicted, mut seen) = (self.contradicted_shells(), BTreeSet::new());
        // A shell of bands alone may have every one wrong and none contradict another.
        let mixed: BTreeSet<usize> = self
            .faces
            .iter()
            .enumerate()
            .filter_map(|(fi, f)| (!bands.contains_key(&fi)).then_some(f.shell))
            .collect();
        for (fi, f) in self.faces.iter().enumerate() {
            let asked = contradicted.contains(&f.shell) || !mixed.contains(&f.shell);
            if !asked || seen.contains(&fi) || !(bands.contains_key(&fi) || self.capped(fi, f)) {
                continue;
            }
            let Some(reached) = self.told_through(fi, work)? else {
                continue;
            };
            seen.extend(reached.faces.keys().copied());
            let right = match reached.said {
                _ if reached.torn => None,
                [Some(_), None] => Some(true),
                [None, Some(_)] => Some(false),
                [None, None] => self.told_by_turns(&reached.faces, &bands),
                [Some(_), Some(_)] => None,
            };
            // Where nothing contradicts them and nothing turns them they are as written.
            if !reached.contradicted && right != Some(false) {
                continue;
            }
            let teller = reached.said.into_iter().flatten().next();
            let mut told = Vec::new();
            for (&gi, &same) in &reached.faces {
                let Some(g) = self.faces.get(gi) else {
                    continue;
                };
                if !bands.contains_key(&gi) && !self.capped(gi, g) {
                    continue;
                }
                if let Some(right) = right {
                    wrong.insert(gi, right != same);
                    told.push(gi);
                    by.extend(teller.map(|t| (gi, t)));
                } else if bands.contains_key(&gi) || self.one_circle(g) {
                    open.insert(gi);
                }
            }
            resting.run(reached.doubts, told);
        }
        Ok(Told {
            wrong,
            by,
            open,
            resting,
        })
    }

    /// The shells with an edge that two faces run the same way, so that one has its loops wrong.
    fn contradicted_shells(&self) -> BTreeSet<usize> {
        let mut out = BTreeSet::new();
        for (fi, f) in self.faces.iter().enumerate() {
            if out.contains(&f.shell) {
                continue;
            }
            let same = |&(e, way): &(_, Sense)| {
                self.neighbours.across(fi, e).is_some_and(|(gi, theirs)| {
                    theirs == way && self.faces.get(gi).is_some_and(|g| g.shell == f.shell)
                })
            };
            if self
                .neighbours
                .face(fi)
                .is_some_and(|seen| seen.loops.iter().flatten().any(same))
            {
                out.insert(f.shell);
            }
        }
        out
    }

    /// Whether face `f`, number `fi`, is on a ball ([`ball_like`]) with one rim, its side not settled yet.
    pub(super) fn capped(&self, fi: usize, f: &FaceIn) -> bool {
        ball_like(&f.surface)
            && f.loops.len() == 1
            && self.sided(f)
            && !self.neighbours.settled(fi)
            && !self.narrower_lune(f.entity)
    }

    /// Whether the one loop of `f` is a single edge or arcs of one circle: a rim, with as good a face
    /// on either side. A patch with corners is taken as the inside of its loop, and named where
    /// that turns it.
    pub(super) fn one_circle(&self, f: &FaceIn) -> bool {
        let mut edges = f.loops.iter().flatten();
        let Some(first) = edges.next().and_then(|&(e, _)| self.edge_in(e)) else {
            return false;
        };
        let ring = match &first.curve {
            Curve::Circle(k) => Some(Ring::of(k)),
            _ => None,
        };
        edges.all(|&(e, _)| {
            ring.as_ref()
                .zip(self.edge_in(e))
                .is_some_and(|(k, x)| k.holds(&x.curve, self.allowance()))
        })
    }

    /// Whether face `f` has no seam and no point off its loops, in a shell that has an inside.
    fn sided(&self, f: &FaceIn) -> bool {
        !has_seam(&f.loops)
            && self.points_on_loops(f)
            && self
                .shells
                .get(f.shell)
                .is_some_and(|s| s.role != ShellRole::Sheet)
    }

    fn band_share(&self, f: &FaceIn, work: &mut Work<'_>) -> Option<f64> {
        let ps = poles(&f.surface);
        let lifted: Option<Vec<Lifted>> = f
            .loops
            .iter()
            .map(|l| {
                if f.natural {
                    self.lift(l, &f.surface, &ps, work)
                } else {
                    self.lift(&reversed(l), &f.surface, &ps, work)
                }
            })
            .collect();
        share(&f.surface, &lifted?)
    }

    /// The faces reached from face `start` across edges that two faces of one shell share, no
    /// further than the first whose own loops prove right.
    ///
    /// Only planes its edges lie in, cylinders and cones are such faces ([`Self::may_turn`]). A wall
    /// between two rims, a spline or a flat a hair off is right in itself with its sense and its
    /// loops both turned, so the search goes on through it whatever it says of the rim.
    fn told_through(&self, start: usize, work: &mut Work<'_>) -> Result<Option<Reached>> {
        let mut faces = BTreeMap::from([(start, true)]);
        let mut said = [None; 2];
        let (mut contradicted, mut torn, mut doubts) = (false, false, Vec::new());
        let mut next = vec![start];
        while let Some(k) = next.pop() {
            let (Some(&same), Some(face)) = (faces.get(&k), self.neighbours.face(k)) else {
                return Ok(None);
            };
            // Its loops are read once more among the faces told.
            work.charge(1 + 2 * face.loops.iter().map(Vec::len).sum::<usize>())?;
            for &(e, way) in face.loops.iter().flatten() {
                let Some((gi, theirs)) = self.neighbours.across(k, e) else {
                    continue;
                };
                let Some(g) = self.neighbours.face(gi).filter(|g| g.shell == face.shell) else {
                    continue;
                };
                contradicted |= theirs == way;
                let same = same == (theirs != way);
                if let Some(&before) = faces.get(&gi) {
                    torn |= before != same;
                    continue;
                }
                if self.may_turn(g) && self.all_right(gi, work)? {
                    let weighed = if k == start {
                        self.weigh_beside(k, gi, theirs != way, work)?
                    } else {
                        self.neighbours.weigh(gi, theirs != way)
                    };
                    let Some(turned) = weighed.turned else {
                        torn = true;
                        continue;
                    };
                    if weighed.doubted {
                        doubts.push(Doubt {
                            beside: gi,
                            turned: Some(turned),
                        });
                    }
                    let right = same != turned;
                    let [bears, denies] = &mut said;
                    (if right { bears } else { denies }).get_or_insert(gi);
                } else {
                    faces.insert(gi, same);
                    next.push(gi);
                }
            }
        }
        Ok(Some(Reached {
            faces,
            said,
            contradicted,
            torn,
            doubts,
        }))
    }

    /// Whether the loops of the first of `faces` are right, all of them `bands` of one torus: the
    /// bands go round it once together, and the other way round `n` bands go round `n - 1` times.
    /// The turns are whole, since each rim is one band's end and the next one's start, so they are
    /// told apart at a half. Two bands go round once either way, the same two faces changed over:
    /// the first in the file is then right.
    fn told_by_turns(
        &self,
        faces: &BTreeMap<usize, bool>,
        bands: &BTreeMap<usize, f64>,
    ) -> Option<bool> {
        let (&first, &first_same) = faces.iter().next()?;
        let torus = &self.faces.get(first)?.surface;
        let mut turns = [0.0; 2];
        for (fi, &same) in faces {
            let share = *bands.get(fi)?;
            if !one_surface(torus, &self.faces.get(*fi)?.surface, self.allowance()) {
                return None;
            }
            let as_told = if same { share } else { 1.0 - share };
            turns[0] += as_told;
            turns[1] += 1.0 - as_told;
        }
        match turns.map(|t| t < 1.5) {
            [true, false] => Some(true),
            [false, true] => Some(false),
            [true, true] => Some(first_same),
            [false, false] => None,
        }
    }
}
