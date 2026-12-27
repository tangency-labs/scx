// Written for solidcorex. Apache-2.0.
//! Which of two faces that contradict each other is written wrong, where the one asked is a flat, a
//! cylinder or a cone (row PF8940).
//!
//! A face whose loops agree with its sense tells the rim of a ball beside it
//! ([`Assembler::rim_said`]). With its sense and its loops both turned over it still agrees with
//! itself, and then runs every edge it shares the wrong way: the rim of the ball and the edges of
//! the other faces beside it. So a face the rim alone contradicts is taken at its word, and where
//! others contradict it too the planes, cylinders and cones beside it are counted
//! ([`Neighbours::weigh`]): the reading that leaves the fewer mistakes in the file is taken. A flat
//! in two pieces is counted once, and another piece of the face itself does not bear it out, though it
//! may deny it. So the count rests on how the file cuts its faces up: a wall in two pieces may be
//! refused where the same wall in one is read.
//!
//! Such a count is no proof: the same file is the other body with more mistakes in it. So
//!
//! - a rim read by a count, or against faces beside its witness that are not counted, is noted
//!   ([`Note::SideInDoubt`]), and so is one where any flat, cylinder or cone of the shell that is
//!   right in itself supports the other side ([`Assembler::witnesses`]);
//! - as many for the one as for the other, or two witnesses that disagree about a rim, are refused
//!   by name ([`Waits::Contradicted`]). Before a count turns a face over, or is refused as a tie, one
//!   thing is asked that no count holds: whether the body would cross itself
//!   ([`Assembler::crossing`]). It settles some ties, and a rim it settles is noted;
//! - the volume's sign must bear the reading out. The contradiction also fits the other body with
//!   its whole shell inside out, and a file that comes out so, or has no sign, is refused
//!   ([`Neighbours::unsettled`]).
//!
//! [`Note::SideInDoubt`]: crate::import::Note::SideInDoubt
//! [`Waits::Contradicted`]: crate::import::Waits::Contradicted

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, VertexId};
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::{Closest, Surface};

use super::beside::{Neighbours, Seen};
use super::{Work, poles};
use crate::ShellRole;
use crate::assemble::{Assembler, Result, reversed};
use crate::import::{BuildError, Note, Waits};

/// What the faces beside a flat, a cylinder or a cone, right in itself, say of it.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Standing {
    /// How many planes, cylinders and cones, right in themselves, run the edges they share with it
    /// against it, but for others of its own surface.
    borne: usize,
    /// How many of those run them the same way.
    denied: usize,
    /// How many faces beside it of any kind run an edge the same way as it.
    contradicted: usize,
    /// How many flats, cylinders and cones beside it contradict themselves.
    astray: usize,
    /// How many faces lie beside it.
    beside: usize,
}

/// What the faces beside a face `gi` say of it, a rim beside it counted with them.
#[derive(Debug, Clone, Copy)]
pub(super) struct Weighed {
    /// Whether `gi` is turned over as a whole; `None` where as many say so as do not.
    pub(super) turned: Option<bool>,
    /// Whether the other answer fits the file too, with more mistakes in it.
    pub(super) doubted: bool,
}

/// A face that a decision about a rim rests on though others contradict it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Doubt {
    pub(super) beside: usize,
    /// Whether the decision has that face turned over as a whole; `None` where it only says
    /// that the face contradicts itself.
    pub(super) turned: Option<bool>,
}

/// The faces of the shells that contradict themselves ([`Assembler::witnesses`]).
#[derive(Default)]
pub(super) struct Witnesses {
    /// Of each face the component it is in, and whether its loops are right where those of the
    /// component's first face are.
    of: BTreeMap<usize, (usize, bool)>,
    /// Of each component the first face right in itself whose loops are right where the first's are,
    /// and the first whose are not.
    right: Vec<[Option<usize>; 2]>,
}

impl Witnesses {
    /// A face right in itself that supports the other side of the rim of face `fi` than the one
    /// taken, its rim `wrong` or not.
    pub(super) fn against(&self, fi: usize, wrong: bool) -> Option<usize> {
        let &(k, rim) = self.of.get(&fi)?;
        let [like, unlike] = *self.right.get(k)?;
        if rim == wrong { like } else { unlike }
    }
}

/// What the sides of the faces read rest on though the file contradicts it.
#[derive(Default)]
pub(super) struct Resting {
    /// What each component of faces told together ([`Assembler::told_from_afar`]) rests on, once for
    /// all of them.
    runs: Vec<Run>,
    of: BTreeMap<usize, Rest>,
}

struct Run {
    doubts: Vec<Doubt>,
    /// Whether the shell's sign is to bear them out for the rim of one of the faces.
    signed: bool,
    /// Whether they are asked for.
    asked: bool,
}

/// What the side of one face rests on.
enum Rest {
    /// What its component does.
    Run(usize),
    /// What the faces beside it say, or one further on.
    Own(Vec<Doubt>),
}

impl Resting {
    /// Has each of `faces` rest on `doubts`, kept once.
    pub(super) fn run(&mut self, doubts: Vec<Doubt>, faces: Vec<usize>) {
        if doubts.is_empty() || faces.is_empty() {
            return;
        }
        let k = self.runs.len();
        self.runs.push(Run {
            doubts,
            signed: false,
            asked: false,
        });
        self.of
            .extend(faces.into_iter().map(|fi| (fi, Rest::Run(k))));
    }

    /// Has face `fi` rest on `doubts` and on nothing else.
    pub(super) fn own(&mut self, fi: usize, doubts: Vec<Doubt>) {
        if doubts.is_empty() {
            self.of.remove(&fi);
        } else {
            self.of.insert(fi, Rest::Own(doubts));
        }
    }

    /// Has face `fi` rest on `doubt` where it rests on nothing.
    pub(super) fn or_on(&mut self, fi: usize, doubt: Doubt) {
        self.of.entry(fi).or_insert_with(|| Rest::Own(vec![doubt]));
    }

    /// How many doubts are kept.
    #[cfg(test)]
    pub(super) fn kept(&self) -> usize {
        let own = |r: &Rest| match r {
            Rest::Own(doubts) => doubts.len(),
            Rest::Run(_) => 0,
        };
        let runs: usize = self.runs.iter().map(|r| r.doubts.len()).sum();
        runs + self.of.values().map(own).sum::<usize>()
    }

    /// How many faces rest on something.
    #[cfg(test)]
    pub(super) fn faces(&self) -> usize {
        self.of.len()
    }
}

/// What is known of the faces that tell others, kept over the seam pass.
#[derive(Default)]
pub(super) struct Trust {
    /// Of each plane, cylinder or cone, right in itself, that some face contradicts.
    standing: BTreeMap<usize, Standing>,
    /// By the face a decision rests on.
    premises: BTreeMap<usize, Premise>,
}

/// What a decision about a rim takes for granted of a face beside it.
#[derive(Debug, Clone, Copy)]
struct Premise {
    /// Whether that face is turned over as a whole.
    turned: bool,
    /// The first face with a rim it was asked about.
    rim: usize,
    /// Whether the shell's sign is to bear it out.
    signed: bool,
}

impl Neighbours {
    /// Whether face `gi`, right in itself, is the one turned over where a face without a say of
    /// its own `agrees` with it along their edge, or does not. If `gi` is wrong, so is every face
    /// that agrees with it; if it is right, so is every one that does not.
    pub(super) fn weigh(&self, gi: usize, agrees: bool) -> Weighed {
        let Some(s) = self.trust.standing.get(&gi) else {
            return Weighed {
                turned: Some(false),
                doubted: false,
            };
        };
        // Those that contradict it but for the face asked about.
        let others = s.contradicted.saturating_sub(usize::from(!agrees));
        let doubted = if agrees {
            s.denied > 0 || (others > 0 && s.borne == 0)
        } else {
            others > 0 || s.astray > 0 || (s.borne == 0 && s.beside > 1)
        };
        let right = s.denied + usize::from(!agrees);
        let wrong = 1 + s.borne + usize::from(agrees);
        let turned = match right.cmp(&wrong) {
            // No other face that tells contradicts it: it is taken at its word.
            _ if s.denied == 0 => Some(false),
            Ordering::Less => Some(false),
            Ordering::Equal => None,
            Ordering::Greater => Some(true),
        };
        Weighed { turned, doubted }
    }

    /// The faces some decision about a rim rests on that the sign of their shell is to bear out.
    pub(in crate::assemble) fn premises(&self) -> impl Iterator<Item = usize> {
        let signed = self.trust.premises.iter().filter(|(_, p)| p.signed);
        signed.map(|(&gi, _)| gi)
    }

    /// The first of [`Self::premises`] that did not come out as decided, `came_out` telling whether
    /// a face is turned over in the body (`None`: its shell has no sign), after the face with the
    /// rim it was asked about.
    pub(in crate::assemble) fn unsettled(
        &self,
        mut came_out: impl FnMut(usize) -> Option<bool>,
    ) -> Option<(usize, usize)> {
        self.trust
            .premises
            .iter()
            .find(|&(&gi, p)| p.signed && came_out(gi) != Some(p.turned))
            .map(|(&gi, p)| (p.rim, gi))
    }
}

impl Assembler<'_> {
    /// The [`Standing`] of every plane, cylinder and cone that is right in itself and runs an edge
    /// the same way as a face beside it.
    pub(super) fn standings(&self, work: &mut Work<'_>) -> Result<Trust> {
        let mut out = Trust::default();
        for fi in self.neighbours.contradicted(work)? {
            let Some(f) = self.neighbours.face(fi).filter(|f| self.may_turn(f)) else {
                continue;
            };
            if !self.all_right(fi, work)? {
                continue;
            }
            work.charge(f.loops.iter().map(Vec::len).sum())?;
            let edges: BTreeSet<EdgeId> = f.loops.iter().flatten().map(|&(e, _)| e).collect();
            let mut beside: BTreeMap<usize, [bool; 2]> = BTreeMap::new();
            for &(e, way) in f.loops.iter().flatten() {
                if let Some((gi, theirs)) = self.neighbours.across(fi, e) {
                    let [against, same] = beside.entry(gi).or_default();
                    *against |= theirs != way;
                    *same |= theirs == way;
                }
            }
            let mut standing = Standing {
                beside: beside.len(),
                ..Standing::default()
            };
            let (mut borne, mut denied) = (vec![f], Vec::new());
            for (gi, ways) in beside {
                standing.contradicted += usize::from(ways[1]);
                let Some(g) = self
                    .neighbours
                    .face(gi)
                    .filter(|g| g.shell == f.shell && self.may_turn(g))
                else {
                    continue;
                };
                match (self.runs_right(gi, &edges, work)?, ways) {
                    (Some(true), [true, false]) => self.count_once(&mut borne, g, work)?,
                    (Some(true), [false, true]) => self.count_once(&mut denied, g, work)?,
                    (Some(false), _) => standing.astray += 1,
                    _ => {}
                }
            }
            standing.borne = borne.len() - 1;
            standing.denied = denied.len();
            out.standing.insert(fi, standing);
        }
        Ok(out)
    }

    /// Adds `g` to `counted` unless one of them lies on its surface: a flat in two pieces.
    fn count_once<'s>(
        &self,
        counted: &mut Vec<&'s Seen>,
        g: &'s Seen,
        work: &mut Work<'_>,
    ) -> Result<()> {
        let edges: usize = g.loops.iter().map(Vec::len).sum();
        work.charge(4 * edges * (1 + counted.len()))?;
        let points: Vec<Point3> = g
            .loops
            .iter()
            .flatten()
            .filter_map(|&(e, _)| self.edge_in(e))
            .flat_map(|x| {
                [0.0, 0.25, 0.5, 0.75].map(|share| {
                    x.curve
                        .point(x.interval.min() + x.interval.length() * share)
                })
            })
            .collect();
        let reach = self.allowance();
        let on = |k: &&Seen| {
            points.iter().all(|&p| {
                let foot = match &k.surface {
                    Surface::Plane(s) => s.closest(p),
                    Surface::Cylinder(s) => s.closest(p),
                    Surface::Cone(s) => s.closest(p),
                    _ => return false,
                };
                match foot {
                    Closest::One(foot) => foot.distance <= reach,
                    Closest::AlongU { distance, .. } => distance <= reach,
                    Closest::AlongV { .. } | Closest::Every { .. } => false,
                }
            })
        };
        let one = |k: &&Seen| {
            core::mem::discriminant(&k.surface) == core::mem::discriminant(&g.surface) && on(k)
        };
        if !counted.iter().any(one) {
            counted.push(g);
        }
        Ok(())
    }

    /// [`Neighbours::weigh`] of face `gi` beside the rim of face `fi`, but for a reading whose body
    /// would cross itself ([`Self::crossing`]): that is asked where the count has `gi` turned over
    /// or does not tell.
    pub(super) fn weigh_beside(
        &self,
        fi: usize,
        gi: usize,
        agrees: bool,
        work: &mut Work<'_>,
    ) -> Result<Weighed> {
        let said = self.neighbours.weigh(gi, agrees);
        if said.turned == Some(false) {
            return Ok(said);
        }
        let [written, turned] = self.crossing(fi, gi, work)?;
        // With `gi` at its word the rim is right where the two agree, turned over where they do not.
        let (at_its_word, turned_over) = if agrees {
            (written, turned)
        } else {
            (turned, written)
        };
        let turned = match (at_its_word, turned_over) {
            (true, true) => None,
            (false, true) => Some(false),
            (true, false) => Some(true),
            (false, false) => said.turned,
        };
        Ok(Weighed { turned, ..said })
    }

    /// Whether a wall `gi`, a cylinder or a cone, runs from the rim of a sphere's face `fi` into
    /// the ball, and the faces beyond come out of it again where that face lies as the file has its
    /// rim, or where it lies with the rim turned. The body would cross itself there: a rod with a
    /// domed end is no hollow in its dome's ball.
    ///
    /// They come out where a corner of the shell, or a cone's tip, lies outside the ball, on the
    /// face's side of the rim as seen from the ball's centre. That is no proof, since they may come
    /// out elsewhere and go round, and what rests on it is noted as a count is.
    fn crossing(&self, fi: usize, gi: usize, work: &mut Work<'_>) -> Result<[bool; 2]> {
        if let Some(&known) = work.crossed.get(&(fi, gi)) {
            return Ok(known);
        }
        let found = self.comes_out(fi, gi, work)?;
        work.crossed.insert((fi, gi), found);
        Ok(found)
    }

    fn comes_out(&self, fi: usize, gi: usize, work: &mut Work<'_>) -> Result<[bool; 2]> {
        let neither = Ok([false; 2]);
        let (Some(f), Some(g)) = (self.neighbours.face(fi), self.neighbours.face(gi)) else {
            return neither;
        };
        let (Surface::Sphere(ball), [rim]) = (&f.surface, f.loops.as_slice()) else {
            return neither;
        };
        let (centre, reach) = (ball.frame().origin(), self.allowance());
        let start = |u: &(EdgeId, Sense)| self.point_of(self.start_of(*u)?);
        let Some(at) = rim.first().and_then(start) else {
            return neither;
        };
        // The wall's straight line at the rim, towards the rest of the wall.
        let line = match (&g.surface, poles(&g.surface).first()) {
            (Surface::Cylinder(c), _) => c.frame().z().as_vec(),
            (Surface::Cone(_), Some(tip)) => tip.point - at,
            _ => return neither,
        };
        // A cone bounded by one rim runs on to its tip.
        let tip = |k: &Seen| {
            let one = k.loops.len() == 1 && matches!(k.surface, Surface::Cone(_));
            one.then(|| poles(&k.surface).first().map(|p| p.point))?
        };
        work.charge(g.loops.iter().map(Vec::len).sum())?;
        let own = g.loops.iter().flatten().filter_map(start).chain(tip(g));
        let along: f64 = own.map(|p| (p - at).dot(line)).sum();
        if along * (at - centre).dot(line) >= 0.0 {
            return neither;
        }
        // About the ball's normal away from its centre, which the face's loops may run against.
        let out = (ball.sense() == Sense::Forward) == f.natural;
        let rim = if out { rim.clone() } else { reversed(rim) };
        let mut corners: BTreeSet<VertexId> = BTreeSet::new();
        let mut far = Vec::new();
        for k in self.neighbours.of_shell(f.shell) {
            work.charge(k.loops.iter().map(Vec::len).sum())?;
            corners.extend(k.loops.iter().flatten().filter_map(|&u| self.start_of(u)));
            far.extend(tip(k));
        }
        far.extend(corners.into_iter().filter_map(|v| self.point_of(v)));
        let mut found = [false; 2];
        for to in far.into_iter().map(|p| p - centre) {
            if to.length() <= ball.radius().mm() + reach {
                continue;
            }
            // The rim is read again about each axis, in its pieces.
            work.charge(rim.len() * super::outside::PARTS as usize)?;
            if let Some([there, _]) = self.ends_held(&rim, centre, to) {
                let [written, turned] = &mut found;
                *(if there { written } else { turned }) = true;
            }
            if found == [true; 2] {
                break;
            }
        }
        Ok(found)
    }

    /// The flats, cylinders and cones that are right in themselves in each shell where two faces run
    /// an edge the same way, with every face of the shell's reached from the first across its edges:
    /// whether its loops are right where those of the first are. Two faces that are right in
    /// themselves and differ in that support the two sides of a rim, however far off they lie. One
    /// of each kind is kept.
    pub(super) fn witnesses(&self, work: &mut Work<'_>) -> Result<Witnesses> {
        let mut out = Witnesses::default();
        for start in self.neighbours.contradicted(work)? {
            if out.of.contains_key(&start) {
                continue;
            }
            let component = out.right.len();
            out.of.insert(start, (component, true));
            let mut right: [Option<usize>; 2] = [None; 2];
            let mut next = vec![(start, true)];
            while let Some((k, like)) = next.pop() {
                let Some(f) = self.neighbours.face(k) else {
                    continue;
                };
                work.charge(1 + f.loops.iter().map(Vec::len).sum::<usize>())?;
                if self.may_turn(f) && self.all_right(k, work)? {
                    let [alike, unlike] = &mut right;
                    let first = if like { alike } else { unlike };
                    *first = Some(first.map_or(k, |g| g.min(k)));
                }
                for &(e, way) in f.loops.iter().flatten() {
                    let Some((gi, theirs)) = self.neighbours.across(k, e) else {
                        continue;
                    };
                    let same_shell = |g: &Seen| g.shell == f.shell;
                    if self.neighbours.face(gi).is_some_and(same_shell) && !out.of.contains_key(&gi)
                    {
                        let like = like == (theirs != way);
                        out.of.insert(gi, (component, like));
                        next.push((gi, like));
                    }
                }
            }
            out.right.push(right);
        }
        Ok(out)
    }

    /// The refusal of a file that contradicts itself about the rim of face `fi`, with nothing to
    /// settle it, naming the face `gi` that says otherwise, beside it or further on.
    pub(in crate::assemble) fn contradicted(&self, fi: usize, gi: usize) -> BuildError {
        let entity = |fi: usize| self.faces.get(fi).map(|f| f.entity);
        BuildError::Pending {
            entity: entity(fi).unwrap_or_default(),
            waits: Waits::Contradicted { beside: entity(gi) },
        }
    }

    /// Whether every loop of face `gi`, a plane, a cylinder or a cone, runs the right way round
    /// ([`Self::runs_right`]), asked once.
    pub(super) fn all_right(&self, gi: usize, work: &mut Work<'_>) -> Result<bool> {
        if let Some(&known) = work.right.get(&gi) {
            return Ok(known);
        }
        let Some(g) = self.neighbours.face(gi) else {
            return Ok(false);
        };
        let edges: BTreeSet<EdgeId> = g.loops.iter().flatten().map(|&(e, _)| e).collect();
        let right = self.runs_right(gi, &edges, work)? == Some(true);
        work.right.insert(gi, right);
        Ok(right)
    }

    /// Notes each face whose side rests on what the file contradicts, and keeps what that takes for
    /// granted for the shell's sign to bear out ([`Neighbours::unsettled`]): what faces told
    /// together rest on is asked for once, for all of them. After every rim is turned.
    ///
    /// # Errors
    ///
    /// [`Self::contradicted`] where two rims take opposites for granted.
    pub(super) fn bear(&mut self, mut resting: Resting, work: &mut Work<'_>) -> Result<()> {
        work.charge(resting.of.len())?;
        for (&fi, rest) in &resting.of {
            if let Rest::Run(k) = rest
                && let Some(run) = resting.runs.get_mut(*k)
            {
                run.signed |= !self.void_as_written(fi);
            }
        }
        for (&fi, rest) in &resting.of {
            let first = match rest {
                Rest::Own(doubts) => {
                    self.ask(fi, doubts, !self.void_as_written(fi), work)?;
                    doubts.first()
                }
                Rest::Run(k) => {
                    let Some(run) = resting.runs.get_mut(*k) else {
                        continue;
                    };
                    if !run.asked {
                        run.asked = true;
                        self.ask(fi, &run.doubts, run.signed, work)?;
                    }
                    run.doubts.first()
                }
            };
            self.note_doubt(fi, first);
        }
        Ok(())
    }

    /// [`Self::bear`] for face `fi` alone.
    pub(super) fn doubt(&mut self, fi: usize, doubts: &[Doubt], work: &mut Work<'_>) -> Result<()> {
        self.ask(fi, doubts, !self.void_as_written(fi), work)?;
        self.note_doubt(fi, doubts.first());
        Ok(())
    }

    /// Whether face `fi` is of a void's shell, its rim not turned. Such a shell may face either way:
    /// its sign says nothing of a face right as written.
    fn void_as_written(&self, fi: usize) -> bool {
        let shell = self.faces.get(fi).and_then(|f| self.shells.get(f.shell));
        shell.is_some_and(|s| s.role == ShellRole::Void) && !self.turned_rims.contains(&fi)
    }

    /// Keeps what `doubts` take for granted, first for the rim of face `fi`; the shell's sign is to
    /// bear all of it out where `signed`, and always that a face is turned over.
    fn ask(
        &mut self,
        fi: usize,
        doubts: &[Doubt],
        signed: bool,
        work: &mut Work<'_>,
    ) -> Result<()> {
        work.charge(doubts.len())?;
        for d in doubts {
            let Some(turned) = d.turned else { continue };
            let asked = Premise {
                turned,
                rim: fi,
                signed: turned || signed,
            };
            let premises = &mut self.neighbours.trust.premises;
            let premise = premises.entry(d.beside).or_insert(asked);
            if premise.turned != turned {
                return Err(self.contradicted(fi, d.beside));
            }
            premise.signed |= asked.signed;
        }
        Ok(())
    }

    fn note_doubt(&mut self, fi: usize, first: Option<&Doubt>) {
        let entity = |fi: usize| self.faces.get(fi).map(|f| f.entity);
        if let Some(first) = first
            && let (Some(face), Some(beside)) = (entity(fi), entity(first.beside))
        {
            self.notes.push(Note::SideInDoubt { face, beside });
        }
    }
}

#[cfg(test)]
mod tests;
