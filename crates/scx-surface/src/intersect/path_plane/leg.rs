// Written for solidcorex. Apache-2.0.
//! Which stretch of a run is a leg that lies in the plane.
//!
//! **The definition.** The path is read by its length `s`. It follows one law ([`super::law`])
//! after another; a *break* is a corner, an open end, or a joint or knot where the law changes. A
//! cut within one law is no break. The law before a break, had it gone on, would have left the
//! zone at some `f`, and the law after it, run back, would have entered the zone at some `b`:
//! the first exit each way within the run's length. The stretch from the break `i` to the break
//! `j`, no corner between them, is a leg where `f(i) < s(j)` and `b(j) > s(i)`: the path stayed
//! where neither neighbour would have. A corner and an open end hold their side by themselves; a
//! law that never leaves within the run's length does not hold it. Every one of these is a length
//! along a law or the path, so none depends on how the path is cut, written or directed.
//!
//! - a curve cut within one span has no break there;
//! - a level span lies in the plane beside a cubic that departs from it at rest, `x = y^3`;
//! - a side between two rounds shorter than they stay in the zone is one touch with them.
//!
//! The shortest such stretches are taken.
//!
//! **What is decided.** `f`, `b` and the lengths are brackets, and a stretch too short to show its
//! law may be taken for either neighbour's. The legs are picked with each open question answered
//! both ways, whether the law changes at a joint among them, and with such stretches given to the law before them and to the law after. Where the
//! picks differ, an end by more than the zone along the path, the answer is [`SurfaceError::Undecided`].
//!
//! **Noise.** A path drawn as one curve may come with its joints moved a little, and is then
//! several laws with corners between them. So where a corner is slight enough for points moved by
//! `Z / 4096` to have made it, the legs are picked once more with such corners as none, and laws that
//! agree to such points as one. This reading only refuses: where it has a leg and the
//! exact one none, or the other way about, or an end of the leg farther off than the zone, the
//! answer is [`SurfaceError::Undecided`].

use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use super::joint::Through;
use super::law::{Direction, Law, Work, down_by};
use super::{Off, PathPlaneError, Place, Reading, Run, undecided};
use crate::error::SurfaceError;
use crate::nurbs_invert::up;

/// How far the points of two laws may have been moved from one drawn curve's, in zones.
const NOISE: f64 = 1.0 / 4096.0;

/// A joint or knot that the path has a law on both sides of.
struct Joint<'a> {
    /// Its first and last place: a curve of no length between two others makes two of one.
    places: [usize; 2],
    point: Point3,
    /// The rounding of the point.
    off: f64,
    /// The laws before and after it, each with its own parameter there.
    sides: [(Law<'a>, f64); 2],
    /// What comparing its two laws said, with no slack.
    one: Compared,
}

/// A place that may bound a leg.
struct Break {
    /// The places a leg ends and starts at.
    places: [usize; 2],
    /// A corner or an open end, which bounds a leg by itself and which none goes past.
    wall: bool,
    /// How far the law before it, continued, and the law after it, run back, stay in the zone.
    stays: [[f64; 2]; 2],
}

type Leg = Option<(usize, usize)>;

/// The answers given to questions that rounding leaves open, in the order they are asked. Each
/// reading is made with one set of them, until all were ([`Self::next`]).
#[derive(Default)]
struct Answers {
    given: Vec<bool>,
    asked: usize,
}

impl Answers {
    /// The most sets that are gone through. Past it what hangs on the open questions is not told.
    const MOST: usize = 16;

    /// This set's answer to the next open question.
    fn ask(&mut self) -> bool {
        if self.asked == self.given.len() {
            self.given.push(true);
        }
        self.asked += 1;
        self.given.get(self.asked - 1).copied().unwrap_or(true)
    }

    /// Goes on to the next set, from its first question; `false` where there is none.
    fn next(&mut self) -> bool {
        self.given.truncate(self.asked);
        self.asked = 0;
        while let Some(last) = self.given.pop() {
            if last {
                self.given.push(false);
                return true;
            }
        }
        false
    }
}

/// What [`Reading::one_law`] said of the two laws at a joint itself. Both walks, and every set of
/// answers, ask the same.
#[derive(Clone, Copy, Default)]
pub(super) enum Compared {
    #[default]
    Unasked,
    /// One law, two, or open.
    Told(Option<bool>),
}

/// The law of each stretch, and the joints where whether it changes is open.
struct Grouped {
    whose: Vec<usize>,
    open: Vec<usize>,
}

impl Reading<'_> {
    /// The run's places between which the path lies in the plane: from the start of the first leg
    /// that does to the end of the last.
    pub(super) fn lying(
        &self,
        run: &Run<'_>,
        ways: &[Through],
        work: &mut Work<'_>,
    ) -> Result<Leg, PathPlaneError> {
        let near = run.near();
        let way = |i: usize| ways.get(i).copied().unwrap_or(Through::Unasked);
        let asked = near.clone().filter(|&i| way(i) != Through::Unasked).count();
        let open = run.far.iter().filter(|far| !**far).count();
        if asked + open < 2 {
            return Ok(None);
        }
        let whose = run.all.get(near.start).map_or(0, |p| p.told().piece);
        let failed = |source| PathPlaneError {
            piece: whose,
            source,
        };
        // perf: with corners and open ends alone, each two in a row bound a leg.
        if near.clone().all(|i| !matches!(way(i), Through::On { .. })) {
            let walls = |i: &usize| {
                way(*i) == Through::Corner
                    || (*i == near.start && !run.far[0])
                    || (*i + 1 == near.end && !run.far[1])
            };
            let walls: Vec<usize> = near.clone().filter(walls).collect();
            let noisy = self.noisy(run, near.clone(), &way);
            if !noisy {
                return Ok(match walls.as_slice() {
                    [a, .., b] => Some((*a, *b)),
                    _ => None,
                });
            }
        }
        let joints = self.joints(run.all, near.clone(), |i| way(i) != Through::Unasked);
        let along = self.along(run, work).map_err(failed)?;
        let mut picks: Vec<Leg> = Vec::with_capacity(4);
        let mut told = true;
        let slacks = if self.noisy(run, near.clone(), &way) {
            &[0.0, NOISE][..]
        } else {
            &[0.0]
        };
        for slack in slacks.iter().map(|s| s * self.tol) {
            let mut last: Option<Vec<usize>> = None;
            // What the places' rounding was shared by holds here: it was asked with no slack.
            let mut compared = if slack == 0.0 {
                joints.iter().map(|j| j.one).collect()
            } else {
                Vec::new()
            };
            for back in [false, true] {
                let mut answers = Answers::default();
                for set in 0.. {
                    if !told {
                        break;
                    }
                    if set == Answers::MOST {
                        told = false;
                        break;
                    }
                    // The reading that allows for noise only refuses: it takes open ones for one law.
                    let mut ask = || slack > 0.0 || answers.ask();
                    let whose = self
                        .grouped(&joints, slack, back, &mut ask, &mut compared, work)
                        .map_err(failed)?
                        .whose;
                    // perf: most often both walks give each stretch to the same law.
                    if last.as_ref() != Some(&whose) {
                        let breaks = self
                            .breaks(run, &joints, &along, slack, &whose, &mut ask, work)
                            .map_err(failed)?;
                        for sure in [false, true] {
                            let leg =
                                pick(&breaks, &along, near.start, sure, work).map_err(failed)?;
                            picks.push(leg);
                            let first = picks.first().copied().flatten();
                            told &= self.agree(first, leg, &along, near.start);
                        }
                        // Read once for all only where nothing was asked of it.
                        last = (answers.asked == 0).then_some(whose);
                    }
                    if !answers.next() {
                        break;
                    }
                }
            }
        }
        let leg = picks.first().copied().flatten();
        if told {
            return Ok(leg);
        }
        // The joint it hangs on: the first whose law is in question.
        let at = picks.iter().flatten().map(|(_, b)| *b).min();
        let at = at.or_else(|| joints.first().map(|j| j.places[0]));
        Err(run
            .all
            .get(at.unwrap_or(near.start))
            .map_or_else(|| failed(SurfaceError::NurbsIntersection), undecided))
    }

    /// Whether two picks are one answer: no leg, or legs whose ends stand within the zone of each other
    /// along the path, whose near places start at `start`.
    fn agree(&self, a: Leg, b: Leg, along: &[[f64; 2]], start: usize) -> bool {
        let near = |i: usize, j: usize| {
            let between = along.get(i.min(j) - start..i.max(j) - start);
            between.is_some_and(|l| l.iter().map(|l| l[1]).sum::<f64>() <= self.tol)
        };
        match (a, b) {
            (None, None) => true,
            (Some((a, b)), Some((c, d))) => near(a, c) && near(b, d),
            _ => false,
        }
    }

    /// Whether any corner of the run is so slight that joints moved by [`NOISE`] may have made it.
    fn noisy(
        &self,
        run: &Run<'_>,
        near: core::ops::Range<usize>,
        way: &dyn Fn(usize) -> Through,
    ) -> bool {
        near.filter(|&i| way(i) == Through::Corner).any(|i| {
            let Some(p) = run.all.get(i) else {
                return false;
            };
            if let Some((_, slight)) = p.way {
                return slight;
            }
            let sides = self.both(p);
            sides.is_some_and(|(a, b)| !a.turns_far(&b, NOISE * self.tol))
        })
    }

    /// The joints and knots of the run's places `at`.
    fn joints<'a>(
        &'a self,
        all: &[Place],
        at: core::ops::Range<usize>,
        asked: impl Fn(usize) -> bool,
    ) -> Vec<Joint<'a>> {
        let mut out: Vec<Joint<'a>> = Vec::new();
        // The curves and parameters the last joint stands between.
        let mut last = None;
        for i in at.filter(|i| asked(*i)) {
            let Some(p) = all.get(i) else { break };
            let Some(((a, s), (b, t))) = self.sides_of(p) else {
                continue;
            };
            let here = (core::ptr::from_ref(a), s, core::ptr::from_ref(b), t);
            if last == Some(here) {
                if let Some(j) = out.last_mut() {
                    j.places[1] = i;
                }
                continue;
            }
            let laws = self
                .law(a, s, Approach::Below)
                .zip(self.law(b, t, Approach::Above));
            let Some((before, after)) = laws else {
                continue;
            };
            last = Some(here);
            let (s, t) = (before.own(s), after.own(t));
            out.push(Joint {
                places: [i, i],
                point: self.position(p.told()).unwrap_or_default(),
                off: p.off.point,
                sides: [(before, s), (after, t)],
                one: p.one,
            });
        }
        out
    }

    /// The law each stretch between `joints` belongs to, by the stretch whose law it is: the
    /// longest. Stretch `k` ends at joint `k`. The walk goes from the first on, or `back` from the last,
    /// so a stretch that fits both its neighbours goes with the one the walk comes from. Where
    /// neither one law nor two is shown, `ask` says whether to take them for one. `compared` is what
    /// another walk of these joints with this slack found.
    fn grouped(
        &self,
        joints: &[Joint<'_>],
        slack: f64,
        back: bool,
        ask: &mut dyn FnMut() -> bool,
        compared: &mut Vec<Compared>,
        work: &mut Work<'_>,
    ) -> Result<Grouped, SurfaceError> {
        let mut open = Vec::new();
        let n = joints.len();
        compared.resize(n, Compared::Unasked);
        let mut whose = vec![0; n + 1];
        let turned = |k: usize| if back { n - k } else { k };
        // The law walked along, and the stretches known to follow it.
        let (mut law, mut from) = (turned(0), 0);
        for k in 0..n {
            work.step()?;
            // Between stretch k and the next of the walk.
            let next = turned(k + 1);
            let which = if back { n - 1 - k } else { k };
            let Some(joint) = joints.get(which) else {
                break;
            };
            let [before, after] = &joint.sides;
            let (this, that) = if back {
                (after, before)
            } else {
                (before, after)
            };
            // The two laws at the joint themselves, whichever way the walk goes.
            let own = law == turned(k);
            let rep = if own {
                Some(&this.0)
            } else {
                stretch(joints, law)
            };
            let known = compared.get(which).filter(|_| own);
            let at = if own {
                Some(this.1)
            } else {
                rep.and_then(|rep| rep.locate(self.target, joint.point, reach(joint, slack)))
            };
            let one = match (known, rep.zip(at)) {
                // perf: a comparison of two laws is most of the cost of a leg.
                (Some(Compared::Told(known)), _) => *known,
                (_, Some((rep, at))) => {
                    let (this, that) = ((rep, at), (&that.0, that.1));
                    let (a, b) = if back { (that, this) } else { (this, that) };
                    self.one_law(a, b, slack, work)?
                }
                (_, None) => None,
            };
            if own && let Some(slot) = compared.get_mut(which) {
                *slot = Compared::Told(one);
            }
            let one = one.unwrap_or_else(|| {
                open.push(which);
                ask()
            });
            if !one {
                for i in from..=k {
                    if let Some(w) = whose.get_mut(turned(i)) {
                        *w = law;
                    }
                }
                (law, from) = (next, k + 1);
            } else if longer(joints, next, law) {
                law = next;
            }
        }
        for i in from..=n {
            if let Some(w) = whose.get_mut(turned(i)) {
                *w = law;
            }
        }
        Ok(Grouped { whose, open })
    }

    /// The laws of the stretches `of` before and after joint `k`, each at its own place of the joint. A
    /// stretch that ends at the joint is there at its own end, however wide the joint's gap is.
    fn laws_at<'a, 'b>(
        &self,
        joints: &'b [Joint<'a>],
        k: usize,
        of: [usize; 2],
        slack: f64,
    ) -> Option<[(&'b Law<'a>, f64); 2]> {
        let joint = joints.get(k)?;
        let one = |side: usize| {
            let (own, at) = joint.sides.get(side)?;
            let which = *of.get(side)?;
            if which == k + side {
                return Some((own, *at));
            }
            let law = stretch(joints, which)?;
            Some((
                law,
                law.locate(self.target, joint.point, reach(joint, slack))?,
            ))
        };
        Some([one(0)?, one(1)?])
    }

    /// The run's breaks, in order. Where it is open whether one is a corner, `ask` says.
    #[expect(clippy::too_many_arguments, reason = "one reading's parts, taken")]
    fn breaks(
        &self,
        run: &Run<'_>,
        joints: &[Joint<'_>],
        along: &[[f64; 2]],
        slack: f64,
        whose: &[usize],
        ask: &mut dyn FnMut() -> bool,
        work: &mut Work<'_>,
    ) -> Result<Vec<Break>, SurfaceError> {
        const ANY: [[f64; 2]; 2] = [[-1.0, -1.0]; 2];
        let near = run.near();
        let wall = |i: usize| Break {
            places: [i, i],
            wall: true,
            stays: ANY,
        };
        let limit = 2.0 * along.iter().map(|l| l[1]).sum::<f64>();
        let mut out = Vec::new();
        if !run.far[0] {
            out.push(wall(near.start));
        }
        for (k, (joint, w)) in joints.iter().zip(whose.windows(2)).enumerate() {
            let &[before, after] = w else { break };
            if before == after {
                continue;
            }
            let off = run
                .all
                .get(joint.places[0])
                .map_or_else(Off::default, |p| p.off);
            let laws = self.laws_at(joints, k, [before, after], slack);
            // By these laws, not by another reading's; one that noise may have made is none in the
            // reading that allows for it.
            let corner = laws
                .as_ref()
                .and_then(|[(a, s), (b, t)]| {
                    let sides = (a.side(self.target, *s, off)?, b.side(self.target, *t, off)?);
                    let (Direction::Side(a), Direction::Side(b)) = sides else {
                        return Some(true);
                    };
                    let far = slack == 0.0 || a.turns_far(&b, slack);
                    Some(far && a.through(&b) == Through::Corner)
                })
                .unwrap_or_else(&mut *ask);
            let mut stays = ANY;
            if !corner {
                stays = [[0.0, f64::INFINITY]; 2];
                for (slot, ((law, at), ahead)) in stays
                    .iter_mut()
                    .zip(laws.into_iter().flatten().zip([true, false]))
                {
                    let zone = (self.tol, off.height);
                    *slot = law.stays(self.target, (at, ahead), zone, limit, work)?;
                }
            }
            out.push(Break {
                places: joint.places,
                wall: corner,
                stays,
            });
        }
        if !run.far[1] {
            out.push(wall(near.end.saturating_sub(1)));
        }
        Ok(out)
    }

    /// The path's length from each near place of the run to the next, in brackets.
    fn along(&self, run: &Run<'_>, work: &mut Work<'_>) -> Result<Vec<[f64; 2]>, SurfaceError> {
        let near = run.all.get(run.near()).unwrap_or(&[]);
        let mut out = Vec::with_capacity(near.len());
        for s in super::segments(near) {
            work.step()?;
            if s.from == s.to {
                out.push([0.0; 2]);
                continue;
            }
            out.push(self.read.get(s.piece).map_or([0.0; 2], |r| {
                let rough = r.travel(s.from, s.to);
                Extent1d::new(s.from.min(s.to), s.from.max(s.to))
                    .and_then(|e| r.curve.length_bracket(e, 1e-9 * rough).ok())
                    .map_or([0.0, rough], |l| [l.lower, l.upper])
            }));
        }
        Ok(out)
    }

    /// Gives the near places of one law its rounding: a short stretch cut from a curve is as
    /// rounded as the curve was, and only the longer ones beside it show how much that is. Past a
    /// corner, or on another law, a place keeps its own.
    pub(super) fn share(
        &self,
        part: &mut [Place],
        work: &mut Work<'_>,
    ) -> Result<(), SurfaceError> {
        let mut from = 0;
        while from < part.len() {
            let len = part
                .get(from..)
                .map_or(0, |p| p.iter().take_while(|p| p.near()).count());
            if let Some(places) = part.get_mut(from..from + len) {
                self.share_near(places, work)?;
            }
            from += len + 1;
        }
        Ok(())
    }

    fn share_near(&self, near: &mut [Place], work: &mut Work<'_>) -> Result<(), SurfaceError> {
        let asked = |p: &Place| p.joint || p.knot;
        // perf: one joint has the rounding and the directions of both its curves.
        if near.iter().filter(|p| asked(p)).count() < 2 {
            return Ok(());
        }
        // perf: lines that all meet in corners are each a law of its own, and a line's own ends say
        // how rounded it is.
        let bent = |p: &Place| {
            let bent = |i: usize| self.read.get(i).is_some_and(|r| !r.straight());
            bent(p.arrive.piece) || bent(p.after().piece)
        };
        if !near.iter().any(bent)
            && near
                .iter()
                .all(|p| !asked(p) || self.through(p) == Through::Corner)
        {
            return Ok(());
        }
        let own: Vec<Off> = near.iter().map(|p| p.off).collect();
        let joints = self.joints(near, 0..near.len(), |i| near.get(i).is_some_and(asked));
        // Of an open joint both sides take the larger rounding, as if of one law, and each keeps its
        // direction.
        let mut compared = Vec::new();
        let Grouped { whose, open } =
            self.grouped(&joints, 0.0, false, &mut || true, &mut compared, work)?;
        let mut shared = own;
        let ends = |k: usize| {
            let start = k.checked_sub(1).and_then(|k| joints.get(k));
            let end = joints.get(k);
            (
                start.map_or(0, |j| j.places[0]),
                end.map_or_else(|| shared.len().saturating_sub(1), |j| j.places[1]),
            )
        };
        let spans: Vec<(usize, (usize, usize))> = whose
            .iter()
            .enumerate()
            .map(|(k, w)| (*w, ends(k)))
            .collect();
        for one in spans.chunk_by(|a, b| a.0 == b.0) {
            let (Some(&(law, (from, _))), Some(&(_, (_, to)))) = (one.first(), one.last()) else {
                continue;
            };
            let Some(law) = stretch(&joints, law).filter(|_| one.len() > 1) else {
                continue;
            };
            for i in from..=to {
                let off = near
                    .get(i)
                    .and_then(|p| Some((self.position(p.told())?, p.off.point)))
                    .and_then(|(p, off)| self.law_off(law, p, off));
                if let (Some(slot), Some(off)) = (shared.get_mut(i), off) {
                    *slot = slot.max(off);
                }
            }
        }
        // Each joint by the longest stretches of the laws it stands between. A short stretch that fits
        // both its neighbours' laws may be the one's or the other's, and where the laws meet smoothly
        // the wrong choice makes a corner of the stretch's other end: it is a corner where both do.
        let of = |whose: &[usize], open: &[usize]| -> Vec<Option<(Through, bool)>> {
            let one = |(k, (joint, w)): (usize, (&Joint<'_>, &[usize]))| {
                let &[before, after] = w else { return None };
                if open.contains(&k) {
                    return None;
                }
                let off = shared.get(joint.places[0]).copied().unwrap_or_default();
                let [(a, s), (b, t)] = self.laws_at(&joints, k, [before, after], 0.0)?;
                let (a, b) = (
                    a.side(self.target, s, off)?.side()?,
                    b.side(self.target, t, off)?.side()?,
                );
                Some((a.through(&b), !a.turns_far(&b, NOISE * self.tol)))
            };
            let each = joints.iter().zip(whose.windows(2)).enumerate();
            each.map(one).collect()
        };
        let breaks = |whose: &[usize]| -> Vec<usize> {
            let each = whose.windows(2).enumerate();
            each.filter(|(_, w)| w.first() != w.get(1))
                .map(|(k, _)| k)
                .collect()
        };
        let mut told = of(&whose, &open);
        let other = self.grouped(&joints, 0.0, true, &mut || true, &mut compared, work)?;
        let (here, there) = (breaks(&whose), breaks(&other.whose));
        // perf: most often both walks part the laws at the same joints.
        if here != there {
            let otherwise = of(&other.whose, &other.open);
            let corner = |ways: &[Option<(Through, bool)>], k: usize| {
                matches!(ways.get(k), Some(Some((Through::Corner, _))))
            };
            if here.len() == there.len() {
                for (&i, &j) in here.iter().zip(&there).filter(|(i, j)| i != j) {
                    if corner(&told, i) && !corner(&otherwise, j) {
                        for k in i.min(j)..=i.max(j) {
                            if let (Some(way), Some(new)) = (told.get_mut(k), otherwise.get(k)) {
                                *way = *new;
                            }
                        }
                    }
                }
            } else {
                // Not told by either: by the curves beside each.
                for k in here.iter().filter(|k| !there.contains(k)) {
                    if let Some(way) = told.get_mut(*k) {
                        *way = None;
                    }
                }
            }
        }
        let ways: Vec<_> = joints
            .iter()
            .map(|j| j.places)
            .zip(told.into_iter().zip(compared))
            .collect();
        for (p, off) in near.iter_mut().zip(shared) {
            p.off = off;
        }
        for (places, (way, one)) in ways {
            for p in near.get_mut(places[0]..=places[1]).unwrap_or(&mut []) {
                if asked(p) {
                    p.way = way;
                    p.one = one;
                }
            }
        }
        Ok(())
    }
}

/// How far off a law that runs through the joint its point may be found. In the reading that allows for
/// noise the point may have been moved off it, by more the further the law is continued: anywhere.
const fn reach(joint: &Joint<'_>, slack: f64) -> f64 {
    if slack > 0.0 {
        f64::INFINITY
    } else {
        joint.off
    }
}

/// The stretch `k` between the joints.
fn stretch<'a, 'b>(joints: &'b [Joint<'a>], k: usize) -> Option<&'b Law<'a>> {
    let side = |j: Option<&'b Joint<'a>>, side: usize| {
        j.and_then(|j| j.sides.get(side)).map(|(law, _)| law)
    };
    side(joints.get(k), 0).or_else(|| side(k.checked_sub(1).and_then(|k| joints.get(k)), 1))
}

fn longer(joints: &[Joint<'_>], a: usize, b: usize) -> bool {
    let long = |k: usize| stretch(joints, k).map_or(0.0, Law::length);
    long(a) > long(b)
}

/// The legs of the run whose near places start at `start`: the start of the first and the end of
/// the last, the shortest that hold. `sure` takes those proved, else all that may be.
fn pick(
    breaks: &[Break],
    along: &[[f64; 2]],
    start: usize,
    sure: bool,
    work: &mut Work<'_>,
) -> Result<Leg, SurfaceError> {
    let add = |a: [f64; 2], b: [f64; 2]| [down_by(a[0], b[0]), up(a[1] + b[1])];
    // A stretch's length is summed over the stretch alone: a long way before it takes nothing from it.
    let sum = |from: usize, to: usize| {
        let part = along.get(from - start..to - start).unwrap_or(&[]);
        part.iter().fold([0.0, 0.0], |s, l| add(s, *l))
    };
    // From each break to the next, and across each.
    let gaps: Vec<[f64; 2]> = breaks
        .iter()
        .zip(breaks.iter().skip(1))
        .map(|(a, b)| sum(a.places[1], b.places[0].max(a.places[1])))
        .collect();
    let across = |b: &Break| sum(b.places[0], b.places[1]);
    let lies = |a: &Break, b: &Break, length: [f64; 2]| {
        let (f, r) = (a.stays[0], b.stays[1]);
        if sure {
            let least = length[0] * (1.0 - 1e-12);
            least > f[1] && least > r[1]
        } else {
            length[1] > f[0] && length[1] > r[0]
        }
    };
    let mut first = None;
    'ends: for (j, b) in breaks.iter().enumerate() {
        let mut length = [0.0, 0.0];
        for (a, gap) in breaks.iter().zip(&gaps).take(j).rev() {
            work.step()?;
            length = add(length, *gap);
            if lies(a, b, length) {
                first = Some(a.places[1]);
                break 'ends;
            }
            if a.wall {
                break;
            }
            length = add(length, across(a));
        }
    }
    let mut last = None;
    'starts: for (i, a) in breaks.iter().enumerate().rev() {
        let mut length = [0.0, 0.0];
        for (b, gap) in breaks.iter().skip(1).zip(&gaps).skip(i) {
            work.step()?;
            length = add(length, *gap);
            if lies(a, b, length) {
                last = Some(b.places[0]);
                break 'starts;
            }
            if b.wall {
                break;
            }
            length = add(length, across(b));
        }
    }
    Ok(first.zip(last))
}
