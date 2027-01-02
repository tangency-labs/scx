// Written for solidcorex. Apache-2.0.
//! Where two curves meet: the points and the stretches they share ([`Curve::meetings`]).
//!
//! It answers what the pin's `global_curve_intersect` answers, for a pair of curves of any
//! kinds:
//!
//! 1. **Proved places.** [`Curve::proved_places`] settles curves that only cross. The nearest
//!    approach in each place is the meeting.
//! 2. **Overlaps.** Two curves that run together start and stop doing so at an end or a break
//!    of one of them ([`Curve::hull_breaks`]): between breaks each is one analytic piece. Every
//!    end and break of either is dropped on the other. Between two neighbours that both land
//!    within the reach, [`SAMPLES`] points of this curve are dropped too. All of them within
//!    the reach, their feet in order, is an overlap.
//! 3. **Points.** What is left of this curve is halved against the other as the proved places
//!    are, under the caller's budget. Each place left is one meeting at the curves' nearest
//!    approach there.
//!
//! An overlap found is then tried with [`Curve::proved_along`] between its paired ends; one it
//! does not prove is sampled ([`Meetings::owed`]).
//!
//! Steps 2 and 3 are found, not proved, except where no overlap is found and in every place
//! left one curve is proved to come near the other in one run ([`Curve::one_run`], for the
//! pin's WR-647 conic and touch certificates): each place then holds one meeting. Two ways
//! they can be wrong are known: an overlap could part by more than the reach between two
//! samples, and a run within the reach that no break of either curve bounds (a touch, or two
//! fits of one curve) is given as one point.
//!
//! Under [`Proofs::Sample`], where one curve is a NURBS curve, steps 1 and 3 are the pin's
//! sampled search instead (the sampled arm of [`DecisionSite::MeetingsSeeded`], row PF4563,
//! module `seeded`): its curve-cache leaves paired where their boxes meet, a local solve from
//! the pin's guesses in each pair, and where one pair is all and its meeting crosses clearly,
//! no search for overlaps. Nothing it gives is proved ([`Meetings::proved`] is `false`).

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;

use crate::places::{LEAF, MAX_PAIRS, Pieces, joined, near};
use crate::proximity::foot_on;
use crate::{Curve, CurveError, Degenerate, Part};

mod seeded;

/// The points of a stretch between two breaks that are dropped on the other curve.
const SAMPLES: u32 = 9;

/// The points of a place from which its nearest approach is looked for.
const STARTS: u32 = 8;

/// A second look between two pairs ([`Search::one_contact`]), beside the half way one: a curve
/// that goes round twice between them is back at its start half way, and that pass is not the
/// same meeting (#24794). The pin's fraction (`goes_away_between`).
const AWAY: f64 = 0.456_789;

/// The most steps to a nearest approach. One at a touch is reached by a third of what is left
/// at each step.
const STEPS: usize = 100;

/// One meeting of two curves ([`Curve::meetings`]). The first of each pair belongs to the
/// curve asked, the second to the other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Meeting {
    /// The curves meet at one point.
    Point {
        /// The parameters. A meeting at an end of a range has that end's, to the bit.
        t: [f64; 2],
        /// The distance between the two points, at most the reach.
        gap: f64,
    },
    /// The curves run together.
    Overlap {
        /// The stretches, each from its least parameter to its greatest whichever way the
        /// curves run. One that runs to an end of a range has that end's parameter, to the
        /// bit.
        over: [Extent1d; 2],
        /// Whether the curves run opposite ways: the start of the first stretch is then beside
        /// the end of the second.
        reversed: bool,
        /// The greater distance between the curves at the stretch's two ends. It says nothing
        /// of the distance between them.
        gap_at_ends: f64,
    },
}

impl Meeting {
    fn start(&self) -> f64 {
        match self {
            Self::Point { t, .. } => t[0],
            Self::Overlap { over, .. } => over[0].min(),
        }
    }
}

/// Where two curves meet ([`Curve::meetings`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Meetings {
    /// The meetings, in the order of the curve asked.
    pub meets: Vec<Meeting>,
    /// Whether these are proved to be all of them. `false` when the curves run together, or
    /// touch or cross at a small angle where neither is proved to come near the other in one
    /// run ([`Curve::one_run`]): they were then searched for.
    pub proved: bool,
    /// What an overlap owes, `None` when every overlap is proved to keep both curves within
    /// the reach of each other along a path pairing their points ([`Curve::proved_along`]).
    /// An overlap is found from samples (module docs); one the path does not prove is sampled
    /// and owes
    /// [`Owed::MeetingOverlapSampled`]. Under [`Proofs::Sample`], where a long overlap read
    /// at the pin's samples ended the search ([`Curve::meetings_under`]), its overlaps are
    /// not proved and owe [`Owed::LongOverlapSampled`]. Otherwise under [`Proofs::Sample`]
    /// an overlap read within the reach at the pin's samples, its proof not asked, owes
    /// [`Owed::OverlapReadSampled`]. An answer of the pin's sampled search
    /// ([`Curve::meetings_under`]) with no overlap that owes owes [`Owed::MeetingsSeeded`].
    pub owed: Option<Owed>,
}

/// What [`Search::gives_up`] answers: whether the search is sure to give up, and what
/// [`Curve::proved_along`] said of each overlap it was asked of, by index.
type GivesUp = (bool, Vec<Option<bool>>);

/// A curve over its range.
struct Ranged<'a> {
    curve: &'a Curve,
    over: Extent1d,
    /// Whether its two ends are one point.
    closed: bool,
}

/// A parameter of each curve, and the distance between the two points.
#[derive(Clone, Copy, Debug)]
struct Pair {
    t: [f64; 2],
    gap: f64,
}

impl<'a> Ranged<'a> {
    fn new(curve: &'a Curve, over: Extent1d, reach: f64) -> Self {
        let (a, b) = (curve.point(over.min()), curve.point(over.max()));
        let closed = a.distance(b) <= reach && a.distance(curve.point(over.mid())) > reach;
        Self {
            curve,
            over,
            closed,
        }
    }

    /// The end of the range that `t` is within `reach` of along the curve.
    fn end_beside(&self, t: f64, reach: f64) -> Option<f64> {
        let p = self.curve.point(t);
        let end = if t - self.over.min() <= self.over.max() - t {
            self.over.min()
        } else {
            self.over.max()
        };
        [end, 0.5 * (end + t)]
            .into_iter()
            .all(|x| self.curve.point(x).distance(p) <= reach)
            .then_some(end)
    }

    /// The same point's other parameter, for an end of a closed range.
    fn across_seam(&self, t: f64) -> Option<f64> {
        let (a, b) = (self.over.min(), self.over.max());
        match () {
            () if !self.closed => None,
            () if t == a => Some(b),
            () if t == b => Some(a),
            () => None,
        }
    }

    /// `t` and the parameters of the same point.
    fn names(&self, t: f64) -> impl Iterator<Item = f64> {
        std::iter::once(t).chain(self.across_seam(t))
    }
}

struct Search<'a, 'b> {
    c: [Ranged<'a>; 2],
    reach: f64,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

impl Search<'_, '_> {
    fn gap(&self, t: [f64; 2]) -> f64 {
        let [a, b] = &self.c;
        a.curve.point(t[0]).distance(b.curve.point(t[1]))
    }

    /// The nearest point of curve `on` over `over` to the other curve's at `t`.
    fn foot(&mut self, on: usize, over: &Extent1d, t: f64) -> Result<Option<Pair>, CurveError> {
        let [a, b] = &self.c;
        let (from, to) = if on == 1 { (a, b) } else { (b, a) };
        let p = from.curve.point(t);
        let foot = foot_on(to.curve, over, p, self.budget, self.stop)?;
        Ok(foot.map(|(s, gap)| Pair {
            t: if on == 1 { [t, s] } else { [s, t] },
            gap,
        }))
    }

    /// `x` moved to the ends of the ranges beside it, where they too are within the reach.
    fn snapped(&self, x: Pair) -> Pair {
        let ends = [0, 1].map(|i| {
            let (c, t) = (self.c.get(i)?, x.t.get(i)?);
            c.end_beside(*t, self.reach)
        });
        let [t, s] = x.t;
        let tries = [[ends[0], ends[1]], [ends[0], Some(s)], [Some(t), ends[1]]];
        for to in tries {
            if let [Some(t), Some(s)] = to {
                let gap = self.gap([t, s]);
                if gap <= self.reach {
                    return Pair { t: [t, s], gap };
                }
            }
        }
        x
    }

    /// The ends and breaks of both curves in this curve's order, each with its foot where that
    /// is within the reach.
    fn contacts(&mut self) -> Result<Vec<(f64, Option<Pair>)>, CurveError> {
        let [a, b] = [0, 1].map(|i| {
            self.c
                .get(i)
                .and_then(|c| c.curve.hull_breaks(c.over.min(), c.over.max()))
                .unwrap_or_default()
        });
        let (over, other) = (self.c[0].over, self.c[1].over);
        let mut out = Vec::new();
        for t in a {
            let near = self.foot(1, &other, t)?.filter(|x| x.gap <= self.reach);
            // the parameter stays: a break that has no foot parts the stretches beside it
            let near = near.map(|x| {
                let to = self.snapped(x);
                if to.t[0] == t { to } else { x }
            });
            out.push((t, near));
        }
        for s in b {
            if let Some(x) = self.foot(0, &over, s)?
                && x.gap <= self.reach
            {
                let x = self.snapped(x);
                out.push((x.t[0], Some(x)));
            }
        }
        out.sort_by(|x, y| x.0.total_cmp(&y.0));
        Ok(out)
    }

    /// `x` with each closed curve's seam by the name that starts its range.
    fn named(&self, x: Pair) -> Pair {
        let [a, b] = &self.c;
        let first = |c: &Ranged<'_>, t: f64| c.names(t).fold(t, f64::min);
        let t = [first(a, x.t[0]), first(b, x.t[1])];
        let gap = self.gap(t);
        if gap <= self.reach {
            Pair { t, gap }
        } else {
            x
        }
    }

    /// The stretch between two contacts, where the curves run together over all of it.
    fn stretch(&mut self, from: Pair, to: Pair) -> Result<Option<[Pair; 2]>, CurveError> {
        let other = self.c[1].over;
        let (t0, t1) = (from.t[0], to.t[0]);
        let p = self.c[0].curve.point(t0);
        let mut far = 0.0_f64;
        let mut feet = Vec::new();
        for i in 1..=SAMPLES {
            let t = t0 + (t1 - t0) * (f64::from(i) / f64::from(SAMPLES + 1));
            if !(t0 < t && t < t1) {
                return Ok(None);
            }
            far = far.max(self.c[0].curve.point(t).distance(p));
            match self.foot(1, &other, t)? {
                Some(x) if x.gap <= self.reach => feet.push(x.t[1]),
                _ => return Ok(None),
            }
        }
        // as short as a place: one point
        if far <= LEAF * self.reach {
            return Ok(None);
        }
        let (Some(&first), Some(&last)) = (feet.first(), feet.last()) else {
            return Ok(None);
        };
        // an end on the other curve's seam is on the side that the stretch is
        let beside = |x: Pair, s: f64| {
            let name = self.c[1]
                .names(x.t[1])
                .min_by(|p, q| (p - s).abs().total_cmp(&(q - s).abs()));
            let t = [x.t[0], name.unwrap_or(x.t[1])];
            Pair {
                t,
                gap: self.gap(t),
            }
        };
        let ends = [beside(from, first), beside(to, last)];
        let [s0, s1] = ends.map(|x| x.t[1]);
        let order: Vec<f64> = std::iter::once(s0).chain(feet).chain([s1]).collect();
        let runs = |up: bool| {
            order
                .iter()
                .zip(order.iter().skip(1))
                .all(|(p, q)| if up { p < q } else { p > q })
        };
        Ok((runs(true) || runs(false)).then_some(ends))
    }

    /// The overlaps, each as its two ends in this curve's order.
    fn overlaps(&mut self) -> Result<Vec<[Pair; 2]>, CurveError> {
        let contacts = self.contacts()?;
        let mut out: Vec<[Pair; 2]> = Vec::new();
        for (x, y) in contacts.iter().zip(contacts.iter().skip(1)) {
            let (Some(x), Some(y)) = (x.1, y.1) else {
                continue;
            };
            let Some([from, to]) = self.stretch(x, y)? else {
                continue;
            };
            let up = |x: &[Pair; 2]| x[0].t[1] < x[1].t[1];
            match out.last_mut() {
                // contacts closer than the reach are one, found from either curve
                Some(last) if up(last) == up(&[from, to]) && self.one_contact(last[1], from) => {
                    last[1] = to;
                }
                _ => out.push([from, to]),
            }
        }
        Ok(out)
    }

    /// Whether one of the overlaps `found` is proved to make the search of
    /// [`Curve::proved_places`] give up, its pieces' hulls rounded by at most `pad`, and what
    /// [`Curve::proved_along`] said of each overlap it was asked of, by index.
    ///
    /// The condition is that of [`Curve::runs_along`] (row SD36): this curve's points at the
    /// overlap's ends and middle span more than `4 LEAF MAX_PAIRS` reaches, and the path
    /// pairing it with the other is proved within the reach by [`Curve::proved_along`]. The
    /// ends are asked to lie in both ranges, so the path, monotone, does too. A pair of pieces
    /// that holds a point of the path and its pair is never set aside: their hulls, as padded,
    /// hold two points within the reach, and setting a pair aside proves every point of one
    /// further than the reach from every point of the other. That proof is the one
    /// [`Curve::proved_places`] answers by, so no more is asked of the path than the reach.
    /// The answer for the overlap is the one [`Curve::meetings`] asks later, and is kept.
    ///
    /// The pin's `global_coincidence_checker`, which its curve intersector runs where its
    /// search has not settled, samples the gap; this proves it.
    fn gives_up(&mut self, found: &[[Pair; 2]], pad: f64) -> Result<GivesUp, CurveError> {
        let reach = self.reach;
        let mut said = vec![None; found.len()];
        if pad.is_nan() || pad > reach {
            return Ok((false, said));
        }
        let a = self.c[0].curve;
        let b = self.c[1].curve;
        for (i, [x, y]) in found.iter().enumerate() {
            if self.dooms(*x, *y) {
                let along = a.proved_along(b, x.t, y.t, reach, self.budget, self.stop)?;
                if let Some(s) = said.get_mut(i) {
                    *s = Some(along);
                }
                if along {
                    return Ok((true, said));
                }
            }
        }
        Ok((false, said))
    }

    /// Whether the overlap from `x` to `y` is one that [`Search::gives_up`] asks of: this
    /// curve's points at its ends and middle span more than `4 LEAF MAX_PAIRS` reaches, and
    /// both ends lie in both ranges.
    fn dooms(&self, x: Pair, y: Pair) -> bool {
        let [a, b] = &self.c;
        let pairs = f64::from(u32::try_from(MAX_PAIRS).unwrap_or(u32::MAX));
        let span = 4.0 * LEAF * self.reach * pairs;
        let points = [x.t[0], 0.5 * (x.t[0] + y.t[0]), y.t[0]].map(|t| a.curve.point(t));
        let long = points
            .iter()
            .any(|p| points.iter().any(|q| p.distance(*q) > span));
        let inside = [x, y]
            .iter()
            .all(|e| a.over.contains_value(e.t[0], 0.0) && b.over.contains_value(e.t[1], 0.0));
        long && inside
    }

    /// Whether two pairs are one point of each curve, the stretch between them within the
    /// reach: looked at half way, at [`AWAY`] of the way and at the end.
    fn one_contact(&self, x: Pair, y: Pair) -> bool {
        self.c.iter().zip(x.t).zip(y.t).all(|((c, t), s)| {
            let p = c.curve.point(t);
            [0.5, AWAY, 1.0]
                .into_iter()
                .all(|f| c.curve.point(t + (s - t) * f).distance(p) <= self.reach)
        })
    }

    /// The parts of this curve's range outside the overlaps.
    fn outside(&self, overlaps: &[[Pair; 2]]) -> Vec<Extent1d> {
        let over = self.c[0].over;
        let mut out = Vec::new();
        let mut from = over.min();
        for [x, y] in overlaps {
            out.extend(Extent1d::new(from, x.t[0]));
            from = y.t[0];
        }
        out.extend(Extent1d::new(from, over.max()));
        // no part of no length, unless the range itself has none
        out.retain(|e| e.length() > 0.0 || over.length() == 0.0);
        out
    }

    /// The curves' nearest approach over a place.
    fn nearest(&mut self, at: [Extent1d; 2]) -> Result<Option<Pair>, CurveError> {
        let mut best: Option<Pair> = None;
        for i in 0..=STARTS {
            let f = f64::from(i) / f64::from(STARTS);
            let t = at[0].clamp_value(at[0].min() + at[0].length() * f);
            if let Some(x) = self.foot(1, &at[1], t)?
                && best.is_none_or(|b| x.gap < b.gap)
            {
                best = Some(x);
            }
        }
        Ok(best.map(|x| self.polished(x, at)))
    }

    /// `x` moved by damped Newton steps to the least distance between the curves over `at`.
    fn polished(&self, mut x: Pair, at: [Extent1d; 2]) -> Pair {
        let [a, b] = &self.c;
        let [ea, eb] = at;
        // a parameter that the step would take past its bound stays there
        let held =
            |t: f64, e: Extent1d, g: f64| (t == e.min() && g > 0.0) || (t == e.max() && g < 0.0);
        let mut damp = 0.0_f64;
        for _ in 0..STEPS {
            let [t, s] = x.t;
            let (p, q) = (
                a.curve.jet::<1>(t, Approach::Above),
                b.curve.jet::<1>(s, Approach::Above),
            );
            let ([u], [v]) = (p.d, q.d);
            let w = p.point - q.point;
            let (gu, gv) = (u.dot(w), -v.dot(w));
            let (uu, vv) = (u.dot(u) * (1.0 + damp), v.dot(v) * (1.0 + damp));
            let uv = -u.dot(v);
            let (dt, ds) = match (held(t, ea, gu), held(s, eb, gv)) {
                (true, true) => break,
                (true, false) => (0.0, gv / vv),
                (false, true) => (gu / uu, 0.0),
                (false, false) => {
                    let det = uu * vv - uv * uv;
                    ((vv * gu - uv * gv) / det, (uu * gv - uv * gu) / det)
                }
            };
            let to = [ea.clamp_value(t - dt), eb.clamp_value(s - ds)];
            let gap = self.gap(to);
            if to.iter().all(|t| t.is_finite()) && gap < x.gap {
                x = Pair { t: to, gap };
                damp = if damp < 1e-11 { 0.0 } else { damp * 0.1 };
            } else if damp > 1e6 || to == x.t {
                break;
            } else {
                damp = (damp * 10.0).max(1e-6);
            }
        }
        x
    }

    /// The ranges of both curves in which they come near each other over `part` of this one.
    fn places(&mut self, part: Extent1d) -> Result<Vec<[Extent1d; 2]>, CurveError> {
        let [a, b] = &self.c;
        let left = match (Pieces::of(a.curve, part), Pieces::of(b.curve, b.over)) {
            (Some(mut x), Some(mut y)) => near(&mut x, &mut y, self.reach, || {
                self.stop.check()?;
                self.budget.charge(1)?;
                Ok::<_, CurveError>(true)
            })?,
            _ => None,
        };
        let left = left.ok_or(CurveError::Unsupported(crate::Unsupported::NurbsInversion))?;
        Ok(joined(left)
            .into_iter()
            .filter_map(|[p, q]| Some([Extent1d::new(p.0, p.1)?, Extent1d::new(q.0, q.1)?]))
            .collect())
    }

    /// Whether `x` and `y` are one meeting: the same parameters, or the same points of a
    /// closed curve.
    fn same(&self, x: Pair, y: Pair) -> bool {
        let [a, b] = &self.c;
        a.names(x.t[0]).any(|t| {
            b.names(x.t[1]).any(|s| {
                self.one_contact(
                    Pair {
                        t: [t, s],
                        gap: 0.0,
                    },
                    y,
                )
            })
        })
    }
}

impl Curve {
    /// The pieces the pin's coincidence check (`global_coincidence_checker`) cuts this curve
    /// over `over` into before it drops their ends on another curve: `over` cut at 3/8 and
    /// 5/8 of its length (`split_in_three`) while a piece is closed at `tol` or its tangents'
    /// polar box (the middle's for axis, the ends' and quarters') is unbounded or spans half
    /// a turn (`is_split_needed`), in order. The same cut as the sampled arm of
    /// [`DecisionSite::MeetingsSeeded`]. `None` past the pin's deepest split, where the pin
    /// refuses the call.
    #[must_use]
    pub fn coincidence_pieces(&self, over: Extent1d, tol: f64) -> Option<Vec<Extent1d>> {
        seeded::coincidence_pieces(self, over, tol)
    }

    /// Every place where this curve over `over` comes within `reach` of `other` over
    /// `other_over`: the points and the stretches they share (module docs).
    ///
    /// - The empty list says that the curves are further apart than `reach`.
    /// - A point has a gap of at most `reach`: a place whose nearest approach is wider is not
    ///   given. Two approaches with no more than `reach` between
    ///   the curves all the way are one point.
    /// - An end of a range, of either curve, has its own parameter, to the bit, in a point or
    ///   an overlap there.
    /// - An overlap has some length in both curves. One that is no longer than a place is a
    ///   point.
    /// - A closed curve's two ends are one point, given once, by the parameter that starts the
    ///   range. An overlap across a seam is two overlaps that touch there.
    /// - The answer says whether it is proved ([`Meetings::proved`]).
    ///
    /// # Errors
    ///
    /// [`Degenerate::Radius`] for a `reach` not above zero, and [`CurveError::NotFinite`] for
    /// one not finite. [`CurveError::Exhausted`] or [`CurveError::Stopped`], leaving no partial
    /// answer. [`CurveError::Unsupported`] for a range that is not finite, and for a NURBS
    /// curve with a weight that is not positive.
    pub fn meetings(
        &self,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Meetings, CurveError> {
        self.meetings_under(Proofs::Prove, over, other, other_over, reach, budget, stop)
    }

    /// [`Curve::meetings`] under `proofs`. Under [`Proofs::Sample`], where one curve is a
    /// NURBS curve and both ranges have length, the meetings are found by the pin's sampled
    /// search (the sampled arm of [`DecisionSite::MeetingsSeeded`], row PF4563, module docs),
    /// and the answer owes [`Owed::MeetingsSeeded`] unless an overlap owes more; its overlaps
    /// are read as below. Otherwise under [`Proofs::Sample`], where the search runs
    /// long, whether a long overlap ends it is decided as the pin's coincidence check
    /// decides it, at its samples (the sampled arm of [`DecisionSite::LongOverlapSampled`],
    /// row PF4388), and an answer it ends owes [`Owed::LongOverlapSampled`]
    /// ([`Meetings::owed`]); under [`Proofs::Prove`] and [`Proofs::Defer`] it is proved, as
    /// [`Curve::meetings`] proves it. Each overlap found is then, under [`Proofs::Sample`],
    /// read at the pin's samples in place of its proof (the sampled arm of
    /// [`DecisionSite::OverlapReadSampled`]): within the reach it owes
    /// [`Owed::OverlapReadSampled`], past it [`Owed::MeetingOverlapSampled`] as Prove's failed
    /// proof does.
    ///
    /// # Errors
    ///
    /// As [`Curve::meetings`].
    #[allow(
        clippy::too_many_arguments,
        reason = "Curve::meetings' inputs and the mode they are asked under"
    )]
    pub fn meetings_under(
        &self,
        proofs: Proofs,
        over: Extent1d,
        other: &Self,
        other_over: Extent1d,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Meetings, CurveError> {
        if !reach.is_finite() {
            return Err(CurveError::NotFinite(Part::Radius));
        }
        if reach <= 0.0 {
            return Err(CurveError::Degenerate(Degenerate::Radius { radius: reach }));
        }
        let mut search = Search {
            c: [
                Ranged::new(self, over, reach),
                Ranged::new(other, other_over, reach),
            ],
            reach,
            budget,
            stop,
        };
        // the certified route, or under Sample the pin's seeds (row PF4563)
        // (the leaves are cut only where the mode takes the site)
        let mut cx = (&mut search, None);
        let decided = proofs.fork_decision_when(
            DecisionSite::MeetingsSeeded,
            &mut cx,
            proofs,
            |(s, leaves), _| {
                *leaves = seeded::leaves_of(s);
                Ok(leaves.is_some())
            },
            |(s, _), proofs| s.proved_route(proofs),
            |(s, leaves), licence, _| sampled::seeded(s, licence, leaves),
        )?;
        let mut seeded_mark = None;
        let Route {
            places,
            mut points,
            overlaps,
            mut sure,
            mut owed,
            said,
        } = decided.settle_with(|m| seeded_mark = Some(m.site().owed()));
        for at in places {
            // a place that runs on from an overlap is the overlap's end
            let holds = |x: &Pair| {
                let [a, b] = &search.c;
                a.names(x.t[0]).any(|t| at[0].contains_value(t, 0.0))
                    && b.names(x.t[1]).any(|s| at[1].contains_value(s, 0.0))
            };
            if overlaps.iter().flatten().any(holds) {
                continue;
            }
            let Some(x) = search.nearest(at)? else {
                sure = false;
                continue;
            };
            if x.gap > reach {
                // near, but not a meeting: the hulls did not show it
                sure = false;
                continue;
            }
            points.push(x);
        }
        let mut points: Vec<Pair> = points
            .into_iter()
            .map(|x| search.named(search.snapped(x)))
            .collect();
        points.sort_by(|x, y| x.t[0].total_cmp(&y.t[0]).then(x.t[1].total_cmp(&y.t[1])));
        let mut kept: Vec<Pair> = Vec::new();
        for x in points {
            let known = kept.iter().any(|y| search.same(*y, x))
                || overlaps.iter().flatten().any(|y| search.same(*y, x));
            if !known {
                kept.push(x);
            }
        }
        let mut meets: Vec<Meeting> = kept
            .into_iter()
            .map(|x| Meeting::Point { t: x.t, gap: x.gap })
            .collect();
        for (i, [x, y]) in overlaps.into_iter().enumerate() {
            let (low, high) = (x.t[1].min(y.t[1]), x.t[1].max(y.t[1]));
            if let (Some(a), Some(b)) = (Extent1d::new(x.t[0], y.t[0]), Extent1d::new(low, high)) {
                if owed.is_none() {
                    let known = said.get(i).copied().flatten();
                    // proved when `Curve::proved_along` proves the path pairing the ends
                    let decided = proofs.fork_decision(
                        DecisionSite::OverlapReadSampled,
                        &mut search,
                        [x, y],
                        |s, [x, y]| {
                            let along = if let Some(along) = known {
                                along
                            } else {
                                let [a, b] = [s.c[0].curve, s.c[1].curve];
                                a.proved_along(b, x.t, y.t, s.reach, s.budget, s.stop)?
                            };
                            Ok::<_, CurveError>((!along).then_some(Owed::MeetingOverlapSampled))
                        },
                        |s, licence, ends| sampled::read_overlap(s, licence, ends),
                    )?;
                    let mut mark = None;
                    let read = decided.settle_with(|m| mark = Some(m.site().owed()));
                    // a read past the reach owes what Prove's failed proof owes
                    owed = read.or(mark);
                }
                meets.push(Meeting::Overlap {
                    over: [a, b],
                    reversed: y.t[1] < x.t[1],
                    gap_at_ends: x.gap.max(y.gap),
                });
            }
        }
        meets.sort_by(|x, y| x.start().total_cmp(&y.start()));
        Ok(Meetings {
            meets,
            proved: sure,
            owed: owed.or(seeded_mark),
        })
    }
}

/// What a route of [`Curve::meetings_under`] found, before its points are read: the places
/// whose nearest approach is a meeting, the meetings found already, the overlaps, whether the
/// answer is proved so far, what it owes, and what [`Curve::proved_along`] said of each
/// overlap it was asked of, by index.
#[derive(Debug, Default)]
struct Route {
    places: Vec<[Extent1d; 2]>,
    points: Vec<Pair>,
    overlaps: Vec<[Pair; 2]>,
    sure: bool,
    owed: Option<Owed>,
    said: Vec<Option<bool>>,
}

impl Search<'_, '_> {
    /// The certified route of [`Curve::meetings_under`] (module docs): the proved places, or
    /// where their search gives up the overlaps and the places left outside them. Under
    /// [`Proofs::Sample`], for two curves the sampled route does not take, a long overlap
    /// ends the search as the sampled arm of [`DecisionSite::LongOverlapSampled`] reads it.
    fn proved_route(&mut self, proofs: Proofs) -> Result<Route, CurveError> {
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let [over, other_over] = [self.c[0].over, self.c[1].over];
        let (reach, stop) = (self.reach, self.stop);
        // the overlaps, found where the search of the proved places runs long, and what
        // `Curve::proved_along` said of those it was asked of
        let mut early: Option<Vec<[Pair; 2]>> = None;
        let mut said = Vec::new();
        // the mark of the sampled arm, where it ended the search
        let mut owed = None;
        let proved = a.places_unless(over, b, other_over, reach, stop, |pad| {
            let found = self.overlaps()?;
            let decided = proofs.fork_decision(
                DecisionSite::LongOverlapSampled,
                &mut *self,
                (&found, pad),
                |s, (found, pad)| s.gives_up(found, pad),
                |s, licence, (found, pad)| sampled::gives_up(s, licence, found, pad),
            )?;
            let mut mark = None;
            let doomed;
            (doomed, said) = decided.settle_with(|m| mark = Some(m.site().owed()));
            // a sampled "no" leaves the search to run on, as under Prove: only a sampled
            // "yes" decides the answer
            if doomed {
                owed = mark;
            }
            early = Some(found);
            Ok::<_, CurveError>(doomed)
        })?;
        if let Some(places) = proved {
            return Ok(Route {
                places: places.into_iter().map(|p| p.at).collect(),
                sure: true,
                owed,
                said,
                ..Route::default()
            });
        }
        let overlaps = match early.take() {
            Some(found) => found,
            None => self.overlaps()?,
        };
        let mut places = Vec::new();
        for part in self.outside(&overlaps) {
            places.extend(self.places(part)?);
        }
        // hulls that part everywhere prove that there is no meeting; without overlaps,
        // places where one curve is proved to come near the other in one run hold one
        // meeting each (`Curve::one_run`)
        let sure = overlaps.is_empty()
            && places.iter().all(|at| {
                a.one_run(over, b, at[1], reach) || b.one_run(other_over, a, at[0], reach)
            });
        Ok(Route {
            places,
            points: Vec::new(),
            overlaps,
            sure,
            owed,
            said,
        })
    }
}

/// The sampled arms of `DecisionSite::LongOverlapSampled` and
/// `DecisionSite::OverlapReadSampled` (row PF4388).
mod sampled {
    use scx_num::cert::{Licence, Owed, Unproved};
    use scx_num::extent1d::Extent1d;

    use super::{GivesUp, Pair, Search};
    use crate::CurveError;
    use crate::sampled_gap::{CurveGapSamples, sampled_curve_curve_gap};

    /// The sampled arm of `DecisionSite::MeetingsSeeded` beside [`Search::proved_route`]: the
    /// pin's seeded route (`super::seeded::route`) on the leaves that the site's `when` cut.
    pub(super) fn seeded(
        search: &mut Search<'_, '_>,
        licence: &Licence<'_>,
        leaves: &mut Option<super::seeded::Leaves>,
    ) -> Result<Unproved<super::Route>, CurveError> {
        // `when` cut the leaves before the sampled arm runs
        super::seeded::route(search, licence, leaves.take().unwrap_or_default())
    }

    /// The sampled arm of `DecisionSite::LongOverlapSampled` beside [`Search::gives_up`]:
    /// whether one of the overlaps `found` is long and inside both ranges as there, and the
    /// other curve's points over it, at the pin's samples, lie within the reach of this
    /// curve's stretch. The pin's `global_coincidence_checker` (its curve intersector runs it
    /// where its search has not settled) drops the four ends, then reads the gap between the
    /// first and last drop by `curve_max_distance_between` at the larger degree plus 3
    /// samples, `max_needed` the tolerance ([`sampled_curve_curve_gap`]); the overlap's ends
    /// here are its drops. Nothing is proved: no answer of [`Curve::proved_along`] is given.
    pub(super) fn gives_up(
        search: &mut Search<'_, '_>,
        licence: &Licence<'_>,
        found: &[[Pair; 2]],
        pad: f64,
    ) -> Result<Unproved<GivesUp>, CurveError> {
        let reach = search.reach;
        let no = |licence: &Licence<'_>| licence.unproved((false, Vec::new()));
        if pad.is_nan() || pad > reach {
            return Ok(no(licence));
        }
        let a = search.c[0].curve;
        let b = search.c[1].curve;
        let samples = CurveGapSamples::coincidence(a, b);
        for [x, y] in found {
            if !search.dooms(*x, *y) {
                continue;
            }
            let (Some(this), Some(that)) = (
                Extent1d::new(x.t[0].min(y.t[0]), x.t[0].max(y.t[0])),
                Extent1d::new(x.t[1].min(y.t[1]), x.t[1].max(y.t[1])),
            ) else {
                continue;
            };
            // the pin's `this` is this curve; it samples `other` over the drops' range
            let gap = sampled_curve_curve_gap(
                licence,
                (b, &that),
                (a, &this),
                samples,
                Some(reach),
                search.budget,
                search.stop,
            )?;
            if gap.is_some_and(|g| g.mm() <= reach) {
                return Ok(licence.unproved((true, Vec::new())));
            }
        }
        Ok(no(licence))
    }

    /// The sampled arm of `DecisionSite::OverlapReadSampled` (row PF4388) beside the proof
    /// of an overlap found ([`Curve::proved_along`]): the overlap from `x` to `y` read as the
    /// pin's `global_coincidence_checker` reads it, the other curve's points over its stretch
    /// at the larger degree plus 3 even samples against this curve's stretch
    /// ([`sampled_curve_curve_gap`], `max_needed` the reach). `None` where they read within
    /// the reach: the overlap then owes the site's kind (the mark). Past the reach, or where
    /// the read gives no gap, `Owed::MeetingOverlapSampled`, what Prove's failed proof owes:
    /// a certified foot further than the reach from this curve's stretch is a point of the
    /// other's that no path within the reach pairs, so `proved_along` would not prove it
    /// either. Nothing here proves; the overlap is kept either way, as under Prove.
    pub(super) fn read_overlap(
        search: &mut Search<'_, '_>,
        licence: &Licence<'_>,
        [x, y]: [Pair; 2],
    ) -> Result<Unproved<Option<Owed>>, CurveError> {
        let reach = search.reach;
        let a = search.c[0].curve;
        let b = search.c[1].curve;
        let owes = Some(Owed::MeetingOverlapSampled);
        let (Some(this), Some(that)) = (
            Extent1d::new(x.t[0].min(y.t[0]), x.t[0].max(y.t[0])),
            Extent1d::new(x.t[1].min(y.t[1]), x.t[1].max(y.t[1])),
        ) else {
            return Ok(licence.unproved(owes));
        };
        let gap = sampled_curve_curve_gap(
            licence,
            (b, &that),
            (a, &this),
            CurveGapSamples::coincidence(a, b),
            Some(reach),
            search.budget,
            search.stop,
        )?;
        let within = gap.is_some_and(|g| g.mm() <= reach);
        Ok(licence.unproved(if within { None } else { owes }))
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use scx_num::cert::{Owed, Proofs};
    use scx_num::vector3d::{Point3, Vec3};

    use super::{Meeting, Ranged, Search};
    use crate::{Curve, CurveError, Line};

    const REACH: f64 = 1e-5;

    /// A 56.8 by 30.4 ellipse as a NURBS curve over `[0, 4]`, traced back where `back`,
    /// moved by `up` across its plane, and its degree raised by `raise`.
    fn ellipse(back: bool, up: f64, raise: usize) -> Curve {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let mut points = vec![
            [28.4, 0.0, up],
            [28.4, 15.2, up],
            [0.0, 15.2, up],
            [-28.4, 15.2, up],
            [-28.4, 0.0, up],
            [-28.4, -15.2, up],
            [0.0, -15.2, up],
            [28.4, -15.2, up],
            [28.4, 0.0, up],
        ];
        if back {
            points.reverse();
        }
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
        let mut n =
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap();
        if raise > 0 {
            n = n.elevate(raise).unwrap();
        }
        Curve::Nurbs(Arc::new(n))
    }

    /// Row PF4388: an overlap that `Search::gives_up` takes as proof is one where the search
    /// of `Curve::proved_places`, run to its end, gives up too. The pairs are on two degrees,
    /// which `Curve::runs_along` leaves to the search, apart by up to 0.9 of the reach (at 0.95
    /// the bound is too tight to be proved, and the search is left to run, which is never
    /// wrong); one apart by more, and a stretch too short, are not taken.
    #[test]
    fn an_overlap_that_dooms_the_search_is_one_the_search_gives_up_on() {
        let e = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let whole = e(0.0, 4.0);
        let a = ellipse(false, 0.0, 0);
        // (other curve, this curve's range, doomed)
        for (k, (b, over, doomed)) in [
            (ellipse(true, 0.0, 1), whole, true),
            (ellipse(false, 0.0, 1), whole, true),
            (ellipse(true, 0.6 * REACH, 1), whole, true),
            (ellipse(true, 0.9 * REACH, 2), e(0.5, 3.0), true),
            (ellipse(true, 1.5 * REACH, 1), whole, false),
            (ellipse(true, 0.0, 1), e(1.0, 1.001), false),
        ]
        .into_iter()
        .enumerate()
        {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut search = Search {
                c: [Ranged::new(&a, over, REACH), Ranged::new(&b, whole, REACH)],
                reach: REACH,
                budget: &mut budget,
                stop: &stop,
            };
            let mut said = None;
            // the hook answers `false`, so the search runs to its own end
            let places = a
                .places_unless(over, &b, whole, REACH, &stop, |pad| {
                    let found = search.overlaps()?;
                    said = Some(search.gives_up(&found, pad)?.0);
                    Ok::<_, CurveError>(false)
                })
                .unwrap();
            let said = said.unwrap_or(false);
            assert_eq!(said, doomed, "case {k}");
            if said {
                assert_eq!(places, None, "case {k}");
            }
        }
    }

    /// Row PF4388 (`Owed::LongOverlapSampled`): under `Proofs::Sample` a long overlap whose
    /// other curve reads within the reach at the pin's samples ends the certified route's
    /// search, and the overlap is given owing the site's kind, `Curve::proved_along` never
    /// asked. Under Prove the same curves, apart by 0.95 of the reach where the path's bound is
    /// too tight to be proved, are searched to the end and the overlap owes
    /// `MeetingOverlapSampled`. Curves apart by more than the reach are not ended early under
    /// Sample either. The route is asked directly: `Curve::meetings_under` takes it under Sample
    /// only for curves the seeded route does not (row PF4563), and these are NURBS curves.
    #[test]
    fn a_long_overlap_read_at_the_pins_samples_ends_the_search_under_sample_only() {
        let whole = Extent1d::new(0.0, 4.0).unwrap();
        let a = ellipse(false, 0.0, 0);
        let near = ellipse(true, 0.95 * REACH, 2);
        let route = |b: &Curve, proofs: Proofs| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut search = Search {
                c: [Ranged::new(&a, whole, REACH), Ranged::new(b, whole, REACH)],
                reach: REACH,
                budget: &mut budget,
                stop: &stop,
            };
            search.proved_route(proofs).unwrap()
        };
        let sampled = route(&near, Proofs::Sample);
        assert_eq!(sampled.owed, Some(Owed::LongOverlapSampled));
        assert!(!sampled.overlaps.is_empty(), "{sampled:?}");
        let proved = a
            .meetings_under(
                Proofs::Prove,
                whole,
                &near,
                whole,
                REACH,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert_eq!(proved.owed, Some(Owed::MeetingOverlapSampled));
        assert!(
            proved
                .meets
                .iter()
                .any(|x| matches!(x, Meeting::Overlap { .. })),
            "{proved:?}"
        );
        assert_eq!(route(&near, Proofs::Defer).owed, None);
        let far = route(&ellipse(true, 1.5 * REACH, 1), Proofs::Sample);
        assert_ne!(far.owed, Some(Owed::LongOverlapSampled));
    }

    /// Row PF4563 (`Owed::MeetingsSeeded`): under `Proofs::Sample` the pin's seeds find the
    /// meetings the certified search proves, and the answer owes the site's kind; under Prove
    /// and Defer it is proved. The cases: an ellipse and the same ellipse turned a quarter turn
    /// (four crossings, many leaf pairs), and two straight NURBS polylines crossing in one leaf
    /// pair each, which the pin's one-pair exit answers without an overlap search.
    #[test]
    fn the_pins_seeds_find_the_crossings_the_certified_search_proves_under_sample_only() {
        let whole = Extent1d::new(0.0, 4.0).unwrap();
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let line = |points: Vec<[f64; 3]>| {
            let knots = vec![0.0, 0.0, 0.5, 1.0, 1.0];
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let cases = [
            (ellipse(false, 0.0, 0), whole, turned(), whole, 4),
            (
                line(vec![[-1.0, 0.0, 0.0], [-0.4, 0.0, 0.0], [1.0, 0.0, 0.0]]),
                unit,
                line(vec![[0.3, -1.0, 0.0], [0.3, -0.4, 0.0], [0.3, 1.0, 0.0]]),
                unit,
                1,
            ),
        ];
        for (k, (a, over, b, other_over, count)) in cases.into_iter().enumerate() {
            let met = |proofs: Proofs| {
                a.meetings_under(
                    proofs,
                    over,
                    &b,
                    other_over,
                    REACH,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
            };
            let prove = met(Proofs::Prove);
            assert_eq!(prove.owed, None, "case {k}");
            assert!(prove.proved, "case {k}");
            assert_eq!(met(Proofs::Defer), prove, "case {k}");
            let sample = met(Proofs::Sample);
            assert_eq!(sample.owed, Some(Owed::MeetingsSeeded), "case {k}");
            assert!(!sample.proved, "case {k}");
            assert_eq!(sample.meets.len(), count, "case {k}: {sample:?}");
            assert_eq!(prove.meets.len(), count, "case {k}: {prove:?}");
            for (x, y) in sample.meets.iter().zip(&prove.meets) {
                let (Meeting::Point { t: s, .. }, Meeting::Point { t, .. }) = (x, y) else {
                    panic!("case {k}: {x:?} {y:?}");
                };
                assert!((s[0] - t[0]).abs() < 1e-7, "case {k}: {x:?} {y:?}");
                assert!((s[1] - t[1]).abs() < 1e-7, "case {k}: {x:?} {y:?}");
            }
        }
    }

    /// Row PF5053: under `Proofs::Sample` a cubic wave and its own first half (de Casteljau
    /// at 1/2) share one stretch, the wave's `[0, 1/2]` and all of the half, given as one
    /// overlap. The coincidence check splits the wave (it turns half a turn) into parts whose
    /// stretches touch; the pin's merge (`merge_split_solutions`, `add_sorted_solution` with
    /// touching ranges joined) makes them one, where only concatenating gave two.
    #[test]
    fn a_wave_and_its_first_half_share_one_stretch_under_sample() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let cubic = |points: Vec<[f64; 3]>| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            let n = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let wave = cubic(vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -2.0, 0.0],
            [3.0, 0.0, 0.0],
        ]);
        let half = cubic(vec![
            [0.0, 0.0, 0.0],
            [0.5, 1.0, 0.0],
            [1.0, 0.5, 0.0],
            [1.5, 0.0, 0.0],
        ]);
        for (k, (a, b)) in [(&wave, &half), (&half, &wave)].into_iter().enumerate() {
            let met = a
                .meetings_under(
                    Proofs::Sample,
                    unit,
                    b,
                    unit,
                    REACH,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
            let [Meeting::Overlap { over, reversed, .. }] = met.meets[..] else {
                panic!("case {k}: {met:?}");
            };
            assert!(!reversed, "case {k}: {met:?}");
            let (w, h) = if k == 0 {
                (over[0], over[1])
            } else {
                (over[1], over[0])
            };
            assert_eq!(w.min(), 0.0, "case {k}: {met:?}");
            assert!((w.max() - 0.5).abs() < 1e-7, "case {k}: {met:?}");
            assert_eq!((h.min(), h.max()), (0.0, 1.0), "case {k}: {met:?}");
        }
    }

    /// A line along x, and a polyline that runs along it twice, its last piece first, and crosses it
    /// at (4, 0) in between. The two stretches follow each other on the line; on the polyline they
    /// leave out the part that crosses. That part is still searched: the crossing is found as under
    /// Prove, whichever curve is asked, whichever way each runs, and for a line of any short range.
    #[test]
    fn a_crossing_between_two_stretches_that_follow_each_other_is_found() {
        let line = |knots: Vec<f64>, points: Vec<[f64; 3]>| {
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let back = |mut points: Vec<[f64; 3]>, on: bool| {
            if on {
                points.reverse();
            }
            points
        };
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        for long in [5e-6, 5e-5, 1.0] {
            let over = Extent1d::new(0.0, long).unwrap();
            for (a_back, b_back) in [(false, false), (true, false), (false, true), (true, true)] {
                let a = line(
                    vec![0.0, 0.0, long, long],
                    back(vec![[-1.0, 0.0, 0.0], [9.0, 0.0, 0.0]], a_back),
                );
                let knots = [0.0, 0.0, 0.375, 0.4, 0.44, 0.56, 0.625, 1.0, 1.0];
                let b = line(
                    if b_back {
                        knots.iter().rev().map(|k| 1.0 - k).collect()
                    } else {
                        knots.to_vec()
                    },
                    back(
                        vec![
                            [2.0, 1e-6, 0.0],
                            [1.0, 1e-6, 0.0],
                            [0.8, 1.0, 0.0],
                            [4.0, 2.0, 0.0],
                            [4.0, -2.0, 0.0],
                            [1.0, -1e-6, 0.0],
                            [0.0, -1e-6, 0.0],
                        ],
                        b_back,
                    ),
                );
                let (a, b) = ((a, over), (b, unit));
                for swap in [false, true] {
                    let case = format!("{long} {a_back} {b_back} {swap}");
                    let met = if swap {
                        both_modes(&b, &a)
                    } else {
                        both_modes(&a, &b)
                    };
                    for (mode, met) in met.iter().enumerate() {
                        let crossings: Vec<_> = met
                            .iter()
                            .filter_map(|m| match m {
                                Meeting::Point { t, .. } => Some(*t),
                                Meeting::Overlap { .. } => None,
                            })
                            .collect();
                        let [t] = crossings[..] else {
                            panic!("{case} {mode}: {met:?}");
                        };
                        let t = if swap { [t[1], t[0]] } else { t };
                        assert!((t[0] / long - 0.5).abs() < 1e-6, "{case} {mode}: {met:?}");
                        assert!((t[1] - 0.5).abs() < 1e-6, "{case} {mode}: {met:?}");
                    }
                }
            }
        }
    }

    /// Under `Proofs::Sample`, a line tangent to a quadratic NURBS parabola at its interior
    /// (`t = 0.5`) returns a single point meeting at `(0.5, 0.5)` matching `Proofs::Prove`,
    /// never a spurious overlap range.
    #[test]
    fn a_tangent_parabola_and_line_give_one_point_under_sample() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let line = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                None,
            )
            .unwrap(),
        ));
        let c = 0.05;
        let parabola = Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![
                    [0.0, c / 4.0, 0.0],
                    [0.5, -c / 4.0, 0.0],
                    [1.0, c / 4.0, 0.0],
                ],
                None,
            )
            .unwrap(),
        ));
        for (a, b) in [(&line, &parabola), (&parabola, &line)] {
            let sample = a
                .meetings_under(
                    Proofs::Sample,
                    unit,
                    b,
                    unit,
                    REACH,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
            assert_eq!(sample.owed, Some(Owed::MeetingsSeeded), "{sample:?}");
            assert!(
                matches!(sample.meets[..], [Meeting::Point { t, gap }] if (t[0] - 0.5).abs() < 1e-5 && (t[1] - 0.5).abs() < 1e-5 && gap < 1e-10),
                "{sample:?}"
            );
        }
    }

    /// `y = k x^2` over `x` from `x0` to `x1`, a quadratic over `over`.
    fn dish(k: f64, x0: f64, x1: f64, over: Extent1d) -> (Curve, Extent1d) {
        let (lo, hi) = (over.min(), over.max());
        let n = NurbsCurve::new(
            KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap(),
            vec![
                [x0, k * x0 * x0, 0.0],
                [0.5 * (x0 + x1), k * x0 * x1, 0.0],
                [x1, k * x1 * x1, 0.0],
            ],
            None,
        );
        (Curve::Nurbs(Arc::new(n.unwrap())), over)
    }

    fn both_modes(a: &(Curve, Extent1d), b: &(Curve, Extent1d)) -> [Vec<Meeting>; 2] {
        [Proofs::Prove, Proofs::Sample].map(|proofs| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let met =
                a.0.meetings_under(proofs, a.1, &b.0, b.1, REACH, &mut budget, &stop);
            met.unwrap().meets
        })
    }

    /// A line that ends at `x = 4` beside the dish `y = 5e-7 x^2`, which starts at `x = -4` or, the
    /// second time, at the touch itself: the two lie within 8e-6 of each other over 8 mm, or 4 mm,
    /// from one curve's end to the other's. That is one overlap in either mode and order, not the
    /// touch alone. The same shape 4e-4 mm long is one point in either mode.
    #[test]
    fn a_stretch_within_the_reach_between_two_ends_is_an_overlap_in_either_mode() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        for (k, from, to, whole) in [
            (5e-7, -4.0, 4.0, true),
            (5e-7, 0.0, 4.0, true),
            (2e2, -2e-4, 2e-4, false),
        ] {
            let line = dish(0.0, -20.0, to, unit);
            let curve = dish(k, from, if whole { 30.0 } else { 0.02 }, unit);
            for (x, y) in [(&line, &curve), (&curve, &line)] {
                for (mode, met) in ["Prove", "Sample"].into_iter().zip(both_modes(x, y)) {
                    match met[..] {
                        [Meeting::Overlap { over, .. }] if whole => {
                            let ends = [over[0].min(), over[0].max()].map(|t| x.0.point(t).x);
                            assert!(
                                (ends[0] - from).abs() < 1e-4 && (ends[1] - to).abs() < 1e-4,
                                "{mode} from {from}: {ends:?}"
                            );
                        }
                        [Meeting::Point { t, .. }] if !whole => {
                            assert!(x.0.point(t[0]).x.abs() <= 2e-4, "{mode}: {t:?}");
                        }
                        _ => panic!("{mode} from {from}: {met:?}"),
                    }
                }
            }
        }
    }

    /// The x axis and a curve of two zigzags, the first in the plane of `x` and `y`, the second
    /// in that of `x` and `z`, going back between the crossings of the first: twelve crossings half a millimetre
    /// apart, their places on the second curve far from one zigzag to the other, with a long piece off the axis
    /// between them. Each is found once, in either mode and order and at three sizes.
    #[test]
    fn crossings_between_those_of_another_pass_are_all_found() {
        let side = |i: i32| if i % 2 == 0 { 1.0 } else { -1.0 };
        for scale in [1.0, 0.2, 0.1] {
            let mut poles: Vec<[f64; 3]> = (0..7)
                .map(|i| [f64::from(i) * scale, side(i), 0.0])
                .collect();
            poles.push([6.0 * scale, 2.0, 0.0]);
            poles.extend(
                (0..7)
                    .rev()
                    .map(|i| [(f64::from(i) + 0.5) * scale, 0.0, side(i)]),
            );
            let mut knots = vec![0.0];
            knots.extend((0..7).map(f64::from));
            knots.push(500.0);
            knots.extend((994..=1000).map(f64::from));
            knots.push(1000.0);
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), poles, None).unwrap();
            let zigzags = (
                Curve::Nurbs(Arc::new(n)),
                Extent1d::new(0.0, 1000.0).unwrap(),
            );
            let end = if scale < 1.0 { 8.0 * scale + 1.0 } else { 9.0 };
            let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap();
            let axis = (Curve::Line(line), Extent1d::new(-1.0, end).unwrap());
            for (x, y) in [(&axis, &zigzags), (&zigzags, &axis)] {
                for (mode, met) in ["Prove", "Sample"].into_iter().zip(both_modes(x, y)) {
                    let mut at: Vec<f64> = met.iter().map(|m| x.0.point(m.start()).x).collect();
                    at.sort_by(f64::total_cmp);
                    assert_eq!(at.len(), 12, "{mode}, scale {scale}: {at:?}");
                    for (k, x) in (1..).zip(&at) {
                        let want = 0.5 * f64::from(k) * scale;
                        assert!((x - want).abs() < 1e-9, "{mode}, scale {scale}: {at:?}");
                    }
                }
            }
        }
    }

    /// The x axis and a zigzag over it in several passes, there and back, each moved `off` steps
    /// from the one before, its corners `height` reaches off the axis: every piece crosses it once,
    /// the link from pass to pass not at all. With corners past the reach each crossing is found in
    /// Sample in either order, though the even places of the coincidence check may miss the corners.
    /// With corners half a reach off, one pass runs along the axis: one overlap that takes them all.
    #[test]
    fn a_run_of_crossings_is_no_range_that_takes_or_hides_them() {
        for (height, step, pieces, passes, off) in [
            // corners missed within fifty reaches; the same found as such; a long run missed
            (1.2, 5.0, 10, 2, 0.5),
            (1.3, 5.0, 10, 2, 0.5),
            (1.2, 15.0, 12, 3, 0.4),
            (0.5, 20.0, 10, 1, 0.0),
        ] {
            let d = step * REACH;
            let mut poles: Vec<[f64; 3]> = Vec::new();
            for pass in 0..passes {
                poles.extend((0..=pieces).map(|i| {
                    let i = if pass % 2 == 0 { i } else { pieces - i };
                    let side = if i % 2 == 0 { REACH } else { -REACH };
                    let x = f64::from(i) + off * f64::from(pass);
                    [x * d, height * side, 0.0]
                }));
            }
            let mut want: Vec<f64> = (poles.windows(2))
                .filter(|w| w[0][1] * w[1][1] < 0.0)
                .map(|w| 0.5 * (w[0][0] + w[1][0]))
                .collect();
            want.sort_by(f64::total_cmp);
            assert_eq!(want.len(), (passes * pieces) as usize);
            let end = f64::from(passes * (pieces + 1) - 1);
            let mut knots = vec![0.0];
            knots.extend((0..passes * (pieces + 1)).map(f64::from));
            knots.push(end);
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), poles, None).unwrap();
            let zigzag = (Curve::Nurbs(Arc::new(n)), Extent1d::new(0.0, end).unwrap());
            let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap();
            let over = Extent1d::new(-d, f64::from(pieces + 2) * d).unwrap();
            let axis = (Curve::Line(line), over);
            for (x, y) in [(&axis, &zigzag), (&zigzag, &axis)] {
                let [_, met] = both_modes(x, y);
                if height < 1.0 {
                    assert!(matches!(met[..], [Meeting::Overlap { .. }]), "{met:?}");
                    continue;
                }
                let at: Vec<f64> = (met.iter())
                    .filter(|m| matches!(m, Meeting::Point { .. }))
                    .map(|m| x.0.point(m.start()).x)
                    .collect();
                for want in &want {
                    assert!(
                        at.iter().any(|x| (x - want).abs() < 1e-12),
                        "height {height}, step {step}: no {want} in {met:?}"
                    );
                }
                assert_eq!(
                    at.len(),
                    want.len(),
                    "height {height}, step {step}: {met:?}"
                );
            }
        }
    }

    /// A line of 100 mm and a dish that cross at `x = -20` and `x = 20`, each asked over
    /// parameters near nought and near 1e5 either side of it. There a parameter's last digit is
    /// 1e-9 mm of the line, so a crossing's gap is not nought; both crossings are found all the same.
    #[test]
    fn crossings_far_along_a_curves_parameter_are_found_on_either_side_of_nought() {
        for from in [0.0, 1e5, -1e5 - 1.0] {
            let over = Extent1d::new(from, from + 1.0).unwrap();
            for turned in 0..12 {
                // the line leans through both crossings of the lifted dish
                let k = 0.01 * (1.0 + 0.07 * f64::from(turned));
                let (dish, unit) = dish(k, -40.0, 45.0, Extent1d::new(0.0, 1.0).unwrap());
                let up = k * 400.0;
                let n = NurbsCurve::new(
                    KnotVector::new(1, vec![from, from, from + 1.0, from + 1.0]).unwrap(),
                    vec![[-50.0, up, 0.0], [50.0, up, 0.0]],
                    None,
                );
                let line = (Curve::Nurbs(Arc::new(n.unwrap())), over);
                for met in both_modes(&line, &(dish, unit)) {
                    let at: Vec<f64> = met.iter().map(|m| line.0.point(m.start()).x).collect();
                    assert_eq!(at.len(), 2, "from {from}, k {k}: {met:?}");
                    assert!(
                        (at[0] + 20.0).abs() < 1e-6 && (at[1] - 20.0).abs() < 1e-6,
                        "from {from}, k {k}: {at:?}"
                    );
                }
            }
        }
    }

    /// The ellipse of [`ellipse`] turned a quarter turn about its centre: 30.4 by 56.8.
    fn turned() -> Curve {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let points = [
            [28.4, 0.0],
            [28.4, 15.2],
            [0.0, 15.2],
            [-28.4, 15.2],
            [-28.4, 0.0],
            [-28.4, -15.2],
            [0.0, -15.2],
            [28.4, -15.2],
            [28.4, 0.0],
        ]
        .map(|[x, y]| [-y, x, 0.0])
        .to_vec();
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
        let n = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap();
        Curve::Nurbs(Arc::new(n))
    }

    /// Row PF4388 (`Owed::OverlapReadSampled`): an overlap too short to end the search is,
    /// under `Proofs::Sample`, read at the pin's samples in place of its proof, and owes the
    /// site's kind, the same overlaps given (under Sample found by the pin's coincidence check,
    /// row PF4563). Prove proves both (the same ellipse, reversed,
    /// and 0.95 of the reach apart, over a stretch this short). Defer answers as Prove.
    #[test]
    fn an_overlap_read_at_the_pins_samples_skips_the_proof_under_sample_only() {
        let whole = Extent1d::new(0.0, 4.0).unwrap();
        let part = Extent1d::new(1.0, 1.05).unwrap();
        let a = ellipse(false, 0.0, 0);
        let met = |b: &Curve, proofs: Proofs| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            a.meetings_under(proofs, part, b, whole, REACH, &mut budget, &stop)
                .unwrap()
        };
        for b in [ellipse(true, 0.0, 1), ellipse(true, 0.95 * REACH, 2)] {
            let prove = met(&b, Proofs::Prove);
            assert!(
                prove
                    .meets
                    .iter()
                    .any(|x| matches!(x, Meeting::Overlap { .. }))
            );
            assert_eq!(prove.owed, None);
            assert_eq!(met(&b, Proofs::Defer), prove);
            let sample = met(&b, Proofs::Sample);
            assert_eq!(sample.owed, Some(Owed::OverlapReadSampled));
            // the pin's coincidence check (row PF4563 slice 2) finds the same stretch; its
            // ends' gaps are its drops', not the certified search's
            assert_eq!(sample.meets.len(), prove.meets.len());
            for (x, y) in sample.meets.iter().zip(&prove.meets) {
                let (
                    Meeting::Overlap {
                        over: [p, q],
                        reversed: r,
                        gap_at_ends: g,
                    },
                    Meeting::Overlap {
                        over: [s, t],
                        reversed: u,
                        ..
                    },
                ) = (x, y)
                else {
                    panic!("{x:?} {y:?}");
                };
                assert_eq!(r, u);
                assert!(*g <= REACH);
                for (e, f) in [(p, s), (q, t)] {
                    assert!((e.min() - f.min()).abs() < 1e-9, "{x:?} {y:?}");
                    assert!((e.max() - f.max()).abs() < 1e-9, "{x:?} {y:?}");
                }
            }
        }
    }

    /// Row PF4388: where the read of `sampled::read_overlap` goes past the reach, the overlap
    /// owes `MeetingOverlapSampled`, and `Curve::proved_along` does not prove the same ends:
    /// a point of the other curve's stretch further than the reach from this curve's is paired
    /// by no path within the reach. The other's stretch here runs half a unit past this one's.
    #[test]
    fn an_overlap_read_past_the_reach_owes_what_the_failed_proof_owes() {
        let whole = Extent1d::new(0.0, 4.0).unwrap();
        let a = ellipse(false, 0.0, 0);
        // b(s) = a(4 - s): b over [1, 2.5] is a over [1.5, 3], against a over [1, 2]
        let b = ellipse(true, 0.0, 1);
        let ends = [
            super::Pair {
                t: [1.0, 2.5],
                gap: 0.0,
            },
            super::Pair {
                t: [2.0, 1.0],
                gap: 0.0,
            },
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search {
            c: [Ranged::new(&a, whole, REACH), Ranged::new(&b, whole, REACH)],
            reach: REACH,
            budget: &mut budget,
            stop: &stop,
        };
        let read = Proofs::Sample
            .fork_decision(
                scx_num::cert::DecisionSite::OverlapReadSampled,
                &mut search,
                ends,
                |_, _| Ok::<_, CurveError>(None),
                |s, licence, ends| super::sampled::read_overlap(s, licence, ends),
            )
            .unwrap()
            .settle_with(|_| ());
        assert_eq!(read, Some(Owed::MeetingOverlapSampled));
        let along = a
            .proved_along(
                &b,
                ends[0].t,
                ends[1].t,
                REACH,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
        assert!(!along);
    }
}
