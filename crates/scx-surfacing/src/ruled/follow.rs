// Written for solidcorex. Apache-2.0.
//! The far edge of a free strip that follows its rulings' ends (row `PF10352`; the pin's
//! `followed`, SolidCraft #40705).
//!
//! **The far curve** ([`followed`]) is the least-squares fit of the rulings' ends on its edge's
//! own basis, from corner to corner, and nothing else: no fairness, end tangents or joint terms.
//! Those pull the far curve straight by as much however narrow the strip is: a strip 0.5 wide
//! off a wavy edge came out up to 2.9 times too large. While the curve strays past the tolerance
//! the edge is taken with more knots (the same curve, exactly). A far curve that cannot follow
//! is refused, never built wide or narrow.
//!
//! **The knots** ([`rung`]). Round `k` cuts every span of the edge in `2^k` even parts, as the pin
//! does. Alone that closes in on the rulings' ends slowly beside a joint of the edge: a ruling
//! follows the edge's direction and the face's normal, so the far edge is one order less smooth at
//! a joint than the edge is. What a round does there is what the joint needs ([`Need`]). One held
//! so seldom that the curve keeps its bend there is held once more, and the far curve can do what
//! the rulings' ends do. One the edge and the face run through smoothly, however often it is held,
//! needs nothing. Where the bend jumps, the speed of the rulings' ends jumps, and it depends on
//! whether they go straight on there ([`straight_on`]):
//!
//! - They do ([`Way::Straight`]): the joint is held once more, which is as often as the degree, and
//!   the far curve is kept straight through it ([`straightened`]).
//! - They turn a corner ([`Way::Smooth`]), which the far curve must not get: the parts beside the
//!   joint are halved towards it, but to no less than [`LEAST_PART`] before the last rounds.
//!
//! **The bend** ([`tightest`], [`over`]). The fit answers for its places, not for its bend. Near the width at
//! which the rulings' ends come to a point, a round within the tolerance can turn with a radius
//! below the resolution, far tighter than they do; rounds of more knots come nearer to them. So a
//! round is taken only where its radius is proved to be the resolution or more all along each span:
//! first read at places, which finds most of the others, then bounded between them. A joint the far
//! curve holds as often as its degree can keep a corner, which has no radius: that is not looked
//! for. Where no round is taken, the strip is refused
//! ([`StripRefusal::BendsTooTightly`]) unless it folds or crosses itself, which is said first.
//! One that bends over the resolution, but too tightly for the full check, is built and says so
//! ([`scx_brep::op::WarningKind::FarEdgeBendsTightly`]).
//!
//! Until 0.12.0 the parts beside every joint were halved towards it three times a round, whatever
//! it needed. That left spans under `1e-6` long with the rounding of their control points in their
//! bend, and the full check read a tight corner there (#4796). Lists of handles saved for such
//! knots still fit ([`Way::Closing`]).
//!
//! Which knots a round of either way has depends on the body alone, and no two that are used have
//! equally many unless they are the same ([`taken`]). So a list of handles still finds its knots by
//! its length when the strip's width or angle changes ([`knots_for`]).
//!
//! **Work** is paid and polled before it is done ([`pay`]), the lists of knots included.

use scx_bodyq::BodyqError;
use scx_num::banded::solve_banded_many;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::{
    CLOSE_PER_SPAN, Edge, Field, MAX_FREE, Reading, StripError, StripRefusal, face_normal_at,
    point, rational_basis, refused, unit, with_points,
};

/// Rounds of more knots. The pin's `MAX_HALVINGS`, 6, are of a far curve within `1e-5` of the body's
/// size; this one is held to the approximation tolerance.
const ROUNDS: u32 = 9;
/// Rounds that close in on the knots by [`CLOSER`]; those of [`Way::Smooth`] past it go below
/// [`LEAST_PART`], each to half the length of the one before.
const CLOSING: u32 = 6;
/// The most halvings a round closes in on a knot by, over halving the spans: where a bend jumps the
/// error falls with the span's length alone, elsewhere with its fourth power.
const CLOSER: u32 = 3;
/// The length along the edge (mm) the parts beside a joint are kept to at least in the first
/// [`CLOSING`] rounds of [`Way::Smooth`]: ten resolutions. The shorter they are, the tighter the far
/// curve turns in them. Where a strip needs shorter ones, the rounds go on.
const LEAST_PART: f64 = 1e-4;
/// The sine of the angle up to which two directions read at [`TURN_STEP`] are one.
const SAME_WAY: f64 = 1e-6;
/// Edge and face run smoothly through a joint where their directions turn at the same rate before
/// and after it, within this many radians over the shorter span beside it. A strip `d` wide is off by
/// less than an eighth of `d` times that, over the parts a span is cut in.
const SAME_TURN: f64 = 1e-6;
/// The step, as a share of a span, the face's normal is read at to see how fast it turns.
const TURN_STEP: f64 = 1e-4;
/// The shares of the values at a place and one and two steps on that make the rate there, right to
/// the second order.
const ONE_SIDED: [f64; 3] = [-1.5, 2.0, -0.5];
/// The parts of a span between the places its bend is read at ([`tightest`]).
const BENDS_PER_SPAN: usize = 16;
/// The most times a span is halved to tell its bend from the least allowed ([`over`]): to a millionth.
const DEEPEST: u32 = 20;
/// The least share of the largest diagonal number a pivot of the fit may be.
const LEAST_PIVOT: f64 = 1e-14;
/// Numbers read, copied or sorted for a unit of the budget.
const LISTED: usize = 16;

/// Work paid and polled before it is done.
pub(super) fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StripError> {
    #[cfg(test)]
    tests::late(budget, stop);
    stop.check().map_err(BodyqError::from)?;
    Ok(budget.charge(units as u64).map_err(BodyqError::from)?)
}

/// [`pay`] for a walk over `count` numbers: a unit for each [`LISTED`] begun.
pub(super) fn pay_list(count: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StripError> {
    pay(count.div_ceil(LISTED), budget, stop)
}

/// The spans of a curve.
pub(super) fn spans(
    c: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, StripError> {
    pay_list(c.knots().len(), budget, stop)?;
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|(t, _)| t).collect();
    Ok(breaks
        .windows(2)
        .filter_map(|w| match *w {
            [a, z] => Some([a, z]),
            _ => None,
        })
        .collect())
}

/// How a round's knots are laid over those of the edge ([`rung`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Way {
    /// The spans cut evenly, as the pin lists them.
    Even,
    /// The parts beside each joint halved towards it as well: what was listed until 0.12.0.
    Closing,
    /// Each joint that needs it held once more.
    Straight,
    /// The same, but where the bend jumps the parts beside the joint halved towards it.
    Smooth,
}

/// A knot inside a curve, held less often than its degree: the curve has a direction there.
struct Joint {
    at: f64,
    held: usize,
    /// The shorter span beside it.
    beside: f64,
    need: Need,
}

/// What the far edge needs at a joint of the edge ([`Knots::ask`]).
#[derive(Clone, Copy)]
enum Need {
    Nothing,
    /// The joint held once more.
    Once,
    /// What the rulings' ends do there tells: the bend jumps. The shorter span beside it is this
    /// long (mm) at the edge's speed there.
    Jump(f64),
}

impl Need {
    /// How often round `k` of [`Way::Smooth`] halves the parts beside the joint towards it.
    fn halvings(self, k: u32) -> u32 {
        let Self::Jump(beside) = self else {
            return 0;
        };
        let mut part = beside * fmath::powi(0.5, k as i32);
        let mut halved = 0;
        while halved < closings(k) && part >= 2.0 * LEAST_PART {
            part *= 0.5;
            halved += 1;
        }
        halved + k.saturating_sub(CLOSING)
    }
}

/// A curve's knots, read once for all its rounds ([`rung`]).
struct Knots {
    /// Its spans, and the joints at their two ends, by their place in `joints`.
    spans: Vec<([f64; 2], [Option<usize>; 2])>,
    /// What each needs is known once it is asked ([`Self::ask`]).
    joints: Vec<Joint>,
    /// How many knots each round of [`Way::Straight`] and of [`Way::Smooth`] has more than an even
    /// one, once it is asked.
    more: [[usize; 2]; ROUNDS as usize + 1],
    points: usize,
}

impl Knots {
    fn of(c: &NurbsCurve<3>, budget: &mut Budget, stop: &Stop) -> Result<Self, StripError> {
        pay_list(c.knots().len(), budget, stop)?;
        let (d, p) = (c.domain(), c.degree());
        let (mut spans, mut joints) = (Vec::new(), Vec::<Joint>::new());
        let mut before: Option<(f64, Option<usize>)> = None;
        for (t, m) in c.knot_vector().breakpoints() {
            let here = (t > d.min() && t < d.max() && m < p).then_some(joints.len());
            if let Some((a, there)) = before {
                spans.push(([a, t], [there, here]));
                if there.is_some()
                    && let Some(j) = joints.last_mut()
                {
                    j.beside = j.beside.min(t - a);
                }
                if here.is_some() {
                    joints.push(Joint {
                        at: t,
                        held: m,
                        beside: t - a,
                        need: Need::Nothing,
                    });
                }
            }
            before = Some((t, here));
        }
        Ok(Self {
            spans,
            joints,
            more: [[0; 2]; ROUNDS as usize + 1],
            points: c.points().len(),
        })
    }

    /// Finds what the far edge needs at each joint of `c`, whose knots these are.
    fn ask(
        &mut self,
        c: &NurbsCurve<3>,
        edge: &Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StripError> {
        pay_list(self.joints.len(), budget, stop)?;
        for j in &mut self.joints {
            j.need = if j.held + 1 < c.degree() {
                Need::Once
            } else if turns(c, j, edge, budget, stop)? {
                pay(1, budget, stop)?;
                let [_, v] = c.derivs::<2>(j.at, Approach::Above)?;
                Need::Jump(j.beside * Vec3::from(v).length())
            } else {
                Need::Nothing
            };
            for (k, more) in (0..).zip(&mut self.more).skip(1) {
                let [straight, smooth] = match j.need {
                    Need::Nothing => [0, 0],
                    Need::Once => [1, 1],
                    need @ Need::Jump(_) => [1, 2 * need.halvings(k) as usize],
                };
                more[0] += straight;
                more[1] += smooth;
            }
        }
        Ok(())
    }

    /// How often round `k` halves the parts beside the joint `j` towards it.
    fn halvings(&self, j: Option<usize>, k: u32, way: Way) -> u32 {
        let joint = j.and_then(|j| self.joints.get(j));
        match (joint, way) {
            (None, _) | (_, Way::Even | Way::Straight) => 0,
            (_, Way::Closing) => closings(k),
            (Some(j), Way::Smooth) => j.need.halvings(k),
        }
    }

    /// The joints a round past the first holds once more.
    fn once(&self, way: Way) -> impl Iterator<Item = &Joint> {
        self.joints.iter().filter(move |j| match j.need {
            Need::Nothing => false,
            Need::Once => matches!(way, Way::Straight | Way::Smooth),
            Need::Jump(_) => way == Way::Straight,
        })
    }

    /// How many control points [`rung`] `k` has.
    fn count(&self, k: u32, way: Way) -> usize {
        let more = match way {
            Way::Even => 0,
            Way::Closing => 2 * closings(k) as usize * self.joints.len(),
            Way::Straight => self.more.get(k as usize).map_or(0, |m| m[0]),
            Way::Smooth => self.more.get(k as usize).map_or(0, |m| m[1]),
        };
        self.points + self.spans.len() * ((1_usize << k) - 1) + more
    }

    /// The round and way a list for `count` control points was made by, the older ways first.
    fn listed(&self, count: usize, ways: &[Way]) -> Option<(u32, Way)> {
        ways.iter()
            .flat_map(|&w| (0..=ROUNDS).map(move |k| (k, w)))
            .find(|&(k, w)| self.count(k, w) == count)
    }
}

/// Whether `c` or the face beside `edge`, whose form it is, turns at another rate before the joint
/// `j` than after it ([`SAME_TURN`]). The edge's rate is read from its derivatives, the face's from
/// its normal at three places on either side.
fn turns(
    c: &NurbsCurve<3>,
    j: &Joint,
    edge: &Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let no_tangent = || StripError::Refused(StripRefusal::NoTangent(edge.id));
    let jumps = |a: Vec3, b: Vec3| {
        // a rate that is not a number jumps
        ((a - b).length() * j.beside).partial_cmp(&SAME_TURN) != Some(core::cmp::Ordering::Less)
    };
    let mut bends = [Vec3::default(); 2];
    for (bend, side) in bends.iter_mut().zip([Approach::Below, Approach::Above]) {
        pay(1, budget, stop)?;
        let [_, v, a] = c.derivs::<3>(j.at, side)?.map(Vec3::from);
        *bend = v.cross(a) * (1.0 / v.dot(v));
    }
    if jumps(bends[0], bends[1]) {
        return Ok(true);
    }
    let step = TURN_STEP * j.beside;
    let d = c.domain();
    let mut rates = [Vec3::default(); 2];
    for (rate, by) in rates.iter_mut().zip([-step, step]) {
        for (k, share) in ONE_SIDED.into_iter().enumerate() {
            pay(1, budget, stop)?;
            let f = (j.at + by * k as f64 - d.min()) / (d.max() - d.min());
            let p = point(c, f).ok_or_else(no_tangent)?;
            let n = face_normal_at(edge.body, edge.face, p, budget, stop)?
                .and_then(unit)
                .ok_or(StripError::Refused(StripRefusal::NoNormal(edge.id)))?;
            *rate += n * (share / by);
        }
    }
    Ok(jumps(rates[0], rates[1]))
}

/// How often round `k` of [`Way::Closing`] halves the part beside a knot towards it, and any round
/// at most.
fn closings(k: u32) -> u32 {
    CLOSER * k.min(CLOSING)
}

/// `c`, whose knots are `of`, with each span cut in `2^k` even parts and, from the first round on,
/// its joints seen to as `way` says (Boehm's insertion: the same curve).
fn rung(
    c: &NurbsCurve<3>,
    of: &Knots,
    k: u32,
    way: Way,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let count = of.count(k, way);
    pay_list(count, budget, stop)?;
    let parts = 1_u32 << k;
    let mut knots: Vec<f64> = Vec::with_capacity(count.saturating_sub(of.points));
    if k > 0 {
        knots.extend(of.once(way).map(|j| j.at));
    }
    for &([a, z], [from, to]) in &of.spans {
        let part = (z - a) / f64::from(parts);
        let by = |halving: u32| part * fmath::powi(0.5, halving as i32);
        let near = of.halvings(from, k, way);
        knots.extend((1..=near).rev().map(|h| a + by(h)));
        knots.extend((1..parts).map(|i| a + (z - a) * f64::from(i) / f64::from(parts)));
        let near = of.halvings(to, k, way);
        knots.extend((1..=near).map(|h| z - by(h)));
    }
    let mut out = c.clone();
    for t in knots {
        pay(1 + out.points().len() / 64, budget, stop)?;
        out = out.insert_knot(t, 1)?;
    }
    Ok(out)
}

/// The edge a list of handles for `count` control points was given for, by its length alone: the
/// edge as it is (`own`), then `needed` (its joints less those it does not need) with its spans
/// halved evenly, as the pin lists them, then a round of the releases until 0.12.0, then one of
/// [`followed`]'s. `None` for a length none of them has.
pub(super) fn knots_for(
    edge: &Edge<'_>,
    own: &NurbsCurve<3>,
    needed: &NurbsCurve<3>,
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NurbsCurve<3>>, StripError> {
    if own.points().len() == count {
        pay_list(count, budget, stop)?;
        return Ok(Some(own.clone()));
    }
    let mut knots = Knots::of(needed, budget, stop)?;
    let mut round = knots.listed(count, &[Way::Even, Way::Closing]);
    if round.is_none() {
        knots.ask(needed, edge, budget, stop)?;
        round = knots.listed(count, &[Way::Straight, Way::Smooth]);
    }
    let Some((k, way)) = round else {
        return Ok(None);
    };
    rung(needed, &knots, k, way, budget, stop).map(Some)
}

/// Whether [`knots_for`] would read a list of handles for round `k` of `way` as another edge's.
fn taken(own: &NurbsCurve<3>, needed: &Knots, k: u32, way: Way) -> bool {
    let count = needed.count(k, way);
    let order = [Way::Even, Way::Closing, Way::Straight, Way::Smooth];
    k > 0
        && (own.points().len() == count
            || needed
                .listed(count, &order)
                .is_some_and(|(j, w)| j != k || (w != way && w != Way::Even)))
}

/// A free strip to be followed.
pub(super) struct Free<'a> {
    pub(super) edge: &'a Edge<'a>,
    /// The edge's own form: the rulings stand on it, whatever its knots become.
    pub(super) own: &'a NurbsCurve<3>,
    pub(super) field: &'a Field,
    /// The strip's place in the chain.
    pub(super) place: usize,
    /// Its first and last reading: the far edge runs from the one's ruling end to the other's.
    pub(super) ends: [Reading; 2],
    /// Fractions of the edge the far curve is measured at, besides those in its spans.
    pub(super) watch: &'a [f64],
}

impl Free<'_> {
    /// The place a fraction `f` of the way along the edge as the body has it, and its ruling's end.
    fn at(&self, f: f64, budget: &mut Budget, stop: &Stop) -> Result<[Point3; 2], StripError> {
        let r = self.edge.at(self.own, self.field, f, budget, stop)?;
        Ok([r.p, r.p + r.ruling * self.field.distance])
    }
}

/// What [`followed`] finds.
pub(super) struct Followed {
    /// The strip's edge on the knots its far curve needs.
    pub(super) base: NurbsCurve<3>,
    /// The far curve.
    pub(super) top: NurbsCurve<3>,
    /// Its tightest bend: one not [`Bend::over`] the least asked only where no round's is.
    pub(super) bend: Bend,
}

/// The strip's edge on the knots its far curve needs, and that far curve: within `tol` of the
/// rulings' ends, and its edge of the body's, at [`CLOSE_PER_SPAN`] places a span and at every
/// place watched (module docs).
/// Sampled between them ([`scx_num::cert::Owed::RuledFarCurve`]).
///
/// More knots by a stated rule while a measured distance is past its bound, not a retry; past
/// [`ROUNDS`] or [`MAX_FREE`] the strip is refused ([`StripRefusal::FarStrays`]). The same where the
/// far curve is not proved to turn with a radius of `least` or more ([`tightest`], [`over`]), but of
/// such rounds the one that bends the least tightly is given back then.
// perf: some tens of ms for a wavy edge of four spans, one or two before (PF10352), when it missed.
// Each round reads the face at some 13 places a span; a round costs about twice the one
// before it. The fit is banded: its cost runs with the control points.
pub(super) fn followed(
    free: &Free<'_>,
    needed: &NurbsCurve<3>,
    tol: f64,
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Followed, StripError> {
    let mut knots = Knots::of(needed, budget, stop)?;
    knots.ask(needed, free.edge, budget, stop)?;
    let way = if straight_on(free, needed, &knots, budget, stop)? {
        Way::Straight
    } else {
        Way::Smooth
    };
    let mut best: Option<Followed> = None;
    for k in (0..=ROUNDS).filter(|&k| !taken(free.own, &knots, k, way)) {
        let count = knots.count(k, way);
        if count > MAX_FREE {
            if k == 0 {
                return refused(StripRefusal::TooManyFree(count));
            }
            break;
        }
        let base = rung(needed, &knots, k, way, budget, stop)?;
        let mut top = fitted(free, &base, budget, stop)?;
        if way == Way::Straight && k > 0 {
            top = straightened(&top, &knots, tol, budget, stop)?;
        }
        if strays(free, &base, &top, tol, budget, stop)? {
            continue;
        }
        let mut bend = tightest(&base, &top, budget, stop)?;
        if bend.radius >= least {
            over(&top, least, &mut bend, budget, stop)?;
        }
        let (done, back) = (bend.over, bend.back);
        if done || best.as_ref().is_none_or(|b| bend.radius > b.bend.radius) {
            best = Some(Followed { base, top, bend });
        }
        // where the rulings cross no round mends it
        if done || back {
            break;
        }
    }
    best.ok_or(StripError::Refused(StripRefusal::FarStrays {
        strip: free.place,
        tol,
    }))
}

/// Where a far curve bends the most tightly.
#[derive(Clone, Copy)]
pub(super) struct Bend {
    /// The radius there; infinite where the curve is straight.
    pub(super) radius: f64,
    pub(super) at: Point3,
    /// Whether the far curve runs back against its edge somewhere: the strip folds.
    back: bool,
    /// Whether the radius is proved to be the least asked or more all along ([`over`]).
    pub(super) over: bool,
}

/// The smallest radius of `top`, the far curve of `base`, read at both ends of each span, from inside
/// it, and at [`BENDS_PER_SPAN`]` - 1` places between. Sampled, as the whole far curve is
/// ([`scx_num::cert::Owed::RuledFarCurve`]).
pub(super) fn tightest(
    base: &NurbsCurve<3>,
    top: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bend, StripError> {
    let mut bend = Bend {
        radius: f64::INFINITY,
        at: Point3::ORIGIN,
        back: false,
        over: false,
    };
    for [a, z] in spans(top, budget, stop)? {
        for q in 0..=BENDS_PER_SPAN {
            pay(2, budget, stop)?;
            let (t, side) = if q == BENDS_PER_SPAN {
                (z, Approach::Below)
            } else {
                let t = a + (z - a) * q as f64 / BENDS_PER_SPAN as f64;
                (t, Approach::Above)
            };
            let [p, v, w] = top.derivs::<3>(t, side)?.map(Vec3::from);
            let [_, along] = base.derivs::<2>(t, side)?.map(Vec3::from);
            bend.back |= v.dot(along) < 0.0;
            // straight, or standing still, it has no radius: the comparison is false
            let speed = v.length();
            let radius = speed * speed * speed / v.cross(w).length();
            if radius < bend.radius {
                bend.radius = radius;
                bend.at = Point3::from_array(p.to_array());
            }
        }
    }
    Ok(bend)
}

/// Sets [`Bend::over`] where `top` is proved to move at a speed above 0 and turn with a radius of
/// `least` or more all along each of its spans: [`NurbsCurve::piece_bounds`] bounds both over a
/// piece, and a piece its bounds leave open is halved. Ends at the first place found with a smaller
/// radius, which `bend` then tells, and at the first piece still open after [`DEEPEST`] halvings.
// perf: a bound for most spans, after the 17 readings of each.
fn over(
    top: &NurbsCurve<3>,
    least: f64,
    bend: &mut Bend,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), StripError> {
    for [a, z] in spans(top, budget, stop)? {
        let mut open = vec![(a, z, 0)];
        while let Some((lo, hi, halved)) = open.pop() {
            pay(top.degree() + 1, budget, stop)?;
            let held = top.piece_bounds(lo, hi).is_some_and(|b| {
                b.speed.lo > 0.0
                    && (b.turn_rate == 0.0
                        || (Ivl::from(b.speed.lo) / Ivl::from(b.turn_rate)).lo >= least)
            });
            if held {
                continue;
            }
            let mid = lo + 0.5 * (hi - lo);
            if halved == DEEPEST || !(lo < mid && mid < hi) {
                return Ok(());
            }
            pay(1, budget, stop)?;
            let [p, v, w] = top.derivs::<3>(mid, Approach::Above)?.map(Vec3::from);
            let speed = v.length();
            let radius = speed * speed * speed / v.cross(w).length();
            if radius < least {
                bend.radius = radius;
                bend.at = Point3::from_array(p.to_array());
                return Ok(());
            }
            open.extend([(mid, hi, halved + 1), (lo, mid, halved + 1)]);
        }
    }
    bend.over = true;
    Ok(())
}

/// The far curve on `base`'s knots and weights nearest the rulings' ends in least squares, at the
/// Greville abscissae and [`CLOSE_PER_SPAN`] places inside each span; its ends the rulings' own.
fn fitted(
    free: &Free<'_>,
    base: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let singular = || StripError::Refused(StripRefusal::Singular);
    let [a, b] = free.ends.map(|r| r.p + r.ruling * free.field.distance);
    let (count, p, d) = (base.points().len(), base.degree(), base.domain());
    let m = count.saturating_sub(2);
    if m == 0 {
        return with_points(base, &[a, b]);
    }
    let within = spans(base, budget, stop)?;
    let width = 2 * p + 1;
    let listed = count * p + within.len() * CLOSE_PER_SPAN + m * width;
    pay_list(listed, budget, stop)?;
    let mut at: Vec<f64> = (0..count)
        .map(|i| base.knots().iter().skip(i + 1).take(p).sum::<f64>() / p.max(1) as f64)
        .collect();
    for [a, z] in within {
        at.extend(
            (0..CLOSE_PER_SPAN).map(|q| a + (z - a) * (q as f64 + 0.5) / CLOSE_PER_SPAN as f64),
        );
    }
    let mut rows = vec![0.0; m * width];
    let mut right = vec![[0.0; 3]; m];
    for t in at {
        let t = t.clamp(d.min(), d.max());
        pay(1, budget, stop)?;
        let [_, end] = free.at((t - d.min()) / (d.max() - d.min()), budget, stop)?;
        let mut rest = end.to_vec();
        let mut unknown: Vec<(usize, f64)> = Vec::with_capacity(p + 1);
        for (i, [r, ..]) in rational_basis(base, t).ok_or_else(singular)? {
            if i == 0 {
                rest -= a.to_vec() * r;
            } else if i > m {
                rest -= b.to_vec() * r;
            } else {
                unknown.push((i - 1, r));
            }
        }
        for &(i, ri) in &unknown {
            for &(j, rj) in &unknown {
                if let Some(x) = rows.get_mut(i * width + j + p - i) {
                    *x += ri * rj;
                }
            }
            if let Some(x) = right.get_mut(i) {
                for (x, r) in x.iter_mut().zip([rest.x, rest.y, rest.z]) {
                    *x += ri * r;
                }
            }
        }
    }
    pay(m * (p + 1), budget, stop)?;
    let x = solve_banded_many(m, p, &rows, &right, LEAST_PIVOT).map_err(|_| singular())?;
    let points: Vec<Point3> = core::iter::once(a)
        .chain(x.into_iter().map(Point3::from_array))
        .chain([b])
        .collect();
    with_points(base, &points)
}

/// Whether the rulings' ends go straight on through every joint of the edge where its bend jumps:
/// their direction before it and after it, read at three places on either side, is one
/// ([`SAME_WAY`]).
fn straight_on(
    free: &Free<'_>,
    c: &NurbsCurve<3>,
    knots: &Knots,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    pay_list(knots.joints.len(), budget, stop)?;
    let d = c.domain();
    for j in &knots.joints {
        if !matches!(j.need, Need::Jump(_)) {
            continue;
        }
        let step = TURN_STEP * j.beside;
        let mut ways = [Vec3::default(); 2];
        for (way, by) in ways.iter_mut().zip([-step, step]) {
            for (k, share) in ONE_SIDED.into_iter().enumerate() {
                pay(1, budget, stop)?;
                let f = (j.at + by * k as f64 - d.min()) / (d.max() - d.min());
                let [_, end] = free.at(f, budget, stop)?;
                *way += end.to_vec() * (share / by);
            }
        }
        let [Some(before), Some(after)] = ways.map(unit) else {
            return Ok(false);
        };
        if before.dot(after) <= 0.0 || before.cross(after).length() > SAME_WAY {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `top` going straight on through each joint it holds as often as its degree where the bend jumps:
/// the control point there is put on the line between the two beside it, where that is no more than
/// `tol` away. [`strays`] measures what comes out.
fn straightened(
    top: &NurbsCurve<3>,
    knots: &Knots,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let p = top.degree();
    pay_list(top.knots().len() + 3 * top.points().len(), budget, stop)?;
    let mut points: Vec<Point3> = top
        .points()
        .iter()
        .map(|q| Point3::from_array(*q))
        .collect();
    let mut joints = knots.once(Way::Straight).peekable();
    // the knots before the one looked at
    let mut before = 0_usize;
    for (t, m) in top.knot_vector().breakpoints() {
        if joints.next_if(|j| j.at == t).is_some()
            && m == p
            && let Some(i) = before.checked_sub(2)
            && let Some([a, q, b]) = points.get_mut(i..i + 3)
        {
            let along = *b - *a;
            let foot = *a + along * ((*q - *a).dot(along) / along.dot(along));
            if foot.distance(*q) <= tol {
                *q = foot;
            }
        }
        before += m;
    }
    with_points(top, &points)
}

/// Whether `top` is more than `tol` from a ruling's end, or `base` from the body's edge, where
/// they are measured ([`followed`]): between the places the fit read, and at the knots.
fn strays(
    free: &Free<'_>,
    base: &NurbsCurve<3>,
    top: &NurbsCurve<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let d = base.domain();
    let inside = spans(base, budget, stop)?.into_iter().flat_map(|[a, z]| {
        (0..CLOSE_PER_SPAN).map(move |q| a + (z - a) * q as f64 / CLOSE_PER_SPAN as f64)
    });
    let at = free
        .watch
        .iter()
        .copied()
        .chain(inside.map(|t| (t - d.min()) / (d.max() - d.min())));
    for f in at {
        pay(1, budget, stop)?;
        for (c, want) in [base, top].into_iter().zip(free.at(f, budget, stop)?) {
            let on =
                point(c, f).ok_or(StripError::Refused(StripRefusal::NoTangent(free.edge.id)))?;
            // a distance that is not a number strays
            if on.distance(want).partial_cmp(&tol) != Some(core::cmp::Ordering::Less) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
#[path = "follow/tests.rs"]
mod tests;
