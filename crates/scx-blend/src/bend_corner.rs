// Written for solidcorex. Apache-2.0.
//! A round of radius `R` along a rim that bends smoothly tighter than `R` (row `PF11513`; beyond
//! the pin, which refuses the size): the corner between the two rounds beside the bend is the
//! ball of the bend's own least radius `rho`, rolled on down the crease of the two rounds. It is
//! the law of a corner rounded smaller ([`crate::tight`], row `PF7558`) where the corner is no arc
//! of one radius but a curve whose curvature has one maximum, `1 / rho`: the arc on the wall
//! has shrunk to a point.
//!
//! **The geometry.** The rim lies in the plane of a flat cap and its wall stands square to it. At
//! the rim's point `p(s)` (`s` its length), `n` is the unit normal in the cap toward the ball and
//! `w` the direction along the wall away from the rim. The round is `p + R n + R w` less `R`
//! times a direction between `n` and `w`: moved in by `R (1 - cos a)` at the angle `a` from the wall.
//! - Two places `s1 < s2` of the rim beside the bend have one circle of radius `m` that touches
//!   both from inside; `m` grows from `rho`, at the bend, as they part ([`Outline::touching`]). Its
//!   centre runs on the outline's medial axis.
//! - The ball of `rho` touches the round at angle `a` with its centre `R - (R - rho) cos a` in
//!   from the rim, which is one circle's radius `m`: so `a` from 0 (the bend, at depth `R` on the
//!   wall) to a quarter turn (`m = R`, the cap's point `P`, `R` from both sides) gives the
//!   ball's every place, its two contacts and its centre.
//! - The centre keeps `R - rho` from both rounds' spines, so its path is square to both contact
//!   directions: the arc between them is the circle in which the ball touches its envelope.
//!
//! **The faces.** The rim is cut at the contacts `s1`, `s2` of `m = R` ([`cuts`]), and the piece
//! between is bridged as [`crate::tight`]'s arc is: each round beside it ends on its own section
//! there, which ends at `P`. The corner has three faces ([`solve`]): on each side what is left of
//! the round, between that section, the wall and the ball's contact line; and the ball's, a pipe of radius `rho`
//! between the two contact lines, which meet at the bend's point on the wall and at `P`. On all
//! they keep the rounds are regular: they are moved in by less than the circle's radius there.
//!
//! **Sampled** ([`Owed::BendRolled`]): the bend is found, the circles solved and the faces fitted
//! at samples, so only [`Proofs::Sample`] takes this route; under any other the trace refuses the
//! rim as before ([`crate::TraceError::TooTight`]).
//!
//! **Taken**: a constant circular round; a flat cap; a wall read square to it down to depth `R`;
//! one bend tighter than `R` between the two contacts, on a spline. A bend of constant radius
//! is [`crate::tight`]'s or refused as before.
//!
//! **Work.** Everything here is on the caller's budget and stop ([`Work`]): a place read on the outline costs a unit
//! ([`unit`]), paid before it is read, whether or not anything comes of it.

mod sampled;
#[cfg(test)]
mod tests;
#[cfg(test)]
pub(crate) use tests::sets_the_stop;

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::convert::Infallible;
use std::sync::Arc;

use scx_brep::{Brep, Changes, Document, Draft, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, Spline, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::blend::Section;
use scx_surface::{PcurveAim, PcurveFitError, Surface, fit_pcurve};

use crate::corner::{self, Contact, CornerError, CornerFace, Seam, SidesFrom};
use crate::flat::Halt;
use crate::geom::{BlendFace, FaceEnd};
use crate::plan::BlendAsk;
use crate::{Size, turn};

/// The spans a rim's edge is read at for its length and its curvature, at least.
const SPANS: usize = 128;

/// How often such a span is halved for its length: close by a tight bend a spline's speed falls and
/// rises again within a small part of one.
const DEEPER: u32 = 24;

/// The most spans an edge is read at for its length. A bend takes a few dozen past the first [`SPANS`]; an edge
/// with more is one whose sums do not settle, for a [`rounding`] that is too small for it.
const MOST_SPANS: usize = 2048;

/// The degree the faces and contact lines are fitted at along the bend.
const DEGREE: usize = 5;

/// The most points one fit takes.
const MOST: usize = 513;

/// How far (a sine) the wall may be read off square to the cap, and the rim's pieces off
/// tangent to each other.
const SQUARE: f64 = 1e-7;

/// The five-point Gauss rule on `[-1, 1]`: place and weight.
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// The caller's budget and stop.
struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Work<'_> {
    /// Pays `units` for the block that follows, and asks for the stop.
    fn pay(&mut self, units: u64) -> Result<(), Halt> {
        self.budget.charge(units).map_err(Halt::Exhausted)?;
        #[cfg(test)]
        sets_the_stop(self.stop);
        self.poll()
    }

    /// Pays for a pass over `count` things that takes little for each.
    fn pass(&mut self, count: usize) -> Result<(), Halt> {
        self.pay(1 + count as u64 / 64)
    }

    fn poll(&self) -> Result<(), Halt> {
        self.stop.check().map_err(|_| Halt::Stopped)
    }
}

/// Why a step here gives nothing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Miss {
    /// There is no such place, circle or fit.
    Nothing,
    /// The length of an edge does not settle within [`MOST_SPANS`].
    Unread,
    /// The caller's budget or stop ended it, which tells nothing about the rim.
    Halted(Halt),
}

impl From<Halt> for Miss {
    fn from(h: Halt) -> Self {
        Self::Halted(h)
    }
}

impl From<Miss> for CornerError {
    fn from(m: Miss) -> Self {
        match m {
            Miss::Nothing | Miss::Unread => Self::Shape,
            Miss::Halted(Halt::Exhausted(x)) => Self::Exhausted(x),
            Miss::Halted(Halt::Stopped) => Self::Stopped,
        }
    }
}

/// `of`, or that there is nothing.
fn some<T>(of: Option<T>) -> Result<T, Miss> {
    of.ok_or(Miss::Nothing)
}

/// What was found, if anything; a halt is passed on.
fn settled<T>(of: Result<T, Miss>) -> Result<Option<T>, Halt> {
    match of {
        Ok(t) => Ok(Some(t)),
        Err(Miss::Nothing | Miss::Unread) => Ok(None),
        Err(Miss::Halted(h)) => Err(h),
    }
}

/// The units a few dozen reads of `curve` cost: one, more at a high degree.
fn unit(curve: &Curve) -> u64 {
    match curve {
        Curve::Nurbs(c) => ((c.degree() as u64 + 1).pow(2)).div_ceil(16),
        _ => 1,
    }
}

/// An edge of the rim, in the outline's direction.
#[derive(Debug, Clone, PartialEq)]
struct Piece {
    edge: EdgeId,
    wall: FaceId,
    curve: Curve,
    over: Extent1d,
    forward: bool,
    /// The outline's length at its start.
    from: f64,
    /// The share of the way along at the ends of its spans, and its own length there.
    marks: Vec<(f64, f64)>,
    /// What a place on it costs to read ([`unit`]).
    unit: u64,
    /// What the length of a span of it may be out by past the rounding of a length, for that of its points
    /// ([`rounding`]).
    rounding: f64,
}

/// What a length along `curve` between `ends` may be out by past a length's own last place: nothing but for a
/// weighted spline. The speed of one is a sum of its points times factors that cancel, about `degree` in size, so
/// it is rounded as the points are. An estimate, not a bound. A plain spline's is read about a place beside it
/// and keeps the spans it has near the origin: with more room a short bend is stepped over.
fn rounding(curve: &Curve, ends: [Point3; 2]) -> f64 {
    let Curve::Nurbs(c) = curve else {
        return 0.0;
    };
    if c.weights().is_none() {
        return 0.0;
    }
    let size = ends
        .iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    4.0 * c.degree() as f64 * f64::EPSILON * size
}

impl Piece {
    /// The curve's parameter at share `u` of the way along.
    fn param(&self, u: f64) -> f64 {
        let l = self.over.length();
        if self.forward {
            self.over.min() + u * l
        } else {
            self.over.max() - u * l
        }
    }

    /// The length from share `a` to share `b`.
    fn between(&self, a: f64, b: f64) -> f64 {
        let half = 0.5 * (b - a);
        GAUSS
            .iter()
            .map(|(x, w)| w * self.speed(0.5 * (a + b) + half * x))
            .sum::<f64>()
            * half
    }

    /// The length by share, at share `u`.
    fn speed(&self, u: f64) -> f64 {
        #[cfg(test)]
        tests::a_speed_is_read(&self.curve);
        let [d, _] = self.curve.jet::<2>(self.param(u), Approach::Above).d;
        d.length() * self.over.length()
    }

    fn length(&self) -> f64 {
        self.marks.last().map_or(0.0, |m| m.1)
    }

    /// Marks the lengths along it, in [`SPANS`] spans and more where it needs them; [`Miss::Unread`] past
    /// [`MOST_SPANS`].
    fn measure(&mut self, work: &mut Work<'_>) -> Result<(), Miss> {
        for k in 0..SPANS {
            let (a, b) = (k as f64 / SPANS as f64, (k + 1) as f64 / SPANS as f64);
            self.mark(a, b, None, DEEPER, work)?;
        }
        Ok(())
    }

    /// Adds the spans from share `a` to share `b`, of length `whole` by one rule (read here where it is not
    /// known), halved until the rule holds to rounding: of the length, and of the numbers a weighted curve is
    /// stored by. Without the second it did not hold on such a rim a metre from the origin (issue 3868).
    fn mark(
        &mut self,
        a: f64,
        b: f64,
        whole: Option<f64>,
        deeper: u32,
        work: &mut Work<'_>,
    ) -> Result<(), Miss> {
        let most = MOST_SPANS;
        #[cfg(test)]
        let most = tests::spans_allowed(work.stop).unwrap_or(most);
        if self.marks.len() > most {
            return Err(Miss::Unread);
        }
        work.pay(self.unit)?;
        let whole = whole.unwrap_or_else(|| self.between(a, b));
        let mid = 0.5 * (a + b);
        let (one, two) = (self.between(a, mid), self.between(mid, b));
        if deeper == 0 || (one + two - whole).abs() <= (1e-14 * whole).max(self.rounding) {
            let l = self.length() + one + two;
            self.marks.push((b, l));
        } else {
            self.mark(a, mid, Some(one), deeper - 1, work)?;
            self.mark(mid, b, Some(two), deeper - 1, work)?;
        }
        Ok(())
    }

    /// The share at length `l` from its start.
    fn share(&self, l: f64) -> f64 {
        let k = (self.marks.partition_point(|m| m.1 <= l)).clamp(1, self.marks.len().max(2) - 1);
        let (a, base) = self.marks.get(k - 1).copied().unwrap_or_default();
        let b = self.marks.get(k).map_or(1.0, |m| m.0);
        let mut u = 0.5 * (a + b);
        for _ in 0..12 {
            let v = self.speed(u);
            if v <= 0.0 || v.is_nan() {
                break;
            }
            let step = (self.between(a, u) + base - l) / v;
            u -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        u.clamp(0.0, 1.0)
    }
}

/// The rim read at one place.
#[derive(Debug, Clone, Copy)]
struct At {
    p: Point3,
    /// Toward the ball, in the cap.
    n: Vec3,
    /// The curvature toward `n`.
    k: f64,
}

/// A place where the rim goes on from one curve to another.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Joint {
    /// The outline's length there.
    at: f64,
    /// By how much the curvature jumps.
    jump: f64,
}

/// A run of asked edges of one cap that go on into each other smoothly.
#[derive(Debug, Clone, PartialEq)]
struct Outline {
    pieces: Vec<Piece>,
    closed: bool,
    total: f64,
    /// Where one curve ends and another goes on, between its pieces and round it where it is closed.
    joints: Vec<Joint>,
    base: FaceId,
    /// The unit normal of the cap, and whether `n` is it crossed with the tangent.
    normal: Vec3,
    turned: bool,
    /// Along the wall away from the rim, unit.
    down: Vec3,
}

/// One bend tighter than the round, solved.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bend {
    outline: Arc<Outline>,
    /// The round's radius and the bend's.
    big: f64,
    small: f64,
    /// The contacts of the circle of radius `big` and, between them, the bend.
    s: [f64; 2],
    peak: f64,
    near: Near,
    /// The contacts, as lengths either way from the bend, by the ball's angle: near enough each other
    /// for a place between two to be solved from them.
    table: Vec<(f64, [f64; 2])>,
    /// The proof a body rounded over it owes ([`bends`]).
    owed: Option<Owed>,
}

/// The steps the ball's contacts are followed in from the bend to the pole, at least.
const STEPS: usize = 64;

/// How often such a step is halved where its end is not solved from the two before it.
const HALVES: u32 = 14;

/// The least radius the round's edge on the cap may turn in at the bend, over the rim's length: the shape
/// check takes one under a ten-thousandth of the edge's size for a crease.
const TURNS: f64 = 1e-4;

/// The nodes of [`Near`].
const NODES: usize = 12;

/// The outline's curvature close to the bend, as a polynomial of the length from it. Two places so near each other
/// lie on one circle but for the third power of their distance, so their points and normals
/// do not tell which circle touches both; how the curvature falls either way does.
#[derive(Debug, Clone, PartialEq)]
struct Near {
    /// How far it reaches either way.
    wide: f64,
    /// The curvature's coefficients, and its integral's (the tangent's turn), over `wide`.
    turn: [f64; NODES + 1],
    small: f64,
}

/// Share `u` of the way from `a` to `b`, or past them.
fn toward([a0, a1]: [f64; 2], [b0, b1]: [f64; 2], u: f64) -> [f64; 2] {
    [a0 + (b0 - a0) * u, a1 + (b1 - a1) * u]
}

/// `c` at `x`, by Horner's rule.
fn poly(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |v, c| v * x + c)
}

impl Near {
    /// Read about `peak`, `wide` either way; with where in it the curvature is greatest.
    fn read(o: &Outline, peak: f64, wide: f64, work: &mut Work<'_>) -> Result<(Self, f64), Miss> {
        if !o.closed && (peak < wide || peak + wide > o.total) {
            return Err(Miss::Nothing);
        }
        let mut xs = [0.0; NODES];
        let mut ks = [0.0; NODES];
        for (i, (x, k)) in xs.iter_mut().zip(&mut ks).enumerate() {
            *x = fmath::cos(core::f64::consts::PI * (i as f64 + 0.5) / NODES as f64);
            *k = o.at(peak + *x * wide, work)?.k;
        }
        // the polynomial through them, by Newton's rule: at each node a term that is 0 at those before it
        let mut c = [0.0; NODES];
        let mut base = [0.0; NODES];
        if let Some(b) = base.first_mut() {
            *b = 1.0;
        }
        for (x, k) in xs.iter().zip(&ks) {
            let term = (k - poly(&c, *x)) / poly(&base, *x);
            let mut before = 0.0;
            for (c, b) in c.iter_mut().zip(&mut base) {
                *c += term * *b;
                (*b, before) = (before - x * *b, *b);
            }
        }
        let slope = |x: f64| {
            let terms = || c.iter().enumerate().map(|(j, c)| (j as f64, c));
            let d = terms().skip(1).rev().fold(0.0, |v, (j, c)| v * x + j * c);
            let dd = (terms().skip(2).rev()).fold(0.0, |v, (j, c)| v * x + j * (j - 1.0) * c);
            [d, dd]
        };
        let mut top = 0.0;
        for _ in 0..8 {
            let [d, dd] = slope(top);
            top -= d / dd;
        }
        if top.is_nan() || top.abs() >= 0.1 {
            return Err(Miss::Nothing);
        }
        let mut turn = [0.0; NODES + 1];
        for (j, (t, k)) in turn.iter_mut().skip(1).zip(&c).enumerate() {
            *t = k * wide / (j + 1) as f64;
        }
        let small = 1.0 / poly(&c, top);
        Ok((Self { wide, turn, small }, top * wide))
    }

    /// The circle that touches at two places `2 h` apart (over `wide`): the middle between them and its radius.
    fn circle(&self, h: f64) -> (f64, f64) {
        let t = |x: f64| poly(&self.turn, x);
        let nodes = GAUSS.map(|(x, w)| (0.5 * h * (1.0 + x), 0.5 * h * w));
        // the chord is square to the middle one of the two normals
        let off = |c: f64| -> f64 {
            let ends = t(c + h) + t(c - h);
            nodes
                .iter()
                .map(|(u, w)| {
                    let (a, b) = (t(c + u), t(c - u));
                    w * fmath::sin(0.5 * (a + b - ends)) * fmath::cos(0.5 * (a - b))
                })
                .sum()
        };
        let (mut c0, mut c) = (0.0, 0.01 * h);
        let mut f0 = off(c0);
        for _ in 0..12 {
            let f = off(c);
            if f == f0 {
                break;
            }
            let next = c - f * (c - c0) / (f - f0);
            (c0, f0, c) = (c, f, next);
            if (c - c0).abs() < 1e-15 {
                break;
            }
        }
        let middle = 0.5 * (t(c + h) + t(c - h));
        let chord: f64 = nodes
            .iter()
            .map(|(u, w)| w * (fmath::cos(t(c + u) - middle) + fmath::cos(t(c - u) - middle)))
            .sum();
        let turned = 0.5 * (t(c + h) - t(c - h));
        (c, 0.5 * chord * self.wide / fmath::sin(turned))
    }

    /// The contacts of the circle `grow` larger than the bend's, as lengths either way from the bend;
    /// nothing where they are not well within what was read. Each circle tried costs a unit.
    fn touching(&self, grow: f64, work: &mut Work<'_>) -> Result<[f64; 2], Miss> {
        let mut grown = |q: f64| -> Result<f64, Halt> {
            work.pay(1)?;
            Ok(self.circle(q.sqrt()).1 - self.small)
        };
        // the growth goes nearly by the square of the distance
        let mut q0 = 0.25;
        let mut f0 = grown(q0)?;
        let mut q = q0 * grow / f0;
        for _ in 0..24 {
            if !(q > 0.0 && q < 0.64) {
                return Err(Miss::Nothing);
            }
            let f = grown(q)?;
            if f == f0 {
                break;
            }
            let next = q - (f - grow) * (q - q0) / (f - f0);
            (q0, f0, q) = (q, f, next);
            // a radius is told no closer than its rounding
            if (q - q0).abs() <= 1e-15 * q0 || (f - grow).abs() <= 1e-14 * self.small {
                break;
            }
        }
        let h = q.sqrt();
        work.pay(1)?;
        let c = self.circle(h).0;
        let found = [(h - c) * self.wide, (h + c) * self.wide];
        some((h.is_finite() && c.is_finite()).then_some(found))
    }
}

/// The asked edges, indexed, each with the places in the request of the asks that hold it.
struct Picks(BTreeSet<(EdgeId, usize)>);

impl Picks {
    fn of(asks: &[BlendAsk], work: &mut Work<'_>) -> Result<Self, Halt> {
        let mut all = BTreeSet::new();
        for (i, a) in asks.iter().enumerate() {
            work.pass(a.edges.len())?;
            all.extend(a.edges.iter().map(|&e| (e, i)));
        }
        Ok(Self(all))
    }

    /// The asks that hold `edge`, in turn.
    fn on(&self, edge: EdgeId) -> impl Iterator<Item = usize> + '_ {
        (self.0.range((edge, 0)..=(edge, usize::MAX))).map(|x| x.1)
    }
}

/// Of the edges at `v` that `asked` holds and that lie on `base`, the one that `e`, on the rim, goes on into
/// smoothly, with whether it leaves `v` at its start.
fn next_on(
    body: &Brep,
    asked: &dyn Fn(EdgeId) -> bool,
    base: FaceId,
    (e, v): (EdgeId, VertexId),
    work: &mut Work<'_>,
) -> Result<Option<(EdgeId, bool)>, Halt> {
    let leaves = |x: EdgeId, start: bool| -> Option<Vec3> {
        let EdgeShape::Curve { curve, interval } = body.edge(x)?.shape() else {
            return None;
        };
        let (t, side, sign) = if start {
            (interval.min(), Approach::Above, 1.0)
        } else {
            (interval.max(), Approach::Below, -1.0)
        };
        Some((curve.jet::<2>(t, side).d[0] * sign).normalized()?.as_vec())
    };
    let (Some(here), Some(at)) = (body.edge(e), body.vertex(v)) else {
        return Ok(None);
    };
    let [a, b] = here.ends();
    let mut found = None;
    for x in at.edges().map(scx_brep::Edge::id) {
        work.pay(1)?;
        if !asked(x) {
            continue;
        }
        let Some(on) = body.edge_face_pair(x) else {
            return Ok(None);
        };
        if !on.contains(&base) {
            continue;
        }
        let Some(ends) = body.edge(x).map(scx_brep::Edge::ends) else {
            return Ok(None);
        };
        for (start, end) in [(true, ends[0]), (false, ends[1])] {
            if end != v || (x == e && a != b) {
                continue;
            }
            for from in [a == v, b != v] {
                let (Some(one), Some(two)) = (leaves(e, from), leaves(x, start)) else {
                    return Ok(None);
                };
                if (x != e || from != start) && (one + two).length() < SQUARE {
                    // a closed edge goes on into itself, read from either end
                    if x != e && found.is_some_and(|f| f != (x, start)) {
                        return Ok(None);
                    }
                    found = Some((x, start));
                }
            }
        }
    }
    Ok(found)
}

/// The smooth run of asked edges on `base` that holds `edge`, each with whether it runs `edge`'s way, and whether
/// it closes.
fn run_through(
    body: &Brep,
    asked: &dyn Fn(EdgeId) -> bool,
    base: FaceId,
    edge: EdgeId,
    work: &mut Work<'_>,
) -> Result<(VecDeque<(EdgeId, bool)>, bool), Miss> {
    let mut run = VecDeque::from([(edge, true)]);
    let mut on_it = BTreeSet::from([edge]);
    for ahead in [true, false] {
        let mut here = (edge, true);
        loop {
            let ends = some(body.edge(here.0))?.ends();
            let v = if here.1 == ahead { ends[1] } else { ends[0] };
            let Some((x, start)) = next_on(body, asked, base, (here.0, v), work)? else {
                break;
            };
            if !on_it.insert(x) {
                if x == edge {
                    return Ok((run, true));
                }
                break;
            }
            // it runs forward where it is entered at its start going ahead
            here = (x, start == ahead);
            #[cfg(test)]
            tests::an_edge_is_gathered(work.stop);
            if ahead {
                run.push_back(here);
            } else {
                run.push_front(here);
            }
        }
    }
    Ok((run, false))
}

impl Outline {
    /// `s` within the outline: round it where it is closed.
    fn wrap(&self, s: f64) -> f64 {
        if self.closed {
            s.rem_euclid(self.total)
        } else {
            s.clamp(0.0, self.total)
        }
    }

    /// The piece at `s`.
    fn piece(&self, s: f64) -> Option<&Piece> {
        let s = self.wrap(s);
        let k = self.pieces.partition_point(|p| p.from <= s).max(1) - 1;
        self.pieces.get(k)
    }

    /// The piece at `s`, and the curve's parameter there.
    fn place(&self, s: f64, work: &mut Work<'_>) -> Result<(&Piece, f64), Miss> {
        let p = some(self.piece(s))?;
        work.pay(p.unit)?;
        Ok((p, p.param(p.share(self.wrap(s) - p.from))))
    }

    /// How far the rim runs on in one curve from `s`, back or ahead.
    fn smooth(&self, s: f64, back: bool, work: &mut Work<'_>) -> Result<f64, Halt> {
        work.pass(self.joints.len())?;
        let ends = [0.0, self.total].map(|at| Joint { at, jump: 0.0 });
        let ends = ends.iter().filter(|_| !self.closed);
        Ok((self.joints.iter().chain(ends))
            .map(|j| {
                let d = if back { s - j.at } else { j.at - s };
                // at a joint to rounding there is none of it left
                let near = 1e-9 * self.total;
                let d = d + near;
                let d = if self.closed {
                    d.rem_euclid(self.total)
                } else {
                    d
                };
                (d - near, d >= 0.0)
            })
            .filter(|d| d.1)
            .fold(self.total, |least, d| least.min(d.0.max(0.0))))
    }

    /// The rim read at `s`: a unit, or more at a high degree ([`unit`]).
    fn at(&self, s: f64, work: &mut Work<'_>) -> Result<At, Miss> {
        let (piece, t) = self.place(s, work)?;
        let [d, dd] = piece.curve.jet::<2>(t, Approach::Above).d;
        let v = d.length();
        let along = d * (if piece.forward { 1.0 } else { -1.0 } / v);
        let n = self.normal.cross(along) * if self.turned { -1.0 } else { 1.0 };
        let k = dd.dot(n) / (v * v);
        some((k.is_finite()).then_some(At {
            p: piece.curve.point(t),
            n,
            k,
        }))
    }

    /// The circle of radius `m` that touches the outline from inside before and past `peak`: its two places as
    /// lengths either way from there, by Newton's steps from `guess`. Moved along the outline by `ds`, a
    /// centre `m` in from it moves `(1 - k m) ds` along the tangent.
    fn touching(
        &self,
        peak: f64,
        m: f64,
        guess: [f64; 2],
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], Miss> {
        let [mut x, mut y] = guess;
        for _ in 0..24 {
            let [one, two] = [self.at(peak - x, work)?, self.at(peak + y, work)?];
            let apart = (one.p - two.p) + (one.n - two.n) * m;
            let [t1, t2] = [one, two].map(|q| self.normal.cross(q.n));
            let turn = t1.cross(t2).dot(self.normal);
            let sign = if self.turned { 1.0 } else { -1.0 };
            // apart + e1 dx + e2 dy = 0, the outline's direction being `sign` times `t`
            let (e1, e2) = (-(1.0 - one.k * m) * sign, -(1.0 - two.k * m) * sign);
            let dx = -apart.cross(t2).dot(self.normal) / (turn * e1);
            let dy = -t1.cross(apart).dot(self.normal) / (turn * e2);
            x += dx;
            y += dy;
            if !(x.is_finite() && y.is_finite())
                || (!self.closed && (x > peak || peak + y > self.total))
            {
                return Err(Miss::Nothing);
            }
            if dx.abs().max(dy.abs()) < 1e-13 * (x.abs() + y.abs()) + 1e-15 * self.total {
                return Ok([x, y]);
            }
        }
        // no nearer than rounding lets it
        let [one, two] = [self.at(peak - x, work)?, self.at(peak + y, work)?];
        let apart = (one.p - two.p) + (one.n - two.n) * m;
        some((apart.length() < 1e-12 * self.total).then_some([x, y]))
    }

    /// The edges `asked` holds from `edge` on, either way, while they go on into each other smoothly on one
    /// flat cap; nothing where the edge is no curve between a flat face and another. Where the length of
    /// one of them does not settle the whole run goes into `unread`, each edge with the cap, and is not gathered
    /// again from another of its edges. `unread` is for one `asked`.
    fn read(
        body: &Brep,
        asked: &dyn Fn(EdgeId) -> bool,
        edge: EdgeId,
        big: f64,
        unread: &mut BTreeSet<(EdgeId, FaceId)>,
        work: &mut Work<'_>,
    ) -> Result<Self, Miss> {
        let pair = some(body.edge_face_pair(edge))?;
        let [one, two] = pair;
        let mut cap = None;
        for (f, w) in [(one, two), (two, one)] {
            if let Some(n) = flat(body, f, work)? {
                cap = Some((f, w, n));
                break;
            }
        }
        let (base, wall, out) = some(cap.filter(|(f, w, _)| f != w))?;
        if unread.contains(&(edge, base)) {
            return Err(Miss::Unread);
        }
        // the ball is in the solid where the wall runs down from the rim into it
        let EdgeShape::Curve { curve, interval } = some(body.edge(edge))?.shape() else {
            return Err(Miss::Nothing);
        };
        work.pay(unit(curve))?;
        let mid = curve.point(interval.mid());
        let toward = normal_near(body, wall, mid, work)?;
        let tol = body.resolution().approx().mm();
        let mut on = |d: Vec3| {
            let q = mid + d * (0.5 * big);
            crate::tight::on_face_within(body, wall, q, tol, false, work.budget, work.stop)
        };
        let (down, ball) = match (on(-out)?, on(out)?) {
            (Some(true), Some(false)) => (-out, -toward),
            (Some(false), Some(true)) => (out, toward),
            _ => return Err(Miss::Nothing),
        };
        let along = curve.jet::<2>(interval.mid(), Approach::Above).d[0];
        let turned = out.cross(along).dot(ball) < 0.0;
        // forward from `edge`, then back, the outline's direction being `edge`'s own
        let (run, closed) = run_through(body, asked, base, edge, work)?;
        let mut from = 0.0;
        let mut pieces = Vec::with_capacity(run.len());
        for &(x, forward) in &run {
            let ed = some(body.edge(x))?;
            let EdgeShape::Curve { curve, interval } = ed.shape() else {
                return Err(Miss::Nothing);
            };
            let pair = some(body.edge_face_pair(x))?;
            let wall = some(pair.into_iter().find(|&f| f != base))?;
            let mut piece = Piece {
                edge: x,
                wall,
                curve: curve.clone(),
                over: *interval,
                forward,
                from,
                marks: vec![(0.0, 0.0)],
                unit: unit(curve),
                rounding: rounding(curve, [ed.start().point(), ed.end().point()]),
            };
            // compared with its neighbours' below
            if let Curve::Nurbs(c) = curve {
                work.pass(c.points().len())?;
            }
            if let Err(miss) = piece.measure(work) {
                if miss == Miss::Unread {
                    for (k, &(x, _)) in run.iter().enumerate() {
                        if k % 64 == 0 {
                            work.pay(1)?;
                        }
                        unread.insert((x, base));
                    }
                }
                return Err(miss);
            }
            from += piece.length();
            pieces.push(piece);
        }
        let curvature = |p: &Piece, start: bool| -> f64 {
            let (t, side) = match (start, start == p.forward) {
                (_, true) => (p.over.min(), Approach::Above),
                (_, false) => (p.over.max(), Approach::Below),
            };
            let [d, dd] = p.curve.jet::<2>(t, side).d;
            let v = d.length();
            let along = d * (if p.forward { 1.0 } else { -1.0 } / v);
            dd.dot(out.cross(along)) / (v * v)
        };
        let round = pieces
            .iter()
            .skip(1)
            .chain(pieces.first().filter(|_| closed));
        let joints = (pieces.iter().zip(round))
            .filter(|(a, b)| a.curve != b.curve)
            .map(|(a, b)| Joint {
                at: b.from,
                jump: (curvature(a, false) - curvature(b, true)).abs(),
            })
            .collect();
        some((from.is_finite() && from > 0.0).then_some(Self {
            pieces,
            closed,
            total: from,
            joints,
            base,
            normal: out,
            turned,
            down,
        }))
    }

    /// The bends tighter than `reach`, read once for every size up to it ([`Tops::within`]).
    fn tops(&self, reach: f64, work: &mut Work<'_>) -> Result<Tops, Miss> {
        let mut read = Vec::with_capacity(self.pieces.len() * SPANS);
        for piece in &self.pieces {
            let spline = matches!(piece.curve, Curve::Nurbs(_));
            for w in piece.marks.windows(2) {
                let &[(_, a), (_, b)] = w else { continue };
                let s = piece.from + 0.5 * (a + b);
                read.push((s, self.at(s, work)?.k, spline));
            }
        }
        let n = read.len();
        let mut out = Tops {
            other: 0.0,
            bends: Vec::new(),
        };
        for i in 0..n {
            let Some(&(s, k, spline)) = read.get(i) else {
                continue;
            };
            if k * reach <= 1.0 {
                continue;
            }
            let beside = |j: Option<usize>| j.and_then(|j| read.get(j)).map(|r| (r.0, r.1));
            let before = beside(match i {
                0 if self.closed => Some(n - 1),
                0 => None,
                i => Some(i - 1),
            });
            let after = beside(match i + 1 {
                j if j == n && self.closed => Some(0),
                j => Some(j),
            });
            let (true, Some(before), Some(after)) = (spline, before, after) else {
                out.other = out.other.max(k);
                continue;
            };
            if !(k >= before.1 && k > after.1) {
                continue;
            }
            // the least radius, by golden section between the reads either side
            let (mut a, mut b) = (before.0, after.0);
            if a > s {
                a -= self.total;
            }
            if b < s {
                b += self.total;
            }
            let g = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..48 {
                let (x, y) = (b - g * (b - a), a + g * (b - a));
                if self.at(x, work)?.k > self.at(y, work)?.k {
                    b = y;
                } else {
                    a = x;
                }
            }
            let peak = 0.5 * (a + b);
            let small = 1.0 / self.at(peak, work)?.k;
            out.bends.push((k, self.wrap(peak), small));
        }
        Ok(out)
    }

    /// Whether the walls stand square to the cap from `s0` to `s1`, down to depth `big`.
    fn stands(
        &self,
        body: &Brep,
        [s0, s1]: [f64; 2],
        big: f64,
        work: &mut Work<'_>,
    ) -> Result<bool, Miss> {
        let tol = body.resolution().approx().mm();
        for k in 0..=8 {
            let s = s0 + (s1 - s0) * f64::from(k) / 8.0;
            let wall = some(self.piece(s))?.wall;
            let at = self.at(s, work)?;
            for depth in [0.5 * big, big] {
                let q = at.p + self.down * depth;
                let on = crate::tight::on_face_within(
                    body,
                    wall,
                    q,
                    tol,
                    false,
                    work.budget,
                    work.stop,
                )?;
                if on != Some(true)
                    || normal_near(body, wall, q, work)?.dot(self.down).abs() > SQUARE
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

/// The unit normal out of the solid of `face` where it is flat, its net's points paid for as they are read.
fn flat(body: &Brep, face: FaceId, work: &mut Work<'_>) -> Result<Option<Vec3>, Halt> {
    work.pay(1)?;
    let Some(face) = body.face(face) else {
        return Ok(None);
    };
    let read = face.outward_flat_by(|units| work.pay(units))?;
    Ok(read.map(|(_, n, _)| n))
}

/// The unit normal out of the solid on `face` beside `p`.
fn normal_near(body: &Brep, face: FaceId, p: Point3, work: &mut Work<'_>) -> Result<Vec3, Miss> {
    work.pay(1)?;
    match scx_bodyq::outward_normal_near(body, face, p, work.budget, work.stop) {
        Ok(n) => some(n),
        Err(e) => Err(crate::tight::halt_of(e).map_or(Miss::Nothing, Miss::Halted)),
    }
}

/// The bends of an outline tighter than some reach.
#[derive(Debug, Clone, PartialEq)]
struct Tops {
    /// The greatest curvature read where no bend of the kind taken is: on another curve than a spline, or at an open
    /// end. 0 where there is none.
    other: f64,
    /// The bends in the outline's order: the curvature read by each, its place, and its radius there.
    bends: Vec<(f64, f64, f64)>,
}

impl Tops {
    /// The places of the bends tighter than `big`, no larger than the reach they were read for, each the one maximum
    /// of the curvature on a run of the outline where it is above `1 / big`, with its radius. `None` where one is
    /// of another kind.
    fn within(&self, big: f64) -> Option<impl Iterator<Item = (f64, f64)> + '_> {
        let above = move |k: f64| k * big > 1.0;
        (!above(self.other)).then(|| {
            (self.bends.iter())
                .filter(move |b| above(b.0))
                .map(|&(_, peak, small)| (peak, small))
        })
    }
}

/// What [`bends`] finds.
#[derive(Debug, Default)]
pub(crate) struct Found {
    /// The bends of the rims whose every bend has its corner.
    pub(crate) bends: Vec<Bend>,
    /// The rims with a bend tighter than their round that has none.
    pub(crate) short: Vec<Short>,
}

/// A rim with a bend tighter than its round that no corner is solved for at its size.
#[derive(Debug)]
pub(crate) struct Short {
    outline: Arc<Outline>,
    /// Its bends; `None` where they are not told.
    tops: Option<Tops>,
    big: f64,
    /// Whether the size is too near a bend's own radius ([`beside_a_bend`]).
    near: bool,
    /// The ask it is of.
    ask: usize,
    ends: [Option<Beside>; 2],
}

/// The round of another picked edge at an end of a rim, which takes the rim's walls up to where it touches
/// them.
#[derive(Debug, Clone)]
struct Beside {
    ask: usize,
    radius: f64,
    /// The rim beyond the end, and whether it leaves it at its start.
    next: Arc<Outline>,
    from_start: bool,
}

/// Whether the round of `big` stands too near one of the radii `tight` the outline bends with: its edge on the cap
/// turns there in what is left of the bend's radius, or past the bend in about twice that.
fn beside_a_bend(outline: &Outline, big: f64, tight: &Tops) -> bool {
    let least = TURNS * outline.total;
    let reach = big + least;
    (tight.within(reach)).is_none_or(|mut bends| {
        bends.any(|(_, small)| {
            let over = big - small;
            -over < least && 2.0 * over < least
        })
    })
}

/// The bends of `outline` tighter than `big`, each solved and clear of the others; nothing where one is
/// not, or the outline's curvature has no single greatest places there (`tops`).
/// Nor does one that has no rim left before the rounds at the rim's `ends`.
fn all(
    body: &Brep,
    outline: &Arc<Outline>,
    tops: &Tops,
    big: f64,
    ends: [f64; 2],
    work: &mut Work<'_>,
) -> Result<Vec<Bend>, Miss> {
    work.pass(tops.bends.len())?;
    let mut here = Vec::new();
    // read a little beyond `big`: a run just above it may lie between two reads
    for (peak, small) in some(tops.within(big + TURNS * outline.total))? {
        if small < big {
            here.push(Bend::new(body, outline, peak, small, big, work)?);
        }
    }
    // two need a flank between them: each and the one after it, and round a closed rim the last and the first
    let mut parts: Vec<[f64; 2]> = here.iter().map(|b| b.s).collect();
    parts.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let round = (parts.first().filter(|_| outline.closed)).map(|p| p.map(|s| s + outline.total));
    let apart = (parts.iter())
        .zip(parts.iter().skip(1).chain(round.as_ref()))
        .all(|(a, b)| a[1] < b[0]);
    let clear = outline.closed
        || (here.iter()).all(|b| ends[0] < b.s[0] && b.s[1] < outline.total - ends[1]);
    some((apart && clear).then_some(here))
}

impl Outline {
    /// The place `d` in from its start or its end.
    fn in_from(&self, start: bool, d: f64, work: &mut Work<'_>) -> Result<At, Miss> {
        if d > self.total || d.is_nan() {
            return Err(Miss::Nothing);
        }
        self.at(if start { d } else { self.total - d }, work)
    }

    /// The radius of the circle that touches it `d` from its end and touches `next` in their corner.
    fn grown(
        &self,
        start: bool,
        next: (&Self, bool),
        d: f64,
        work: &mut Work<'_>,
    ) -> Result<f64, Miss> {
        let one = self.in_from(start, d, work)?;
        let mut off = |b: f64| -> Result<f64, Miss> {
            let two = next.0.in_from(next.1, b, work)?;
            Ok((one.p - two.p).dot(one.n + two.n))
        };
        let mut lo = 0.2 * d;
        let first = off(lo)?;
        let mut hi = lo;
        while off(hi)? * first > 0.0 {
            lo = hi;
            hi *= 1.2;
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if off(mid)? * first > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let two = next.0.in_from(next.1, 0.5 * (lo + hi), work)?;
        Ok((one.p - two.p).length() / (one.n - two.n).length())
    }

    /// How far from its end the circle of `radius` that touches it and `next` in their corner touches it.
    fn corner(
        &self,
        start: bool,
        next: (&Self, bool),
        radius: f64,
        work: &mut Work<'_>,
    ) -> Result<f64, Miss> {
        let (mut lo, mut hi) = (0.0, 1e-2 * radius);
        while self.grown(start, next, hi, work)? < radius {
            lo = hi;
            hi *= 1.2;
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if self.grown(start, next, mid, work)? < radius {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(hi)
    }

    /// The round asked at its start or its end beside it ([`Beside`]); nothing at a closed one's.
    fn beside(
        self: &Arc<Self>,
        body: &Brep,
        (asks, picks): (&[BlendAsk], &Picks),
        big: f64,
        start: bool,
        work: &mut Work<'_>,
    ) -> Result<Beside, Miss> {
        let piece = if start {
            self.pieces.first()
        } else {
            self.pieces.last()
        };
        let piece = some(piece.filter(|_| !self.closed))?;
        let [first, last] = some(body.edge(piece.edge))?.ends();
        let v = if start == piece.forward { first } else { last };
        // the first ask of a round that picks an edge there off the cap, and the cap's other edge there
        let (mut found, mut other) = (None::<(usize, f64)>, None);
        for e in some(body.vertex(v))?.edges().map(scx_brep::Edge::id) {
            work.pay(1)?;
            let on_cap = (body.edge_face_pair(e)).is_some_and(|f| f.contains(&self.base));
            if on_cap {
                other = other.or_else(|| (e != piece.edge).then_some(e));
                continue;
            }
            let round = picks.on(e).find_map(|i| {
                let a = asks.get(i)?;
                let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
                    return None;
                };
                Some((i, r.mm()))
            });
            found = match (found, round) {
                (Some(f), Some(r)) if f.0 <= r.0 => Some(f),
                (f, r) => r.or(f),
            };
        }
        let (ask, radius) = some(found)?;
        work.pass(self.pieces.len())?;
        let (next, from_start) = match other {
            Some(e) if !self.pieces.iter().any(|p| p.edge == e) => {
                let next = Self::read(body, &|x| x == e, e, big, &mut BTreeSet::new(), work)?;
                let from_start = some(body.edge(e))?.ends()[0] == v;
                (Arc::new(next), from_start)
            }
            // the rim comes back to its own start at a corner
            _ => (Arc::clone(self), !start),
        };
        Ok(Beside {
            ask,
            radius,
            next,
            from_start,
        })
    }

    /// How far the rounds at its ends take it, those of ask `own` at radius `big`.
    fn taken(
        &self,
        ends: &[Option<Beside>; 2],
        own: usize,
        big: f64,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], Miss> {
        let mut out = [0.0; 2];
        for ((x, b), start) in out.iter_mut().zip(ends).zip([true, false]) {
            if let Some(b) = b {
                let radius = if b.ask == own { big } else { b.radius };
                *x = self.corner(start, (&b.next, b.from_start), radius, work)?;
            }
        }
        Ok(out)
    }
}

/// Whether `curve` may bend tighter than `big` over `over`: at [`SPANS`] places it bends half so tightly, or it runs
/// so much slower at one that a bend may lie between two. Its length is not read for it, which costs more.
fn may_bend(curve: &Curve, over: Extent1d, big: f64, work: &mut Work<'_>) -> Result<bool, Halt> {
    /// The places a payment is for.
    const BLOCK: usize = 32;
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for k in 0..SPANS {
        if k % BLOCK == 0 {
            work.pay(unit(curve))?;
        }
        let t = over.min() + over.length() * (k as f64 + 0.5) / SPANS as f64;
        let [d, dd] = curve.jet::<2>(t, Approach::Above).d;
        let v = d.length();
        if 2.0 * big * d.cross(dd).length() > v * v * v {
            return Ok(true);
        }
        (least, most) = (least.min(v), most.max(v));
    }
    Ok(least < 0.1 * most)
}

/// The bends of the rims `asks` rounds that are tighter than the round (module docs), each once,
/// in the order their rims are asked: the one fork of the decision site [`Owed::BendRolled`]. Proving, none is
/// taken, and the trace refuses the rim.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn bends(
    body: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, Halt> {
    let read = proofs
        .fork_decision(
            DecisionSite::BendRolled,
            budget,
            (),
            |_, ()| Ok(Ok(Found::default())),
            |budget, lic, ()| sampled::found(lic, body, asks, budget, stop),
        )
        .unwrap_or_else(|never: Infallible| match never {});
    let mut owed = None;
    let mut found = read.settle_with(|mark| owed = Some(mark.site().owed()))?;
    for b in &mut found.bends {
        b.owed = owed;
    }
    Ok(found)
}

/// The asks and edges gone over in a search for bends, paid for in blocks across the asks.
#[derive(Default)]
struct Scan(usize);

impl Scan {
    /// The asks and edges a payment is for.
    const BLOCK: usize = 64;

    /// One more: its block is paid for before the first of it, and the stop asked for at each.
    fn next(&mut self, work: &mut Work<'_>) -> Result<(), Halt> {
        if self.0.is_multiple_of(Self::BLOCK) {
            work.pay(1)?;
        }
        self.0 += 1;
        work.poll()
    }
}

/// The bends as [`bends`] reads them at samples. A rim is taken with all its bends or not at all. One whose
/// length is not read ([`MOST_SPANS`]), or that of a rim beside it, gives neither a bend nor a [`Short`], and
/// ordinary planning decides on it, as it does when proving.
fn found(body: &Brep, asks: &[BlendAsk], budget: &mut Budget, stop: &Stop) -> Result<Found, Halt> {
    let work = &mut Work { budget, stop };
    let mut out = Found::default();
    let mut picks = None;
    let mut scan = Scan::default();
    for (index, ask) in asks.iter().enumerate() {
        scan.next(work)?;
        let (Size::Radius(big), Section::Circle) = (&ask.size, ask.section) else {
            continue;
        };
        let big = big.mm();
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        let mut unread = BTreeSet::new();
        for &edge in &ask.edges {
            scan.next(work)?;
            // the cheap test first: a spline that may bend so
            let Some(EdgeShape::Curve { curve, interval }) =
                body.edge(edge).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            // perf: PF11513: a rim's curvature read at SPANS places an edge, on asked splines alone
            if !matches!(curve, Curve::Nurbs(_))
                || seen.contains(&edge)
                || !may_bend(curve, *interval, big, work)?
            {
                continue;
            }
            if picks.is_none() {
                picks = Some(Picks::of(asks, work)?);
            }
            let Some(picks) = picks.as_ref() else {
                continue;
            };
            let asked = |e: EdgeId| picks.on(e).any(|i| i == index);
            let Some(outline) = settled(Outline::read(body, &asked, edge, big, &mut unread, work))?
            else {
                continue;
            };
            let outline = Arc::new(outline);
            seen.extend(outline.pieces.iter().map(|p| p.edge));
            // most rims have no bend so tight
            let reach = big + TURNS * outline.total;
            let tops = settled(outline.tops(reach, work))?;
            if let Some(t) = &tops {
                work.pass(t.bends.len())?;
                if t.within(reach).is_some_and(|mut b| b.next().is_none()) {
                    continue;
                }
            }
            let near = (tops.as_ref()).is_none_or(|t| beside_a_bend(&outline, big, t));
            let mut ends = [None, None];
            let mut told = true;
            for (end, start) in ends.iter_mut().zip([true, false]) {
                let beside = outline.beside(body, (asks, picks), big, start, work);
                told &= beside.as_ref().err() != Some(&Miss::Unread);
                *end = settled(beside)?;
            }
            // how far the round beside it reaches is not known: no corner is laid out next to it
            if !told {
                continue;
            }
            let found = match &tops {
                Some(tops) if !near => settled(
                    (outline.taken(&ends, index, big, work))
                        .and_then(|taken| all(body, &outline, tops, big, taken, work)),
                )?,
                _ => None,
            };
            match found {
                Some(found) => out.bends.extend(found),
                None => out.short.push(Short {
                    near,
                    outline,
                    tops,
                    big,
                    ask: index,
                    ends,
                }),
            }
        }
    }
    Ok(out)
}

impl Short {
    /// Whether `edge` is of this rim.
    pub(crate) fn of(&self, edge: EdgeId) -> bool {
        self.outline.pieces.iter().any(|p| p.edge == edge)
    }

    /// The radius from which on the rim has no corner for a bend, every bend having one just below it, and
    /// what ends it there. `None` where there is none past the tightest bend's own radius either.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    // perf: PF11513: on a refusal only, the rim's bends solved at up to 80 sizes
    pub(crate) fn below(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, BendLimit)>, Halt> {
        let work = &mut Work { budget, stop };
        let least = TURNS * self.outline.total;
        let Some(tops) = &self.tops else {
            return Ok(None);
        };
        work.pass(tops.bends.len())?;
        let Some(bends) = tops.within(self.big + least) else {
            return Ok(None);
        };
        if self.near {
            let bend = bends
                .map(|b| b.1)
                .filter(|small| 2.0 * (self.big - small) < least)
                .fold(f64::INFINITY, f64::min);
            return Ok((bend > least).then_some((bend - least, BendLimit::BendRadius)));
        }
        let tightest = bends.map(|b| b.1).fold(self.big, f64::min);
        let Some(bound) = self.most(body, tops, tightest, &self.ends, work)? else {
            return Ok(None);
        };
        // the same without the rounds at its ends: further on, they are what is in the way
        let limit = if self.ends.iter().any(Option::is_some)
            && (self.most(body, tops, tightest, &[None, None], work)?)
                .is_some_and(|free| free > bound * (1.0 + 1e-6))
        {
            BendLimit::RoundedCorner
        } else {
            BendLimit::Room
        };
        Ok(Some((bound, limit)))
    }

    /// The largest size over `tightest` at which every bend of the rim has its corner between the rounds at `ends`.
    fn most(
        &self,
        body: &Brep,
        tops: &Tops,
        tightest: f64,
        ends: &[Option<Beside>; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<f64>, Halt> {
        let (mut lo, mut hi) = (tightest, self.big);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let fits = (self.outline.taken(ends, self.ask, mid, work))
                .and_then(|taken| all(body, &self.outline, tops, mid, taken, work));
            if settled(fits)?.is_some() {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok((lo > tightest).then_some(lo))
    }
}

/// What ends the sizes a rim's round has a corner for at a bend tighter than it
/// ([`crate::TraceError::TooTight`], row `PF11513`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BendLimit {
    /// The corner reaches the end of the rim's walls, a jump in the rim's curvature, another bend's
    /// corner, or the far side of the cap. A part rounded so exists; it is not built yet (row `PF11558`).
    Room,
    /// It reaches the round of another picked edge at the rim's end.
    RoundedCorner,
    /// The size is near a local bend radius, to a few thousandths: the round's edge on the cap would turn there
    /// too sharply for an edge and too gently for a corner.
    BendRadius,
    /// On the rim cut at the corner's contacts these are not found at the cuts again. It is cut once and no more.
    Unsettled,
}

impl Bend {
    /// The corner at which the rim comes back to its own start, where it does. As a rim of one round it is
    /// mitred there; cut beside its bends it stays so.
    fn turned_back(&self, body: &Brep) -> Option<(VertexId, FaceId)> {
        let o = &self.outline;
        let (one, two) = (o.pieces.first()?, o.pieces.last()?);
        let end = |p: &Piece, start: bool| {
            let [first, last] = body.edge(p.edge)?.ends();
            Some(if start == p.forward { first } else { last })
        };
        let v = end(one, true)?;
        (!o.closed && end(two, false)? == v).then_some((v, o.base))
    }

    fn new(
        body: &Brep,
        outline: &Arc<Outline>,
        peak: f64,
        small: f64,
        big: f64,
        work: &mut Work<'_>,
    ) -> Result<Self, Miss> {
        let wide = 0.15 * small.min(outline.total);
        let (_, off) = Near::read(outline, peak, wide, work)?;
        let peak = peak + off;
        let (near, _) = Near::read(outline, peak, wide, work)?;
        let near_small = near.small;
        let mut bend = Self {
            outline: Arc::clone(outline),
            big,
            small: near_small,
            s: [peak; 2],
            peak,
            near,
            table: vec![(0.0, [0.0; 2])],
            owed: None,
        };
        if near_small < body.resolution().approx().mm() {
            return Err(Miss::Nothing);
        }
        let end = core::f64::consts::FRAC_PI_2;
        let longest = end / STEPS as f64;
        let shortest = longest / f64::from(1_u32 << HALVES);
        let mut step = longest;
        while let Some(&(from, last)) = bend.table.last() {
            if from >= end {
                break;
            }
            let to = if from + 1.01 * step >= end {
                end
            } else {
                from + step
            };
            let guess = match bend.table.as_slice() {
                [.., (a0, x0), (a1, x1)] => toward(*x0, *x1, (to - a0) / (a1 - a0)),
                _ => [0.0; 2],
            };
            let next = settled(bend.follow(to, guess, last, work))?;
            if let Some(next) = next {
                bend.table.push((to, next));
                step = (2.0 * step).min(longest);
            } else {
                step *= 0.5;
                if step < shortest {
                    return Err(Miss::Nothing);
                }
            }
        }
        let [a, b] = some(bend.table.last())?.1;
        let s = [peak - a, peak + b];
        if outline.closed && a + b >= outline.total {
            return Err(Miss::Nothing);
        }
        // the circle of radius `m` lies in the outline at both its places all the way, which keeps the
        // faces regular: between two contacts the rim may bend again, but nowhere so tightly
        for &(a, [x, y]) in &bend.table {
            let m = big - (big - bend.small) * fmath::cos(a);
            let [one, two] = [outline.at(peak - x, work)?, outline.at(peak + y, work)?];
            if one.k.max(two.k) * m > 1.0 + 1e-9 {
                return Err(Miss::Nothing);
            }
        }
        // where the curvature jumps the round's surface does too, and no one face holds both
        let jumps = |j: &Joint| {
            let at = [j.at - outline.total, j.at, j.at + outline.total];
            j.jump * small > 1e-6 && at.iter().any(|x| s[0] < *x && *x < s[1])
        };
        work.pass(outline.joints.len())?;
        if outline.joints.iter().any(jumps) {
            return Err(Miss::Nothing);
        }
        // `P` strictly in the cap, and the wall under the bend
        let tol = body.resolution().approx().mm();
        let one = outline.at(s[0], work)?;
        let pole = one.p + one.n * big;
        let inside = crate::tight::on_face_within(
            body,
            outline.base,
            pole,
            tol,
            true,
            work.budget,
            work.stop,
        )?;
        bend.s = s;
        some((some(inside)? && outline.stands(body, s, big, work)?).then_some(bend))
    }

    /// The contacts at angle `a`, `guess` near them, where they lie on along the outline from `last` and the circle is
    /// still opening: past where the two sides stand parallel it grows no more, and one found there is
    /// another place's.
    fn follow(
        &self,
        a: f64,
        guess: [f64; 2],
        last: [f64; 2],
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], Miss> {
        let next = self.touching(a, guess, work)?;
        let on = (next.iter().zip(&guess).zip(&last)).all(|((next, guess), last)| {
            let (went, by) = (next - last, (guess - last).abs());
            went > 0.0 && (by == 0.0 || went < 1.5 * by)
        });
        if !on {
            return Err(Miss::Nothing);
        }
        let o = &self.outline;
        let [one, two] = [
            o.at(self.peak - next[0], work)?,
            o.at(self.peak + next[1], work)?,
        ];
        some(((one.n + two.n).length() > 0.05).then_some(next))
    }

    /// The ball's contacts at angle `a`, as lengths either way from the bend, `guess` near them.
    fn touching(&self, a: f64, guess: [f64; 2], work: &mut Work<'_>) -> Result<[f64; 2], Miss> {
        let half = fmath::sin(0.5 * a);
        let grow = (self.big - self.small) * 2.0 * half * half;
        if a <= 0.0 {
            return Ok([0.0; 2]);
        }
        if guess[0].max(guess[1]) < 0.6 * self.near.wide
            && let Some(found) = settled(self.near.touching(grow, work))?
        {
            return Ok(found);
        }
        (self.outline).touching(self.peak, self.small + grow, guess, work)
    }

    /// As [`Self::touching`], from the steps already followed.
    fn contacts(&self, a: f64, work: &mut Work<'_>) -> Result<[f64; 2], Miss> {
        let k = (self.table.partition_point(|t| t.0 <= a)).clamp(1, self.table.len().max(2) - 1);
        let (&(a0, one), &(a1, two)) = (some(self.table.get(k - 1))?, some(self.table.get(k))?);
        let u = ((a - a0) / (a1 - a0)).clamp(0.0, 1.0);
        self.touching(a, toward(one, two, u), work)
    }

    /// The vertex of the rim within `tol` of `s`, if any.
    fn vertex(
        &self,
        body: &Brep,
        s: f64,
        tol: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<VertexId>, Miss> {
        let p = self.outline.at(s, work)?.p;
        let ends = some(body.edge(some(self.outline.piece(s))?.edge))?.ends();
        Ok((ends.into_iter())
            .find(|&v| body.vertex(v).is_some_and(|v| v.point().distance(p) <= tol)))
    }

    /// The bridge over the bend, where the rim is cut at both contacts.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(crate) fn bridge(
        self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Bridged>, Halt> {
        settled(self.bridged(body, tol, &mut Work { budget, stop }))
    }

    fn bridged(self, body: &Brep, tol: f64, work: &mut Work<'_>) -> Result<Bridged, Miss> {
        let v0 = some(self.vertex(body, self.s[0], tol, work)?)?;
        let v1 = some(self.vertex(body, self.s[1], tol, work)?)?;
        let o = &self.outline;
        // the pieces whose middles lie between the contacts, in turn, and the two beside them
        work.pass(o.pieces.len())?;
        let mut mids: Vec<(f64, &Piece)> = o
            .pieces
            .iter()
            .filter_map(|p| {
                let m = p.from + 0.5 * p.length();
                let m = [m - o.total, m, m + o.total].into_iter().find(|m| {
                    (o.closed || *m == p.from + 0.5 * p.length())
                        && self.s[0] < *m
                        && *m < self.s[1]
                })?;
                Some((m, p))
            })
            .collect();
        mids.sort_by(|a, b| a.0.total_cmp(&b.0));
        let edges: Vec<EdgeId> = mids.iter().map(|m| m.1.edge).collect();
        let among: BTreeSet<EdgeId> = edges.iter().copied().collect();
        let step = 2.0 * tol;
        let flanks = [
            some(o.piece(self.s[0] - step))?.edge,
            some(o.piece(self.s[1] + step))?.edge,
        ];
        if edges.is_empty() || flanks.iter().any(|f| among.contains(f)) {
            return Err(Miss::Nothing);
        }
        // the rim's vertices between them, each with the walls' edge there if there is one
        let mut inner = Vec::new();
        for (_, p) in mids.iter().skip(1) {
            let [start, end] = some(body.edge(p.edge))?.ends();
            let v = if p.forward { start } else { end };
            let mut up = None;
            for e in some(body.vertex(v))?.edges().map(scx_brep::Edge::id) {
                work.pay(1)?;
                if !among.contains(&e) && up.replace(e).is_some() {
                    return Err(Miss::Nothing);
                }
            }
            inner.push((v, up));
        }
        let mut walls: Vec<FaceId> = mids.iter().map(|m| m.1.wall).collect();
        walls.sort_unstable();
        walls.dedup();
        let joints = mids
            .iter()
            .map(|m| m.0 - 0.5 * m.1.length())
            .skip(1)
            .collect();
        Ok(Bridged {
            base: o.base,
            edges,
            vertices: [v0, v1],
            flanks,
            inner,
            walls,
            joints,
            bend: self,
        })
    }
}

/// A bend whose rim is cut at both contacts, as the plan bridges it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bridged {
    pub(crate) base: FaceId,
    /// The rim between the contacts, in turn.
    pub(crate) edges: Vec<EdgeId>,
    pub(crate) vertices: [VertexId; 2],
    pub(crate) flanks: [EdgeId; 2],
    /// The vertices between `edges`, each with the walls' edge there.
    pub(crate) inner: Vec<(VertexId, Option<EdgeId>)>,
    pub(crate) walls: Vec<FaceId>,
    /// The outline's lengths at `inner`.
    joints: Vec<f64>,
    bend: Bend,
}

impl Bridged {
    /// The proof the body it is built on owes.
    pub(crate) const fn owed(&self) -> Option<Owed> {
        self.bend.owed
    }
}

/// A place on a rim where the round of a bend's corner ends and the body has no vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Uncut {
    pub(crate) edge: EdgeId,
    pub(crate) wall: FaceId,
    /// The round's radius.
    pub(crate) big: f64,
    /// The curve's parameter there.
    at: f64,
}

/// The contacts of `bends` at which `body`, whose rims they are read on, has no vertex.
fn uncut(body: &Brep, bends: &[Bend], work: &mut Work<'_>) -> Result<Vec<Uncut>, Miss> {
    let tol = body.resolution().approx().mm();
    let mut out = Vec::new();
    for b in bends {
        for s in b.s {
            if b.vertex(body, s, tol, work)?.is_none() {
                let (piece, at) = b.outline.place(s, work)?;
                out.push(Uncut {
                    edge: piece.edge,
                    wall: piece.wall,
                    big: b.big,
                    at,
                });
            }
        }
    }
    Ok(out)
}

/// A body with the rims that bend tighter than their round cut beside the bends.
#[derive(Debug)]
pub(crate) struct Cut {
    pub(crate) body: Brep,
    pub(crate) changes: Changes,
    /// The asks on it.
    pub(crate) asks: Vec<BlendAsk>,
    /// The new pieces of each edge cut, which keeps the first itself.
    pub(crate) made: BTreeMap<EdgeId, Vec<EdgeId>>,
    /// The vertices at which a rim turns back into itself, each with its cap ([`Bend::turned_back`]).
    pub(crate) turned_back: BTreeSet<(VertexId, FaceId)>,
    /// A contact not found at a cut when the bends are read again on the cut body: none is cut a second time.
    pub(crate) unsettled: Option<Uncut>,
}

impl Cut {
    /// `edge` and what was cut off it.
    pub(crate) fn pieces(&self, edge: EdgeId) -> impl Iterator<Item = EdgeId> + '_ {
        std::iter::once(edge).chain(self.made.get(&edge).into_iter().flatten().copied())
    }
}

/// `body` with the rim of each bend tighter than its round ([`bends`]) cut at its contacts, where no vertex is
/// there already, and `asks` on it; `None` where nothing is to be cut. The bends are read again on what is cut,
/// as the plan reads them.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn cut(
    body: &Brep,
    asks: &[BlendAsk],
    proofs: Proofs,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Cut>, Halt> {
    let found = bends(body, asks, proofs, budget, stop)?.bends;
    if found.is_empty() {
        return Ok(None);
    }
    let Some(mut cut) = settled(cut_at(body, asks, &found, doc, &mut Work { budget, stop }))?
    else {
        return Ok(None);
    };
    let again = bends(&cut.body, &cut.asks, proofs, budget, stop)?.bends;
    cut.unsettled = settled(uncut(&cut.body, &again, &mut Work { budget, stop }))?
        .and_then(|left| left.first().copied());
    Ok(Some(cut))
}

/// The uses on the outlines of the faces whose edges are split, those the splits made too: a split goes over every
/// use of each face beside its edge.
#[derive(Default)]
struct Outlines(BTreeMap<FaceId, u64>);

impl Outlines {
    /// Pays for `edge` of `body` split at `cuts` places, before it is.
    fn pay_split(
        &mut self,
        body: &Brep,
        edge: EdgeId,
        cuts: usize,
        work: &mut Work<'_>,
    ) -> Result<(), Halt> {
        // a seam's face is beside it twice and gains twice, and is gone over once
        let mut beside: BTreeMap<FaceId, u64> = BTreeMap::new();
        for fin in body.edge(edge).into_iter().flat_map(scx_brep::Edge::fins) {
            work.pay(1)?;
            *beside.entry(fin.face).or_default() += 1;
        }
        for (face, held) in beside {
            let uses = if let Some(&uses) = self.0.get(&face) {
                uses
            } else {
                let mut uses = 0;
                for l in body.face(face).into_iter().flat_map(scx_brep::Face::loops) {
                    work.pay(1)?;
                    uses += l.uses().len() as u64;
                }
                uses
            };
            work.pay(uses)?;
            self.0.insert(face, uses + held * cuts as u64);
        }
        Ok(())
    }
}

/// The edges of `draft`, which is `body` still, split at the places `at` in the order of their edges; the new
/// pieces of each.
fn split(
    body: &Brep,
    draft: &mut Draft,
    at: &[Uncut],
    work: &mut Work<'_>,
) -> Result<BTreeMap<EdgeId, Vec<EdgeId>>, Miss> {
    let mut made = BTreeMap::new();
    let mut outlines = Outlines::default();
    for run in at.chunk_by(|a, b| a.edge == b.edge) {
        work.pay(run.len() as u64)?;
        let edge = some(run.first())?.edge;
        outlines.pay_split(body, edge, run.len(), work)?;
        let ts: Vec<f64> = run.iter().map(|r| r.at).collect();
        let new = some(draft.split_edge_at(edge, &ts).ok())?;
        made.insert(edge, new.into_iter().map(|n| n.1).collect());
    }
    Ok(made)
}

/// [`cut`] at the contacts of `bends`.
fn cut_at(
    body: &Brep,
    asks: &[BlendAsk],
    bends: &[Bend],
    doc: Document,
    work: &mut Work<'_>,
) -> Result<Cut, Miss> {
    let mut at = uncut(body, bends, work)?;
    if at.is_empty() {
        return Err(Miss::Nothing);
    }
    at.sort_by(|a, b| a.edge.cmp(&b.edge).then(a.at.total_cmp(&b.at)));
    // the body is copied, and read whole when it is finished
    work.pay(body.edges().len() as u64)?;
    let mut draft = body.edit();
    let made = split(body, &mut draft, &at, work)?;
    let (cut, changes) = some(draft.finish(&doc).ok())?;
    let mut out = Cut {
        body: cut,
        changes,
        asks: Vec::with_capacity(asks.len()),
        made,
        turned_back: bends.iter().filter_map(|b| b.turned_back(body)).collect(),
        unsettled: None,
    };
    for a in asks {
        work.pass(a.edges.len())?;
        let edges = a.edges.iter().flat_map(|&e| out.pieces(e)).collect();
        out.asks.push(BlendAsk {
            edges,
            size: a.size.clone(),
            section: a.section,
        });
    }
    Ok(out)
}

/// The faces' parameters are graded, `x = scale sinh(p)`: close by a tight bend everything turns within about its
/// radius, and far from it hardly.
fn graded(x: f64, scale: f64) -> f64 {
    fmath::asinh(x / scale)
}

/// The place at `p` of [`graded`].
fn ungraded(p: f64, scale: f64) -> f64 {
    scale * fmath::sinh(p)
}

/// The ball of the bend at angle `a` of its contacts (module docs).
#[derive(Debug, Clone, Copy)]
struct Ball {
    centre: Point3,
    /// The unit directions to its contacts.
    to: [Vec3; 2],
    /// The unit direction midway, and the unit one square to it and to the centre's path.
    mid: Vec3,
    across: Vec3,
}

impl Bend {
    fn ball(&self, a: f64, work: &mut Work<'_>) -> Result<Ball, Miss> {
        let o = &self.outline;
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let m = self.big - (self.big - self.small) * cos;
        let [x, y] = self.contacts(a, work)?;
        let s = [self.peak - x, self.peak + y];
        let [one, two] = [o.at(s[0], work)?, o.at(s[1], work)?];
        // both sides give the centre: their middle
        let [c0, c1] =
            [one, two].map(|q| q.p + q.n * m + o.down * (self.big - (self.big - self.small) * sin));
        let centre = c0 + (c1 - c0) * 0.5;
        let to = [one, two].map(|q| q.n * -cos - o.down * sin);
        let mid = some((to[0] + to[1]).normalized())?.as_vec();
        // the centre's path: along the medial axis by the circle's growth, and up to the cap
        let axis = some((one.n + two.n).normalized())?.as_vec();
        let path = axis * (sin / axis.dot(one.n)) - o.down * cos;
        let across = some(path.normalized())?.as_vec().cross(mid);
        Ok(Ball {
            centre,
            to,
            mid,
            across,
        })
    }

    /// The angle within which the circle grows by about the bend's radius.
    fn early(&self) -> f64 {
        (2.0 * self.small / (self.big - self.small)).sqrt().min(1.0)
    }

    /// The parameters of the ball's way, [`graded`] by [`Self::early`].
    fn way(&self) -> Option<Extent1d> {
        Extent1d::new(0.0, graded(core::f64::consts::FRAC_PI_2, self.early()))
    }

    /// The ball's angle at `p` of its way.
    fn angle(&self, p: f64) -> f64 {
        ungraded(p, self.early()).clamp(0.0, core::f64::consts::FRAC_PI_2)
    }

    /// The balls at `count` even places of the way from the bend to the pole.
    fn balls(&self, count: usize, work: &mut Work<'_>) -> Result<Vec<Ball>, Miss> {
        let way = some(self.way())?;
        (0..count)
            .map(|k| self.ball(self.angle(way.max() * k as f64 / (count - 1) as f64), work))
            .collect()
    }
}

/// `count` even places over `over`, its ends exactly.
fn even(over: Extent1d, count: usize) -> Vec<f64> {
    let step = over.length() / (count - 1) as f64;
    let inner = (1..count - 1).map(|k| over.min() + step * k as f64);
    (std::iter::once(over.min()).chain(inner))
        .chain(std::iter::once(over.max()))
        .collect()
}

/// The middles between neighbours of `ts`.
fn between(ts: &[f64]) -> Vec<f64> {
    (ts.iter().zip(ts.iter().skip(1)))
        .map(|(a, b)| 0.5 * (a + b))
        .collect()
}

/// A place of a curve to fit, read at a parameter.
type Reads<'a> = dyn Fn(f64, &mut Work<'_>) -> Result<Point3, Miss> + 'a;

/// The spline of degree [`DEGREE`] through `data` at `ts`.
fn through(data: &[[f64; 3]], ts: &[f64], work: &mut Work<'_>) -> Result<Spline<3>, Miss> {
    // solved, then read between its points
    work.pay(1 + data.len() as u64 / 8)?;
    some(interpolate(data, ts, DEGREE, &End::Point, &End::Point).ok())
}

/// The curve of degree [`DEGREE`] through `read` over `over`, by points doubled until it is within `tol` of it
/// between them; nothing where it does not come so near.
fn fitted(
    read: &Reads<'_>,
    over: Extent1d,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<NurbsCurve<3>, Miss> {
    let mut count = 17;
    while count <= MOST {
        let ts = even(over, count);
        let mut data = Vec::with_capacity(count);
        for &t in &ts {
            data.push(read(t, work)?.to_array());
        }
        let c = some(through(&data, &ts, work)?.into_curve().ok())?;
        let held = Curve::Nurbs(Arc::new(c.clone()));
        let mut off = 0.0_f64;
        for t in between(&ts) {
            off = off.max(held.point(t).distance(read(t, work)?));
        }
        if off <= tol {
            return Ok(c);
        }
        count = 2 * count - 1;
    }
    Err(Miss::Nothing)
}

/// The surface whose rows across `u` are the circle's arc of control points `rows` at each place
/// of `over`, the middle one weighted `cos`.
fn swept(
    rows: [&Reads<'_>; 3],
    cos: f64,
    over: Extent1d,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<NurbsSurface<3>, Miss> {
    // one knot vector for the three: that of the finest, the others read again on its points
    let mut count = 0;
    for r in rows {
        count = count.max(fitted(r, over, tol, work)?.points().len());
    }
    let ts = even(over, count);
    let mut points = Vec::with_capacity(3 * count);
    let mut weights = Vec::with_capacity(3 * count);
    let mut knots = None;
    for (r, w) in rows.into_iter().zip([1.0, cos, 1.0]) {
        let data: Vec<[f64; 3]> = ts
            .iter()
            .map(|&t| r(t, work).map(Point3::to_array))
            .collect::<Result<_, _>>()?;
        let c = through(&data, &ts, work)?;
        points.extend_from_slice(c.points());
        weights.extend(std::iter::repeat_n(w, count));
        knots = Some(c.knot_vector().clone());
    }
    let made = || {
        NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?,
            knots?,
            Net::new(3, count, points).ok()?,
            Some(Net::new(3, count, weights).ok()?),
        )
        .ok()
    };
    some(made())
}

/// Solves bridge `b` over the faces `all`: each round beside the bend ended on its section at the
/// contact, and the corner's three faces (module docs), all at the bridge's first vertex, whose slots 0 and 1 are
/// the sections and 2 and 3 the ball's contact lines. Each rail must end within `reach` of its
/// section's end.
///
/// # Errors
///
/// [`CornerError`]: a rail apart from its section, a fit not had, the budget's and the stop's.
pub(crate) fn solve(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    b: &Bridged,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CornerFace>, CornerError> {
    let bend = &b.bend;
    let o = &bend.outline;
    let (big, small) = (bend.big, bend.small);
    let shape = || CornerError::Shape;
    let [first, _] = b.vertices;
    // a fit well within what an edge may stand off its faces
    let near = 0.01 * res.approx().mm();
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(shape)?;
    let quarter = bend.way().ok_or_else(shape)?;
    // perf: PF11513: the circles of a bend solved by Newton's steps, at up to MOST places a fit
    let work = &mut Work { budget, stop };
    let contact = |i: usize| {
        move |p: f64, work: &mut Work<'_>| -> Result<Point3, Miss> {
            let ball = bend.ball(bend.angle(p), work)?;
            Ok(ball.centre + *some(ball.to.get(i))? * small)
        }
    };
    let on = |curve: &Curve, over: Extent1d, s: &Surface, work: &mut Work<'_>| match fit_pcurve(
        curve,
        s,
        over,
        PcurveAim::within(res.approx().mm()),
        res,
        work.budget,
        work.stop,
    ) {
        Ok(fit) => Ok(fit.curve()),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Patch),
    };
    let mut lines = Vec::with_capacity(2);
    for i in 0..2 {
        let c = fitted(&contact(i), quarter, near, work)?;
        lines.push(Curve::Nurbs(Arc::new(c)));
    }
    // the ball's face: a pipe about its centre's path, past both contact lines
    let widest = bend
        .balls(65, work)?
        .iter()
        .map(|x| fmath::acos(x.mid.dot(x.to[0]).clamp(-1.0, 1.0)))
        .fold(0.0, f64::max);
    let half = 0.5 * (widest + (widest + 0.3).min(core::f64::consts::FRAC_PI_2));
    let (sin, cos) = (fmath::sin(half), fmath::cos(half));
    let row = |x: f64, y: f64| {
        move |p: f64, work: &mut Work<'_>| -> Result<Point3, Miss> {
            let q = bend.ball(bend.angle(p), work)?;
            Ok(q.centre + (q.mid * x + q.across * y) * small)
        }
    };
    let pipe = swept(
        [&row(cos, -sin), &row(1.0 / cos, 0.0), &row(cos, sin)],
        cos,
        quarter,
        near,
        work,
    )?;
    let pipe = Surface::Nurbs(Arc::new(pipe));
    let mut faces = Vec::with_capacity(3);
    let mut pipe_ribs = Vec::with_capacity(2);
    let mut beside = None;
    for (i, ((v, line), s)) in b.vertices.into_iter().zip(&lines).zip(bend.s).enumerate() {
        let at = corner::ends_at(all, v);
        let [x] = at.as_slice() else {
            return Err(CornerError::Faces);
        };
        // the round beside ends on its section at the contact
        let place = o.at(s, work)?;
        let foot = place.p + o.down * big;
        let pole = place.p + place.n * big;
        let f = corner::face_at(all, *x)?;
        let (surface, edge) = (f.surface.clone(), f.lead());
        let net = turn::net_of(f).is_ok();
        let square = o.normal.cross(place.n);
        for rail in &mut f.rails {
            let want = if rail.face == o.base { pole } else { foot };
            if matches!(rail.curve, Curve::Line(_)) {
                corner::trim_rail(body, &surface, rail, x.2, want, square, res, edge)?;
            } else if net {
                turn::trim_net_to(
                    body,
                    rail,
                    x.2,
                    want,
                    reach,
                    res,
                    edge,
                    work.budget,
                    work.stop,
                )?;
            } else {
                turn::trim_exact_to(
                    body,
                    &surface,
                    rail,
                    x.2,
                    want,
                    reach,
                    res,
                    edge,
                    work.budget,
                    work.stop,
                )?;
            }
        }
        let arc = section(foot, place.p, pole).ok_or_else(shape)?;
        let rib = if net {
            turn::rib_on_net(f, &arc, unit, res, work.budget, work.stop)?
        } else {
            corner::rib_on(f, &arc, unit, res)?
        };
        let there = f.rails.iter().find(|r| r.face == o.base).and_then(|r| {
            let t = if x.2 == 0 { r.over.min() } else { r.over.max() };
            surface.normal(r.on_blend.point(t), [Approach::Above; 2])
        });
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: first,
                slot: i,
                rib,
            };
        }
        // what is left of the round from the section to the ball's contact line
        let side = bend.side(i, near, work)?;
        let ribs = vec![
            (i, on(&arc, unit, &side, work)?),
            (2 + i, on(line, quarter, &side, work)?),
        ];
        pipe_ribs.push((2 + i, on(line, quarter, &pipe, work)?));
        // the wall takes the round's edge at depth `big`, a piece to a wall
        let (lo, hi) = if i == 0 {
            (s, bend.peak)
        } else {
            (bend.peak, s)
        };
        work.pass(b.joints.len()).map_err(Miss::Halted)?;
        let mut stops = vec![lo];
        stops.extend(b.joints.iter().filter(|j| lo < **j && **j < hi));
        stops.push(hi);
        let mut contacts = Vec::with_capacity(stops.len());
        for w in stops.windows(2) {
            let &[from, to] = w else { continue };
            // a joint at the bend itself leaves no piece between
            if to - from <= res.zone().mm() {
                continue;
            }
            let over = Extent1d::new(
                graded(from - bend.peak, small),
                graded(to - bend.peak, small),
            )
            .ok_or_else(shape)?;
            let piece = o.piece(0.5 * (from + to)).ok_or_else(shape)?;
            let wall = body.face(piece.wall).ok_or(CornerError::Faces)?.surface();
            let foot = |p: f64, work: &mut Work<'_>| {
                let s = (bend.peak + ungraded(p, small)).clamp(from, to);
                Ok(o.at(s, work)?.p + o.down * big)
            };
            let c = Curve::Nurbs(Arc::new(fitted(&foot, over, near, work)?));
            contacts.push(Contact {
                on_face_stands: Some(Length::from_mm(res.approx().mm())),
                face: piece.wall,
                on_corner: on(&c, over, &side, work)?,
                on_face: on(&c, over, wall, work)?,
                curve: c,
                over,
            });
        }
        if beside.is_none() {
            beside = Some((*x, there.ok_or_else(shape)?.as_vec()));
        }
        faces.push(CornerFace {
            vertex: first,
            surface: side,
            ribs,
            like: *x,
            sides: SidesFrom::Rib,
            contacts,
            seams: vec![Seam {
                slot: 2 + i,
                curve: line.clone(),
                over: quarter,
            }],
            pole: false,
        });
    }
    let (like, there) = beside.ok_or(CornerError::Faces)?;
    let here = pipe_ribs
        .first()
        .and_then(|(_, pc)| pipe.normal(pc.point(quarter.max()), [Approach::Above; 2]))
        .ok_or_else(shape)?;
    faces.push(CornerFace {
        vertex: first,
        surface: pipe,
        ribs: pipe_ribs,
        like,
        sides: SidesFrom::Like {
            alike: here.as_vec().dot(there) > 0.0,
        },
        contacts: Vec::new(),
        seams: Vec::new(),
        pole: false,
    });
    Ok(faces)
}

impl Bend {
    /// What is left of the round on side `i`: `u` its angle from the wall to the cap, `v` from a little before the
    /// section there to a little past the ball's contact line, both [`graded`]. No further: past that line the
    /// round turns over soon.
    fn side(&self, i: usize, near: f64, work: &mut Work<'_>) -> Result<Surface, Miss> {
        let o = &self.outline;
        let (s, ahead) = (*some(self.s.get(i))?, i == 1);
        // the round at length `x` from the bend, on this side
        let at = |x: f64, work: &mut Work<'_>| {
            o.at(if ahead { self.peak + x } else { self.peak - x }, work)
        };
        let whole = (s - self.peak).abs();
        // by how much the round opens there at angle `a`: 0 where it turns over
        let opens = |x: f64, a: f64, work: &mut Work<'_>| -> Result<f64, Miss> {
            Ok(1.0 - at(x, work)?.k * self.big * (1.0 - fmath::cos(a)))
        };
        let line = |a: f64, work: &mut Work<'_>| some(self.contacts(a, work)?.get(i).copied());
        let way = some(self.way())?;
        let regular = |before: f64, past: f64, work: &mut Work<'_>| -> Result<bool, Miss> {
            for k in 0..=16 {
                let a = self.angle(way.max() * f64::from(k) / 16.0);
                let x = line(a, work)?;
                if opens(x - past, a, work)? < 0.5 * opens(x, a, work)?
                    || opens(whole + before, a, work)? < 0.5 * opens(whole, a, work)?
                {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        // before the section no further than the rim runs on in one curve
        let mut before = (0.05 * whole).min(o.smooth(s, !ahead, work)?);
        let mut past = (0.05 * whole).min(0.5 * self.small);
        let mut tries = 0;
        while !regular(before, past, work)? {
            (before, past) = (0.5 * before, 0.5 * past);
            tries += 1;
            if tries > 16 {
                return Err(Miss::Nothing);
            }
        }
        let far = graded(whole + before, self.small);
        let read = |p: f64, ts: &[f64], work: &mut Work<'_>| -> Result<Vec<[f64; 3]>, Miss> {
            let a = self.angle(p);
            let (sin, cos) = (fmath::sin(a), fmath::cos(a));
            // `n`'s share, and down the wall
            let (inward, down) = (self.big * (1.0 - cos), o.down * (self.big * (1.0 - sin)));
            let to = graded(line(a, work)? - past, self.small);
            ts.iter()
                .map(|t| {
                    let x = ungraded(far + (to - far) * t, self.small).min(whole + before);
                    let q = at(x, work)?;
                    Ok((q.p + q.n * inward + down).to_array())
                })
                .collect()
        };
        patch(&read, way, near, work).map(|s| Surface::Nurbs(Arc::new(s)))
    }
}

/// The surface of degree [`DEGREE`] both ways through the rows `read` gives, at an angle over `wide` and places
/// from 0 to 1, by rows and places doubled until it is within `tol` of them between.
#[allow(clippy::type_complexity)]
fn patch(
    read: &dyn Fn(f64, &[f64], &mut Work<'_>) -> Result<Vec<[f64; 3]>, Miss>,
    wide: Extent1d,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<NurbsSurface<3>, Miss> {
    let unit = some(Extent1d::new(0.0, 1.0))?;
    let (mut rows, mut places) = (17, 17);
    while rows.max(places) <= 257 {
        let (us, vs) = (even(wide, rows), even(unit, places));
        let mut lines = Vec::with_capacity(rows);
        for &u in &us {
            lines.push(through(&read(u, &vs, work)?, &vs, work)?);
        }
        let mut columns = Vec::with_capacity(places);
        for j in 0..places {
            let data: Vec<[f64; 3]> = lines
                .iter()
                .map(|l| some(l.points().get(j).copied()))
                .collect::<Result<_, _>>()?;
            columns.push(through(&data, &us, work)?);
        }
        let mut points = Vec::with_capacity(rows * places);
        for i in 0..rows {
            for c in &columns {
                points.push(*some(c.points().get(i))?);
            }
        }
        work.pass(points.len())?;
        let made = some(
            NurbsSurface::new(
                some(columns.first())?.knot_vector().clone(),
                some(lines.first())?.knot_vector().clone(),
                some(Net::new(rows, places, points).ok())?,
                None,
            )
            .ok(),
        )?;
        let held = Surface::Nurbs(Arc::new(made.clone()));
        let off = |us: &[f64], vs: &[f64], work: &mut Work<'_>| -> Result<f64, Miss> {
            let mut off = 0.0_f64;
            for &u in us {
                for (q, &v) in read(u, vs, work)?.into_iter().zip(vs) {
                    off = off.max(
                        held.point(Point2::new(u, v))
                            .distance(Point3::from_array(q)),
                    );
                }
            }
            Ok(off)
        };
        let few = |ts: &[f64]| -> Vec<f64> {
            ts.iter().copied().step_by((ts.len() / 8).max(1)).collect()
        };
        let over_u = off(&between(&us), &few(&vs), work)? > tol;
        let over_v = off(&few(&us), &between(&vs), work)? > tol;
        if !over_u && !over_v {
            return Ok(made);
        }
        if over_u {
            rows = 2 * rows - 1;
        }
        if over_v {
            places = 2 * places - 1;
        }
    }
    Err(Miss::Nothing)
}

/// The quarter circle from `foot` on the wall to `pole` on the cap, about the corner across
/// from the rim's point `p`.
fn section(foot: Point3, p: Point3, pole: Point3) -> Option<Curve> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    NurbsCurve::new(
        knots,
        [foot, p, pole].map(Point3::to_array).to_vec(),
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .ok()
    .map(|c| Curve::Nurbs(Arc::new(c)))
}
