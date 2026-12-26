// Written for solidcorex. Apache-2.0.
//! The sharp line where one rolled round crosses itself (row `PF7108`).
//!
//! Where the ball's centre curve bends tighter than the ball along part of a run, the round
//! folds: an oval of its strip, between the two rails, lies inside other balls. The round's
//! outside is the strip less a wider oval, whose two halves are one curve in space: the
//! crease. It ends at two points where the two halves meet, and past them the round is
//! smooth.
//!
//! With `c(s)` the centre and `g(s, X) = |X - c(s)|^2 - r^2` (derivatives in `s`, `X` fixed) a
//! point of the round has `g = g' = 0`. A point of the crease has them at two stations
//! `m - d` and `m + d`; divided through by `d` those four conditions are ([`Centres::contact`])
//! the mean of `g` at the two stations, and the means between them of `g'`, of `g''`, and of
//! `g'''` weighted by `(1 - x^2) / 2`, each zero. They are smooth in `q = d^2`, and at `q = 0`
//! are the end's own conditions `g = g' = g'' = g''' / 3 = 0`, so the line is marched from
//! one end to the other through a system whose only solutions with equal stations are its ends.
//!
//! The face is cut in two along one line across it ([`cut`]): the ball's circle from one rail
//! to the crease's near end, the crease, and the ball's circle from its far end to the other
//! rail.
//!
//! **The ends.** At an end the ball's section stands still, so the written net's own fit
//! decides which way it faces there, and a cut to the end itself leaves a reversed speck of the
//! net beside it (row `PF7108`). The cut therefore stops short of the ends, where its images
//! part by a small known distance ([`opened`]), and each runs on along its own direction to
//! where the two meet, clear of the fold by two thirds of its depth ([`knots`]). What that
//! moves the edge off the two images is inside the bound recorded on it.
//!
//! **What is proved of the net**: that the crease's edge is within its recorded bound of both
//! images; from the net's own bounds over boxes, that each image rises from rail to rail
//! ([`risen`]), that the net's normal nowhere on a kept part turns a quarter from the way out of the
//! ball its centre's series gives there, that centre enclosed ([`one_facing`], [`Centres::held`]), and that a kept part beside each tip is
//! one to one ([`one_sheet`]). **What is sampled** (`Owed::BallsCover`): that the fold is one oval with
//! these two ends, that no ball covers a kept part, and that the removed part is covered
//! ([`exposed`]).

mod sampled;

use std::convert::Infallible;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Mark, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::matrix::Matrix;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, FeetNear, Section, Size, StationCache};
use scx_surface::{BlendSurface, Definition, Surface};

use crate::TraceError;
use crate::geom::GeomError;
use crate::trace::Run;

/// The stations the centre curve is read through: the least, and how many the crease's own
/// curve may take ([`Centres::resolved`]).
const NODES: usize = 48;
const MOST_NODES: usize = 384;
/// The tail of the centre's series, in ball radii, at which it is the curve ([`Centres::resolved`]).
const RESOLVED: f64 = 1e-8;
/// The turn, in radians of the series' last term, one set of [`GAUSS`]'s nodes is read over.
const PHASE: f64 = 16.0;
/// The stations marched to bracket them.
const MARCH: usize = 64;
/// The derivatives of the centre curve kept: the crease's own derivative reads the fifth.
const DERIVS: usize = 6;
/// The stations of each half of the fold's oval its ends are looked for between.
const OVAL: usize = 64;
/// The march's step, in ball radii.
const STEP: f64 = 0.05;
/// The most steps of a march.
const STEPS: usize = 4096;
/// The boxes each polynomial piece of the cut is read over.
const PARTS: u32 = 32;
/// Gauss's nodes and weights on `[-1, 1]`, eight of them (one half).
const GAUSS: [[f64; 2]; 4] = [
    [0.183_434_642_495_649_8, 0.362_683_783_378_362],
    [0.525_532_409_916_329, 0.313_706_645_877_887_3],
    [0.796_666_477_413_626_7, 0.222_381_034_453_374_5],
    [0.960_289_856_497_536_3, 0.101_228_536_290_376_3],
];

const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);
const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// Why a folded round is given no crease.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NoCrease {
    /// The centre curve is not had, or not one way along the run's chord.
    Centres,
    /// The fold's oval has not two ends, or reaches an end of the run.
    Ends,
    /// The march does not arrive at the other end.
    March,
    /// The crease is not within the tolerance of the net at both its images.
    Fit,
    /// The face is not one strip between two rails.
    Face,
    /// The net's bounds do not show a kept part one sheet facing one way.
    Turned,
    /// A ball covers a point of a kept part, or the removed part is not covered.
    Covered,
    /// The budget ran out, or the search was stopped.
    Halt(TraceError),
}

/// The stop's or the budget's end, as the trace names it.
fn halted(stop: &Stop) -> Result<(), NoCrease> {
    stop.check()
        .map_err(|_| NoCrease::Halt(TraceError::Stopped))
}

/// The ball's centre along a run, in its own parameter `s` (its reach along the run's chord),
/// with its derivatives.
#[derive(Debug)]
pub(crate) struct Centres {
    origin: Point3,
    along: Vec3,
    span: [f64; 2],
    radius: f64,
    /// The Chebyshev coefficients of each derivative over `span`.
    series: [Vec<Vec3>; DERIVS],
    /// Stations of the spine: `s`, the spine's `t` and the feet's parameters.
    stations: Vec<(f64, f64, [Point2; 2])>,
    /// The solved centre at each of them.
    marks: Vec<Ball>,
}

/// A point of the crease: where, its stations' middle and the square of half their distance.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Meet {
    at: Point3,
    m: f64,
    q: f64,
}

/// A ball of a run: its centre from the origin, and its radius.
#[derive(Debug, Clone, Copy)]
struct Ball {
    centre: Vec3,
    radius: f64,
}

/// Another round near a folded one: its balls in order, and points of it, foot to foot.
type Near = (Vec<Ball>, Vec<Vec3>);

/// A piece of a round written in several faces: its ball and the spine parameters it spans.
type Piece<'a> = (&'a Blend, [f64; 2]);

/// The stations of `blend` at [`MARCH`] equal steps of `[t0, t1]`, in order.
fn marched_stations(
    blend: &Blend,
    [t0, t1]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FeetNear>, NoCrease> {
    budget
        .charge(MARCH as u64)
        .map_err(|x| NoCrease::Halt(TraceError::Exhausted(x)))?;
    let at = |k: usize| t0 + (t1 - t0) * k as f64 / MARCH as f64;
    let mid = blend
        .station_in(at(MARCH / 2), &mut StationCache::new())
        .map_err(|_| NoCrease::Centres)?
        .near();
    let mut read = vec![mid];
    for up in [true, false] {
        let mut seed = mid.uv;
        for i in 1..=MARCH / 2 {
            halted(stop)?;
            let k = if up { MARCH / 2 + i } else { MARCH / 2 - i };
            let s = blend
                .feet_settled_from(at(k), seed)
                .map_err(|_| NoCrease::Centres)?;
            seed = s.uv;
            read.push(s);
        }
    }
    read.sort_by(|a, b| a.t.total_cmp(&b.t));
    Ok(read)
}

/// How far outside the balls of `marks`, a run's in order, the point `x` stands (below zero:
/// how deep inside one): the least at the marks, and between the neighbours of each local
/// least a ball could reach past, on the quartic through the five marks about it.
///
/// Sampled: a least that two neighbouring marks do not show is not seen (`Owed::BallsCover`).
// perf: the quartic is read only beside a ball that comes near
fn outside(marks: &[Ball], x: Vec3) -> f64 {
    let off = |m: &Ball| (x - m.centre).length() - m.radius;
    let read: Vec<f64> = marks.iter().map(off).collect();
    let mut least = f64::INFINITY;
    for (k, &g) in read.iter().enumerate() {
        let before = k.checked_sub(1);
        if before.and_then(|i| read.get(i)).is_some_and(|b| *b < g)
            || read.get(k + 1).is_some_and(|a| *a < g)
        {
            continue;
        }
        least = least.min(g);
        let first = k.saturating_sub(2).min(marks.len().saturating_sub(5));
        let Some(near) = marks.get(first..first + 5) else {
            continue;
        };
        let step = near
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some((b.centre - a.centre).length()),
                _ => None,
            })
            .fold(0.0, f64::max);
        if g > step {
            continue;
        }
        let y = (k - first) as f64;
        let between = [(y - 1.0).max(0.0), (y + 1.0).min(4.0)];
        least = least.min(closed_on(between, |y| off(&through(near, y))));
    }
    least
}

/// The ball at `y` on the polynomial through `near`, one a unit from `0`.
fn through(near: &[Ball], y: f64) -> Ball {
    let mut out = Ball {
        centre: ZERO,
        radius: 0.0,
    };
    for (i, m) in near.iter().enumerate() {
        let w = (0..near.len())
            .filter(|j| *j != i)
            .map(|j| (y - j as f64) / (i as f64 - j as f64))
            .product::<f64>();
        out.centre += m.centre * w;
        out.radius += m.radius * w;
    }
    out
}

/// The crease as marched: its points and their directions in `(X, m, q)`, end to end.
type March = Vec<(Meet, [f64; 5])>;

impl Centres {
    /// The centre curve of `blend`'s ball of `radius` over the spine parameters `over`, read
    /// through [`NODES`] stations.
    pub(crate) fn of(
        blend: &Blend,
        over: [f64; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NoCrease> {
        let mut found = Self::marked(blend, over, radius, budget, stop)?;
        found.read_through(blend, NODES, budget, stop)?;
        Ok(found)
    }

    /// The same, through as many stations as the curve needs (row `PF8731`): doubled until its
    /// series ends under [`RESOLVED`]. Near the largest ball that stands at a corner the centre
    /// bends ever more sharply there, and the crease is read from its derivatives.
    ///
    /// # Errors
    ///
    /// [`NoCrease::Centres`] too where [`MOST_NODES`] do not resolve it.
    // perf: each doubling solves its stations anew, on a sharply bent centre only
    pub(crate) fn resolved(
        blend: &Blend,
        over: [f64; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NoCrease> {
        let mut found = Self::marked(blend, over, radius, budget, stop)?;
        let mut nodes = NODES;
        while found.read_through(blend, nodes, budget, stop)? > RESOLVED * radius {
            nodes *= 2;
            if nodes > MOST_NODES {
                return Err(NoCrease::Centres);
            }
        }
        Ok(found)
    }

    /// The marched stations of the curve, its series not read yet.
    fn marked(
        blend: &Blend,
        [t0, t1]: [f64; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NoCrease> {
        let read: Vec<_> = marched_stations(blend, [t0, t1], budget, stop)?
            .into_iter()
            .map(|s| (s.t, s.centre, s.uv))
            .collect();
        let (first, last) = (
            read.first().ok_or(NoCrease::Centres)?.1,
            read.last().ok_or(NoCrease::Centres)?.1,
        );
        let along = (last - first)
            .normalized()
            .ok_or(NoCrease::Centres)?
            .as_vec();
        let stations: Vec<_> = read
            .iter()
            .map(|&(t, c, uv)| ((c - first).dot(along), t, uv))
            .collect();
        if !stations.is_sorted_by(|a, b| a.0 < b.0) {
            return Err(NoCrease::Centres);
        }
        let span = [
            stations.first().ok_or(NoCrease::Centres)?.0,
            stations.last().ok_or(NoCrease::Centres)?.0,
        ];
        let marks = read
            .iter()
            .map(|r| Ball {
                centre: r.1 - ORIGIN,
                radius,
            })
            .collect();
        Ok(Self {
            origin: first,
            along,
            span,
            radius,
            series: Default::default(),
            stations,
            marks,
        })
    }

    /// The series of the curve and its derivatives, read through `count` stations: the size of
    /// its last quarter.
    fn read_through(
        &mut self,
        blend: &Blend,
        count: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, NoCrease> {
        budget
            .charge(8 * count as u64)
            .map_err(|x| NoCrease::Halt(TraceError::Exhausted(x)))?;
        let span = self.span;
        let mut nodes = Vec::with_capacity(count);
        for j in 0..count {
            halted(stop)?;
            let x = fmath::cos(PI * (j as f64 + 0.5) / count as f64);
            let s = 0.5 * (span[0] + span[1]) + 0.5 * (span[1] - span[0]) * x;
            nodes.push(self.station(blend, s).ok_or(NoCrease::Centres)?.1 - ORIGIN);
        }
        let mut series: Vec<Vec3> = (0..count)
            .map(|k| {
                let sum = nodes.iter().enumerate().fold(ZERO, |a, (j, c)| {
                    a + *c * fmath::cos(PI * k as f64 * (j as f64 + 0.5) / count as f64)
                });
                sum * (if k == 0 { 1.0 } else { 2.0 } / count as f64)
            })
            .collect();
        // the coefficients past the solves' rounding only roughen the high derivatives: what the
        // last quarter still holds is that rounding, and the series ends where it is reached
        let floor = series
            .iter()
            .skip(count - count / 4)
            .fold(0.0_f64, |a, c| a.max(c.length()));
        let kept = series
            .iter()
            .rposition(|c| c.length() > 4.0 * floor)
            .map_or(1, |k| k + 1);
        series.truncate(kept.max(DERIVS + 1));
        for slot in &mut self.series {
            let next = differentiated(&series, 2.0 / (span[1] - span[0]));
            *slot = core::mem::replace(&mut series, next);
        }
        Ok(floor)
    }

    /// Whether the edge's normal planes meet before the centre at a marched station
    /// (`Tracer::folds`, its formula): the march of the rails stops there.
    fn planes_meet(&self, blend: &Blend) -> bool {
        self.stations.iter().any(|&(s, t, _)| {
            let j = blend.spine().jet::<2>(t, Approach::Above);
            let [d1, d2] = j.d;
            let [c, ..] = self.at(s);
            let g = d1.length_squared() - (ORIGIN + c - j.point).dot(d2);
            g.is_nan() || g <= 0.0
        })
    }

    /// The spine's parameter, the centre and the rate `dt/ds` where the centre is at `s`.
    fn station(&self, blend: &Blend, s: f64) -> Option<(f64, Point3, f64)> {
        let i = self
            .stations
            .partition_point(|p| p.0 < s)
            .clamp(1, self.stations.len() - 1);
        let (&(mut s0, mut t0, uv), &(mut s1, mut t1, _)) =
            (self.stations.get(i - 1)?, self.stations.get(i)?);
        let rate = (t1 - t0) / (s1 - s0);
        let mut seed = uv;
        let mut best: Option<(f64, f64, Point3)> = None;
        for _ in 0..24 {
            let t = t0 + (s - s0) * (t1 - t0) / (s1 - s0);
            let n = blend.feet_settled_from(t, seed).ok()?;
            seed = n.uv;
            let got = (n.centre - self.origin).dot(self.along);
            let off = (got - s).abs();
            if best.is_some_and(|b| b.0 <= off) {
                break;
            }
            best = Some((off, t, n.centre));
            // the secant through the new station and the nearer of the two kept
            if (s0 - s).abs() > (s1 - s).abs() {
                (s0, t0) = (got, t);
            } else {
                (s1, t1) = (got, t);
            }
            if off == 0.0 || s0 == s1 {
                break;
            }
        }
        let (_, t, c) = best?;
        // the rate, from stations a hundredth of the marched ones' spacing either side
        let h = 1e-2 * (self.span[1] - self.span[0]) / MARCH as f64 * rate;
        let a = blend.feet_settled_from(t - h, seed).ok()?;
        let b = blend.feet_settled_from(t + h, seed).ok()?;
        Some((t, c, 2.0 * h / (b.centre - a.centre).dot(self.along)))
    }

    /// The centre, from the origin, and its derivatives at `s`.
    fn at(&self, s: f64) -> [Vec3; DERIVS] {
        let [a, b] = self.span;
        let x = (2.0 * s - a - b) / (b - a);
        self.series.each_ref().map(|c| clenshaw(c, x))
    }

    /// `g` and its derivatives at `s` for the point `x`, with the centre's.
    fn g(&self, s: f64, x: Vec3) -> ([Vec3; DERIVS], [f64; DERIVS]) {
        let c = self.at(s);
        let [c0, c1, c2, c3, c4, c5] = c;
        let u = x - c0;
        let r = self.radius;
        (
            c,
            [
                u.dot(u) - r * r,
                -2.0 * u.dot(c1),
                2.0 * (c1.dot(c1) - u.dot(c2)),
                2.0 * (3.0 * c1.dot(c2) - u.dot(c3)),
                2.0 * (3.0 * c2.dot(c2) + 4.0 * c1.dot(c3) - u.dot(c4)),
                2.0 * (10.0 * c2.dot(c3) + 5.0 * c1.dot(c4) - u.dot(c5)),
            ],
        )
    }

    /// The four contact conditions at `z` and their derivatives in `(X, m, q)` (module docs).
    /// `None` where its stations are farther apart than the whole curve: a step of the solve gone
    /// astray, of which no crease is read. With it the parts below are at most
    /// `4 * MOST_NODES / (2 * PHASE)`, 48.
    fn contact(&self, z: &Meet) -> Option<([f64; 4], [[f64; 5]; 4])> {
        let d = z.q.max(0.0).sqrt();
        let span = self.span[1] - self.span[0];
        if 2.0 * d > span {
            return None;
        }
        let x = z.at - ORIGIN;
        // the means between the stations, in as many parts as the series turns there: one set of
        // nodes over a whole wide crease misses a sharp bend between them (row `PF8731`)
        let [c, ..] = &self.series;
        let turns = c.len() as f64 * 4.0 * d / span;
        let parts = (turns / PHASE).ceil().max(1.0) as u32;
        let each = 1.0 / f64::from(parts);
        let mut h = [0.0; 4];
        let mut j = [[0.0; 5]; 4];
        let mut add = |i: usize, w: f64, v: f64, dx: Vec3, dm: f64, dq: f64| {
            if let (Some(h), Some(j)) = (h.get_mut(i), j.get_mut(i)) {
                *h += w * v;
                for (slot, by) in j.iter_mut().zip([dx.x, dx.y, dx.z, dm, dq]) {
                    *slot += w * by;
                }
            }
        };
        for side in [-1.0, 1.0] {
            let ([c0, ..], [g0, g1, ..]) = self.g(z.m + side * d, x);
            add(0, 0.5, g0, (x - c0) * 2.0, g1, 0.0);
            for ([a, w], k) in GAUSS.iter().flat_map(|g| (0..parts).map(move |k| (g, k))) {
                let (a, w) = ((f64::from(2 * k + 1) + side * a) * each - 1.0, w * each);
                let ([_, c1, c2, c3, ..], [_, g1, g2, g3, g4, g5]) = self.g(z.m + a * d, x);
                let b = 1.0 - a * a;
                add(0, 0.25 * w, 0.0, ZERO, 0.0, g2);
                add(1, 0.5 * w, g1, c1 * -2.0, g2, 0.25 * b * g3);
                add(2, 0.5 * w, g2, c2 * -2.0, g3, 0.25 * b * g4);
                add(3, 0.25 * w * b, g3, c3 * -2.0, g4, 0.125 * b * g5);
            }
        }
        Some((h, j))
    }

    /// The angle from the centre curve's bend, either way, at which the round at `s` stops
    /// moving forward, with the frame it is read in; `None` where it does not fold there.
    fn fold(&self, s: f64) -> Option<(f64, Vec3, Vec3)> {
        let [_, c1, c2, ..] = self.at(s);
        let t = c1.normalized()?.as_vec();
        let e = (c2 - t * c2.dot(t)).normalized()?.as_vec();
        let x = c1.dot(c1) / (self.radius * c2.dot(e));
        (x < 1.0 && x > 0.0).then(|| (fmath::acos(x), e, t.cross(e)))
    }

    /// Whether the round folds at one of the steps [`Self::ends`] looks at.
    fn folds(&self) -> bool {
        let [a, b] = self.span;
        let n = 16 * OVAL;
        (0..=n).any(|k| self.fold(a + (b - a) * k as f64 / n as f64).is_some())
    }

    /// The fold's two ends: the zeros of `g'''` round the oval where `g'' = 0`, each with
    /// `g'''' > 0`.
    pub(crate) fn ends(&self) -> Result<[Meet; 2], NoCrease> {
        let [a, b] = self.span;
        let n = 16 * OVAL;
        let at = |k: usize| a + (b - a) * k as f64 / n as f64;
        let folded: Vec<usize> = (0..=n).filter(|&k| self.fold(at(k)).is_some()).collect();
        let (Some(&k0), Some(&k1)) = (folded.first(), folded.last()) else {
            return Err(NoCrease::Ends);
        };
        if k0 == 0 || k1 == n || folded.len() != k1 - k0 + 1 {
            return Err(NoCrease::Ends);
        }
        let edge = |mut out: f64, mut inn: f64| {
            for _ in 0..60 {
                let m = 0.5 * (out + inn);
                if self.fold(m).is_some() {
                    inn = m;
                } else {
                    out = m;
                }
            }
            inn
        };
        let (lo, hi) = (edge(at(k0 - 1), at(k0)), edge(at(k1 + 1), at(k1)));
        // round the oval: up one half and down the other
        let round = |x: f64| -> Option<(f64, f64, f64, Vec3)> {
            let s = 0.5 * (lo + hi) - 0.5 * (hi - lo) * fmath::cos(x);
            let s = s.clamp(lo, hi);
            let (th, e, f) = self.fold(s)?;
            let th = if x % (2.0 * PI) <= PI { th } else { -th };
            let [c, ..] = self.at(s);
            let p = c + (e * fmath::cos(th) + f * fmath::sin(th)) * self.radius;
            let (_, [_, _, _, g3, g4, _]) = self.g(s, p);
            Some((s, g3, g4, p))
        };
        let x = |k: usize| PI * (k as f64 + 0.5) / OVAL as f64;
        let mut found = Vec::new();
        for k in 0..2 * OVAL {
            let (mut x0, mut x1) = (x(k), x(k + 1));
            let (Some(g0), Some(g1)) = (round(x0), round(x1)) else {
                return Err(NoCrease::Ends);
            };
            let up = g0.1 > 0.0;
            if up == (g1.1 > 0.0) {
                continue;
            }
            for _ in 0..60 {
                let m = 0.5 * (x0 + x1);
                if round(m).is_some_and(|g| (g.1 > 0.0) == up) {
                    x0 = m;
                } else {
                    x1 = m;
                }
            }
            let (s, _, g4, p) = round(x0).ok_or(NoCrease::Ends)?;
            if g4.is_nan() || g4 <= 0.0 {
                return Err(NoCrease::Ends);
            }
            found.push(Meet {
                at: ORIGIN + p,
                m: s,
                q: 0.0,
            });
        }
        <[Meet; 2]>::try_from(found).map_err(|_| NoCrease::Ends)
    }

    /// The scale of `(X, m, q)` the march steps in.
    fn scale(&self) -> [f64; 5] {
        let r = self.radius;
        [r, r, r, r, r * r]
    }

    /// The direction of the line at `z`, unit in the march's scale, on the side of `like`.
    fn heading(&self, z: &Meet, like: &[f64; 5]) -> Option<[f64; 5]> {
        let (_, j) = self.contact(z)?;
        let v = self.solved(&j, like, [0.0; 4], 1.0)?;
        let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        Some(v.map(|x| x / n))
    }

    /// `x` with `J S x = b` and `row . x = c`, `S` the march's scale.
    fn solved(&self, j: &[[f64; 5]; 4], row: &[f64; 5], b: [f64; 4], c: f64) -> Option<[f64; 5]> {
        let mut m = Vec::with_capacity(25);
        let mut rhs = Vec::with_capacity(5);
        for (r, b) in j.iter().zip(b) {
            let r: Vec<f64> = r.iter().zip(self.scale()).map(|(a, s)| a * s).collect();
            // each condition by its own size
            let big = r.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
            m.extend(r.iter().map(|x| x / big));
            rhs.push(b / big);
        }
        m.extend(row);
        rhs.push(c);
        let x = Matrix::from_row_major(5, 5, m)
            .ok()?
            .solve_linear_system(&rhs)
            .ok()?
            .x;
        let x = <[f64; 5]>::try_from(x).ok()?;
        x.iter().all(|x| x.is_finite()).then_some(x)
    }

    /// `z` put on the line, in the plane through it square to `row` (in the march's scale).
    fn corrected(&self, mut z: Meet, row: &[f64; 5]) -> Option<Meet> {
        let mut last = f64::INFINITY;
        for _ in 0..20 {
            let (h, j) = self.contact(&z)?;
            let x = self.solved(&j, row, h.map(|h| -h), 0.0)?;
            z = self.moved(&z, &x, 1.0);
            let by = x.iter().map(|x| x * x).sum::<f64>().sqrt();
            // to the rounding of the system: the step no longer falls
            if by >= last {
                return (by < 1e-9).then_some(z);
            }
            last = by;
        }
        // solved too where the rounding, a few parts in 1e16, still fell at the last step
        (last < 1e-9).then_some(z)
    }

    fn moved(&self, z: &Meet, by: &[f64; 5], h: f64) -> Meet {
        let r = self.radius * h;
        let [x, y, w, m, q] = *by;
        Meet {
            at: z.at + Vec3::new(x, y, w) * r,
            m: z.m + m * r,
            q: z.q + q * r * self.radius,
        }
    }

    /// The line from `from` to `to`, its two ends (module docs).
    pub(crate) fn marched(&self, [from, to]: [Meet; 2], stop: &Stop) -> Result<March, NoCrease> {
        let off = |z: &Meet| (to.at - z.at).length() / self.radius;
        let mut dir = self
            .heading(&from, &[0.0, 0.0, 0.0, 0.0, 1.0])
            .ok_or(NoCrease::March)?;
        let mut out = vec![(from, dir)];
        let mut z = from;
        for _ in 0..STEPS {
            halted(stop)?;
            let ahead = self.moved(&z, &dir, STEP);
            let next = if ahead.q > 0.0 {
                Some(self.corrected(ahead, &dir).ok_or(NoCrease::March)?).filter(|n| n.q > 0.0)
            } else {
                None
            };
            let Some(next) = next else {
                // the step passes an end: solved onto it with the stations equal, it must be
                // the other one found on the oval
                let [.., dq] = dir;
                let h = -z.q / (dq * self.radius * self.radius);
                let mut end = self.moved(&z, &dir, h);
                end.q = 0.0;
                let end = self
                    .corrected(end, &[0.0, 0.0, 0.0, 0.0, 1.0])
                    .ok_or(NoCrease::March)?;
                if !(off(&end) < 1e-6 && out.len() > 1) {
                    return Err(NoCrease::March);
                }
                let last = self.heading(&to, &dir).ok_or(NoCrease::March)?;
                out.push((to, last));
                return Ok(out);
            };
            dir = self.heading(&next, &dir).ok_or(NoCrease::March)?;
            z = next;
            out.push((z, dir));
        }
        Err(NoCrease::March)
    }
}

impl Centres {
    /// The least of `f` over the stations in `[a, b]`: read at the marched ones' spacing, each
    /// local least (an end's too) then closed on by golden section between its neighbours.
    ///
    /// Sampled: a least that two neighbouring stations do not show is not seen
    /// (`Owed::BallsCover`).
    fn least(&self, [a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
        if a >= b {
            return f64::INFINITY;
        }
        let n = ((b - a) / (self.span[1] - self.span[0]) * MARCH as f64)
            .ceil()
            .max(4.0) as usize;
        let at = |k: usize| a + (b - a) * k as f64 / n as f64;
        let read: Vec<f64> = (0..=n).map(|k| f(at(k))).collect();
        let mut least = f64::INFINITY;
        for (k, &g) in read.iter().enumerate() {
            let before = k.checked_sub(1);
            if before.and_then(|i| read.get(i)).is_some_and(|b| *b < g)
                || read.get(k + 1).is_some_and(|a| *a < g)
            {
                continue;
            }
            least = least.min(g);
            let (lo, hi) = (at(before.unwrap_or(k)), at((k + 1).min(n)));
            least = least.min(closed_on([lo, hi], &f));
        }
        least
    }

    /// `g` alone at `s` for the point `x`.
    fn off(&self, s: f64, x: Vec3) -> f64 {
        let [a, b] = self.span;
        let [c, ..] = &self.series;
        let u = x - clenshaw(c, (2.0 * s - a - b) / (b - a));
        u.dot(u) - self.radius * self.radius
    }

    /// The least over the run of `g(u, X) / (u - s)^2` for a point `x` the ball at `s`
    /// touches: above zero, no other ball of the run covers `x`. Within three marched steps of
    /// `s` it is the mean of `g''` between weighted by `1 - y` (no difference of near values).
    fn clear_of(&self, x: Vec3, s: f64) -> f64 {
        let [a, b] = self.span;
        let by = 3.0 * (b - a) / MARCH as f64;
        let near = (0..=12)
            .map(|k| s + by * (f64::from(k) / 6.0 - 1.0))
            .filter(|u| (a..=b).contains(u))
            .map(|u| self.curl(x, s, u))
            .fold(f64::INFINITY, f64::min);
        let r = self.radius;
        self.stations
            .iter()
            .zip(&self.marks)
            .filter(|((u, ..), _)| (u - s).abs() > by)
            .map(|((u, ..), c)| ((x - c.centre).length_squared() - r * r) / ((u - s) * (u - s)))
            .fold(near, f64::min)
    }

    /// The least over the run of `g(u, X) / ((u - a)^2 (u - b)^2)` for the crease's point `z`, `a`
    /// and `b` its two stations: above zero, no other ball of the run covers it. Within a marched
    /// step of the nearer station, and no farther than the middle, `g` over that station's square
    /// is the mean of `g''` between weighted by `1 - y` (no difference of near values).
    ///
    /// The quotient itself, not the sign of the fourth derivative over the stretch: a centre that bends
    /// sharply between the two stations has a fourth derivative below zero there with no ball
    /// nearer (row `PF8731`).
    fn clear_of_both(&self, z: &Meet) -> f64 {
        let x = z.at - ORIGIN;
        let [lo, hi] = self.span;
        let d = z.q.max(0.0).sqrt();
        let step = (hi - lo) / MARCH as f64;
        let mut least = f64::INFINITY;
        for side in [-1.0, 1.0] {
            let (s, other) = (z.m + side * d, z.m - side * d);
            let inward = step.min(d);
            for k in 0..=12 {
                let by = f64::from(k) / 6.0 - 1.0;
                let u = s + side * by * if by < 0.0 { inward } else { step };
                if (lo..=hi).contains(&u) {
                    least = least.min(self.curl(x, s, u) / ((u - other) * (u - other)));
                }
            }
            let over = |u: f64| {
                let by = (u - s) * (u - other);
                self.off(u, x) / (by * by)
            };
            let (inner, outer) = (s - side * inward, s + side * step);
            let parts = if side > 0.0 {
                [[z.m, inner], [outer, hi]]
            } else {
                [[inner, z.m], [lo, outer]]
            };
            for part in parts {
                least = least.min(self.least(part, over));
            }
        }
        least
    }

    /// `g(u, X) / (u - s)^2` for a point `x` the ball at `s` touches: the mean of `g''` between,
    /// weighted by `1 - y`.
    fn curl(&self, x: Vec3, s: f64, u: f64) -> f64 {
        GAUSS
            .iter()
            .flat_map(|[y, w]| [[0.5 - 0.5 * y, 0.5 * w], [0.5 + 0.5 * y, 0.5 * w]])
            .map(|[y, w]| {
                let (_, [_, _, g2, ..]) = self.g(s + y * (u - s), x);
                w * (1.0 - y) * g2
            })
            .sum()
    }

    /// The reach of the ball solved at the spine's `t`.
    fn reach_solved(&self, blend: &Blend, t: f64) -> Option<f64> {
        let seed = self
            .stations
            .iter()
            .min_by(|a, b| (a.1 - t).abs().total_cmp(&(b.1 - t).abs()))?
            .2;
        let c = blend.feet_settled_from(t, seed).ok()?.centre;
        Some((c - self.origin).dot(self.along))
    }

    /// The point of the ball at `s` nearest `x`.
    fn on_ball(&self, s: f64, x: Vec3) -> Option<Vec3> {
        let [c, c1, ..] = self.at(s);
        let along = c1.normalized()?.as_vec();
        let u = x - c;
        let n = (u - along * u.dot(along)).normalized()?.as_vec();
        Some(c + n * self.radius)
    }
}

/// What the balls of a pass leave of a round cut along its crease.
#[derive(Debug)]
struct Exposed {
    /// The least of [`Centres::clear_of`] over the kept parts' points: above zero.
    kept: f64,
    /// The least of [`Centres::clear_of_both`] over the crease's: above zero.
    crease: f64,
    /// The greatest over the removed part's points of the least `g`: below zero, each is
    /// inside another ball of the run.
    removed: f64,
    /// The least `g` of the kept parts' points in any other run's balls, in mm deep.
    others: f64,
    /// The least `g` of the other rounds' points in this run's, in mm deep.
    inside: f64,
}

impl Exposed {
    /// Whether the cut round is the balls' outside: a kept point no ball of its own run
    /// covers, the crease's both contacts apart from every other ball, each removed point
    /// inside one, and no other run's ball deeper over the kept parts, or this one's over
    /// theirs, than `tol`, the runs' joints sharing a ball.
    fn holds(&self, tol: f64) -> bool {
        self.kept > 0.0
            && self.crease > 0.0
            && self.removed < 0.0
            && self.others >= -tol
            && self.inside >= -tol
    }
}

/// Reads the balls of `centres`' run and of `others` against the round `net` cut at `images`.
fn exposed(
    (centres, blend): (&Centres, &Blend),
    (net, turn): (&NurbsSurface<3>, f64),
    [u0, u1]: [f64; 2],
    rails: Extent1d,
    (images, over): ([&Curve2; 2], Extent1d),
    line: &March,
    others: &[Near],
) -> Option<Exposed> {
    let of = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let mut out = Exposed {
        kept: f64::INFINITY,
        crease: f64::INFINITY,
        removed: f64::NEG_INFINITY,
        others: f64::INFINITY,
        inside: f64::INFINITY,
    };
    // the stations the crease's images take at `v`: the removed part lies between them
    let [low, high] = if turn > 0.0 {
        images
    } else {
        [images[1], images[0]]
    };
    let (v0, v1) = (low.point(over.min()).y, low.point(over.max()).y);
    let at = |c: &Curve2, v: f64| {
        let (mut lo, mut hi) = (over.min(), over.max());
        for _ in 0..50 {
            let m = 0.5 * (lo + hi);
            if c.point(m).y < v { lo = m } else { hi = m }
        }
        c.point(0.5 * (lo + hi)).x
    };
    let columns = (0..=48)
        .map(|i| {
            let u = u0 + (u1 - u0) * f64::from(i) / 48.0;
            Some((u, centres.reach_solved(blend, u * turn)?))
        })
        .collect::<Option<Vec<_>>>()?;
    let mut points = Vec::new();
    for k in 0..=32 {
        let v = rails.min() + rails.length() * f64::from(k) / 32.0;
        let gap = (v0 < v && v < v1).then(|| (at(low, v), at(high, v)));
        for &(u, s) in &columns {
            let x = of(net.jet::<1>([u, v], [Approach::Above; 2]).ok()?.point());
            let x = centres.on_ball(s, x)?;
            if gap.is_some_and(|(a, b)| a < u && u < b) {
                out.removed = out.removed.max(outside(&centres.marks, x));
            } else {
                out.kept = out.kept.min(centres.clear_of(x, s));
                points.push(x);
            }
        }
    }
    for (z, _) in line {
        out.crease = out.crease.min(centres.clear_of_both(z));
        points.push(z.at - ORIGIN);
    }
    for (c, theirs) in others {
        for x in &points {
            out.others = out.others.min(outside(c, *x));
        }
        for x in theirs {
            out.inside = out.inside.min(outside(&centres.marks, *x));
        }
    }
    Some(out)
}

/// The balls of the other runs of the pass that come near `centres`' run, each run with points of
/// its round, foot to foot.
fn beside(
    centres: &Centres,
    this: &Run,
    (runs, rest): (&[&Run], &[Piece<'_>]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Near>, NoCrease> {
    let mut out = Vec::new();
    // each run where its ball touches both faces; this round's own edge by its pieces
    let theirs = runs
        .iter()
        .filter(|r| !r.pieces().same(this.pieces()))
        .map(|r| {
            let [[a0, a1], [b0, b1]] = r.rails();
            (r.blend(), [a0.max(b0), a1.min(b1)])
        });
    for (blend, along) in theirs.chain(rest.iter().copied()) {
        if blend.section() != Section::Circle || along[0] >= along[1] {
            continue;
        }
        let read = marched_stations(blend, along, budget, stop)?;
        let marks: Vec<Ball> = read
            .iter()
            .map(|s| Ball {
                centre: s.centre - ORIGIN,
                radius: s.offsets[0].abs(),
            })
            .collect();
        // runs whose marked balls all stand a diameter clear of each other share no point
        let near = |m: &Ball| {
            centres
                .marks
                .iter()
                .any(|c| (c.centre - m.centre).length() < 2.0 * (c.radius + m.radius))
        };
        if !marks.iter().any(near) {
            continue;
        }
        let mut points = Vec::new();
        for s in &read {
            let [a, b] = s.feet.map(|p| p - s.centre);
            let w = fmath::atan2(a.cross(b).length(), a.dot(b));
            for k in 0..=12 {
                let y = f64::from(k) / 12.0;
                // along the arc between the feet
                points.push(if w > 0.0 {
                    s.centre - ORIGIN
                        + (a * fmath::sin((1.0 - y) * w) + b * fmath::sin(y * w))
                            * (1.0 / fmath::sin(w))
                } else {
                    s.centre - ORIGIN + a
                });
            }
        }
        out.push((marks, points));
    }
    Ok(out)
}

/// The least `f` read closing on a least in `[lo, hi]` by golden section.
fn closed_on([mut lo, mut hi]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let share = 0.5 * (5f64.sqrt() - 1.0);
    let mut least = f64::INFINITY;
    for _ in 0..24 {
        let (x, y) = (hi - share * (hi - lo), lo + share * (hi - lo));
        let (fx, fy) = (f(x), f(y));
        least = least.min(fx).min(fy);
        if fx < fy {
            hi = y;
        } else {
            lo = x;
        }
    }
    least
}

/// The Chebyshev coefficients of `rate` times the derivative.
fn differentiated(a: &[Vec3], rate: f64) -> Vec<Vec3> {
    let mut out = Vec::with_capacity(a.len());
    // d_{k-1} = d_{k+1} + 2 k a_k, down from the last
    let (mut d1, mut d2) = (ZERO, ZERO);
    for (k, c) in a.iter().enumerate().skip(1).rev() {
        let d = d2 + *c * (2.0 * k as f64);
        out.push(d * (if k == 1 { 0.5 } else { 1.0 } * rate));
        (d1, d2) = (d, d1);
    }
    out.reverse();
    out
}

/// The Chebyshev series `a` at `x`.
fn clenshaw(a: &[Vec3], x: f64) -> Vec3 {
    let (mut b1, mut b2) = (ZERO, ZERO);
    for c in a.iter().skip(1).rev() {
        (b1, b2) = (*c + b1 * (2.0 * x) - b2, b1);
    }
    a.first().map_or(ZERO, |c| *c) + b1 * x - b2
}

/// The Chebyshev series `a` at a number `x` holds, enclosed: `x` in `[-1, 1]`, as its span has it.
///
/// The polynomials come by halves, `T_{i+j} = 2 T_i T_j - T_{i-j}`: an enclosure grows as `k^2` so,
/// and as a power of `k` by the usual step from one to the next.
fn summed(a: &[Vec3], x: Ivl) -> Option<[Ivl; 3]> {
    let within = |t: Ivl| Ivl::new(t.lo.max(-1.0), t.hi.min(1.0));
    let x = within(x);
    if x.lo > x.hi {
        return None;
    }
    let one = Ivl::from(1.0);
    let mut ts: Vec<Ivl> = Vec::with_capacity(a.len());
    let mut out = [Ivl::from(0.0); 3];
    for (k, c) in a.iter().enumerate() {
        let t = match k {
            0 => one,
            1 => x,
            _ => {
                let (i, j) = (k.div_ceil(2), k / 2);
                let less = if i == j { one } else { x };
                within((*ts.get(i)? * *ts.get(j)?).times_point(2.0) - less)
            }
        };
        ts.push(t);
        for (out, c) in out.iter_mut().zip(row(*c)) {
            *out = *out + t.times_point(c);
        }
    }
    Some(out)
}

/// Where a run's centre is over a piece of it ([`Centres::held`]).
struct Held {
    /// It at the piece's middle, enclosed.
    at: [Ivl; 3],
    /// The most it is from there anywhere on the piece.
    by: f64,
    /// The way it moves there, as evaluated.
    way: Vec3,
}

/// One image of a knot of the crease's fit: the net's parameters and their rates.
#[derive(Debug, Clone, Copy)]
struct Image {
    uv: Point2,
    rate: Vec2,
}

/// A knot of the crease's fit: the point, its unit direction and its two images.
#[derive(Debug, Clone, Copy)]
struct Knot {
    w: f64,
    at: Point3,
    dir: Vec3,
    before: Image,
    after: Image,
}

/// `v` of the net's section at `u` nearest `x`, with the partials there.
fn across(net: &Surface, rails: Extent1d, u: f64, x: Point3) -> Option<(f64, Vec3, Vec3)> {
    let read = |v: f64| {
        let uv = Point2::new(u, v);
        let j = net.jet::<2>(uv, [Approach::Above; 2]);
        Some((net.point(uv) - x, j.get(1, 0)?, j.get(0, 1)?, j.get(0, 2)?))
    };
    let far = |v: f64| (net.point(Point2::new(u, v)) - x).length();
    let mut v = (0..=64)
        .map(|k| rails.min() + rails.length() * f64::from(k) / 64.0)
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))?;
    for _ in 0..12 {
        let (p, _, sv, svv) = read(v)?;
        let by = p.dot(sv) / (sv.dot(sv) + p.dot(svv));
        v = (v - by).clamp(rails.min(), rails.max());
        if by.abs() <= f64::EPSILON {
            break;
        }
    }
    let (_, su, sv, _) = read(v)?;
    Some((v, su, sv))
}

/// The line without the reach `apart` of its ends: from each end's own direction, the point
/// whose two stations stand `apart` either side of their middle.
fn opened(centres: &Centres, line: &March, apart: [f64; 2]) -> Option<March> {
    let equal = [0.0, 0.0, 0.0, 0.0, 1.0];
    let open = |&(z, dir): &(Meet, [f64; 5]), apart: f64| -> Option<(Meet, [f64; 5])> {
        let [.., dq] = dir;
        let q = apart * apart;
        let mut on = centres.moved(&z, &dir, q / (dq * centres.radius * centres.radius));
        on.q = q;
        let on = centres.corrected(on, &equal)?;
        Some((on, centres.heading(&on, &dir)?))
    };
    let (first, last) = (line.first()?, line.last()?);
    let (a, b) = (open(first, apart[0])?, open(last, apart[1])?);
    // the marched points between the two, along the line
    let after = |z: &Meet, of: &(Meet, [f64; 5])| {
        let [x, y, w, ..] = of.1;
        (z.at - of.0.at).dot(Vec3::new(x, y, w)) > 0.0
    };
    let mut out = vec![a];
    out.extend(
        line.iter()
            .filter(|p| p.0.q > a.0.q.max(b.0.q) && after(&p.0, &a) && !after(&p.0, &b))
            .copied(),
    );
    out.push(b);
    Some(out)
}

/// `n + 3` knots of the crease: `n + 1` along the open line (closer toward its ends, where the
/// images run as the root of the length), and one past each of its ends, where the two
/// images, run on along their own directions, meet.
///
/// Near an end the images stand on a parabola of the strip, the fold inside it. A direction of
/// a parabola is wholly outside it, so the round between is regular: with `P` the section's
/// speed, `P >= (2 / 3) b y^2` for images `y` apart where it was opened and the end's `b`,
/// and the two images part in space by no more than `(8 / 27) b y^3`.
fn knots(
    centres: &Centres,
    blend: &Blend,
    (net, rails, turn): (&Surface, Extent1d, f64),
    line: &March,
    n: usize,
) -> Option<Vec<Knot>> {
    let mut whole = 0.0;
    let mut long = vec![0.0];
    for w in line.windows(2) {
        if let [a, b] = w {
            whole += (b.0.at - a.0.at).length();
            long.push(whole);
        }
    }
    // the root of the length from each end, evenly: how far each end was opened
    let past = |(z, dir): &(Meet, [f64; 5])| {
        let [x, y, w, _, dq] = *dir;
        (z.q * Vec3::new(x, y, w).length() / (dq * centres.radius)).abs()
    };
    let (p0, p1) = (past(line.first()?), past(line.last()?));
    let all = whole + p0 + p1;
    let angle = |w: f64| fmath::acos((1.0 - 2.0 * w / all).clamp(-1.0, 1.0));
    let (a0, a1) = (angle(p0), angle(all - p1));
    let mut out: Vec<Knot> = Vec::with_capacity(n + 3);
    for k in 0..=n {
        let a = a0 + (a1 - a0) * k as f64 / n as f64;
        let w = (0.5 * all * (1.0 - fmath::cos(a)) - p0).clamp(0.0, whole);
        let (z, dir) = if k == 0 {
            *line.first()?
        } else if k == n {
            *line.last()?
        } else {
            let i = long.partition_point(|x| *x < w).clamp(1, long.len() - 1);
            let (&(a, da), &(b, _)) = (line.get(i - 1)?, line.get(i)?);
            let (wa, wb) = (*long.get(i - 1)?, *long.get(i)?);
            let f = (w - wa) / (wb - wa);
            let start = Meet {
                at: a.at + (b.at - a.at) * f,
                m: a.m + (b.m - a.m) * f,
                q: a.q + (b.q - a.q) * f,
            };
            let z = centres.corrected(start, &da)?;
            (z, centres.heading(&z, &da)?)
        };
        let [x, y, zz, dm, dq] = dir;
        let size = Vec3::new(x, y, zz).length();
        let t = Vec3::new(x, y, zz) * (1.0 / size);
        let (dm, dq) = (dm / size, dq * centres.radius / size);
        let d = z.q.sqrt();
        let image = |side: f64| -> Option<Image> {
            let (t_at, _, dt) = centres.station(blend, z.m + side * d)?;
            let (u, dt) = (t_at * turn, dt * turn);
            let (v, su, sv) = across(net, rails, u, z.at)?;
            let du = (dm + side * dq / (2.0 * d)) * dt;
            Some(Image {
                uv: Point2::new(u, v),
                rate: Vec2::new(du, (t - su * du).dot(sv) / sv.dot(sv)),
            })
        };
        // the length between two knots, from the chord and how far the directions turn
        let w = out.last().map_or(0.0, |p| {
            let turn = p.dir.cross(t).length();
            p.w + (z.at - p.at).length() * (1.0 + turn * turn / 24.0)
        });
        out.push(Knot {
            w,
            at: z.at,
            dir: t,
            before: image(-1.0)?,
            after: image(1.0)?,
        });
    }
    let first = met(net, rails, out.first()?, -1.0)?;
    let last = met(net, rails, out.last()?, 1.0)?;
    out.insert(0, first);
    out.push(last);
    for k in &mut out {
        k.w -= first.w;
    }
    Some(out)
}

/// The knot past `k` (on the side `way`) where its two images, run on along their directions,
/// come to one station: the net's point there nearest the run-on crease.
fn met(net: &Surface, rails: Extent1d, k: &Knot, way: f64) -> Option<Knot> {
    let (a, b) = (k.before, k.after);
    let run = (b.uv.x - a.uv.x) / (a.rate.x - b.rate.x);
    let past = run * way;
    if past.is_nan() || past <= 0.0 {
        return None;
    }
    let u = 0.5 * ((a.uv.x + a.rate.x * run) + (b.uv.x + b.rate.x * run));
    let (v, ..) = across(net, rails, u, k.at + k.dir * run)?;
    let uv = Point2::new(u, v);
    let at = net.point(uv);
    let run = way * (at - k.at).length();
    let back = |i: &Image| Image {
        uv,
        rate: (uv - i.uv) * (2.0 / run) - i.rate,
    };
    Some(Knot {
        w: k.w + run,
        at,
        dir: (at - k.at) * (2.0 / run) - k.dir,
        before: back(&a),
        after: back(&b),
    })
}

/// The cubic through values and rates at `ws`, its interior knots double.
fn hermite<const D: usize>(ws: &[f64], at: &[([f64; D], [f64; D])]) -> Option<NurbsCurve<D>> {
    let (first, last) = (*ws.first()?, *ws.last()?);
    let mut knots = vec![first; 4];
    let mut points = vec![at.first()?.0];
    let along = |p: &[f64; D], d: &[f64; D], h: f64| -> [f64; D] {
        let mut out = *p;
        for (x, d) in out.iter_mut().zip(d) {
            *x += d * h;
        }
        out
    };
    for (w, a) in ws.windows(2).zip(at.windows(2)) {
        if let ([w0, w1], [(p, dp), (q, dq)]) = (w, a) {
            let h = (w1 - w0) / 3.0;
            points.extend([along(p, dp, h), along(q, dq, -h)]);
            if *w1 < last {
                knots.extend([*w1; 2]);
            }
        }
    }
    points.push(at.last()?.0);
    knots.extend([last; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()
}

/// A cut edge with its image and interval.
type Cut = (EdgeId, Curve2, Extent1d);

fn used((edge, curve, interval): &Cut, sense: Sense) -> EdgeUse {
    EdgeUse::new(
        *edge,
        sense,
        UseGeom::Pcurve {
            curve: curve.clone(),
            interval: *interval,
        },
    )
}

/// The least and greatest station of the uses' ends.
fn reach(uses: &[EdgeUse]) -> [f64; 2] {
    let mut e = [f64::INFINITY, f64::NEG_INFINITY];
    for u in uses {
        if let UseGeom::Pcurve { curve, interval } = &u.geom {
            for t in [interval.min(), interval.max()] {
                let x = curve.point(t).x;
                e = [e[0].min(x), e[1].max(x)];
            }
        }
    }
    e
}

/// A round's strip as its face holds it: the net, whether its `u` runs against the spine's
/// parameter, and the stations it spans, in `u` and along the spine.
struct Strip {
    record: FaceRecord,
    turn: f64,
    u: [f64; 2],
    along: [f64; 2],
}

impl Strip {
    fn of(draft: &Draft, face: FaceId) -> Option<Self> {
        let record = draft.face(face)?.record().clone();
        let turn = if held(&record.surface)?.flip()[0] {
            -1.0
        } else {
            1.0
        };
        let [outer] = record.loops.as_slice() else {
            return None;
        };
        let u = reach(&outer.uses);
        let along = if turn > 0.0 { u } else { [-u[1], -u[0]] };
        (u[0] < u[1]).then_some(Self {
            record,
            turn,
            u,
            along,
        })
    }
}

/// The blend a round's face on its certified net holds.
fn held(surface: &Surface) -> Option<&BlendSurface> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let Definition::Blend(held) = p.definition() else {
        return None;
    };
    Some(held)
}

/// The ball the net of `face` was written from, over the whole of its strip: where several runs'
/// rounds are one face, the ball on their joined spine (row `PF7073`).
pub(crate) fn rolled_by(draft: &Draft, face: FaceId) -> Option<Blend> {
    let surface = &draft.face(face)?.record().surface;
    Some(held(surface)?.base().blend().clone())
}

/// Of the pieces `faces` a folded round is written in, each with its own ball, the one that
/// folds, with the spans of the others: each of them folds at no marched station, and faces as
/// its ball does over its whole strip, from its net's own bounds.
///
/// # Errors
///
/// Where two fold, or none, or another is not shown to face one way.
pub(crate) fn folding<'a>(
    draft: &Draft,
    faces: &'a [(FaceId, Blend)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceId, Vec<Piece<'a>>), NoCrease> {
    if let [(one, _)] = faces {
        return Ok((*one, Vec::new()));
    }
    let (mut found, mut rest) = (None, Vec::new());
    for (face, blend) in faces {
        let face = *face;
        let Size::Constant(radius) = blend.size() else {
            return Err(NoCrease::Face);
        };
        let strip = Strip::of(draft, face).ok_or(NoCrease::Face)?;
        let centres = Centres::of(blend, strip.along, radius.mm(), budget, stop)?;
        if centres.folds() {
            if found.replace(face).is_some() {
                return Err(NoCrease::Ends);
            }
            continue;
        }
        let net = held(&strip.record.surface).ok_or(NoCrease::Face)?.net();
        let whole = Kept {
            edge: &[],
            low: true,
        };
        let on = (net, strip.turn);
        one_facing(&centres, on, &whole, strip.u, (&mut *budget, stop))?;
        rest.push((blend, strip.along));
    }
    Ok((found.ok_or(NoCrease::Ends)?, rest))
}

/// Cuts the folded round `face` along its crease (module docs): the face made of the part cut
/// off. `runs` are the pass's, `this` its own among them, and `rest` the other pieces of its
/// round ([`folding`]), whose balls are asked for cover.
/// The draft is left part cut on an error past the crease's proofs, which refuses the pass.
// perf: the crease's fit, the kept parts' boxes and the balls' cover, on a folded round only
pub(crate) fn cut(
    draft: &mut Draft,
    (face, rest): (FaceId, &[Piece<'_>]),
    this: &Run,
    runs: &[&Run],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceId, NoCrease> {
    let blend = this.blend();
    let Size::Constant(radius) = blend.size() else {
        return Err(NoCrease::Face);
    };
    let radius = radius.mm();
    let Strip {
        record: rec,
        turn,
        u: [u0, u1],
        along,
    } = Strip::of(draft, face).ok_or(NoCrease::Face)?;
    let [outer] = rec.loops.as_slice() else {
        return Err(NoCrease::Face);
    };
    let net = held(&rec.surface).ok_or(NoCrease::Face)?.net();
    let rails = net.knot_vector(ParamAxis::V).domain();
    let centres = Centres::resolved(blend, along, radius, budget, stop)?;
    let mut ends = centres.ends()?;
    let place = |z: &Meet| -> Option<f64> {
        let u = centres.station(blend, z.m)?.0 * turn;
        Some(across(&rec.surface, rails, u, z.at)?.0)
    };
    let [a, b] = ends.each_ref().map(|z| place(z).ok_or(NoCrease::Ends));
    if a? > b? {
        ends.reverse();
    }
    let line = centres.marched(ends, stop)?;
    // the ends opened to where the images part by a sixteenth of the tolerance
    let apart = ends.each_ref().map(|z| {
        let ([_, c1, ..], [.., g4, _]) = centres.g(z.m, z.at - ORIGIN);
        let b = g4 / (12.0 * c1.length());
        fmath::cbrt(27.0 / 8.0 * tol / 16.0 / b)
    });
    let line = opened(&centres, &line, apart).ok_or(NoCrease::March)?;
    let mut made = None;
    for n in [16, 32, 64, 128, 256] {
        let ks =
            knots(&centres, blend, (&rec.surface, rails, turn), &line, n).ok_or(NoCrease::March)?;
        let ws: Vec<f64> = ks.iter().map(|k| k.w).collect();
        let space: Vec<_> = ks
            .iter()
            .map(|k| ([k.at.x, k.at.y, k.at.z], [k.dir.x, k.dir.y, k.dir.z]))
            .collect();
        let image = |of: fn(&Knot) -> Image| {
            let at: Vec<_> = ks
                .iter()
                .map(of)
                .map(|i| ([i.uv.x, i.uv.y], [i.rate.x, i.rate.y]))
                .collect();
            hermite(&ws, &at)
                .map(|c| Curve2::Nurbs(Arc::new(c)))
                .ok_or(NoCrease::Fit)
        };
        let curve = Curve::Nurbs(Arc::new(hermite(&ws, &space).ok_or(NoCrease::Fit)?));
        let images = [image(|k| k.before)?, image(|k| k.after)?];
        let over = Extent1d::new(0.0, *ws.last().ok_or(NoCrease::Fit)?).ok_or(NoCrease::Fit)?;
        let on = images.each_ref().map(|i| (&rec.surface, i));
        let got =
            crate::geom::on_surfaces(&on, &curve, over, tol, budget, stop).map_err(
                |e| match e {
                    GeomError::Exhausted(x) => NoCrease::Halt(TraceError::Exhausted(x)),
                    GeomError::Stopped => NoCrease::Halt(TraceError::Stopped),
                    _ => NoCrease::Fit,
                },
            )?;
        if let Some(bound) = got {
            made = Some((curve, over, images, bound));
            break;
        }
    }
    let (curve, over, [before, after], bound) = made.ok_or(NoCrease::Fit)?;
    let (a, b) = (before.point(over.min()), before.point(over.max()));
    let mut way = 0.0;
    for (image, low) in [(&before, turn > 0.0), (&after, turn < 0.0)] {
        let edge = risen(image, over, rails, (&mut *budget, stop))?;
        let kept = Kept { edge: &edge, low };
        let faces = one_facing(&centres, (net, turn), &kept, [u0, u1], (&mut *budget, stop))?;
        // the two parts are one face's: both out of the ball, or both into it
        if way * faces < 0.0 {
            return Err(NoCrease::Turned);
        }
        way = faces;
        for reach in [[0.0, 0.25], [0.75, 1.0]] {
            let strip = [u0, u1];
            one_sheet(net, image, over, reach, &kept, strip, (&mut *budget, stop))?;
        }
    }
    let others = beside(&centres, this, (runs, rest), budget, stop)?;
    let cover = exposed(
        (&centres, blend),
        (net, turn),
        [u0, u1],
        rails,
        ([&before, &after], over),
        &line,
        &others,
    )
    .ok_or(NoCrease::Covered)?;
    if !cover.holds(tol) {
        return Err(NoCrease::Covered);
    }
    let near_rail = split_rail(draft, outer, a, rails.min())?;
    let far_rail = split_rail(draft, outer, b, rails.max())?;
    let mut tip = |p: Point3| {
        let mut v = VertexRecord::new(p);
        v.accuracy = Some(Arc::clone(&bound));
        draft.add_vertex(v).map_err(|_| NoCrease::Face)
    };
    let near_tip = tip(curve.point(over.min()))?;
    let far_tip = tip(curve.point(over.max()))?;
    let shape = EdgeShape::Curve {
        curve,
        interval: over,
    };
    let mut edge = EdgeGeom::new(shape, [near_tip, far_tip]);
    edge.accuracy = Some(Arc::clone(&bound));
    let crease = draft.add_edge(edge).map_err(|_| NoCrease::Face)?;
    let near = connector(draft, net, a.x, [rails.min(), a.y], [near_rail, near_tip])?;
    let far = connector(draft, net, b.x, [b.y, rails.max()], [far_tip, far_rail])?;
    // the loop as it stands now, its rails cut
    let now = draft.face(face).ok_or(NoCrease::Face)?.record().clone();
    let uses = &now.loops.first().ok_or(NoCrease::Face)?.uses;
    let starts = |v: VertexId| {
        uses.iter().position(|u| {
            draft
                .edge(u.edge)
                .is_some_and(|e| e.geometry().start(u.sense) == v)
        })
    };
    let (Some(i), Some(j)) = (starts(near_rail), starts(far_rail)) else {
        return Err(NoCrease::Face);
    };
    let run = |from: usize, to: usize| -> Vec<EdgeUse> {
        let n = uses.len();
        let len = (to + n - from) % n;
        uses.iter().cycle().skip(from).take(len).cloned().collect()
    };
    // `kept` closed along the cut, the crease at the image on the side `kept` lies
    let closed = |mut kept: Vec<EdgeUse>, sense: Sense| {
        let [lo, hi] = reach(&kept);
        let low = lo - u0 < u1 - hi;
        let image = if low == (turn > 0.0) { &before } else { &after };
        let mut c = used(&(crease, image.clone(), over), sense);
        c.bound = Some(Arc::clone(&bound));
        let (n, f) = (used(&near, sense), used(&far, sense));
        kept.extend(match sense {
            Sense::Forward => [n, c, f],
            Sense::Reversed => [f, c, n],
        });
        LoopRecord::new(kept)
    };
    // from the near rail round to the far one, closed back down the cut; and the rest, up it
    let one = closed(run(i, j), Sense::Reversed);
    let two = closed(run(j, i), Sense::Forward);
    let _edited = draft.edit_face(face, |f| f.loops = vec![one]);
    let mut second = FaceRecord::new(now.surface.clone(), now.sides, vec![two]);
    second.made_over.clone_from(&now.made_over);
    let other = draft.add_face(second).map_err(|_| NoCrease::Face)?;
    Ok(other)
}

/// The rail of `outer` at the net's side `v` = `side` cut at the station `at.x`: the vertex
/// made.
fn split_rail(
    draft: &mut Draft,
    outer: &LoopRecord,
    at: Point2,
    side: f64,
) -> Result<VertexId, NoCrease> {
    for u in &outer.uses {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            continue;
        };
        let (mut lo, mut hi) = (interval.min(), interval.max());
        let (p, q) = (curve.point(lo), curve.point(hi));
        if !((p.y - side).abs() < 0.25
            && (q.y - side).abs() < 0.25
            && (p.x - at.x) * (q.x - at.x) < 0.0)
        {
            continue;
        }
        let up = p.x < q.x;
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if (curve.point(m).x < at.x) == up {
                lo = m;
            } else {
                hi = m;
            }
        }
        return draft
            .split_edge(u.edge, 0.5 * (lo + hi))
            .map(|(v, _)| v)
            .map_err(|_| NoCrease::Face);
    }
    Err(NoCrease::Face)
}

/// The net's section at `u` over `v`, as an edge between `ends`.
fn connector(
    draft: &mut Draft,
    net: &NurbsSurface<3>,
    u: f64,
    [v0, v1]: [f64; 2],
    ends: [VertexId; 2],
) -> Result<Cut, NoCrease> {
    let curve = net.iso(ParamAxis::U, u).map_err(|_| NoCrease::Fit)?;
    let interval = Extent1d::new(v0, v1).ok_or(NoCrease::Fit)?;
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(curve)),
        interval,
    };
    let edge = draft
        .add_edge(EdgeGeom::new(shape, ends))
        .map_err(|_| NoCrease::Face)?;
    let image = Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).map_err(|_| NoCrease::Fit)?;
    Ok((edge, Curve2::Line(image), interval))
}

/// The boxes `[u0, u1, v0, v1]` an image's pieces lie in, `PARTS` to each polynomial piece, in
/// its order. The image is shown to rise in `v` all along, inside the rails, so the part of the
/// strip beside it has one side at each `v`.
fn risen(
    image: &Curve2,
    over: Extent1d,
    rails: Extent1d,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Vec<[f64; 4]>, NoCrease> {
    let Curve2::Nurbs(c) = image else {
        return Err(NoCrease::Turned);
    };
    let ends = [over.min(), over.max()].map(|x| image.point(x).y);
    if !(rails.min() < ends[0] && ends[0] < ends[1] && ends[1] < rails.max()) {
        return Err(NoCrease::Turned);
    }
    let mut out = Vec::new();
    for [a, b] in pieces(c, [over.min(), over.max()]) {
        for k in 0..PARTS {
            work(budget, stop)?;
            let here = Ivl::checked(part(a, b, k), part(a, b, k + 1));
            let (p, d) = c.jet_over::<Ivl, 1>(here, Approach::Above);
            if !d[0][1].is_positive() {
                return Err(NoCrease::Turned);
            }
            out.push([p[0].lo, p[0].hi, p[1].lo, p[1].hi]);
        }
    }
    if out.is_empty() {
        return Err(NoCrease::Turned);
    }
    Ok(out)
}

/// The polynomial pieces of `c` inside `[lo, hi]`.
fn pieces(c: &NurbsCurve<2>, [lo, hi]: [f64; 2]) -> Vec<[f64; 2]> {
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|b| b.0).collect();
    breaks
        .windows(2)
        .filter_map(|w| match w {
            [a, b] if a.max(lo) < b.min(hi) => Some([a.max(lo), b.min(hi)]),
            _ => None,
        })
        .collect()
}

/// The `k`-th of the ends of `PARTS` parts of `[a, b]`: `b` itself at the last.
fn part(a: f64, b: f64, k: u32) -> f64 {
    if k == PARTS {
        b
    } else {
        a + (b - a) * f64::from(k) / f64::from(PARTS)
    }
}

/// One box of a proof: charged to the operation's budget, and the stop's poll.
fn work(budget: &mut Budget, stop: &Stop) -> Result<(), NoCrease> {
    budget
        .charge(1)
        .map_err(|x| NoCrease::Halt(TraceError::Exhausted(x)))?;
    halted(stop)
}

/// Halvings of a box before a proof gives up. A tip whose images stand a share `y` of the strip
/// apart is `y^2` of it from its fold: two halvings to each binary digit of `y^2`, so this
/// reaches `y` of about `5e-4`.
const DEPTH: u32 = 48;

/// The least share of a knot span a box is read over: on a narrower one (a sliver between a knot
/// and a crease that runs beside it) the bounds of a partial are all the points' rounding.
const SLIVER: f64 = 1.0 / 1_048_576.0;

/// `[a, b]` of the span `k` of `knots`, grown inside the span to [`SLIVER`] of it where it is
/// narrower: bounds over more than was asked hold over what was. And whether it was.
fn roomy(knots: &[f64], k: usize, [a, b]: [f64; 2]) -> Option<([f64; 2], bool)> {
    let (k0, k1) = (*knots.get(k)?, *knots.get(k + 1)?);
    let w = (k1 - k0) * SLIVER;
    if b - a >= w {
        return Some(([a, b], false));
    }
    let lo = (0.5 * (a + b) - 0.5 * w).min(k1 - w).max(k0);
    Some(([lo.min(a), (lo + w).min(k1).max(b)], true))
}

/// The spans of `axis`' knots inside `[lo, hi]`.
fn spans(net: &NurbsSurface<3>, axis: ParamAxis, [lo, hi]: [f64; 2]) -> Vec<(usize, f64, f64)> {
    net.knots(axis)
        .windows(2)
        .enumerate()
        .filter_map(|(k, w)| match w {
            [a, b] if a < b && a.max(lo) < b.min(hi) => Some((k, a.max(lo), b.min(hi))),
            _ => None,
        })
        .collect()
}

/// A kept part of the strip: every `u` on one side of the crease's image, and of the ball's
/// circle on from each of its ends; the whole strip where no image is given.
struct Kept<'a> {
    /// The image's boxes, up it ([`risen`]).
    edge: &'a [[f64; 4]],
    /// Whether it is the part of the lower `u`.
    low: bool,
}

impl Kept<'_> {
    /// The part's reach in `u` over the `v` of `[a, b]`, at the most.
    fn reach(&self, a: f64, b: f64) -> f64 {
        let none = if self.low {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        let (Some(first), Some(last)) = (self.edge.first(), self.edge.last()) else {
            return -none;
        };
        let far = |x: f64, y: f64| if self.low { x.max(y) } else { x.min(y) };
        self.edge
            .iter()
            .filter(|e| e[2] <= b && a <= e[3])
            .chain((a <= first[3]).then_some(first))
            .chain((b >= last[2]).then_some(last))
            .fold(none, |m, e| far(m, if self.low { e[1] } else { e[0] }))
    }
}

/// What a box of a kept part says: the sign the claim has all over it, where its bounds give one,
/// and whether it is cut across the run, else across the section.
type Said = (Option<f64>, bool);

/// Shows a claim of one sign over the part `kept` of `[ua, ub] x [va, vb]`: each box, inside one
/// span of the net, is asked (`ask`: the span, the box, and the box its bounds are to be read
/// over) and halved until it answers, all of them alike. At least one is. The sign.
fn alike(
    net: &NurbsSurface<3>,
    kept: &Kept<'_>,
    [us, vs]: [[f64; 2]; 2],
    (budget, stop): (&mut Budget, &Stop),
    ask: impl Fn([usize; 2], [f64; 4], [Ivl; 2]) -> Said,
) -> Result<f64, NoCrease> {
    let mut stack = Vec::new();
    let across = spans(net, ParamAxis::V, vs);
    for (ku, a, b) in spans(net, ParamAxis::U, us) {
        for &(kv, c, d) in &across {
            stack.push(([ku, kv], [a, b, c, d], 0_u32));
        }
    }
    let mut way = 0.0;
    while let Some((span, [mut a, mut b, c, d], depth)) = stack.pop() {
        work(budget, stop)?;
        // clipped to the kept part's reach, no further than half: the bounds of a sliver are all
        // rounding
        let r = kept.reach(c, d);
        if kept.low {
            if r < a {
                continue;
            }
            b = b.min(r.max(0.5 * (a + b)));
        } else {
            if r > b {
                continue;
            }
            a = a.max(r.min(0.5 * (a + b)));
        }
        let roomy = |axis, k, x| roomy(net.knots(axis), k, x).ok_or(NoCrease::Turned);
        let (over_u, thin_u) = roomy(ParamAxis::U, span[0], [a, b])?;
        let (over_v, thin_v) = roomy(ParamAxis::V, span[1], [c, d])?;
        let over = [over_u, over_v].map(|x| Ivl::checked(x[0], x[1]));
        match ask(span, [a, b, c, d], over) {
            (Some(sign), _) if sign * way >= 0.0 => way = sign,
            // two boxes the opposite way, or one with no more room
            (Some(_), _) => return Err(NoCrease::Turned),
            _ if depth >= DEPTH || (thin_u && thin_v) => return Err(NoCrease::Turned),
            (None, true) => {
                let m = 0.5 * (a + b);
                stack.push((span, [a, m, c, d], depth + 1));
                stack.push((span, [m, b, c, d], depth + 1));
            }
            (None, false) => {
                let m = 0.5 * (c + d);
                stack.push((span, [a, b, c, m], depth + 1));
                stack.push((span, [a, b, m, d], depth + 1));
            }
        }
    }
    // no box shows nothing
    if way == 0.0 {
        return Err(NoCrease::Turned);
    }
    Ok(way)
}

/// The sign an enclosure has all over, where it has one.
fn sign(x: Ivl) -> Option<f64> {
    if x.lo > 0.0 {
        Some(1.0)
    } else if x.hi < 0.0 {
        Some(-1.0)
    } else {
        None
    }
}

/// Shows that the net faces as the ball does at every point of `kept`, and gives the sign that says
/// which way: `(S_u x S_v) . (S - c)`, `c(u)` the moving ball's centre, keeps one sign. Over each
/// box the three are enclosed in one frame, the net's two partials and its point from its own
/// Bernstein bounds and the centre from [`Centres::held`], and the product is taken of the
/// enclosures: no sample decides it, nor the rounding of any. What is evaluated only picks the
/// frame. The centre is the fitted series': that this is the ball rolled is the fit's, not
/// proved here.
fn one_facing(
    centres: &Centres,
    (net, turn): (&NurbsSurface<3>, f64),
    kept: &Kept<'_>,
    [u0, u1]: [f64; 2],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<f64, NoCrease> {
    let rails = net.knot_vector(ParamAxis::V).domain();
    let (speed, pace) = (centres.speed(), centres.pace(u0, u1));
    let of = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let ask = |span: [usize; 2], [a, b, c, d]: [f64; 4], over: [Ivl; 2]| -> Said {
        let (um, vm) = (0.5 * (a + b), 0.5 * (c + d));
        let Ok(mid) = net.jet::<1>([um, vm], [Approach::Above; 2]) else {
            return (None, true);
        };
        // the side that is longer in space
        let round = (d - c) * mid.get(0, 1).map_or(0.0, |p| of(p).length());
        let shown = (|| {
            let [ta, tb] = [over[0].lo * turn, over[0].hi * turn];
            let held = centres.held([ta.min(tb), ta.max(tb)], speed)?;
            let n = (of(mid.point()) - of(held.at.map(Ivl::mid)))
                .normalized()?
                .as_vec();
            let t = (held.way - n * held.way.dot(n)).normalized()?.as_vec();
            let map = [row(t), row(n.cross(t)), row(n)];
            // the frame's own numbers are not quite square, and need not be: any three rows
            // multiply the product by their determinant, asked to be positive
            if !triple(map.map(|r| r.map(Ivl::from))).is_positive() {
                return None;
            }
            let j = net.partials_over_piece_mapped::<1>(span, over, &map)?;
            let point = j.get(0, 0)?;
            let mut out = [Ivl::from(0.0); 3];
            for ((out, x), r) in out.iter_mut().zip(point).zip(&map) {
                let c = dot(r.map(Ivl::from), held.at);
                let by = (Ivl::from(norm3_upper(*r)) * Ivl::from(held.by)).hi;
                *out = x - (c + Ivl::new(-by, by));
            }
            Some(triple([j.get(1, 0)?, j.get(0, 1)?, out]))
        })();
        (shown.and_then(sign), (b - a) * pace > round)
    };
    let window = [[u0, u1], [rails.min(), rails.max()]];
    alike(net, kept, window, (budget, stop), ask)
}

/// `a . b`, enclosed.
fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `(a x b) . c`, enclosed.
fn triple([a, b, c]: [[Ivl; 3]; 3]) -> Ivl {
    let across = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    dot(across, c)
}

/// `v` as a map's row.
const fn row(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

impl Centres {
    /// The reach of the ball at the spine's `t`, enclosed: along the chord between the two
    /// marched stations about it, and at the first or the last past them. It rises with `t`.
    fn reach_at(&self, t: f64) -> Option<Ivl> {
        let (first, last) = (self.stations.first()?, self.stations.last()?);
        let t = t.max(first.1).min(last.1);
        let i = self
            .stations
            .partition_point(|p| p.1 < t)
            .clamp(1, self.stations.len().checked_sub(1)?);
        let (a, b) = (self.stations.get(i - 1)?, self.stations.get(i)?);
        let [s0, t0, s1, t1] = [a.0, a.1, b.0, b.1].map(Ivl::from);
        let s = s0 + (s1 - s0) * (Ivl::from(t) - t0) / (t1 - t0);
        // a chord keeps between its ends
        let s = Ivl::new(s.lo.max(a.0), s.hi.min(b.0));
        (a.1 < b.1 && s.lo <= s.hi).then_some(s)
    }

    /// Where the centre is over the spine parameters `[t0, t1]`, every station piece they meet:
    /// the series' own numbers, taken exactly, at the reach [`Self::reach_at`] gives. `speed`
    /// is [`Self::speed`]'s.
    fn held(&self, [t0, t1]: [f64; 2], speed: f64) -> Option<Held> {
        let (from, to) = (self.reach_at(t0)?.lo, self.reach_at(t1)?.hi);
        let s = (0.5 * (from + to)).max(from).min(to);
        let [a, b] = self.span.map(Ivl::from);
        let whole = b - a;
        let two = Ivl::from(2.0);
        let x = (two * Ivl::from(s) - a - b) / whole;
        let [at, along, ..] = &self.series;
        let far = (Ivl::from(to) - Ivl::from(s))
            .hi
            .max((Ivl::from(s) - Ivl::from(from)).hi);
        Some(Held {
            at: summed(at, x)?,
            by: (Ivl::from(speed) * Ivl::from(far)).hi,
            way: clenshaw(along, x.mid()),
        })
    }

    /// The most the centre's series moves to a unit of its reach: the sizes of its derivative's
    /// terms together, the derivative taken of the series' own numbers and enclosed.
    fn speed(&self) -> f64 {
        let [at, ..] = &self.series;
        let zero = [Ivl::from(0.0); 3];
        // as `differentiated`: d_{k-1} = d_{k+1} + 2 k a_k, down from the last
        let (mut d1, mut d2) = (zero, zero);
        let mut sum = Ivl::from(0.0);
        for (k, c) in at.iter().enumerate().skip(1).rev() {
            let mut d = d2;
            for (d, c) in d.iter_mut().zip(row(*c)) {
                *d = *d + Ivl::from(c) * Ivl::from(2.0 * k as f64);
            }
            let size = Ivl::from(norm3_upper(d.map(Ivl::mag)));
            sum = sum + size * Ivl::from(if k == 1 { 0.5 } else { 1.0 });
            (d1, d2) = (d, d1);
        }
        let [a, b] = self.span.map(Ivl::from);
        (sum * Ivl::from(2.0) / (b - a)).hi
    }

    /// The run's reach to a unit of the face's `u`.
    fn pace(&self, u0: f64, u1: f64) -> f64 {
        (self.span[1] - self.span[0]) / (u1 - u0)
    }
}

/// The crease's image as the net carries it: `S . w` along a range of it and its rate there,
/// `(S_u . w) u' + (S_v . w) v'`, from the image's bounds and the net's over the box they give.
/// `w` is the second row of `map`.
fn carried(
    net: &NurbsSurface<3>,
    image: &NurbsCurve<2>,
    [a, b]: [f64; 2],
    map: &[[f64; 3]; 3],
) -> Option<[Ivl; 2]> {
    let (p, d) = image.jet_over::<Ivl, 1>(Ivl::checked(a, b), Approach::Above);
    let [du, dv] = d[0];
    let mut out: Option<[Ivl; 2]> = None;
    // the box in every span of the net it meets, an end on a knot in both
    let within = |axis: ParamAxis, x: Ivl| -> Option<Vec<(usize, Ivl)>> {
        let all = net.knots(axis);
        let domain = net.knot_vector(axis).domain();
        if x.lo < domain.min() || x.hi > domain.max() {
            return None;
        }
        let mut out = Vec::new();
        for (k, w) in all.windows(2).enumerate() {
            if let [k0, k1] = w
                && k0 < k1
                && *k0 <= x.hi
                && x.lo <= *k1
            {
                let (over, _) = roomy(all, k, [x.lo.max(*k0), x.hi.min(*k1)])?;
                out.push((k, Ivl::checked(over[0], over[1])));
            }
        }
        Some(out)
    };
    let vs = within(ParamAxis::V, p[1])?;
    for (ku, u) in within(ParamAxis::U, p[0])? {
        for &(kv, v) in &vs {
            let j = net.partials_over_piece_mapped::<1>([ku, kv], [u, v], map)?;
            let rate = j.get(1, 0)?[1] * du + j.get(0, 1)?[1] * dv;
            let here = [j.get(0, 0)?[1], rate];
            out = Some(out.map_or(here, |o| [o[0].hull(here[0]), o[1].hull(here[1])]));
        }
    }
    out
}

/// Shows that the kept part of the strip beside the crease's image is one to one about the end
/// of it the share `reach` of its length starts or stops at, `0` or `1`.
///
/// The part `K` read is every `u` of `kept` back to one well past the image, over the `v` from
/// the image's other end of `reach` to as far past the tip (or the rail). Its sides: the row at
/// each end of that `v`, the far column, and the crease's image with the ball's circle on from
/// it. `w` is the way the net carries the image at the tip, `W = S . w`, `T = S . t` across it.
///
/// Shown, each from the net's bounds: over `K`, `W_v > 0` and the determinant of `(T, W)` keeps
/// one sign; `W` rises along the image as the net carries it, and so along the whole of that
/// side; and on one of `K`'s two rows `W` keeps clear of every level asked about, on the other it
/// does or runs one way wherever it does not, so a level crosses that row once at the most.
/// Then a level of `W` is a graph over `u` in each connected piece, and a piece has two ends on
/// `K`'s sides. The far column, the crease's side and the one row meet the level once each at the
/// most: three ends, so it is one piece, `T` is monotone along it, and no two of its points are
/// one. Without the rows' part a level could leave through a row and come back.
///
/// The levels asked about run from the tip's to the one half of `reach` along the crease.
fn one_sheet(
    net: &NurbsSurface<3>,
    image: &Curve2,
    over: Extent1d,
    reach: [f64; 2],
    kept: &Kept<'_>,
    [u0, u1]: [f64; 2],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<(), NoCrease> {
    let Curve2::Nurbs(curve) = image else {
        return Err(NoCrease::Turned);
    };
    let low = kept.low;
    let at = |x: f64| {
        if x >= 1.0 {
            over.max()
        } else {
            over.min() + over.length() * x
        }
    };
    let near = reach[0] == 0.0;
    let ends = [at(reach[0]), at(reach[1])];
    let (end, back) = if near {
        (ends[0], ends[1])
    } else {
        (ends[1], ends[0])
    };
    let (tip, base) = (image.point(end), image.point(back));
    let of = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let frame = || {
        let rate = image.jet::<1>(end, Approach::Above).d[0];
        let p = net.jet::<1>([tip.x, tip.y], [Approach::Above; 2]).ok()?;
        let w = of(p.get(1, 0)?) * rate.x + of(p.get(0, 1)?) * rate.y;
        let w = w.normalized()?.as_vec();
        let far = [if low { u0 } else { u1 }, tip.y];
        let far = net.jet::<1>(far, [Approach::Above; 2]).ok()?;
        let run = of(p.point()) - of(far.point());
        let t = (run - w * run.dot(w)).normalized()?.as_vec();
        Some([row(t), row(w), row(t.cross(w))])
    };
    let map = frame().ok_or(NoCrease::Turned)?;
    // the crease's side
    for [a, b] in pieces(curve, ends) {
        let mut stack: Vec<_> = (0..PARTS)
            .map(|k| ([part(a, b, k), part(a, b, k + 1)], 0_u32))
            .collect();
        while let Some(([a, b], depth)) = stack.pop() {
            work(budget, stop)?;
            if carried(net, curve, [a, b], &map).is_some_and(|c| c[1].is_positive()) {
                continue;
            }
            let m = 0.5 * (a + b);
            if depth >= DEPTH || !(a < m && m < b) {
                return Err(NoCrease::Turned);
            }
            stack.extend([([a, m], depth + 1), ([m, b], depth + 1)]);
        }
    }
    // `K`'s window: as far again along the strip as this reach of the image goes from the tip, which
    // so stands inside it, and as far past the tip as it runs up the section here
    let side: Vec<&[f64; 4]> = kept
        .edge
        .iter()
        .filter(|e| e[2] <= tip.y.max(base.y) && tip.y.min(base.y) <= e[3])
        .collect();
    let wide = side
        .iter()
        .fold(0.0_f64, |m, e| m.max(e[1] - tip.x).max(tip.x - e[0]));
    let us = if low {
        let most = side.iter().fold(tip.x, |m, e| m.max(e[1]));
        [(tip.x - 2.0 * wide).max(u0), most]
    } else {
        let least = side.iter().fold(tip.x, |m, e| m.min(e[0]));
        [least, (tip.x + 2.0 * wide).min(u1)]
    };
    let inside = |e: &&[f64; 4]| if low { us[0] < e[0] } else { e[1] < us[1] };
    if side.is_empty() || !side.iter().all(inside) {
        return Err(NoCrease::Turned);
    }
    let rails = net.knot_vector(ParamAxis::V).domain();
    let past = (2.0 * tip.y - base.y).clamp(rails.min(), rails.max());
    let vs = [base.y.min(past), base.y.max(past)];
    // the levels, and how they meet the rows
    let level = |x: f64| {
        carried(net, curve, [x, x], &map)
            .map(|c| c[0])
            .ok_or(NoCrease::Turned)
    };
    let half = level(at(0.5 * (reach[0] + reach[1])))?;
    let (least, most) = if near {
        (level(end)?.lo, half.hi)
    } else {
        (half.lo, level(end)?.hi)
    };
    let mut crossed = 0;
    for (v, clear) in [(vs[0], least), (vs[1], most)] {
        let upper = v == vs[1];
        let ks = spans(net, ParamAxis::V, vs);
        let k = if upper { ks.last() } else { ks.first() };
        let &(kv, ..) = k.ok_or(NoCrease::Turned)?;
        let (row_v, _) = roomy(net.knots(ParamAxis::V), kv, [v, v]).ok_or(NoCrease::Turned)?;
        let row_v = Ivl::checked(row_v[0], row_v[1]);
        // no further than the crease's side
        let r = kept.reach(v, v);
        let row_u = if low {
            [us[0], us[1].min(r)]
        } else {
            [us[0].max(r), us[1]]
        };
        let mut stack = spans(net, ParamAxis::U, row_u);
        if stack.is_empty() {
            return Err(NoCrease::Turned);
        }
        // the way `W` runs along the row wherever a level may cross it
        let mut way = 0.0;
        while let Some((ku, a, b)) = stack.pop() {
            work(budget, stop)?;
            let (over_u, thin) =
                roomy(net.knots(ParamAxis::U), ku, [a, b]).ok_or(NoCrease::Turned)?;
            let boxed = [Ivl::checked(over_u[0], over_u[1]), row_v];
            let (w, wu) = net
                .partials_over_piece_mapped::<1>([ku, kv], boxed, &map)
                .and_then(|j| Some((j.get(0, 0)?[1], j.get(1, 0)?[1])))
                .ok_or(NoCrease::Turned)?;
            if (upper && w.lo > clear) || (!upper && w.hi < clear) {
                continue;
            }
            if let Some(sign) = sign(wu) {
                if sign * way < 0.0 {
                    return Err(NoCrease::Turned);
                }
                way = sign;
                continue;
            }
            if thin {
                return Err(NoCrease::Turned);
            }
            let m = 0.5 * (a + b);
            stack.extend([(ku, a, m), (ku, m, b)]);
        }
        crossed += u32::from(way != 0.0);
    }
    if crossed > 1 {
        return Err(NoCrease::Turned);
    }
    let tall = vs[1] - vs[0];
    let ask = |span: [usize; 2], [a, b, c, d]: [f64; 4], over: [Ivl; 2]| -> Said {
        let shown = net
            .partials_over_piece_mapped::<1>(span, over, &map)
            .and_then(|j| {
                let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
                sv[1]
                    .is_positive()
                    .then(|| sign(su[0] * sv[1] - su[1] * sv[0]))
                    .flatten()
            });
        (shown, (b - a) * tall > (d - c) * wide)
    };
    alike(net, kept, [us, vs], (budget, stop), ask).map(|_| ())
}

/// The one fork of the decision site `BallsCover` (row PF7108): whether the ball of `blend`, which
/// folds over the spine parameters `over`, is traced on, its round to be cut along its crease:
/// the mark for the body the cut makes. `None` where the fold is refused, as Prove and Defer
/// refuse every one.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn creases(
    proofs: Proofs,
    blend: &Blend,
    over: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mark>, TraceError> {
    let cut = proofs
        .fork_decision(
            DecisionSite::BallsCover,
            budget,
            (),
            |_, ()| Ok(Ok(false)),
            |budget, lic, ()| sampled::creases(lic, blend, over, budget, stop),
        )
        .unwrap_or_else(|never: Infallible| match never {});
    let mark = cut.mark();
    Ok(cut.settle_with(|_| ())?.then_some(mark).flatten())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_nurbs_surface::Net;

    /// The flat sheet `(c (v u + u^3), v, 0)` over `[-1, 1]^2`: its normal is `c (v + 3 u^2)`
    /// up, so it is folded inside the parabola `u^2 = -v / 3`, and it crosses itself on `x = 0`,
    /// at the images `u = -+sqrt(-v)`, which end at `u = v = 0`: a round's end in its own terms.
    fn sheet(c: f64) -> NurbsSurface<3> {
        let u3 = [-1.0, 1.0, -1.0, 1.0];
        let u1 = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
        let mut points = Vec::new();
        for (cube, line) in u3.into_iter().zip(u1) {
            for v in [-1.0, 1.0] {
                points.push([c * (v * line + cube), v, 0.0]);
            }
        }
        let clamped = |p: usize| {
            let k = [vec![-1.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, k).unwrap()
        };
        NurbsSurface::new(
            clamped(3),
            clamped(1),
            Net::new(4, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// A ball's centre on a line along `x`, `s = u`, far under the sheet.
    fn under() -> Centres {
        let mut series: [Vec<Vec3>; DERIVS] = Default::default();
        let [c, c1, ..] = &mut series;
        *c = vec![Vec3::new(0.0, 0.0, -100.0), Vec3::new(2.0, 0.0, 0.0)];
        *c1 = vec![Vec3::new(1.0, 0.0, 0.0)];
        Centres {
            origin: Point3::new(-2.0, 0.0, -100.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            span: [-2.0, 2.0],
            radius: 100.0,
            series,
            stations: vec![
                (-2.0, -2.0, [Point2::ORIGIN; 2]),
                (2.0, 2.0, [Point2::ORIGIN; 2]),
            ],
            marks: [-2.0, 2.0]
                .map(|x| Ball {
                    centre: Vec3::new(x, 0.0, -100.0),
                    radius: 100.0,
                })
                .to_vec(),
        }
    }

    /// Review 1285B: a step of the solve may put the two stations any finite distance apart.
    /// Past the span it is declined before anything is summed over it; just inside, near the
    /// widest two stations of the curve stand, it is read.
    #[test]
    fn a_step_past_the_curves_span_is_declined() {
        let mut c = under();
        c.span = [-1e-3, 1e-3];
        let apart = |q: f64| Meet {
            at: ORIGIN,
            m: 0.0,
            q,
        };
        assert!(c.contact(&apart(0.999e-6)).is_some());
        for q in [1.1e-6, 1.0, 1e30, f64::MAX, f64::INFINITY] {
            assert!(c.contact(&apart(q)).is_none(), "{q}");
            assert!(c.corrected(apart(q), &[0.0, 0.0, 0.0, 0.0, 1.0]).is_none());
            assert!(c.heading(&apart(q), &[0.0, 0.0, 0.0, 0.0, 1.0]).is_none());
        }
    }

    /// The crease up to where its images stand `y` off the tip, and then run on: to the tip
    /// itself (`met` false, the ends as they were first cut) or to where their directions meet.
    fn image(y: f64, side: f64, met: bool) -> (Curve, Curve2, Extent1d) {
        let mut at: Vec<([f64; 2], [f64; 2])> = Vec::new();
        let mut ws = Vec::new();
        let mut z = 1.0;
        while z > 1.0001 * y {
            ws.push(-z * z);
            z *= 0.8;
        }
        ws.push(-y * y);
        for w in &ws {
            let u = (-w).sqrt();
            at.push(([side * u, *w], [-side * 0.5 / u, 1.0]));
        }
        let tip = if met { y * y } else { 0.0 };
        let slope = -2.0 * side * y / (tip + y * y) + side * 0.5 / y;
        ws.push(tip);
        at.push(([0.0, tip], [slope, 1.0]));
        let line: Vec<_> = ws
            .iter()
            .map(|w| ([0.0, *w, 0.0], [0.0, 1.0, 0.0]))
            .collect();
        (
            Curve::Nurbs(Arc::new(hermite(&ws, &line).unwrap())),
            Curve2::Nurbs(Arc::new(hermite(&ws, &at).unwrap())),
            Extent1d::new(-1.0, tip).unwrap(),
        )
    }

    /// Run on to where its images' directions meet, the crease keeps clear of the fold, and both
    /// parts are shown to face one way and to be one sheet beside the tip; ended at the tip
    /// itself, a reversed speck is left in each, a hundredth of a millimetre long, `4e-9` deep,
    /// far under any tolerance on the edge, and no part passes.
    #[test]
    fn a_reversed_speck_beside_the_tip_is_seen_under_the_tolerance() {
        let (net, centres, stop) = (sheet(1.0), under(), Stop::new());
        let mut budget = Budget::unlimited();
        for y in [0.3, 0.01] {
            for (met, side) in [(true, -1.0), (true, 1.0), (false, -1.0), (false, 1.0)] {
                let (_, image, over) = image(y, side, met);
                let rails = Extent1d::new(-1.5, 1.5).unwrap();
                let edge = risen(&image, over, rails, (&mut budget, &stop)).unwrap();
                let kept = Kept {
                    edge: &edge,
                    low: side < 0.0,
                };
                let ends = [-1.0, 1.0];
                let want = |ok| if met { Ok(ok) } else { Err(NoCrease::Turned) };
                let work = (&mut budget, &stop);
                let faces = one_facing(&centres, (&net, 1.0), &kept, ends, work);
                assert_eq!(faces, want(1.0), "{y} {side}");
                let work = (&mut budget, &stop);
                let sheet = one_sheet(&net, &image, over, [0.75, 1.0], &kept, ends, work);
                assert_eq!(sheet.map(|()| 1.0), want(1.0), "{y} {side}");
            }
        }
    }

    /// The whole sheet is not one-facing: a cut that keeps the fold is refused.
    #[test]
    fn a_part_that_keeps_the_fold_is_refused() {
        let (net, centres, stop) = (sheet(1.0), under(), Stop::new());
        let (_, image, over) = image(0.3, 1.0, true);
        let mut budget = Budget::unlimited();
        let rails = Extent1d::new(-1.5, 1.5).unwrap();
        let edge = risen(&image, over, rails, (&mut budget, &stop)).unwrap();
        let kept = Kept {
            edge: &edge,
            low: true,
        };
        let ends = [-1.0, 1.0];
        let got = one_facing(&centres, (&net, 1.0), &kept, ends, (&mut budget, &stop));
        assert_eq!(got, Err(NoCrease::Turned));
    }

    /// A centre a rounding from the plane `z = x`, on the side of lower `z`: `x = A + 15 h / 32`
    /// and `z = A + 3 h / 64`, `h` the spacing of the numbers at `A = 1.5`. Evaluated, it is on
    /// the plane's other side; its enclosure holds it where it is, and so gives no side.
    #[test]
    fn a_centre_is_held_where_its_series_puts_it_and_not_where_it_evaluates() {
        let (a, h) = (1.5, f64::EPSILON);
        let mut centres = under();
        centres.span = [-1.0, 1.0];
        centres.stations = vec![
            (-1.0, -1.0, [Point2::ORIGIN; 2]),
            (1.0, 1.0, [Point2::ORIGIN; 2]),
        ];
        let [c, c1, ..] = &mut centres.series;
        *c = vec![
            Vec3::new(a, 0.0, a),
            Vec3::new(15.0 / 16.0 * h, 0.0, 9.0 / 16.0 * h),
            Vec3::new(0.0, 0.0, 15.0 / 32.0 * h),
        ];
        *c1 = differentiated(c, 1.0);
        let [read, ..] = centres.at(0.5);
        assert_eq!((read.x, read.z), (a, a + h));
        // each of the two is between `A` and the next number
        let held = centres.held([0.5, 0.5], centres.speed()).unwrap();
        for x in [held.at[0], held.at[2]] {
            assert!(x.lo <= a && x.hi >= a + h, "{x:?}");
            assert!(x.hi - x.lo < 40.0 * h, "{x:?}");
        }
        assert_eq!(sign(held.at[2] - held.at[0]), None);
    }

    /// Over a piece of the run the centre stays within what is said of it, across the stations
    /// where its reach takes another pace, and past the last of them.
    #[test]
    fn a_centre_is_held_over_every_station_piece_a_box_meets() {
        let mut centres = under();
        centres.stations = [(-2.0, -2.0), (-1.0, 0.0), (1.5, 0.5), (2.0, 2.0)]
            .map(|(s, t)| (s, t, [Point2::ORIGIN; 2]))
            .to_vec();
        let mut series = vec![
            Vec3::new(3.0, -1.0, 7.0),
            Vec3::new(2.0, 0.5, 0.0),
            Vec3::new(0.0, 0.3, -0.4),
            Vec3::new(0.1, 0.0, 0.2),
        ];
        for slot in &mut centres.series {
            let next = differentiated(&series, 0.5);
            *slot = core::mem::replace(&mut series, next);
        }
        let speed = centres.speed();
        for [t0, t1] in [[-2.0, 2.0], [-0.1, 0.1], [0.4, 0.6], [0.5, 0.5], [1.9, 2.3]] {
            let held = centres.held([t0, t1], speed).unwrap();
            let mut far = 0.0_f64;
            for k in 0..=200 {
                let t = (t0 + (t1 - t0) * f64::from(k) / 200.0).min(2.0);
                // the pieces' chords, by hand
                let s = if t < 0.0 {
                    -1.0 + 0.5 * t
                } else if t < 0.5 {
                    -1.0 + 5.0 * t
                } else {
                    1.5 + (t - 0.5) / 3.0
                };
                let x = 0.5 * s;
                let (t2, t3) = (2.0 * x * x - 1.0, 4.0 * x * x * x - 3.0 * x);
                let c = Vec3::new(
                    3.0 + 2.0 * x + 0.1 * t3,
                    -1.0 + 0.5 * x + 0.3 * t2,
                    7.0 - 0.4 * t2 + 0.2 * t3,
                );
                let [cx, cy, cz] = held.at.map(Ivl::mid);
                far = far.max((c - Vec3::new(cx, cy, cz)).length());
            }
            assert!(far <= held.by + 1e-14, "{t0} {t1}: {far} {}", held.by);
        }
    }

    /// A polynomial in `(x, v)`: the coefficient of `x^i v^j` at `[i][j]`.
    type Poly = Vec<Vec<f64>>;

    fn sum(a: &Poly, b: &Poly, by: f64) -> Poly {
        let at =
            |p: &Poly, i: usize, j: usize| p.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
        (0..a.len().max(b.len()))
            .map(|i| (0..4).map(|j| at(a, i, j) + by * at(b, i, j)).collect())
            .collect()
    }

    fn product(a: &Poly, b: &Poly) -> Poly {
        let mut out = vec![vec![0.0; 4]; a.len() + b.len() - 1];
        for (i, r) in a.iter().enumerate() {
            for (j, x) in r.iter().enumerate() {
                for (k, s) in b.iter().enumerate() {
                    for (l, y) in s.iter().enumerate().filter(|(l, _)| j + l < 4) {
                        out[i + k][j + l] += x * y;
                    }
                }
            }
        }
        out
    }

    /// `(T, W, 0)` over the unit square with `W = v + 4 u (1 - u)` and
    /// `T = u + 4 H(u) (W / 0.855)^2 (W - 0.98)`, `H` a cubic step over `[0.45, 0.55]`.
    fn arch() -> NurbsSurface<3> {
        let binomial =
            |n: usize, k: usize| (0..k).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64);
        let mut points = Vec::new();
        for (n, [a, b]) in [[0.0, 0.45], [0.45, 0.55], [0.55, 1.0]].iter().enumerate() {
            let u: Poly = vec![vec![*a], vec![b - a]];
            let w = sum(&vec![vec![0.0, 1.0]], &sum(&u, &product(&u, &u), -1.0), 4.0);
            let h: Poly = match n {
                0 => vec![vec![0.0]],
                1 => vec![vec![0.0], vec![0.0], vec![3.0], vec![-2.0]],
                _ => vec![vec![1.0]],
            };
            let cube = product(&product(&w, &w), &sum(&w, &vec![vec![1.0]], -0.98));
            let t = sum(&u, &product(&h, &cube), 4.0 / (0.855 * 0.855));
            // the coefficient of `x^i v^j` spread over the Bernstein net of degrees 9 and 3
            let net = |p: &Poly, k: usize, l: usize| {
                let mut out = 0.0;
                for (i, r) in p.iter().enumerate().take(k + 1) {
                    for (j, c) in r.iter().enumerate().take(l + 1) {
                        out +=
                            c * binomial(k, i) / binomial(9, i) * binomial(l, j) / binomial(3, j);
                    }
                }
                out
            };
            // the pieces meet: the first row of each is the last of the one before
            for k in usize::from(n > 0)..=9 {
                points.extend((0..=3).map(|l| [net(&t, k, l), net(&w, k, l), 0.0]));
            }
        }
        let ku = [vec![0.0; 10], vec![0.45; 9], vec![0.55; 9], vec![1.0; 10]].concat();
        let kv = [vec![0.0; 4], vec![1.0; 4]].concat();
        NurbsSurface::new(
            KnotVector::new(9, ku).unwrap(),
            KnotVector::new(3, kv).unwrap(),
            Net::new(28, 4, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// A sheet that rises with `v`, turns one way everywhere (the determinant is 1 and more) and
    /// rises up the crease's side, and yet takes two points to one: the level between them leaves
    /// through the lower row and comes back. That row shows it.
    #[test]
    fn a_level_that_leaves_through_a_row_and_comes_back_is_seen() {
        let (net, stop) = (arch(), Stop::new());
        let mut budget = Budget::unlimited();
        let at = |u: f64| {
            net.jet::<1>([u, 0.105], [Approach::Above; 2])
                .unwrap()
                .point()
        };
        for p in [at(0.25), at(0.75)] {
            for (x, want) in p.into_iter().zip([0.25, 0.855, 0.0]) {
                assert!((x - want).abs() < 1e-12, "{p:?}");
            }
        }
        // the crease's side `u = 1 - v^2 / 2`, both points on its lower side
        let knots = KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap();
        let side = NurbsCurve::new(knots, vec![[1.0, 0.0], [1.0, 0.5], [0.5, 1.0]], None);
        let image = Curve2::Nurbs(Arc::new(side.unwrap()));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let rails = Extent1d::new(-0.5, 1.5).unwrap();
        let edge = risen(&image, over, rails, (&mut budget, &stop)).unwrap();
        let kept = Kept {
            edge: &edge,
            low: true,
        };
        let work = (&mut budget, &stop);
        let got = one_sheet(&net, &image, over, [0.0, 1.0], &kept, [0.0, 1.0], work);
        assert_eq!(got, Err(NoCrease::Turned));
    }
}
