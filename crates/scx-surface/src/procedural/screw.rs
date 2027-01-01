// Written for solidcorex. Apache-2.0.
//! The screw motion of a [`super::Sweep`] (research 75 §13.29): a profile point `P` turned
//! by `theta` about the axis through `o` along the unit `k`, lifted `lambda theta` along it
//! (`lambda = pitch / (2 pi)`), and first moved `delta(theta)` along the unit radial
//! direction `e` (the radial law, piecewise linear in `theta`, held beyond its ends):
//!
//! `S(t, v) = o + k (k . (P - o) + lambda theta) + R(theta) (r + e delta(theta))`,
//! `r = P - o - k (k . (P - o))`.
//!
//! The net's knots across the turns are the stations `t_0 < .. < t_n` (radians). On the
//! span `[t_i, t_i+1]` of width `w` and middle `m`, with `tau = tan(w / 4)` and
//! `x = (2 tau / w) (t - m)`, the definition's angle is `theta = m + 2 atan x`: the angle
//! the net's rational quadratic arc (weights `1, cos(w / 2), 1`) turns a point to at the
//! same parameter, so the definition and the net are compared point for point and
//! `theta(t_i) = t_i`.
//!
//! The motion at a fixed angle is affine in the point, so the net is the profile's net
//! carried by the arc, and its gap from the definition is the same for every profile point:
//! per span, along `k` the lift's `|lambda| E_l(x)` and square to it the offset's
//! `|sigma| (w / 2) E_o(x)` (`sigma` the law's slope on the span). With
//! `K = 2 (1 + tau^2) atan(tau) / tau`,
//!
//! - `E_l(x) = K x / (1 + x^2) - 2 atan x`, odd, nought at `0, +-tau`, its extreme at
//!   `x*^2 = (K - 2) / (K + 2)` ([`lift_error_bound`]);
//! - `E_o(x) = (x (1 - tau^2) / tau - A (1 - x^2), tau + x^2 / tau - 2 x A) / (1 + x^2)`,
//!   `A = atan x / atan tau`, its largest length by interval branch and bound
//!   ([`offset_error_bound`]).
//!
//! Both are enclosed in rounded interval arithmetic (`atan` by its alternating series with
//! its remainder), never sampled, over an interval of `tau` that holds every span of a
//! group. Ported from the pin's `surface::procedural_sweep`; its one slope over a whole
//! range is the law's slope on each span here.

use core::f64::consts::{FRAC_PI_4, TAU};
use std::collections::BTreeMap;

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::{FLAT, ProceduralError};

/// The largest half angle of a span: a span turns at most `pi / 4`, so `tau <= tan(pi / 16)`.
pub(crate) const MAX_HALF_ANGLE: f64 = TAU / 16.0;

/// The most spans each whole turn of a screw is cut into: the pin's
/// `SMLIB_SCREW_MAX_STATIONS` (12 000, solidcore-sweep `screw::MAX_STATIONS`), which bounds a
/// screw sweep's spans in all at its caller's tolerance. Here the stations hold the
/// resolution's net goal (a third of its zone), so a long screw needs more spans than the
/// pin's in all; the bound is per whole turn begun ([`most_spans`], PF1732), the memory it
/// guards growing with the turns asked for, and a screw of one turn or less keeps the pin's
/// 12 000.
pub(crate) const MAX_SPANS_PER_TURN: usize = 12_000;

/// The most spans a screw over `width` radians of turn is cut into: [`MAX_SPANS_PER_TURN`]
/// for each whole turn begun, at least one turn's.
pub(crate) fn most_spans(width: f64) -> usize {
    let turns = (width / TAU).ceil();
    let turns = if turns >= 1.0 { turns as usize } else { 1 };
    MAX_SPANS_PER_TURN.saturating_mul(turns)
}

/// The rounding of an angle on the turn `[lo, hi]`: 64 roundings of its largest end.
fn turn_slack(lo: f64, hi: f64) -> f64 {
    64.0 * f64::EPSILON * (lo.abs().max(hi.abs()) + 1.0)
}

/// The most terms of an alternating series.
const SERIES_TERMS: u32 = 64;

/// How close (relative) the offset bound's branch and bound comes to a value it takes.
const SUP_REL: f64 = 1e-3;

/// The most splits of the offset bound's branch and bound.
const SUP_STEPS: usize = 4096;

/// The most rounds of the station choice.
const CHOICE_ROUNDS: usize = 64;

/// `2^-64`.
const TINY_REL: f64 = 5.421010862427522e-20;

// ---------------------------------------------------------------- the bounds

/// `sum_{n >= 0} (-1)^n c(n) p0 r^n` enclosed, for `0 <= p0`, `0 <= r` and terms that fall
/// in size from the first: the partial sum until a term is below `2^-64` of the sum or after
/// [`SERIES_TERMS`] terms, widened by the first term left out, which bounds the rest. `p0`
/// and `r` are intervals, so the sum holds for every series they hold.
fn alternating(p0: Ivl, r: Ivl, c: impl Fn(u32) -> Ivl) -> Ivl {
    let mut power = p0;
    let mut sum = Ivl::from(0.0);
    let mut n = 0;
    while n < SERIES_TERMS {
        let term = c(n) * power;
        sum = if n % 2 == 0 { sum + term } else { sum - term };
        power = power * r;
        n += 1;
        if (c(n) * power).mag() <= sum.mig() * TINY_REL {
            break;
        }
    }
    let rest = (c(n) * power).mag();
    sum + Ivl::new(-rest, rest)
}

/// `1 / m` enclosed.
fn reciprocal(m: u32) -> Ivl {
    Ivl::from(1.0) / Ivl::from(f64::from(m))
}

/// `atan(x)` enclosed for `0 <= x <= 1/2` by its series (the whole line outside).
fn atan_point(x: f64) -> Ivl {
    if !(0.0..=0.5).contains(&x) {
        return Ivl::whole();
    }
    let xi = Ivl::from(x);
    alternating(xi, xi * xi, |n| reciprocal(2 * n + 1))
}

/// `atan` over `x`, `0 <= x <= 1/2` (it rises).
fn atan_ivl(x: Ivl) -> Ivl {
    Ivl::new(atan_point(x.lo).lo, atan_point(x.hi).hi)
}

/// `max |E_l|` over a span, for every `tau` in `tau` (`0 < tau <= 1/2`), enclosed from
/// above (infinite outside): how far, in radians of turn, the net's rational quadratic lift
/// leads or lags the true one. `E_l` is a difference of numbers far larger than it, so it
/// and `K - 2` are taken as their own series, which do not cancel:
///
/// - `K - 2 = 4 sum_{n >= 1} (-1)^(n-1) tau^(2n) / (4 n^2 - 1)`;
/// - `E_l(x) = (K - 2) x / (1 + x^2) + 2 sum_{i >= 1} (-1)^i 2i / (2i + 1) x^(2i+1)`,
///
/// both alternating with falling terms; `E_l` is taken at an interval holding `x*`.
pub(crate) fn lift_error_bound(tau: Ivl) -> f64 {
    if !(tau.lo > 0.0 && tau.hi <= 0.5) {
        return f64::INFINITY;
    }
    let one = Ivl::from(1.0);
    let four = Ivl::from(4.0);
    let t2 = tau * tau;
    let kappa = four * alternating(t2, t2, |n| reciprocal((2 * n + 1) * (2 * n + 3)));
    let x2 = kappa / (four + kappa);
    let x = x2.sqrt();
    let x3 = x * x2;
    let series = alternating(x3, x2, |n| {
        Ivl::from(f64::from(2 * n + 2)) * reciprocal(2 * n + 3)
    });
    let e = kappa * x / (one + x2) - Ivl::from(2.0) * series;
    e.mag()
}

/// `|E_o|^2` over `x`, for every `tau` in `tau`.
pub(crate) fn offset_error_sq(tau: Ivl, x: Ivl) -> Ivl {
    let one = Ivl::from(1.0);
    let two = Ivl::from(2.0);
    let a = atan_ivl(x) / atan_ivl(tau);
    let x2 = x * x;
    let den = one + x2;
    let ex = (x * (one - tau * tau) / tau - a * (one - x2)) / den;
    let ey = (tau + x2 / tau - two * x * a) / den;
    ex * ex + ey * ey
}

/// The largest `|E_o|` over a span, for every `tau` in `tau`, enclosed from above by
/// interval branch and bound over `[0, tau]` (`|E_o|` is even): the box of the largest upper
/// end is split until it is within [`SUP_REL`] of a value the function takes, or after
/// [`SUP_STEPS`] splits; the answer is that box's upper end, which no box exceeds.
pub(crate) fn offset_error_bound(tau: Ivl) -> f64 {
    if !(tau.lo > 0.0 && tau.hi <= 0.5) {
        return f64::INFINITY;
    }
    let top = tau.hi;
    let f = |lo: f64, hi: f64| offset_error_sq(tau, Ivl::new(lo, hi));
    let mut boxes: Vec<(f64, f64, f64)> = vec![(f(0.0, top).hi, 0.0, top)];
    let mut lower = f(0.0, 0.0).lo.max(f(top, top).lo);
    for _ in 0..SUP_STEPS {
        let Some((at, &(up, lo, hi))) = boxes
            .iter()
            .enumerate()
            .max_by(|x, y| x.1.0.total_cmp(&y.1.0))
        else {
            break;
        };
        let mid = 0.5 * (lo + hi);
        let open = up > lower + SUP_REL * lower.abs();
        if !(open && lo < mid && mid < hi) {
            return Ivl::new(0.0, up).sqrt().hi;
        }
        boxes.swap_remove(at);
        lower = lower.max(f(mid, mid).lo);
        boxes.push((f(lo, mid).hi, lo, mid));
        boxes.push((f(mid, hi).hi, mid, hi));
    }
    let up = boxes.iter().fold(0.0_f64, |m, b| m.max(b.0));
    Ivl::new(0.0, up).sqrt().hi
}

/// `2 pi` enclosed, in `T`.
fn tau_in<T: Ring>() -> T {
    T::lift(TAU).join_padded(T::lift(TAU), TAU * f64::EPSILON)
}

// ---------------------------------------------------------------- the radial law

/// The radial law of a screw: an offset along a direction square to the axis, piecewise
/// linear in the turn through `(angles, offsets)` and held beyond its ends.
#[derive(Debug, Clone, PartialEq)]
pub struct RadialLaw {
    direction: UnitVec3,
    angles: Vec<f64>,
    offsets: Vec<f64>,
    /// Every offset is nought ([`RadialLaw::is_nought`]), told once: a law may be long.
    nought: bool,
}

/// Where a turn lies in a law: on a held stretch, or on the segment from `angles[i]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Segment {
    Held(f64),
    Linear(usize),
}

impl RadialLaw {
    /// The law moving the profile `offsets[i]` along `direction` at the turn `angles[i]`
    /// (radians, strictly ascending), linear between and held beyond.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Law`] (`Refused`) for a zero or non-finite direction, no angles,
    /// angles and offsets of different counts, a value that is not finite, or angles not
    /// strictly ascending.
    pub fn new(
        direction: Vec3,
        angles: Vec<f64>,
        offsets: Vec<f64>,
    ) -> Result<Self, ProceduralError> {
        let direction = direction
            .normalized()
            .filter(|_| direction.is_finite())
            .ok_or(ProceduralError::Law)?;
        Self::along(direction, angles, offsets)
    }

    /// [`RadialLaw::new`] along a unit `direction`, kept to the bit: a stored law read back
    /// as it was written.
    ///
    /// # Errors
    ///
    /// As [`RadialLaw::new`].
    pub fn along(
        direction: UnitVec3,
        angles: Vec<f64>,
        offsets: Vec<f64>,
    ) -> Result<Self, ProceduralError> {
        let bad = ProceduralError::Law;
        if angles.is_empty() || angles.len() != offsets.len() {
            return Err(bad);
        }
        if !angles.iter().chain(&offsets).all(|x| x.is_finite()) {
            return Err(bad);
        }
        if angles.windows(2).any(|w| !matches!(w, [a, b] if a < b)) {
            return Err(bad);
        }
        Ok(Self {
            direction,
            angles,
            nought: offsets.iter().all(|&o| o == 0.0),
            offsets,
        })
    }

    /// The direction the offsets move along.
    #[must_use]
    pub const fn direction(&self) -> UnitVec3 {
        self.direction
    }

    /// The angles of the law's points, ascending.
    #[must_use]
    pub fn angles(&self) -> &[f64] {
        &self.angles
    }

    /// The offsets at [`RadialLaw::angles`].
    #[must_use]
    pub fn offsets(&self) -> &[f64] {
        &self.offsets
    }

    /// The offset at the turn `a`.
    #[must_use]
    pub fn offset(&self, a: f64) -> f64 {
        self.offset_on(self.segment(a), a)
    }

    /// The stretch that holds `at`: past the ends, held; inside, the segment it lies on (at
    /// a law point, the segment that starts there; at the last, the one that ends there).
    pub(crate) fn segment(&self, at: f64) -> Segment {
        let (Some(&first), Some(&last)) = (self.offsets.first(), self.offsets.last()) else {
            return Segment::Held(0.0);
        };
        let k = self.angles.partition_point(|&a| a <= at);
        if k == 0 {
            Segment::Held(first)
        } else if k >= self.angles.len() {
            if self.angles.last() == Some(&at) && k >= 2 {
                Segment::Linear(k - 2)
            } else {
                Segment::Held(last)
            }
        } else {
            Segment::Linear(k - 1)
        }
    }

    /// The stretch a span starting at `t0` lies on: the one immediately right of `t0` (at a
    /// law point, the segment that starts there; at or past the last, held). A span's
    /// middle can round onto the law angle that ends it (review 1218zz48: `[b.next_down(),
    /// b]`), and [`RadialLaw::segment`] at the last angle gives the segment that ends there,
    /// so a span is read here from its lower station, never from its middle.
    pub(crate) fn segment_after(&self, t0: f64) -> Segment {
        let (Some(&first), Some(&last)) = (self.offsets.first(), self.offsets.last()) else {
            return Segment::Held(0.0);
        };
        match self.angles.partition_point(|&a| a <= t0) {
            0 => Segment::Held(first),
            k if k >= self.angles.len() => Segment::Held(last),
            k => Segment::Linear(k - 1),
        }
    }

    /// The ends of segment `i`: `(a0, o0, a1, o1)`.
    fn ends(&self, i: usize) -> Option<(f64, f64, f64, f64)> {
        let (&a0, &a1) = (self.angles.get(i)?, self.angles.get(i + 1)?);
        let (&o0, &o1) = (self.offsets.get(i)?, self.offsets.get(i + 1)?);
        Some((a0, o0, a1, o1))
    }

    /// The offset at `theta` on the stretch `seg`, in `T`.
    pub(crate) fn offset_on<T: Ring>(&self, seg: Segment, theta: T) -> T {
        match seg {
            Segment::Held(v) => T::lift(v),
            Segment::Linear(i) => self.ends(i).map_or_else(
                || T::lift(0.0),
                |(a0, o0, a1, o1)| {
                    let (a0, o0) = (T::lift(a0), T::lift(o0));
                    (T::lift(o1) - o0) * (theta - a0) / (T::lift(a1) - a0) + o0
                },
            ),
        }
    }

    /// The slope of the stretch `seg` (`0` held), in `f64` and enclosed.
    pub(crate) fn slope(&self, seg: Segment) -> (f64, Ivl) {
        match seg {
            Segment::Held(_) => (0.0, Ivl::from(0.0)),
            Segment::Linear(i) => self.ends(i).map_or_else(
                || (0.0, Ivl::from(0.0)),
                |(a0, o0, a1, o1)| {
                    let x = (Ivl::from(o1) - Ivl::from(o0)) / (Ivl::from(a1) - Ivl::from(a0));
                    ((o1 - o0) / (a1 - a0), x)
                },
            ),
        }
    }

    /// Every offset nought: the law moves nothing.
    #[must_use]
    pub const fn is_nought(&self) -> bool {
        self.nought
    }

    /// The law of the turn run the other way, `delta'(-a) = delta(a)`, exactly.
    pub(crate) fn reversed(&self) -> Self {
        Self {
            direction: self.direction,
            angles: self.angles.iter().rev().map(|&a| -a).collect(),
            offsets: self.offsets.iter().rev().copied().collect(),
            nought: self.nought,
        }
    }
}

// ---------------------------------------------------------------- the screw

/// A screw motion over a turn: the axis, the pitch (the rise per whole turn, signed: right
/// handed about the axis where positive), the radial law, and the stations the turn is cut
/// at, chosen so the net is within the resolution's net goal of the definition.
#[derive(Debug, Clone, PartialEq)]
pub struct Screw {
    origin: Point3,
    axis: UnitVec3,
    pitch: f64,
    law: Option<RadialLaw>,
    /// The law's direction made square to the axis (`0` without a law).
    radial: Vec3,
    stations: Vec<f64>,
    turn: Extent1d,
    approx: f64,
    /// [`Screw::smooth_across_stations`], decided once from the law and stations (it is read
    /// for every piece of a gap search, row PF1756).
    smooth: bool,
    /// The largest jump of `theta'` at any station ([`Screw::turn_rate_jump`]), decided once.
    kink: f64,
}

/// One span's data: its ends, middle, the `x` scale `2 tau / w`, and the law's stretch.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Span {
    pub(crate) t0: f64,
    pub(crate) t1: f64,
    pub(crate) seg: Segment,
}

/// A complex number `(re, im)`.
type C = (f64, f64);

/// The orders of a screw's `u` derivatives [`Screw::turns`] keeps.
const TURNS_KEPT: usize = 8;

/// A screw's `u` derivatives at one `u` ([`Screw::turn_jet`] for each order to `n`), read
/// once by [`Screw::turns`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct Turns {
    at: [(C, f64, f64); TURNS_KEPT],
    n: usize,
}

/// What [`Screw::place`] reads of one profile point at any angle ([`Screw::placing`]): the
/// screw's origin `o` and axis `k`, the point's part `along` the axis, its radial part `r`
/// and `kr = k x r`.
#[derive(Debug, Clone, Copy)]
struct Placing<T> {
    o: Point3<T>,
    k: Vec3<T>,
    along: T,
    r: Vec3<T>,
    kr: Vec3<T>,
}

/// The part of a screw's `u` derivatives at one `u` that every order reads
/// ([`Screw::turn_jet`]): the span's law segment, middle `m` and scale `a`, `x = a (u - m)`,
/// `q = 1 / (1 - i x)` and `e^(i m)`.
#[derive(Debug, Clone, Copy)]
struct TurnBase {
    seg: Segment,
    m: f64,
    a: f64,
    x: f64,
    q: C,
    em: C,
}

impl TurnBase {
    /// Order `i` of `s`'s turn here: `(E^(i), theta^(i), delta^(i))` for `E = e^(i theta)`.
    fn order(&self, s: &Screw, i: usize) -> (C, f64, f64) {
        let Self {
            seg,
            m,
            a,
            x,
            q,
            em,
        } = *self;
        let ia: C = (0.0, a);
        // n! (ia)^n q^(n+1)
        let term = |n: usize| {
            let mut z = q;
            let mut f = 1.0;
            for j in 1..=n {
                z = cmul(cmul(z, ia), q);
                f *= j as f64;
            }
            (z.0 * f, z.1 * f)
        };
        let e = if i == 0 {
            cmul(em, (2.0 * q.0 - 1.0, 2.0 * q.1))
        } else {
            let z = term(i);
            cmul(em, (2.0 * z.0, 2.0 * z.1))
        };
        let theta = if i == 0 {
            m + 2.0 * fmath::atan(x)
        } else {
            2.0 * a * term(i - 1).0
        };
        let delta = match &s.law {
            None => 0.0,
            Some(l) if i == 0 => l.offset_on(seg, theta),
            Some(l) => l.slope(seg).0 * theta,
        };
        (e, theta, delta)
    }
}

const fn cmul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// The largest gap of the net from the definition over a set of stations, split into its
/// lift and offset parts (each the largest over the spans).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Gap {
    total: f64,
    lift: f64,
    offset: f64,
}

/// `[b0, b1]` cut into `n` equal spans, the last station `b1` exactly.
fn split(b0: f64, b1: f64, n: usize) -> impl Iterator<Item = f64> {
    let w = b1 - b0;
    (0..n)
        .map(move |k| b0 + w * (k as f64 / n as f64))
        .chain([b1])
}

/// A screw's checked motion before its stations are chosen.
#[derive(Debug, Clone, PartialEq)]
struct Unstationed {
    origin: Point3,
    axis: UnitVec3,
    pitch: f64,
    law: Option<RadialLaw>,
    radial: Vec3,
}

/// The first of the law's ascending `angles` strictly inside the ascending `stations`' turn
/// that no station equals (exactly, so `-0.0` holds `0.0`): a span over it would read the
/// law's two stretches as one ([`RadialLaw::segment_after`]). Angles outside the turn are
/// free. One walk over both lists.
fn unstationed_break(angles: &[f64], stations: &[f64]) -> Option<f64> {
    let (&lo, &hi) = (stations.first()?, stations.last()?);
    let mut at = stations.iter().copied().peekable();
    for &a in angles {
        if a <= lo {
            continue;
        }
        if a >= hi {
            break;
        }
        while at.next_if(|&t| t < a).is_some() {}
        if at.peek() != Some(&a) {
            return Some(a);
        }
    }
    None
}

impl Unstationed {
    /// The checked motion.
    fn new(
        origin: Point3,
        axis: Vec3,
        pitch: f64,
        law: Option<RadialLaw>,
    ) -> Result<Self, ProceduralError> {
        if !(origin.is_finite() && axis.is_finite() && pitch.is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        let axis = axis.normalized().ok_or(ProceduralError::ZeroDirection)?;
        Self::unit(origin, axis, pitch, law)
    }

    /// [`Unstationed::new`] about a unit `axis`, kept as it is.
    fn unit(
        origin: Point3,
        axis: UnitVec3,
        pitch: f64,
        law: Option<RadialLaw>,
    ) -> Result<Self, ProceduralError> {
        if !(origin.is_finite() && pitch.is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        if pitch == 0.0 && law.is_none() {
            return Err(ProceduralError::ZeroPitch);
        }
        let radial = match &law {
            None => Vec3::splat(0.0),
            Some(l) => {
                let (k, e) = (axis.as_vec(), l.direction.as_vec());
                if e.dot(k).abs() > FLAT {
                    return Err(ProceduralError::Law);
                }
                (e - k * e.dot(k))
                    .normalized()
                    .ok_or(ProceduralError::Law)?
                    .as_vec()
            }
        };
        Ok(Self {
            origin,
            axis,
            pitch,
            law,
            radial,
        })
    }

    /// The screw over `stations` after checking them, its gap bounded over them.
    fn stationed(self, stations: Vec<f64>) -> Result<Screw, ProceduralError> {
        let (Some(&lo), Some(&hi)) = (stations.first(), stations.last()) else {
            return Err(ProceduralError::Range {
                min: f64::NAN,
                max: f64::NAN,
            });
        };
        let bad = ProceduralError::Range { min: lo, max: hi };
        let ok = stations.len() >= 2
            && stations.iter().all(|t| t.is_finite())
            && stations
                .windows(2)
                .all(|w| matches!(w, [a, b] if a < b && b - a <= 2.0 * MAX_HALF_ANGLE));
        if !ok {
            return Err(bad);
        }
        if stations.len() - 1 > most_spans(hi - lo) {
            return Err(ProceduralError::TooFine {
                spans: stations.len() - 1,
            });
        }
        if let Some(angle) =
            (self.law.as_ref()).and_then(|l| unstationed_break(l.angles(), &stations))
        {
            return Err(ProceduralError::UnstationedBreak { angle });
        }
        let gap = self.gap(&stations);
        if !gap.total.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        let turn = Extent1d::new(lo, hi).ok_or(bad)?;
        let smooth = smooth_across(self.law.is_none(), &stations);
        Ok(Screw {
            origin: self.origin,
            axis: self.axis,
            pitch: self.pitch,
            law: self.law,
            radial: self.radial,
            smooth,
            kink: station_kink(&stations),
            stations,
            turn,
            approx: gap.total,
        })
    }

    /// How many equal spans the piece `[b0, b1]` (one stretch of the law) needs, at most
    /// `most`.
    fn piece(&self, b0: f64, b1: f64, goal: f64, most: usize) -> Result<usize, ProceduralError> {
        let w = b1 - b0;
        let mut n = ((w / FRAC_PI_4) * (1.0 + 1e-12)).ceil().max(1.0) as usize;
        for _ in 0..CHOICE_ROUNDS {
            if n > most {
                break;
            }
            let st: Vec<f64> = split(b0, b1, n).collect();
            let g = self.gap(&st);
            if g.total <= goal {
                return Ok(n);
            }
            let r = g.total / goal;
            // The lift's gap falls as `n^-3`, the offset's as `n^-2`.
            let grow = if g.lift >= g.offset {
                fmath::cbrt(r)
            } else {
                r.sqrt()
            };
            let next = (n as f64 * grow * 1.01).ceil();
            n = if next.is_finite() && next <= most as f64 {
                (next as usize).max(n + 1)
            } else {
                most.saturating_add(1)
            };
        }
        Err(ProceduralError::TooFine { spans: n })
    }

    /// The largest gap over `stations`, each span's lift and offset gaps enclosed over the
    /// group of spans of one law stretch and of nearly one width (`tau` over the hull of
    /// the group's widths, so any grouping is sound).
    fn gap(&self, stations: &[f64]) -> Gap {
        let lambda = (Ivl::from(self.pitch) / tau_in::<Ivl>()).mag();
        let mut groups: BTreeMap<(Option<usize>, u64), Ivl> = BTreeMap::new();
        for w in stations.windows(2) {
            let &[t0, t1] = w else { continue };
            let seg = self
                .law
                .as_ref()
                .map_or(Segment::Held(0.0), |l| l.segment_after(t0));
            let flat = self.law.as_ref().is_none_or(|l| l.slope(seg).0 == 0.0);
            let key = match seg {
                Segment::Linear(i) if !flat => Some(i),
                _ => None,
            };
            let width = Ivl::from(t1) - Ivl::from(t0);
            let bucket = (t1 - t0).to_bits() >> 20;
            groups
                .entry((key, bucket))
                .and_modify(|h| *h = h.hull(width))
                .or_insert(width);
        }
        let mut gap = Gap {
            total: 0.0,
            lift: 0.0,
            offset: 0.0,
        };
        for (&(key, _), &width) in &groups {
            let (s, c) = (width * Ivl::from(0.25)).sin_cos();
            let tau = s / c;
            let lift = if lambda == 0.0 {
                Ivl::from(0.0)
            } else {
                Ivl::from(lambda) * Ivl::from(lift_error_bound(tau))
            };
            let sigma = match (key, &self.law) {
                (Some(i), Some(l)) => l.slope(Segment::Linear(i)).1.mag(),
                _ => 0.0,
            };
            let offset = if sigma == 0.0 {
                Ivl::from(0.0)
            } else {
                Ivl::from(sigma)
                    * Ivl::from((width * Ivl::from(0.5)).hi)
                    * Ivl::from(offset_error_bound(tau))
            };
            let total = (lift * lift + offset * offset).sqrt().hi;
            gap.total = gap.total.max(total);
            gap.lift = gap.lift.max(lift.hi);
            gap.offset = gap.offset.max(offset.hi);
        }
        gap
    }
}

/// Whether a screw is one smooth formula across its stations (see
/// [`Screw::smooth_across_stations`]): no law and spans of one width to the stations' rounding.
fn smooth_across(no_law: bool, stations: &[f64]) -> bool {
    let (Some(&lo), Some(&hi)) = (stations.first(), stations.last()) else {
        return false;
    };
    let n = stations.len() - 1;
    #[allow(clippy::cast_precision_loss)]
    let w = (hi - lo) / n as f64;
    // the stations' own rounding: a few ulps of the turn's ends
    let ulps = 64.0 * f64::EPSILON * (lo.abs() + hi.abs());
    no_law
        && n > 0
        && stations
            .windows(2)
            .all(|p| matches!(p, &[a, b] if ((b - a) - w).abs() <= ulps))
}

/// The rate `theta'` at either end of the span `[t0, t1]`, as [`Screw::eval`] reads it in
/// intervals: with `a = 2 tan(w / 4) / w`, `2 a / (1 + (a w / 2)^2)` (both ends alike).
fn end_rate(t0: f64, t1: f64) -> Ivl {
    let w = Ivl::from(t1) - Ivl::from(t0);
    let (s, c) = (w * Ivl::from(0.25)).sin_cos();
    let a = s / c * Ivl::from(2.0) / w;
    let x = a * w * Ivl::from(0.5);
    a * Ivl::from(2.0) / (Ivl::from(1.0) + x * x)
}

/// The largest jump of `theta'` at any interior station, enclosed from above
/// ([`Screw::turn_rate_jump`]); nought for one span.
fn station_kink(stations: &[f64]) -> f64 {
    let rates: Vec<Ivl> = stations
        .windows(2)
        .filter_map(|w| match w {
            &[a, b] => Some(end_rate(a, b)),
            _ => None,
        })
        .collect();
    rates
        .windows(2)
        .filter_map(|r| match r {
            &[a, b] => Some((a - b).mag()),
            _ => None,
        })
        .fold(0.0, f64::max)
}

impl Screw {
    /// The most spans each whole turn of a screw is cut into (the pin's 12 000 per screw,
    /// per whole turn here): one that needs more than [`Screw::most_spans`] is
    /// [`ProceduralError::TooFine`].
    pub const MAX_SPANS_PER_TURN: usize = MAX_SPANS_PER_TURN;

    /// The most spans a screw over `width` radians of turn is cut into:
    /// [`Screw::MAX_SPANS_PER_TURN`] for each whole turn begun, at least one turn's.
    #[must_use]
    pub fn most_spans(width: f64) -> usize {
        most_spans(width)
    }

    /// The screw about the line through `origin` along `axis`, rising `pitch` per whole turn
    /// (`theta` right handed about `axis`), over `turn` (radians), with the radial law
    /// `law`; its stations cut the turn into spans of at most `pi / 4`, the law's angles
    /// inside the turn among them. Without a moving radial law the goal is
    /// `res.net_goal()`, a third of the zone: a wall's own bound and twice that bound
    /// more on its net stay within the zone (PF3083). With a changing offset, use
    /// a tenth of the zone per pad, leaving four fifths for the trim records (#742).
    ///
    /// # Errors
    ///
    /// `Refused`: [`ProceduralError::NotFinite`], [`ProceduralError::ZeroDirection`] for a
    /// zero axis, [`ProceduralError::ZeroPitch`] for no pitch and no law (that is a
    /// [`super::Revolution`]), [`ProceduralError::Range`] for a turn that is a single value
    /// or not finite, [`ProceduralError::Law`] for a law direction not square to the axis;
    /// [`ProceduralError::TooFine`] (`Exhausted`) past [`Screw::most_spans`] spans.
    pub fn new(
        origin: Point3,
        axis: Vec3,
        pitch: f64,
        turn: Extent1d,
        law: Option<RadialLaw>,
        res: Resolution,
    ) -> Result<Self, ProceduralError> {
        // perf: the net goal (a third of the zone, row PF3083) cuts more stations than the
        // approximation tolerance did; each wall evaluates and certifies more spans (research
        // 88, "PF3083 proc-ssi-3 as built").
        // A radial run-out is cut across the rows, so a rim can have a larger
        // record than the wall's own fit. Choose the tighter net here, before
        // any pcurve is made: different stations change the map t -> theta.
        let moving = law.as_ref().is_some_and(|l| {
            l.angles().windows(2).zip(l.offsets().windows(2)).any(|(t,w)| {
                matches!((t,w), ([lo,hi],[a,b]) if *lo < turn.max() && *hi > turn.min() && a != b)
            })
        });
        // The fit can cost a pad on the trim itself as well as two in the
        // crossing check. Leave room beyond the half-zone approximation for
        // the end records too. The check still reads the actual records.
        let goal = if moving {
            res.zone().mm() / 10.0
        } else {
            res.net_goal().mm()
        };
        Self::within(origin, axis, pitch, turn, law, goal, &[])
    }

    /// The screw of [`Screw::new`] with no law, its stations holding the net within `goal`
    /// (mm) and a station at each angle of `at` inside the turn (merged with one within the
    /// turn's rounding of it): a wall whose edges end at those angles, as a meridian
    /// section's arcs do, has its rows exact there. [`Screw::nearest_station`] finds them.
    ///
    /// # Errors
    ///
    /// As [`Screw::new`]; [`ProceduralError::NotFinite`] for a goal not finite and positive.
    pub fn breaking(
        origin: Point3,
        axis: Vec3,
        pitch: f64,
        turn: Extent1d,
        goal: f64,
        at: &[f64],
    ) -> Result<Self, ProceduralError> {
        if !(goal.is_finite() && goal > 0.0) {
            return Err(ProceduralError::NotFinite);
        }
        Self::within(origin, axis, pitch, turn, None, goal, at)
    }

    /// The station nearest the angle `t`, where one lies within the turn's rounding of it.
    #[must_use]
    pub fn nearest_station(&self, t: f64) -> Option<usize> {
        let slack = self.slack();
        let i = self.stations.partition_point(|&s| s < t);
        [i.checked_sub(1), Some(i)]
            .into_iter()
            .flatten()
            .filter(|&j| {
                self.stations
                    .get(j)
                    .is_some_and(|&s| (s - t).abs() <= slack)
            })
            .min_by(|&a, &b| {
                let d = |j: usize| {
                    self.stations
                        .get(j)
                        .map_or(f64::INFINITY, |&s| (s - t).abs())
                };
                d(a).total_cmp(&d(b))
            })
    }

    /// The rounding of an angle on this turn: breaks this near are one station.
    fn slack(&self) -> f64 {
        turn_slack(self.turn.min(), self.turn.max())
    }

    fn within(
        origin: Point3,
        axis: Vec3,
        pitch: f64,
        turn: Extent1d,
        law: Option<RadialLaw>,
        goal: f64,
        at: &[f64],
    ) -> Result<Self, ProceduralError> {
        let (lo, hi) = (turn.min(), turn.max());
        if !(lo.is_finite() && hi.is_finite()) || lo >= hi {
            return Err(ProceduralError::Range { min: lo, max: hi });
        }
        let s = Unstationed::new(origin, axis, pitch, law)?;
        let most = most_spans(hi - lo);
        let mut breaks = vec![lo];
        if let Some(l) = &s.law {
            breaks.extend(l.angles.iter().copied().filter(|&a| lo < a && a < hi));
        }
        breaks.push(hi);
        // the asked angles, each kept where no break lies within the turn's rounding of it
        let slack = turn_slack(lo, hi);
        let mut asked: Vec<f64> = at.to_vec();
        asked.sort_by(f64::total_cmp);
        for a in asked {
            if a.is_finite() && breaks.iter().all(|&b| (a - b).abs() > slack) {
                let i = breaks.partition_point(|&b| b < a);
                if i > 0 && i < breaks.len() {
                    breaks.insert(i, a);
                }
            }
        }
        let mut stations = vec![lo];
        for w in breaks.windows(2) {
            let &[b0, b1] = w else { continue };
            let n = s.piece(b0, b1, goal, most)?;
            stations.extend(split(b0, b1, n).skip(1));
            if stations.len() - 1 > most {
                return Err(ProceduralError::TooFine {
                    spans: stations.len() - 1,
                });
            }
        }
        s.stationed(stations)
    }

    /// The screw with `stations` as given (ascending, spans of at most `pi / 4`), its gap
    /// bounded: for transforms, reversals and tests.
    pub(crate) fn with_stations(
        origin: Point3,
        axis: Vec3,
        pitch: f64,
        law: Option<RadialLaw>,
        stations: Vec<f64>,
    ) -> Result<Self, ProceduralError> {
        Unstationed::new(origin, axis, pitch, law)?.stationed(stations)
    }

    /// The screw about the unit `axis` (kept to the bit) with `stations` as given: a stored
    /// screw read back as it was written.
    ///
    /// # Errors
    ///
    /// As [`Screw::new`]; [`ProceduralError::Range`] for fewer than two stations, a station
    /// not finite, or stations not ascending in spans of at most `pi / 4`;
    /// [`ProceduralError::UnstationedBreak`] when an angle of the radial law lies strictly
    /// inside the turn (between the first and last station) and no station equals it exactly
    /// (numeric equality, so `-0.0` matches `0.0` and the adjacent floats do not). This holds
    /// even where the left-out angle lies on a constant stretch of the law, so a list older
    /// callers stored without that angle now fails here.
    pub fn stationed(
        origin: Point3,
        axis: UnitVec3,
        pitch: f64,
        law: Option<RadialLaw>,
        stations: Vec<f64>,
    ) -> Result<Self, ProceduralError> {
        Unstationed::unit(origin, axis, pitch, law)?.stationed(stations)
    }

    /// A point of the axis.
    #[must_use]
    pub const fn origin(&self) -> Point3 {
        self.origin
    }

    /// The axis: the turn is right handed about it.
    #[must_use]
    pub const fn axis(&self) -> UnitVec3 {
        self.axis
    }

    /// The rise per whole turn along the axis (signed).
    #[must_use]
    pub const fn pitch(&self) -> f64 {
        self.pitch
    }

    /// The radial law.
    #[must_use]
    pub const fn law(&self) -> Option<&RadialLaw> {
        self.law.as_ref()
    }

    /// The stations: the net's knots across the turn, radians, ascending.
    #[must_use]
    pub fn stations(&self) -> &[f64] {
        &self.stations
    }

    /// The turn, from the first station to the last.
    #[must_use]
    pub const fn turn(&self) -> Extent1d {
        self.turn
    }

    /// The bound of the net's gap from the definition, before the net's rounding.
    #[must_use]
    pub const fn approx(&self) -> f64 {
        self.approx
    }

    /// The definition's angle at the net's parameter `t` (`theta(t_i) = t_i`).
    #[must_use]
    pub fn turn_at(&self, t: f64) -> f64 {
        let sp = self.span(self.span_of(t, Approach::Above));
        let (m, a) = sp.middle_scale();
        m + 2.0 * fmath::atan(a * (t - m))
    }

    /// [`Self::turn_at`] enclosed in rounded intervals: the definition's angle at `t`.
    #[must_use]
    pub fn turn_over(&self, t: f64) -> Ivl {
        self.span(self.span_of(t, Approach::Above))
            .theta(Ivl::from(t))
    }

    /// The net's parameter at the definition's angle `theta`, the inverse of
    /// [`Self::turn_at`]: on the span holding `theta` (`theta(t_i) = t_i`, so the angle's span
    /// is the parameter's), `t = m + tan((theta - m) / 2) / a`. Exact to the rounding; a
    /// station is its own (PF1684: a ruling between the turn's ends, a phase between two
    /// sweeps of one screw).
    #[must_use]
    pub fn param_at(&self, theta: f64) -> f64 {
        let i = self.span_of(theta, Approach::Above);
        let sp = self.span(i);
        if theta == sp.t0 || theta == sp.t1 {
            return theta;
        }
        let (m, a) = sp.middle_scale();
        m + fmath::tan(0.5 * (theta - m)) / a
    }

    /// The net's `u` on this screw at each net `u` of `from`, one helix read a phase `phi`
    /// apart (this screw at the angle `theta - phi` where `from` is at `theta`; PF1684), over
    /// `from`'s `u` in `[lo, hi]`: the breaks (both nets' stations), each with this net's `u`
    /// and a weight, so that between two breaks the map is the rational line through them.
    ///
    /// Exact to the rounding: on one span of each, `theta = m_f + 2 atan(x)` with `x =
    /// a_f (u - m_f)`, and `u' = m + tan(c + atan x) / a` with `c = (m_f - phi - m) / 2`,
    /// where `tan(c + atan x) = (tan c + x) / (1 - x tan c)`: a ratio of two maps affine in
    /// `u`, the rational line whose weights are the denominator's values, here `cos(h)
    /// sqrt(1 + x^2)` (`h = c + atan x`, the half angle from this span's middle) up to one
    /// factor per piece. The end spans reach past the turn as the definition does; `None`
    /// where `[lo, hi]` is empty, the angles leave this screw's turn by more than `past`
    /// (radians) past their rounding, or a weight is not positive and finite.
    pub(crate) fn phased_map(
        &self,
        from: &Self,
        phi: f64,
        lo: f64,
        hi: f64,
        past: f64,
    ) -> Option<Vec<(f64, f64, f64)>> {
        if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less)
            || !phi.is_finite()
            || past
                .partial_cmp(&0.0)
                .is_none_or(core::cmp::Ordering::is_lt)
        {
            return None;
        }
        let (t0, t1) = (from.turn_at(lo) - phi, from.turn_at(hi) - phi);
        // The angles' own rounding, past which `past` is read.
        let rounding = 64.0 * f64::EPSILON * (self.turn.min().abs() + self.turn.max().abs() + 1.0);
        let past = past + rounding;
        if t0 < self.turn.min() - past || t1 > self.turn.max() + past {
            return None;
        }
        let mut us = vec![lo, hi];
        us.extend(from.stations.iter().copied().filter(|&t| lo < t && t < hi));
        us.extend(
            self.stations
                .iter()
                .map(|&t| from.param_at(t + phi))
                .filter(|&u| lo < u && u < hi),
        );
        us.sort_unstable_by(f64::total_cmp);
        us.dedup();
        let mut out = Vec::with_capacity(us.len());
        let mut w = 1.0;
        for pair in us.windows(2) {
            let &[u0, u1] = pair else { continue };
            let mid = 0.5 * (u0 + u1);
            let (mf, af) = from.span(from.span_of(mid, Approach::Above)).middle_scale();
            let theta = mf + 2.0 * fmath::atan(af * (mid - mf));
            let (m, a) = self
                .span(self.span_of(theta - phi, Approach::Above))
                .middle_scale();
            let at = |u: f64| {
                let x = af * (u - mf);
                let h = 0.5 * (mf - phi - m) + fmath::atan(x);
                let (s, c) = fmath::sin_cos(h);
                (m + s / c / a, c * (1.0 + x * x).sqrt())
            };
            let ((v0, d0), (v1, d1)) = (at(u0), at(u1));
            if !(d0 > 0.0 && d1 > 0.0 && d0.is_finite() && d1.is_finite()) {
                return None;
            }
            if out.is_empty() {
                out.push((u0, v0, w));
            }
            w *= d1 / d0;
            out.push((u1, v1, w));
        }
        out.iter()
            .all(|&(_, v, w)| v.is_finite() && w.is_finite() && w > 0.0)
            .then_some(out)
    }

    /// The path of the point `p` under the net: the net's row through it, a rational
    /// quadratic NURBS curve over [`Self::turn`] whose parameter is the net's `u`, within
    /// [`Self::approx`] of the definition's path (its rotation exact, the lift and the law's
    /// offset approximated). A profile vertex's path is the edge between two walls swept by
    /// this screw.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`] when a control point overflows (sizes near the largest
    /// double).
    pub fn path(&self, p: Point3) -> Result<NurbsCurve<3>, ProceduralError> {
        let (knots, pts, w) = self.rows(&[p], &[1.0]);
        let knots = KnotVector::new(2, knots).map_err(|_| ProceduralError::NotFinite)?;
        NurbsCurve::new(knots, pts.iter().map(|q| q.to_array()).collect(), Some(w))
            .map_err(|_| ProceduralError::NotFinite)
    }

    /// Whether the definition is one smooth formula across its stations, read so by a
    /// pcurve's gap check ([`super::Procedural::one_piece_sweep_arcs`], row PF1756): no
    /// radial law (whose slope breaks at its angles) and spans of one width, to the
    /// stations' rounding. The angle `theta = m + 2 atan(a (t - m))` of a span of width `w`
    /// then leaves each station at the rate `4 tau / (w (1 + tau^2))` it arrives at, so the
    /// surface is C1 across it (its second derivative jumps, which an enclosure joined over
    /// both spans holds); the widths' rounding moves that rate by a few ulps, which a chord
    /// bound across a station holds ([`Screw::turn_rate_jump`]). Decided once, at
    /// construction.
    pub(crate) const fn smooth_across_stations(&self) -> bool {
        self.smooth
    }

    /// A bound on how far `theta'` jumps at a station strictly inside `u` (nought for none):
    /// a screw smooth across its stations ([`Screw::smooth_across_stations`]) has spans of
    /// one width only to the rounding, so its rate leaving a station may differ from the rate
    /// arriving by a few ulps, and a chord bound over a piece across it must hold that kink
    /// (row PF1756). The largest over all stations, decided once, so a gap search's piece
    /// reads it in two lookups.
    pub(crate) fn turn_rate_jump(&self, u: Ivl) -> f64 {
        let i0 = self.span_of(u.lo, Approach::Above);
        let i1 = self.span_of(u.hi, Approach::Below);
        if i1 > i0 { self.kink } else { 0.0 }
    }

    /// A bound on how far `S_u` jumps at a station strictly inside `u` for a profile point
    /// in `p`: [`Screw::turn_rate_jump`] times `|S_theta| = sqrt(lambda^2 + |r|^2)` (`r` the
    /// point's radial part, `lambda` the rise per radian). Infinite with a radial law, whose
    /// slope breaks at its angles (row PF1756).
    pub(crate) fn su_jump(&self, u: Ivl, p: Point3<Ivl>) -> f64 {
        let jump = self.turn_rate_jump(u);
        if jump == 0.0 {
            return 0.0;
        }
        if self.law.is_some() {
            return f64::INFINITY;
        }
        let lambda = Ivl::from(self.pitch) / tau_in::<Ivl>();
        let r = self.radial_of(p - self.origin.map(Ivl::from));
        let st = (lambda * lambda + r.dot(r)).sqrt().mag();
        let b = scx_num::interval::round_up(jump * st);
        if b.is_nan() { f64::INFINITY } else { b }
    }

    /// The same screw over a turn that covers `to`: stations added past each end the turn does
    /// not reach, its own stations, and with them the parameter on its turn, kept. Without a
    /// law they are as far apart as its widest span (at most `pi / 4`), so a screw smooth
    /// across its stations stays so, and the turn may run past `to` by less than a span. With
    /// a law ([`Screw::turned_by_law`]) each added range ends at `to`, cut at the law's angles
    /// inside it as [`Screw::new`] cuts its turn, each stretch into equal spans no wider than
    /// its widest. `None` where the turn covers `to`.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`] for an end of `to` not finite;
    /// [`ProceduralError::TooFine`] past [`Screw::most_spans`] spans.
    pub(crate) fn turned_to(&self, to: Extent1d) -> Result<Option<Self>, ProceduralError> {
        let (lo, hi) = (self.turn.min(), self.turn.max());
        if to.min() >= lo && to.max() <= hi {
            return Ok(None);
        }
        if !(to.min().is_finite() && to.max().is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        let step = self
            .stations
            .array_windows::<2>()
            .map(|&[a, b]| b - a)
            .fold(0.0_f64, f64::max);
        let most = most_spans(to.max().max(hi) - to.min().min(lo));
        if let Some(law) = &self.law {
            return self.turned_by_law(law, to, step, most).map(Some);
        }
        let past = |gap: f64| {
            let n = (gap.max(0.0) / step).ceil();
            if n <= most as f64 {
                Ok(n as usize)
            } else {
                Err(ProceduralError::TooFine { spans: most + 1 })
            }
        };
        // perf: one span per `step` of the extension, under the screw's cap.
        let (mut before, mut after) = (past(lo - to.min())?, past(to.max() - hi)?);
        // `n` spans of `step` reach the end of `to`, whatever the quotient's rounding
        if before > 0 && lo - step * before as f64 > to.min() {
            before += 1;
        }
        if after > 0 && hi + step * (after as f64) < to.max() {
            after += 1;
        }
        if self.spans() + before + after > most {
            return Err(ProceduralError::TooFine {
                spans: self.spans() + before + after,
            });
        }
        // Each added span is `step` wide (row PF5521): a screw of spans of one width is one
        // smooth formula across its stations ([`Screw::smooth_across_stations`]), and so is
        // it carried on; spans cut to the ask's end were narrower, and a twisted sweep's rail
        // was then read through its net, its bracket never narrower than twice the net's bound.
        let mut stations: Vec<f64> = (1..=before).rev().map(|i| lo - step * i as f64).collect();
        stations.extend_from_slice(&self.stations);
        stations.extend((1..=after).map(|i| hi + step * i as f64));
        Unstationed::unit(self.origin, self.axis, self.pitch, self.law.clone())?
            .stationed(stations)
            .map(Some)
    }

    /// [`Screw::turned_to`] for a screw with a law (review 1218zz38): spans of the widest
    /// width run past a law angle would put a span across it, read on the segment of its
    /// middle and so on the wrong stretch at the old end, moving the screw on its own turn.
    /// Each added range, `[to.min(), lo]` and `[hi, to.max()]`, is cut at every law angle
    /// inside it, as [`Screw::new`] cuts its turn, and each stretch into equal spans no wider
    /// than the screw's widest (`step`), so each span is on one stretch and the old stations
    /// are kept; the gap is bounded again over all of them ([`Unstationed::stationed`]). The
    /// spans are not chosen against a goal as [`Screw::new`]'s are: the screw keeps its
    /// bound, not the resolution's goal, and its bound is no goal for narrower spans (a tiny
    /// turn's bound is its gap's rounding, which narrower spans do not lower). A screw with a
    /// law is never smooth across its stations ([`smooth_across`]). Each span is read on the
    /// stretch right of its lower station ([`RadialLaw::segment_after`]), so a span one
    /// float short of a law angle stays on its own stretch (review 1218zz48), and the spans
    /// added are counted against the cap before any is made.
    fn turned_by_law(
        &self,
        law: &RadialLaw,
        to: Extent1d,
        step: f64,
        most: usize,
    ) -> Result<Self, ProceduralError> {
        let (lo, hi) = (self.turn.min(), self.turn.max());
        let s = Unstationed::unit(self.origin, self.axis, self.pitch, self.law.clone())?;
        // the spans left under the cap, debited by each stretch before it is generated and
        // shared by both ends (review 1218zz48: many narrow stretches were each under the cap
        // and all materialised before the total was checked)
        let mut left = most.saturating_sub(self.spans());
        // the stations past `b0` up to `b1`, the law's angles between among them
        let mut cut = |b0: f64, b1: f64| {
            let mut breaks = vec![b0];
            breaks.extend(law.angles().iter().copied().filter(|&a| b0 < a && a < b1));
            breaks.push(b1);
            let mut out = Vec::new();
            for &[a, b] in breaks.array_windows::<2>() {
                // perf: at most the screw's own number of spans per `step` of the extension
                let n = ((b - a) / step).ceil().max(1.0);
                if n > left as f64 {
                    return Err(ProceduralError::TooFine { spans: most + 1 });
                }
                let n = n as usize;
                left -= n;
                out.extend(split(a, b, n).skip(1));
            }
            Ok(out)
        };
        let mut stations = Vec::new();
        if to.min() < lo {
            stations.push(to.min());
            let mut before = cut(to.min(), lo)?;
            before.pop();
            stations.extend(before);
        }
        stations.extend_from_slice(&self.stations);
        if to.max() > hi {
            stations.extend(cut(hi, to.max())?);
        }
        s.stationed(stations)
    }

    /// The number of spans.
    pub(crate) fn spans(&self) -> usize {
        self.stations.len().saturating_sub(1)
    }

    /// How many spans [`Screw::partials_over`] reads over `lo..hi`.
    pub(crate) fn spans_over(&self, lo: f64, hi: f64) -> usize {
        let from = self.span_of(lo, Approach::Above);
        self.span_of(hi, Approach::Below).saturating_sub(from) + 1
    }

    /// The span holding `t`, `side` picking at a station; the end spans reach past the turn.
    pub(crate) fn span_of(&self, t: f64, side: Approach) -> usize {
        let n = self.spans();
        let inner = self.stations.get(1..n).unwrap_or(&[]);
        match side {
            Approach::Above => inner.partition_point(|&s| s <= t),
            Approach::Below => inner.partition_point(|&s| s < t),
        }
    }

    /// Span `i`.
    pub(crate) fn span(&self, i: usize) -> Span {
        let t0 = self.stations.get(i).copied().unwrap_or(f64::NAN);
        let t1 = self.stations.get(i + 1).copied().unwrap_or(f64::NAN);
        let seg = self
            .law
            .as_ref()
            .map_or(Segment::Held(0.0), |l| l.segment_after(t0));
        Span { t0, t1, seg }
    }

    /// The part of `w` square to the axis.
    fn radial_of<T: Ring>(&self, w: Vec3<T>) -> Vec3<T> {
        let k = self.axis.as_vec().map(T::lift);
        w - k * w.dot(k)
    }

    /// The screw of `p` at the angle `theta` on the stretch `seg`, `(s, c)` its sine and
    /// cosine, divided by `corner` in its radial part (`1`, or a span's `cos(w / 2)` for the
    /// net's middle row) and lifted by `lift` (`lambda theta`).
    fn place<T: Ring>(
        &self,
        p: Point3<T>,
        theta: T,
        sc: (T, T),
        corner: T,
        lift: T,
        seg: Segment,
    ) -> Point3<T> {
        self.place_from(&self.placing(p), theta, sc, Some(corner), lift, seg)
    }

    /// What [`Screw::place`] reads of the profile point `p` at any angle: `p - O`, its part
    /// along the axis and its radial part `r`, and `k x r`.
    fn placing<T: Ring>(&self, p: Point3<T>) -> Placing<T> {
        let k = self.axis.as_vec().map(T::lift);
        let o = self.origin.map(T::lift);
        let w = p - o;
        let along = w.dot(k);
        let r = w - k * along;
        Placing {
            o,
            k,
            along,
            r,
            kr: k.cross(r),
        }
    }

    /// [`Screw::place`] from the point's [`Placing`], read once for every span it is placed
    /// on; `corner` `None` divides by nothing (a corner of one: the same in `f64`, and in a
    /// ring of enclosures no product by one to round, row PF2729).
    fn place_from<T: Ring>(
        &self,
        pl: &Placing<T>,
        theta: T,
        sc: (T, T),
        corner: Option<T>,
        lift: T,
        seg: Segment,
    ) -> Point3<T> {
        let (s, c) = sc;
        let mut turned = pl.r * c + pl.kr * s;
        if let Some(l) = &self.law {
            let e = self.radial.map(T::lift);
            let d = l.offset_on(seg, theta);
            turned = turned + (e * c + pl.k.cross(e) * s) * d;
        }
        let turned = match corner {
            Some(corner) => turned * (T::lift(1.0) / corner),
            None => turned,
        };
        pl.o + pl.k * (pl.along + lift) + turned
    }

    /// `S` at `u` (the net's parameter, any [`Trig`] scalar) for the profile point `p`: each
    /// span `u` meets, joined.
    pub(crate) fn eval<T: Trig>(&self, u: T, p: Point3<T>) -> Point3<T> {
        let (lo, hi) = u.ends();
        let i0 = self.span_of(lo, Approach::Above);
        let i1 = self.span_of(hi, Approach::Below).max(i0);
        let last = self.spans().saturating_sub(1);
        let lambda = T::lift(self.pitch) / tau_in::<T>();
        let pl = self.placing(p);
        let mut out: Option<Point3<T>> = None;
        for i in i0..=i1 {
            let sp = self.span(i);
            let uc = if i0 == i1 {
                u
            } else {
                let a = if i == 0 { f64::NEG_INFINITY } else { sp.t0 };
                let b = if i >= last { f64::INFINITY } else { sp.t1 };
                u.clip(a, b)
            };
            let theta = sp.theta(uc);
            let q = self.place_from(&pl, theta, theta.sin_cos(), None, lambda * theta, sp.seg);
            out = Some(match out {
                None => q,
                Some(o) => Point3::new(o.x.join(q.x), o.y.join(q.y), o.z.join(q.z)),
            });
        }
        out.unwrap_or_else(|| Point3::new(T::undefined(), T::undefined(), T::undefined()))
    }

    /// The Taylor coefficients `S^(i,j) / (i! j!)`, `i + j <= N`, over `u` by the formula of span
    /// `span` alone, continued past the span's ends where `u` reaches out of it, and over the
    /// stretch of the generator whose Taylor coefficients are `of`. Undefined past `of`'s last.
    ///
    /// A function of `u` times one of `v` in every term, so each coefficient is a product or two,
    /// and those in `u` are closed forms: with `x = a (u - m)` and `q = 1 / (1 - i x)` the turn is
    /// `e^(i theta) = e^(i m) (2 q - 1)`, whose `n`-th coefficient is `2 e^(i m) (i a)^n q^(n + 1)` for `n >= 1`,
    /// and `theta' = 2 a Re q`.
    // perf: the same formulas run on jets in both variables took some forty products of jets a
    // reading, nearly all of them of zeros (row PF11524).
    pub(crate) fn coefficients<const N: usize>(
        &self,
        span: usize,
        u: Ivl,
        of: &[Vec3<Ivl>],
    ) -> SurfaceJet<Vec3<Ivl>, N> {
        let k = self.axis.as_vec().map(Ivl::from);
        let whole = Vec3::new(Ivl::whole(), Ivl::whole(), Ivl::whole());
        let across: Vec<(Ivl, Vec3<Ivl>, Vec3<Ivl>)> = (of.iter().take(N + 1).enumerate())
            .map(|(j, &p)| {
                let w = if j == 0 {
                    p - self.origin.to_vec().map(Ivl::from)
                } else {
                    p
                };
                let along = w.dot(k);
                let r = w - k * along;
                (along, r, k.cross(r))
            })
            .collect();
        let (turn, theta) = self.span(span).turn_series(u, N);
        let lambda = Ivl::from(self.pitch) / tau_in::<Ivl>();
        // the law's part, of `u` alone: its direction turned, times its offset
        let law = self.law.as_ref().map(|l| {
            let seg = self.span(span).seg;
            let e = self.radial.map(Ivl::from);
            let ke = k.cross(e);
            let (_, slope) = l.slope(seg);
            let offset = |n: usize| match theta.get(n) {
                Some(&t) if n == 0 => l.offset_on(seg, t),
                Some(&t) => slope * t,
                None => Ivl::whole(),
            };
            (0..=N)
                .map(|i| {
                    let mut sum = Vec3::new(Ivl::from(0.0), Ivl::from(0.0), Ivl::from(0.0));
                    for (a, &(c, s)) in turn.iter().enumerate().take(i + 1) {
                        sum = sum + (e * c + ke * s) * offset(i - a);
                    }
                    sum
                })
                .collect::<Vec<_>>()
        });
        SurfaceJet::from_fn(|i, j| {
            let (Some(&(c, s)), Some(&t), Some(&(along, r, kr))) =
                (turn.get(i), theta.get(i), across.get(j))
            else {
                return whole;
            };
            let mut out = r * c + kr * s;
            if j == 0 {
                if let Some(l) = law.as_ref().and_then(|l| l.get(i)) {
                    out = out + *l;
                }
                let lift = lambda * t;
                out = if i == 0 {
                    self.origin.to_vec().map(Ivl::from) + k * (along + lift) + out
                } else {
                    k * lift + out
                };
            } else if i == 0 {
                out = k * along + out;
            }
            out
        })
    }

    /// Enclosures of `(S_u, S_v)` over the net's parameters `u` (each span it meets, joined,
    /// as [`Screw::eval`]) for a profile part whose point and first derivative are enclosed by
    /// `p` and `dp`. [`Screw::place`] differentiated: with `r` the radial part of `p - O`,
    /// `e` the law's direction and `(s, c)` the turn's sine and cosine,
    /// `S_u = theta' (k lambda - r s + (k x r) c + (-e s + (k x e) c) delta + (e c + (k x e) s) delta')`
    /// (`delta'` the law's slope, `0` held) and `S_v = k (P' . k) + R' c + (k x R') s` for
    /// `R'` the radial part of `P'`; `theta' = 2 a / (1 + (a (u - m))^2)` on each span.
    pub(crate) fn partials_over(
        &self,
        u: Ivl,
        p: Point3<Ivl>,
        dp: Vec3<Ivl>,
    ) -> (Vec3<Ivl>, Vec3<Ivl>) {
        let i0 = self.span_of(u.lo, Approach::Above);
        let i1 = self.span_of(u.hi, Approach::Below).max(i0);
        let last = self.spans().saturating_sub(1);
        let lambda = Ivl::from(self.pitch) / tau_in::<Ivl>();
        let k = self.axis.as_vec().map(Ivl::from);
        let r = self.radial_of(p - self.origin.map(Ivl::from));
        let kr = k.cross(r);
        let rv = self.radial_of(dp);
        let krv = k.cross(rv);
        let along = k * dp.dot(k);
        let e = self.radial.map(Ivl::from);
        let ke = k.cross(e);
        let hull =
            |a: Vec3<Ivl>, b: Vec3<Ivl>| Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z));
        let mut out: Option<(Vec3<Ivl>, Vec3<Ivl>)> = None;
        for i in i0..=i1 {
            let sp = self.span(i);
            let uc = if i0 == i1 {
                u
            } else {
                let a = if i == 0 { f64::NEG_INFINITY } else { sp.t0 };
                let b = if i >= last { f64::INFINITY } else { sp.t1 };
                u.clip(a, b)
            };
            let (t0, t1) = (Ivl::from(sp.t0), Ivl::from(sp.t1));
            let m = (t0 + t1) * Ivl::from(0.5);
            let (sq, cq) = ((t1 - t0) * Ivl::from(0.25)).sin_cos();
            let a = sq / cq * Ivl::from(2.0) / (t1 - t0);
            let x = a * (uc - m);
            let theta = m + Ivl::from(2.0) * x.atan();
            let dtheta = Ivl::from(2.0) * a / (Ivl::from(1.0) + x * x);
            let (s, c) = theta.sin_cos();
            let mut su = k * lambda - r * s + kr * c;
            if let Some(l) = &self.law {
                let d = l.offset_on(sp.seg, theta);
                let (_, slope) = l.slope(sp.seg);
                su = su + (ke * c - e * s) * d + (e * c + ke * s) * slope;
            }
            let su = su * dtheta;
            let sv = along + rv * c + krv * s;
            out = Some(out.map_or((su, sv), |(ou, ov)| (hull(ou, su), hull(ov, sv))));
        }
        out.unwrap_or_else(|| {
            let w = Ivl::whole();
            (Vec3::new(w, w, w), Vec3::new(w, w, w))
        })
    }

    /// The net's rows over the profile's control points `pts` (weights `w`): `2 n + 1` rows,
    /// the stations' and the spans' middles, with the `u` knots (degree 2).
    pub(crate) fn rows<T: Trig>(
        &self,
        pts: &[Point3<T>],
        w: &[T],
    ) -> (Vec<f64>, Vec<Point3<T>>, Vec<T>) {
        let n = self.spans();
        let lambda = T::lift(self.pitch) / tau_in::<T>();
        let one = T::lift(1.0);
        let mut out_p = Vec::with_capacity((2 * n + 1) * pts.len());
        let mut out_w = Vec::with_capacity(out_p.capacity());
        let mut knots = Vec::with_capacity(2 * n + 4);
        let station = |t: f64, seg: Segment, out_p: &mut Vec<Point3<T>>, out_w: &mut Vec<T>| {
            let th = T::lift(t);
            let sc = th.sin_cos();
            for (&p, &wj) in pts.iter().zip(w) {
                out_p.push(self.place(p, th, sc, one, lambda * th, seg));
                out_w.push(wj);
            }
        };
        for i in 0..n {
            let sp = self.span(i);
            knots.extend(core::iter::repeat_n(sp.t0, if i == 0 { 3 } else { 2 }));
            station(sp.t0, sp.seg, &mut out_p, &mut out_w);
            let (t0, t1) = (T::lift(sp.t0), T::lift(sp.t1));
            let m = (t0 + t1) * T::lift(0.5);
            let ch = ((t1 - t0) * T::lift(0.5)).sin_cos().1;
            let sc = m.sin_cos();
            for (&p, &wj) in pts.iter().zip(w) {
                out_p.push(self.place(p, m, sc, ch, lambda * m, sp.seg));
                out_w.push(wj * ch);
            }
        }
        let end = self.span(n.saturating_sub(1));
        station(end.t1, end.seg, &mut out_p, &mut out_w);
        knots.extend([end.t1; 3]);
        (knots, out_p, out_w)
    }

    /// The `u` derivatives at `t` (span by `side`): `(E^(i), theta^(i), delta^(i))` for
    /// `E = e^(i theta)`.
    pub(crate) fn turn_jet(&self, t: f64, side: Approach, i: usize) -> (C, f64, f64) {
        self.turn_base(t, side).order(self, i)
    }

    /// What every order of [`Screw::turn_jet`] at `t` reads, worked out once: the span (a
    /// search of the stations), its middle and scale (a tangent), `x`, `q` and `e^(i m)` (a
    /// sine and cosine).
    fn turn_base(&self, t: f64, side: Approach) -> TurnBase {
        let sp = self.span(self.span_of(t, side));
        let (m, a) = sp.middle_scale();
        let x = a * (t - m);
        let d = 1.0 + x * x;
        let (sm, cm) = fmath::sin_cos(m);
        TurnBase {
            seg: sp.seg,
            m,
            a,
            x,
            q: (1.0 / d, x / d),
            em: (cm, sm),
        }
    }

    /// The jet's term `S^(i, j)` for `j > 0` or `i = 0`, given the profile's `P^(j)` (`P - o`
    /// for `j = 0`).
    pub(crate) fn partial(&self, t: f64, side: Approach, i: usize, j: usize, pj: Vec3) -> Vec3 {
        self.partial_with(|l| self.turn_jet(t, side, l), i, j, pj)
    }

    /// The `u` derivatives at `t` ([`Screw::turn_jet`]) for every order to `n`, read once:
    /// a run of samples at one `u` (a quadrature's inner integral) reads them from here, not
    /// a tangent, a sine and cosine and an arctangent per sample (PF1689). `None` past
    /// [`TURNS_KEPT`] orders.
    pub(crate) fn turns(&self, t: f64, side: Approach, n: usize) -> Option<Turns> {
        if n >= TURNS_KEPT {
            return None;
        }
        let base = self.turn_base(t, side);
        let mut at = [((0.0, 0.0), 0.0, 0.0); TURNS_KEPT];
        for (i, a) in at.iter_mut().enumerate().take(n + 1) {
            *a = base.order(self, i);
        }
        Some(Turns { at, n })
    }

    /// [`Screw::partial`] from the derivatives read once at its `u` ([`Screw::turns`]), bit
    /// for bit; NaN for an order past them.
    pub(crate) fn partial_on(&self, turns: &Turns, i: usize, j: usize, pj: Vec3) -> Vec3 {
        if i > turns.n {
            return Vec3::splat(f64::NAN);
        }
        let nan = ((f64::NAN, f64::NAN), f64::NAN, f64::NAN);
        self.partial_with(|l| turns.at.get(l).copied().unwrap_or(nan), i, j, pj)
    }

    /// [`Screw::partial`] with the `u` derivatives of order `l` read by `turn(l)`.
    fn partial_with(
        &self,
        turn: impl Fn(usize) -> (C, f64, f64),
        i: usize,
        j: usize,
        pj: Vec3,
    ) -> Vec3 {
        let k = self.axis.as_vec();
        let r = self.radial_of(pj);
        let kr = k.cross(r);
        let (e, _, _) = turn(i);
        let mut out = r * e.0 + kr * e.1;
        if i == 0 {
            out += k * pj.dot(k);
        }
        if j == 0 {
            let lambda = self.pitch / TAU;
            let (_, th, _) = turn(i);
            out += k * (lambda * th);
            if self.law.is_some() {
                let ke = k.cross(self.radial);
                let mut binom = 1.0;
                for l in 0..=i {
                    let (_, _, dl) = turn(l);
                    let (el, _, _) = turn(i - l);
                    out += (self.radial * el.0 + ke * el.1) * (binom * dl);
                    binom = binom * (i - l) as f64 / (l + 1) as f64;
                }
            }
            if i == 0 {
                out += self.origin.to_vec();
            }
        }
        out
    }

    /// The same screw run the other way, `S'(-u) = S(u)`, exactly: the axis negated, the
    /// stations and the law's angles negated and reversed; the pitch and the gap kept.
    pub(crate) fn reversed(&self) -> Self {
        Self {
            origin: self.origin,
            axis: -self.axis,
            pitch: self.pitch,
            law: self.law.as_ref().map(RadialLaw::reversed),
            radial: self.radial,
            stations: self.stations.iter().rev().map(|&t| -t).collect(),
            turn: self.turn.negated(),
            approx: self.approx,
            smooth: self.smooth,
            kink: self.kink,
        }
    }

    /// The image under a similarity of scale `scale`, mirrored where `det < 0`: the origin
    /// and law direction `map`ped, the axis `axis` (the image's, turned for a mirror), the
    /// pitch and offsets scaled; the stations kept, the gap bounded again.
    pub(crate) fn transformed(
        &self,
        origin: Point3,
        axis: Vec3,
        scale: f64,
        mirror: bool,
        law_dir: impl Fn(Vec3) -> Vec3,
    ) -> Result<Self, ProceduralError> {
        let sign = if mirror { -1.0 } else { 1.0 };
        let law = match &self.law {
            None => None,
            Some(l) => Some(RadialLaw::new(
                law_dir(l.direction.as_vec()),
                l.angles.clone(),
                l.offsets.iter().map(|&o| o * scale).collect(),
            )?),
        };
        Self::with_stations(
            origin,
            axis,
            self.pitch * scale * sign,
            law,
            self.stations.clone(),
        )
    }
}

impl Span {
    /// The definition's angle at the net's parameter `u` on this span, in any [`Trig`]
    /// scalar: `m + 2 atan(a (u - m))`, `a = 2 tan(w / 4) / w`.
    fn theta<T: Trig>(&self, u: T) -> T {
        let (t0, t1) = (T::lift(self.t0), T::lift(self.t1));
        let m = (t0 + t1) * T::lift(0.5);
        let (s, c) = ((t1 - t0) * T::lift(0.25)).sin_cos();
        let scale = s / c * T::lift(2.0) / (t1 - t0);
        m + T::lift(2.0) * (scale * (u - m)).atan()
    }

    /// The Taylor coefficients over `u` to order `n` of `(cos theta, sin theta)` and of `theta`
    /// on this span ([`Screw::coefficients`]).
    pub(crate) fn turn_series(&self, u: Ivl, n: usize) -> (Vec<(Ivl, Ivl)>, Vec<Ivl>) {
        let one = Ivl::from(1.0);
        let two = Ivl::from(2.0);
        let (t0, t1) = (Ivl::from(self.t0), Ivl::from(self.t1));
        let m = (t0 + t1) * Ivl::from(0.5);
        let (s, c) = ((t1 - t0) * Ivl::from(0.25)).sin_cos();
        let a = s / c * two / (t1 - t0);
        let x = a * (u - m);
        let at = m + two * x.atan();
        let (s, c) = at.sin_cos();
        let (sm, cm) = m.sin_cos();
        let re = one / (one + x.square());
        let q = (re, x * re);
        let (mut turn, mut theta) = (vec![(c, s)], vec![at]);
        // `(i a)^k q^(k + 1)`
        let mut w = q;
        for k in 1..=n {
            theta.push(two * a * w.0 / Ivl::from(k as f64));
            let z = (w.0 * q.0 - w.1 * q.1, w.0 * q.1 + w.1 * q.0);
            w = (-(a * z.1), a * z.0);
            turn.push((two * (cm * w.0 - sm * w.1), two * (sm * w.0 + cm * w.1)));
        }
        (turn, theta)
    }

    /// The middle and the `x` scale `2 tan(w / 4) / w`, in `f64`.
    pub(crate) fn middle_scale(&self) -> (f64, f64) {
        let w = self.t1 - self.t0;
        (0.5 * (self.t0 + self.t1), 2.0 * fmath::tan(0.25 * w) / w)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_a_moving_radius_reserves_extra_room_for_trims() {
        let res = Resolution::DEFAULT;
        let goal = res.net_goal().mm();
        let turn = Extent1d::new(0.0, 3.0 * TAU).unwrap();
        let make = |law| Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, law, res).unwrap();
        // Keep the constant-depth control's exact stations (#742).
        assert_eq!(
            make(None),
            Screw::breaking(Point3::ORIGIN, Vec3::Z, 2.0, turn, goal, &[]).unwrap()
        );
        let law = |start| {
            RadialLaw::new(Vec3::X, vec![start, start + TAU / 2.0], vec![0.0, 0.9]).unwrap()
        };
        assert_eq!(
            make(Some(law(turn.max()))).stations(),
            make(None).stations()
        );
        let flat = RadialLaw::new(Vec3::X, vec![0.0, turn.max()], vec![0.9, 0.9]).unwrap();
        assert_eq!(make(Some(flat)).stations(), make(None).stations());
        let moving = make(Some(law(2.5 * TAU)));
        assert!(moving.approx() <= res.zone().mm() / 10.0);
        assert!(moving.stations().contains(&(2.5 * TAU)));
    }

    /// The pin's `atan_is_enclosed`: the series encloses `atan` tightly on its range and is
    /// the whole line outside.
    #[test]
    fn atan_is_enclosed() {
        for x in [0.0, 1e-9, 0.05, 0.0985, 0.19891, 0.5] {
            let y = fmath::atan(x);
            let e = atan_point(x);
            assert!(e.lo <= y && y <= e.hi, "{x}: {e:?} misses {y}");
            assert!(e.hi - e.lo <= 1e-13 * y + 1e-290, "{x}: {e:?} is wide");
        }
        assert_eq!(atan_point(0.6), Ivl::whole());
        assert_eq!(atan_point(-0.1), Ivl::whole());
    }

    /// `E_l` in `f64`, from its definition.
    fn lift_error(tau: f64, x: f64) -> f64 {
        let k = 2.0 * (1.0 + tau * tau) * fmath::atan(tau) / tau;
        k * x / (1.0 + x * x) - 2.0 * fmath::atan(x)
    }

    /// The pin's `the_lift_error_bound_is_its_maximum`, judged against `E_l` sampled from its
    /// definition: no sample exceeds the bound, and the largest is within `1e-6` of it.
    #[test]
    fn the_lift_error_bound_is_its_maximum() {
        for half in [MAX_HALF_ANGLE, 0.1, 1e-3] {
            let tau = fmath::tan(half / 2.0);
            let bound = lift_error_bound(Ivl::from(tau));
            let mut most = 0.0_f64;
            for i in 0..=20000 {
                let x = tau * f64::from(i) / 20000.0;
                most = most.max(lift_error(tau, x).abs());
            }
            assert!(most <= bound, "{half}: sample {most} over {bound}");
            assert!(
                most >= bound * (1.0 - 1e-6),
                "{half}: {bound} loose over {most}"
            );
        }
    }

    /// The pin's `the_offset_error_bound_holds_and_is_tight`.
    #[test]
    fn the_offset_error_bound_holds_and_is_tight() {
        for half in [MAX_HALF_ANGLE, 0.05] {
            let tau = fmath::tan(half / 2.0);
            let bound = offset_error_bound(Ivl::from(tau));
            let mut most = 0.0_f64;
            for i in 0..=20000 {
                let x = tau * f64::from(i) / 20000.0;
                most = most.max(offset_error_sq(Ivl::from(tau), Ivl::from(x)).mid().sqrt());
            }
            assert!(most <= bound, "{half}: sample {most} over {bound}");
            assert!(
                most >= bound * (1.0 - 2.0 * SUP_REL),
                "{half}: {bound} loose over {most}"
            );
        }
    }

    /// Row `PF5521`: a screw of spans of one width carried past both ends of its turn keeps
    /// its stations and adds spans of that width, so it stays one smooth formula across them
    /// (a twisted sweep's rail on it is read by its formula, not through its net) and covers
    /// the ask, past it by less than a span.
    #[test]
    fn a_screw_carried_past_its_turn_stays_smooth() {
        let even = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            2.0,
            Extent1d::new(0.0, 0.523_598_775_598_298_8).unwrap(),
            None,
            Resolution::DEFAULT,
        )
        .unwrap();
        assert!(even.smooth_across_stations());
        let to = Extent1d::new(-0.142_517_479_801_569_37, 0.666_116_255_399_868_2).unwrap();
        let x = even.turned_to(to).unwrap().unwrap();
        assert!(x.smooth_across_stations());
        let (old, new) = (even.stations(), x.stations());
        let w = old[1] - old[0];
        let at = new.iter().position(|&t| t == old[0]).unwrap();
        assert_eq!(&new[at..at + old.len()], old);
        let (lo, hi) = (new[0], new[new.len() - 1]);
        assert!(lo <= to.min() && to.min() < lo + w, "{lo} {w}");
        assert!(hi >= to.max() && to.max() > hi - w, "{hi} {w}");
        assert!(
            even.turned_to(Extent1d::new(0.1, 0.2).unwrap())
                .unwrap()
                .is_none()
        );
    }

    /// Review 1218zz38 (row PF5521): a screw with a law carried past its turn keeps its own
    /// stations and its law, a law angle beyond the ask and one inside it, at both ends. The
    /// law holds 0.001 mm beyond `[-0.00012, 0.00022]`, rises from 0 over 0.0001 rad to each
    /// side of `[-0.00002, 0.00012]` and is 0 between; the turn is `[0, 0.0001]`, under the
    /// held stretch. Spans of the screw's width run past 0.00012 put a span across the angle,
    /// read on the rising segment back to the old end: the point at radius 5 moved to
    /// 4.9998 there, and the net left the definition by 2e-4 against its bound of 1.2e-7.
    /// Carried on, every span lies on one stretch, the old stations are kept, the ends are
    /// the ask's, the old turn is the same surface to the bit, the radius of `(5, 0, 0)` is
    /// `5 + offset(theta)` along the whole turn, and its path holds the carried screw's bound.
    #[test]
    fn a_screw_with_a_law_carried_past_its_turn_keeps_its_law() {
        let law = RadialLaw::new(
            Vec3::X,
            vec![-0.000_12, -0.000_02, 0.000_12, 0.000_22],
            vec![0.001, 0.0, 0.0, 0.001],
        )
        .unwrap();
        let s = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            2.0,
            Extent1d::new(0.0, 0.000_1).unwrap(),
            Some(law.clone()),
            Resolution::DEFAULT,
        )
        .unwrap();
        let p = Point3::new(5.0, 0.0, 0.0);
        let radius = |q: Point3| fmath::hypot(q.x, q.y);
        // beyond the ask (the review's case, both ends), then across both angles each end
        for (a, b) in [(-0.000_01, 0.000_11), (-0.000_2, 0.000_3)] {
            let to = Extent1d::new(a, b).unwrap();
            let x = s.turned_to(to).unwrap().unwrap();
            let (old, new) = (s.stations(), x.stations());
            let at = new.iter().position(|&t| t == old[0]).unwrap();
            assert_eq!(&new[at..at + old.len()], old, "{to:?}");
            assert_eq!((new[0], new[new.len() - 1]), (a, b));
            for w in new.windows(2) {
                assert!(
                    law.angles().iter().all(|&g| g <= w[0] || g >= w[1]),
                    "{to:?}: a span across a law angle {w:?}"
                );
            }
            // the gap is bounded again over the new spans (a stretch with a slope adds its
            // offset's gap, 1.2e-7 here), within the resolution's goal as `Screw::new`'s
            assert!(
                x.approx() <= Resolution::DEFAULT.net_goal().mm(),
                "{}",
                x.approx()
            );
            let path = x.path(p).unwrap();
            for i in 0..=2000 {
                let u = a + (b - a) * f64::from(i) / 2000.0;
                let q = x.eval(u, p);
                let want = 5.0 + law.offset(x.turn_at(u));
                assert!(
                    (radius(q) - want).abs() <= 1e-12,
                    "{u}: {} vs {want}",
                    radius(q)
                );
                if 0.0 < u && u < 0.000_1 {
                    assert_eq!(q, s.eval(u, p), "{u}");
                }
                let side = if u < b {
                    Approach::Above
                } else {
                    Approach::Below
                };
                let got = Point3::from_array(path.point(u, side).unwrap());
                assert!(
                    (got - q).length() <= x.approx() + 1e-12,
                    "{u}: {got:?} vs {q:?}"
                );
            }
        }
    }

    /// Review 1218zz48: a law angle one float past the old end. The added span
    /// `[b.next_down(), b]` has its middle round onto `b`, where the law rises; read there,
    /// the shared row at the old end moved the old turn (radius 4.9995, path 4.99e-4 off
    /// its definition inside the old span against a bound of 1.22e-7). Read from its lower
    /// station, the span is held: the old end stays at radius 5, the old turn's points are
    /// the old screw's, and the path holds its bound inside the old span. A second angle
    /// `2^-46` above `b` (512 spacings) is the variant that left 9.7e-7.
    #[test]
    fn a_law_angle_one_float_past_the_old_end_leaves_the_old_turn_alone() {
        let b = 0.125_f64;
        let (hi, p) = (b.next_down(), Point3::new(5.0, 0.0, 0.0));
        let lo = hi - 0.000_1;
        let radius = |q: Point3| fmath::hypot(q.x, q.y);
        for second in [b.next_up(), b + 1.0 / 70_368_744_177_664.0] {
            let law = RadialLaw::new(Vec3::X, vec![b, second], vec![0.0, 0.001]).unwrap();
            let s = Screw::new(
                Point3::ORIGIN,
                Vec3::Z,
                2.0,
                Extent1d::new(lo, hi).unwrap(),
                Some(law),
                Resolution::DEFAULT,
            )
            .unwrap();
            let x = s
                .turned_to(Extent1d::new(lo, 0.125_01).unwrap())
                .unwrap()
                .unwrap();
            assert!(x.stations().contains(&b) && x.stations().contains(&second));
            // the added span ending at `b` is held, as is the last, from `second` on
            let first_new = x.span(x.span_of(hi, Approach::Above));
            assert_eq!(first_new.t0, hi);
            assert_eq!(first_new.seg, Segment::Held(0.0), "{second}");
            assert_eq!(x.span(x.spans() - 1).seg, Segment::Held(0.001), "{second}");
            let path = x.path(p).unwrap();
            for side in [Approach::Above, Approach::Below] {
                let q = Point3::from_array(path.point(hi, side).unwrap());
                assert!((radius(q) - 5.0).abs() <= 1e-12, "{second}: {}", radius(q));
            }
            assert!((radius(x.eval(hi, p)) - 5.0).abs() <= 1e-12, "{second}");
            for i in 0..=1000 {
                let u = if i == 1000 {
                    hi - 1e-7
                } else {
                    lo + (hi - lo) * f64::from(i) / 1000.0
                };
                let q = x.eval(u, p);
                assert_eq!(q, s.eval(u, p), "{second}: {u}");
                let got = Point3::from_array(path.point(u, Approach::Above).unwrap());
                assert!(
                    (got - q).length() <= x.approx() + 1e-12,
                    "{second}: {u}: {} against {}",
                    (got - q).length(),
                    x.approx()
                );
            }
        }
    }

    /// Review 1218zz63: stored stations `[0.125.next_down(), 0.126]` leave out the law's
    /// break at 0.125, where its rise of 0.001 over `[0.125, 0.126]` starts; the one span
    /// read from its lower station was held, so the endpoint's radius was 5, not the law's
    /// 5.001. `Screw::stationed` refuses such stations, naming the angle (a law angle in the
    /// turn compared exactly, `-0.0` holding `0.0`; angles at or outside the turn's ends are
    /// free). With the break stationed (`[lo, 0.125, 0.126]`, `lo` one float below or
    /// `0.12499999`) the endpoint's radius is `5 + law.offset(0.126)`.
    #[test]
    fn stored_stations_missing_a_law_break_are_refused() {
        let b = 0.125_f64;
        let law = RadialLaw::new(Vec3::X, vec![b, 0.126], vec![0.0, 0.001]).unwrap();
        let at = |law: &RadialLaw, stations: Vec<f64>| {
            Screw::stationed(
                Point3::ORIGIN,
                UnitVec3::Z,
                2.0,
                Some(law.clone()),
                stations,
            )
        };
        assert_eq!(
            at(&law, vec![b.next_down(), 0.126]).unwrap_err(),
            ProceduralError::UnstationedBreak { angle: b }
        );
        let e = at(&law, vec![0.124_999_99, 0.126]).unwrap_err();
        assert_eq!(
            (e.name(), e.kind()),
            (
                "procedural_unstationed_break",
                scx_num::error::ErrorKind::Refused
            )
        );
        let p = Point3::new(5.0, 0.0, 0.0);
        let want = 5.0 + law.offset(0.126);
        assert!((want - 5.001).abs() <= 1e-12, "{want}");
        for lo in [b.next_down(), 0.124_999_99] {
            let s = at(&law, vec![lo, b, 0.126]).unwrap();
            let q = s.eval(0.126, p);
            let r = fmath::hypot(q.x, q.y);
            assert!((r - want).abs() <= 1e-12, "{lo}: {r} against {want}");
            let q = s.eval(b, p);
            assert!((fmath::hypot(q.x, q.y) - 5.0).abs() <= 1e-12, "{lo}");
        }
        // angles at or outside the turn's ends are free; a negative zero holds a zero angle
        let wide = RadialLaw::new(Vec3::X, vec![-1.0, 0.0, 0.5, 1.0], vec![0.0; 4]).unwrap();
        for ok in [
            vec![-0.0, 0.25, 0.5],
            vec![0.0, 0.5, 0.75],
            vec![-0.5, -0.0, 0.5],
        ] {
            assert!(at(&wide, ok.clone()).is_ok(), "{ok:?}");
        }
        assert_eq!(
            at(&wide, vec![-0.5, -0.25, 0.25]).unwrap_err(),
            ProceduralError::UnstationedBreak { angle: 0.0 }
        );
        assert_eq!(
            at(&wide, vec![-0.0, 0.25, 0.75]).unwrap_err(),
            ProceduralError::UnstationedBreak { angle: 0.5 }
        );
    }

    /// Review 1218zz48: the cap holds across every stretch of both ends before any span is
    /// made. A turn of `2^-20` (one span that wide) carried a quarter turn on past 33 law
    /// angles `1/128` apart needs 8192 spans a stretch, 262144 in all; the cap of one turn
    /// begun is 12000, so the second stretch is refused, `TooFine` at the cap, before the
    /// rest are built. Each end alone fits; both together share the cap and do not.
    #[test]
    fn a_law_screw_carried_past_many_breaks_is_refused_at_the_cap() {
        let w = 1.0 / 1_048_576.0;
        let angles: Vec<f64> = (0..=32).map(|i| w + f64::from(i) / 128.0).collect();
        let law = RadialLaw::new(Vec3::X, angles, vec![0.0; 33]).unwrap();
        let s = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            2.0,
            Extent1d::new(0.0, w).unwrap(),
            Some(law),
            Resolution::DEFAULT,
        )
        .unwrap();
        assert_eq!(s.spans(), 1);
        let too_fine = ProceduralError::TooFine {
            spans: MAX_SPANS_PER_TURN + 1,
        };
        let to = Extent1d::new(0.0, w + 0.25).unwrap();
        assert_eq!(s.turned_to(to).unwrap_err(), too_fine);
        let (after, before) = (w + 6000.0 * w, -6000.0 * w);
        assert!(s.turned_to(Extent1d::new(0.0, after).unwrap()).is_ok());
        assert!(s.turned_to(Extent1d::new(before, w).unwrap()).is_ok());
        let both = Extent1d::new(before, after).unwrap();
        assert_eq!(s.turned_to(both).unwrap_err(), too_fine);
    }

    /// The jump of `theta'` at a station (row PF1756): `2 sin(w / 2) / w` at either end of a
    /// span of width `w`, so spans of one width leave a station at the rate they arrive at, to
    /// the rounding; spans of two widths jump by the difference, which the bound holds, and a
    /// range with no station inside has none. `S_u` jumps by that times `sqrt(lambda^2 + r^2)`.
    #[test]
    fn a_station_kink_is_bounded() {
        let o = Point3::ORIGIN;
        let res = Resolution::DEFAULT;
        let even =
            Screw::new(o, Vec3::Z, 2.0, Extent1d::new(0.0, 3.0).unwrap(), None, res).unwrap();
        assert!(even.spans() > 2);
        assert!(even.smooth_across_stations());
        let all = Ivl::new(-1.0, 4.0);
        let tiny = even.turn_rate_jump(all);
        assert!(tiny < 1e-13, "{tiny}");
        let uneven = Screw::with_stations(o, Vec3::Z, 2.0, None, vec![0.0, 0.3, 0.7]).unwrap();
        assert!(!uneven.smooth_across_stations());
        let rate = |w: f64| 2.0 * fmath::sin(0.5 * w) / w;
        let truth = (rate(0.3) - rate(0.4)).abs();
        let got = uneven.turn_rate_jump(Ivl::new(0.1, 0.5));
        assert!(
            got >= truth && got <= truth * (1.0 + 1e-9),
            "{got} against {truth}"
        );
        assert_eq!(uneven.turn_rate_jump(Ivl::new(0.0, 0.25)), 0.0);
        assert_eq!(uneven.turn_rate_jump(Ivl::new(0.35, 0.7)), 0.0);
        let p = Point3::new(Ivl::from(3.0), Ivl::from(4.0), Ivl::from(1.0));
        let st = (1.0 / TAU / TAU * 4.0 + 25.0_f64).sqrt();
        let su = uneven.su_jump(Ivl::new(0.1, 0.5), p);
        assert!(su >= truth * st && su <= truth * st * (1.0 + 1e-9), "{su}");
    }

    /// A wider `tau` interval bounds every `tau` it holds.
    #[test]
    fn a_tau_interval_bounds_its_members() {
        let (a, b) = (fmath::tan(0.05), fmath::tan(0.1));
        let wide = Ivl::new(a, b);
        for t in [a, 0.5 * (a + b), b] {
            assert!(lift_error_bound(Ivl::from(t)) <= lift_error_bound(wide));
            assert!(offset_error_bound(Ivl::from(t)) <= offset_error_bound(wide));
        }
        assert_eq!(lift_error_bound(Ivl::new(0.0, 0.1)), f64::INFINITY);
        assert_eq!(offset_error_bound(Ivl::new(0.1, 0.6)), f64::INFINITY);
    }

    /// The pin's `hostile_definitions_are_refused`, its motion and law cases, by name.
    #[test]
    fn hostile_definitions_are_refused() {
        let o = Point3::ORIGIN;
        let res = Resolution::DEFAULT;
        let turn = Extent1d::new(0.0, 1.0).unwrap();
        let name = |r: Result<Screw, ProceduralError>| r.unwrap_err().name();
        assert_eq!(
            name(Screw::new(o, Vec3::splat(0.0), 1.0, turn, None, res)),
            "procedural_zero_direction"
        );
        assert_eq!(
            name(Screw::new(o, Vec3::Z, 0.0, turn, None, res)),
            "procedural_zero_pitch"
        );
        assert_eq!(
            name(Screw::new(o, Vec3::Z, f64::INFINITY, turn, None, res)),
            "procedural_not_finite"
        );
        let law =
            |d: Vec3, a: Vec<f64>, off: Vec<f64>| RadialLaw::new(d, a, off).unwrap_err().name();
        assert_eq!(law(Vec3::X, vec![], vec![]), "procedural_law");
        assert_eq!(
            law(Vec3::X, vec![1.0, 0.0], vec![0.0, 0.0]),
            "procedural_law"
        );
        assert_eq!(
            law(Vec3::X, vec![0.0, 1.0], vec![0.0, f64::NAN]),
            "procedural_law"
        );
        assert_eq!(
            law(Vec3::splat(0.0), vec![0.0], vec![0.0]),
            "procedural_law"
        );
        assert_eq!(law(Vec3::X, vec![0.0, 1.0], vec![0.0]), "procedural_law");
        // A law direction along the axis.
        let along = RadialLaw::new(Vec3::Z, vec![0.0], vec![1.0]).unwrap();
        assert_eq!(
            name(Screw::new(o, Vec3::Z, 1.0, turn, Some(along), res)),
            "procedural_law"
        );
        // A turn that is one value; stations not ascending or too wide.
        let point = Extent1d::point(1.0).unwrap();
        assert_eq!(
            name(Screw::new(o, Vec3::Z, 1.0, point, None, res)),
            "procedural_range"
        );
        assert_eq!(
            name(Screw::with_stations(o, Vec3::Z, 1.0, None, vec![0.0, 0.0])),
            "procedural_range"
        );
        assert_eq!(
            name(Screw::with_stations(o, Vec3::Z, 1.0, None, vec![0.0, 1.0])),
            "procedural_range"
        );
        assert_eq!(
            name(Screw::with_stations(o, Vec3::Z, 1.0, None, vec![0.0])),
            "procedural_range"
        );
        // Pitch nought with a law is a screw, not a revolution.
        let law = RadialLaw::new(Vec3::X, vec![0.0, 1.0], vec![0.0, 1.0]).unwrap();
        assert!(Screw::new(o, Vec3::Z, 0.0, turn, Some(law), res).is_ok());
    }

    /// Too many spans for the resolution is `Exhausted`, by name.
    #[test]
    fn too_fine_is_exhausted() {
        let tiny = Resolution::new(scx_num::units::Length::from_mm(1e-15)).unwrap();
        let turn = Extent1d::new(0.0, 200.0 * TAU).unwrap();
        let e = Screw::new(Point3::ORIGIN, Vec3::Z, 50.0, turn, None, tiny).unwrap_err();
        assert_eq!(e.name(), "procedural_too_fine");
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted);
    }

    /// The pin's `each_span_keeps_its_own_half_angle`: the angle at each station is the
    /// station; inside a span it is `m + 2 atan(tan(h / 2) s)` of that span's half angle; the
    /// gap of mixed spans is the widest's.
    #[test]
    fn each_span_keeps_its_own_half_angle() {
        let law = || Some(RadialLaw::new(Vec3::X, vec![0.0, 2.0], vec![0.0, 0.5]).unwrap());
        let o = Point3::ORIGIN;
        let mixed = Screw::with_stations(o, Vec3::Z, 1.5, law(), vec![0.0, 0.2, 0.3, 0.4]).unwrap();
        for &t in mixed.stations() {
            assert!((mixed.turn_at(t) - t).abs() <= 1e-15, "{t}");
        }
        for (t0, t1) in [(0.0, 0.2), (0.2, 0.3), (0.3, 0.4)] {
            let (half, m) = (0.5 * (t1 - t0), 0.5 * (t0 + t1));
            let t = t0 + 0.3 * (t1 - t0);
            let s = 2.0 * (t - t0) / (t1 - t0) - 1.0;
            let want = m + 2.0 * fmath::atan(fmath::tan(half / 2.0) * s);
            assert!(
                (mixed.turn_at(t) - want).abs() <= 1e-15,
                "{t0}: {}",
                mixed.turn_at(t)
            );
        }
        let narrow = Screw::with_stations(o, Vec3::Z, 1.5, law(), vec![0.2, 0.3, 0.4]).unwrap();
        let wide = Screw::with_stations(o, Vec3::Z, 1.5, law(), vec![0.0, 0.2]).unwrap();
        assert!(narrow.approx() < wide.approx());
        assert_eq!(mixed.approx(), wide.approx());
    }

    /// The chosen stations hold the goal, the law's angles among them, spans of at most
    /// `pi / 4`; a coarser resolution needs no more.
    #[test]
    fn stations_hold_the_goal() {
        let law = RadialLaw::new(Vec3::X, vec![0.5, 3.0, 7.0], vec![0.0, 2.0, -1.0]).unwrap();
        let turn = Extent1d::new(0.0, 4.0 * TAU).unwrap();
        let res = Resolution::DEFAULT;
        let s = Screw::new(Point3::ORIGIN, Vec3::Z, 3.0, turn, Some(law.clone()), res).unwrap();
        assert!(s.approx() <= res.net_goal().mm());
        for a in [0.5, 3.0, 7.0] {
            assert!(s.stations().contains(&a), "{a}");
        }
        assert!(s.stations().windows(2).all(|w| w[1] - w[0] <= FRAC_PI_4));
        assert_eq!(s.stations().first(), Some(&0.0));
        assert_eq!(s.stations().last(), Some(&(4.0 * TAU)));
        let coarse = Resolution::new(scx_num::units::Length::from_mm(1e-3)).unwrap();
        let c = Screw::new(Point3::ORIGIN, Vec3::Z, 3.0, turn, Some(law), coarse).unwrap();
        assert!(c.spans() <= s.spans());
        assert!(c.approx() <= coarse.net_goal().mm());
    }
    /// A point's path is the net's row through it: from the point at the turn's start to
    /// its place at the end, and within `approx` of the definition between.
    #[test]
    fn a_path_is_the_row_through_its_point() {
        let law = RadialLaw::new(Vec3::X, vec![1.0, 9.0], vec![0.0, 0.75]).unwrap();
        let turn = Extent1d::new(0.0, 2.5 * TAU).unwrap();
        let s = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            2.0,
            turn,
            Some(law),
            Resolution::DEFAULT,
        )
        .unwrap();
        let p = Point3::new(5.0, 0.0, 0.25);
        let path = s.path(p).unwrap();
        let d = path.domain();
        let hi = d.max();
        assert_eq!((d.min(), hi), (0.0, 2.5 * TAU));
        for i in 0..=2000 {
            let u = hi * f64::from(i) / 2000.0;
            let got = Point3::from_array(path.point(u, Approach::Below).unwrap());
            let want = s.eval(u, p);
            assert!(
                (got - want).length() <= s.approx() + 1e-12,
                "{u}: {got:?} vs {want:?}"
            );
        }
        let end = Point3::from_array(path.point(hi, Approach::Below).unwrap());
        assert!((end - s.eval(hi, p)).length() <= 1e-12, "{end:?}");
        assert!(
            (Point3::from_array(path.point(0.0, Approach::Above).unwrap()) - p).length() <= 1e-12
        );
    }

    /// A screw with a law and one without, over a few turns.
    fn two_screws() -> [Screw; 2] {
        let law = RadialLaw::new(Vec3::X, vec![1.0, 9.0], vec![0.0, 0.75]).unwrap();
        let turn = Extent1d::new(0.0, 2.5 * TAU).unwrap();
        let res = Resolution::DEFAULT;
        let o = Point3::new(0.5, -0.25, 1.0);
        [
            Screw::new(o, Vec3::Z, 2.0, turn, Some(law), res).unwrap(),
            Screw::new(o, Vec3::new(0.0, 0.6, 0.8), 8.0, turn, None, res).unwrap(),
        ]
    }

    /// The turn read once (row PF2729) gives every term of the jet bit for bit as the term
    /// read alone, at the stations from either side and between them.
    #[test]
    fn a_turn_read_once_gives_each_term_bit_for_bit() {
        let pjs = [
            Vec3::new(20.0, 0.0, 0.0),
            Vec3::new(1.5, -0.5, 0.25),
            Vec3::ZERO,
        ];
        for s in two_screws() {
            let mut us: Vec<f64> = s.stations().to_vec();
            us.extend([0.37, 0.61, 3.0].map(|f| f * TAU));
            for &u in &us {
                for side in [Approach::Below, Approach::Above] {
                    let t = s.turns(u, side, 4).unwrap();
                    for i in 0..=4 {
                        for (j, &pj) in pjs.iter().enumerate() {
                            let got = s.partial_on(&t, i, j, pj);
                            let want = s.partial(u, side, i, j, pj);
                            assert_eq!(
                                got.to_array().map(f64::to_bits),
                                want.to_array().map(f64::to_bits),
                                "{u} {side:?} ({i}, {j})"
                            );
                        }
                    }
                }
            }
            assert!(s.turns(1.0, Approach::Above, TURNS_KEPT).is_none());
        }
    }

    /// A point placed with no corner (row PF2729) is the point placed at a corner of one:
    /// to the bit in `f64`, and in enclosures it holds the `f64` point and is no wider.
    #[test]
    fn a_place_with_no_corner_is_a_corner_of_one() {
        let ps = [Point3::new(21.5, 0.0, 0.0), Point3::new(-3.0, 4.0, 0.5)];
        for s in two_screws() {
            let lambda = s.pitch / TAU;
            for p in ps {
                for k in 0..40 {
                    // Between stations: at one the enclosure joins both spans.
                    let u = 2.5 * TAU * (f64::from(k) + 0.37) / 41.0;
                    let sp = s.span(s.span_of(u, Approach::Above));
                    let th = sp.theta(u);
                    let one = s.place(p, th, fmath::sin_cos(th), 1.0, lambda * th, sp.seg);
                    let got = s.eval(u, p);
                    assert_eq!(
                        got.to_array().map(f64::to_bits),
                        one.to_array().map(f64::to_bits),
                        "{u}"
                    );
                    let ui = Ivl::from(u);
                    let pi = p.map(Ivl::from);
                    let thi = sp.theta(ui);
                    let wide = s.place(
                        pi,
                        thi,
                        thi.sin_cos(),
                        Ivl::from(1.0),
                        Ivl::from(s.pitch) / tau_in::<Ivl>() * thi,
                        sp.seg,
                    );
                    let tight = s.eval(ui, pi);
                    for (c, (t, w)) in [
                        (got.x, (tight.x, wide.x)),
                        (got.y, (tight.y, wide.y)),
                        (got.z, (tight.z, wide.z)),
                    ] {
                        assert!(t.lo <= c && c <= t.hi, "{u}: {t:?} misses {c}");
                        assert!(t.hi - t.lo <= w.hi - w.lo, "{u}: {t:?} wider than {w:?}");
                    }
                }
            }
        }
    }
}
