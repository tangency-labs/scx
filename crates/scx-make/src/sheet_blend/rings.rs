// Written for solidcorex. Apache-2.0.
//! Which way round a second ring runs with a first, and where on it a blend between the two
//! starts, so that the blend does not turn from one to the other. Where a ring's own curve was
//! begun, and which way it was drawn, is no part of its shape and says neither.
//!
//! Two rings run the same way round by their area vectors ([`rings_run_against`]). The start on
//! the second is the one that puts its stations closest to the first's
//! ([`ChainLine::nearest_start`]). The pin's `bridge::pair_with`, the start moved between the
//! stations.

use scx_num::vector3d::{Point3, Vec3};

use super::chain::{ChainLine, ChainPoint};
use super::error::SheetBlendError;
use super::uses::{READ, Work, unpaid};

/// The most steps a ring's start is moved in between its stations.
const START_STEPS: usize = 40;
/// How closely that start is found, as a share of the stations' spacing: where a cost smooth
/// near its least stops telling nearby starts apart (the pin's `f64::EPSILON.sqrt()`).
const START_SHARE: f64 = 1.5e-8;

/// The distances compared for one unit of work, and between two polls of the stop.
const COMPARED: usize = 64;

/// Where a blend starts on a chain and which way it runs along it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChainWay {
    /// Its start.
    pub from: ChainPoint,
    /// Whether it runs against the chain.
    pub backwards: bool,
}

/// The vector area of a closed ring of points (half the sum of the cross products of
/// neighbours about the first point).
pub(super) fn loop_area(ring: &[Point3]) -> Vec3 {
    let Some(&o) = ring.first() else {
        return Vec3::new(0.0, 0.0, 0.0);
    };
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for w in ring.windows(2) {
        if let [a, b] = w {
            sum += (*a - o).cross(*b - o);
        }
    }
    sum * 0.5
}

/// Whether the second ring runs against the first, each given by its stations
/// ([`ChainLine::even`], the last the first again): by their area vectors, or `None` where they
/// stand almost at right angles and those cannot say (the pin's `pair_with`).
///
/// Said by the rings' planes alone, so for two whose blend bends by less than a right angle: round
/// a bend back beside the first they run opposite ways, and this says the same.
/// [`blend_edges`](crate::blend_edges) reads the way along its own sections.
#[must_use]
pub fn rings_run_against(a: &[(Point3, Vec3)], b: &[(Point3, Vec3)]) -> Option<bool> {
    let ring = |s: &[(Point3, Vec3)]| {
        let points: Vec<Point3> = s.iter().rev().skip(1).rev().map(|(p, _)| *p).collect();
        loop_area(&points)
    };
    let (area_a, area_b) = (ring(a), ring(b));
    let agree = area_a.dot(area_b);
    (agree.abs() > 0.2 * area_a.length() * area_b.length()).then_some(agree < 0.0)
}

impl ChainLine<'_> {
    /// `count` points of even arc length over the whole chain, the way it runs, each with the
    /// chain's unit tangent that way. Round a closed chain the last is the first again.
    ///
    /// # Errors
    ///
    /// As [`ChainLine::moving`].
    pub fn even(
        &self,
        way: ChainWay,
        count: usize,
    ) -> Result<Vec<(Point3, Vec3)>, SheetBlendError> {
        unpaid(|work| self.even_paid(way, count, work))
    }

    /// [`ChainLine::even`], each point paid for before it is read.
    pub(super) fn even_paid(
        &self,
        way: ChainWay,
        count: usize,
        work: &mut Work<'_>,
    ) -> Result<Vec<(Point3, Vec3)>, SheetBlendError> {
        let sign = if way.backwards { -1.0 } else { 1.0 };
        (0..count)
            .map(|i| {
                work.charge(READ)?;
                #[allow(clippy::cast_precision_loss)] // a count of stations
                let f = if self.closed() && i + 1 == count {
                    0.0
                } else {
                    i as f64 / (count - 1) as f64
                };
                let (p, t) = self.moving(way.from.along() + sign * self.length() * f)?;
                Ok((p, t * sign))
            })
            .collect()
    }

    /// The start on this closed chain that puts its stations closest to the first ring's `a`
    /// ([`ChainLine::even`]), over the `ways` round it (against the chain where `true`; the pin's
    /// `pair_with`): the best of the starts at its own stations, then moved between them to where
    /// the summed distance is least, by its derivative along the ring.
    ///
    /// # Errors
    ///
    /// As [`ChainLine::moving`].
    pub fn nearest_start(
        &self,
        a: &[(Point3, Vec3)],
        ways: &[bool],
    ) -> Result<ChainWay, SheetBlendError> {
        unpaid(|work| self.nearest_start_paid(a, ways, work))
    }

    /// [`ChainLine::nearest_start`], paid for as it goes: each point of the ring before it is read,
    /// while the starts at its stations are tried and while the best is moved between them, and a
    /// unit for every [`COMPARED`] distances.
    pub(super) fn nearest_start_paid(
        &self,
        a: &[(Point3, Vec3)],
        ways: &[bool],
        work: &mut Work<'_>,
    ) -> Result<ChainWay, SheetBlendError> {
        let from = self.start()?;
        let n = a.len().saturating_sub(1);
        let mut best = (f64::INFINITY, 0usize, false);
        for &backwards in ways {
            let ring = self.even_paid(ChainWay { from, backwards }, a.len(), work)?;
            for s in 0..n {
                let mut c = 0.0;
                for k in 0..n {
                    if k % COMPARED == 0 {
                        work.charge(1)?;
                    }
                    if let (Some(p), Some(q)) = (a.get(k), ring.get((s + k) % n)) {
                        c += p.0.distance(q.0);
                    }
                }
                if c < best.0 {
                    best = (c, s, backwards);
                }
            }
        }
        let (_, s, backwards) = best;
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let step = self.length() / n as f64;
        #[allow(clippy::cast_precision_loss)]
        let at = {
            let d = step * s as f64;
            from.along() + if backwards { -d } else { d }
        };
        // the summed distance's derivative with the start moved `d` the way the ring runs
        let mut slope = |d: f64| -> Result<f64, SheetBlendError> {
            let from = at + if backwards { -d } else { d };
            let sign = if backwards { -1.0 } else { 1.0 };
            let mut sum = 0.0;
            for (k, (p, _)) in a.iter().take(n).enumerate() {
                work.charge(READ)?;
                #[allow(clippy::cast_precision_loss)]
                let (q, t) = self.moving(from + sign * step * k as f64)?;
                sum += (q - *p).normalized().map_or(0.0, |u| u.dot(t)) * sign;
            }
            Ok(sum)
        };
        // perf: the start is moved between the stations, up to `START_STEPS` reads of the ring (the
        // pin's own narrowing takes about 40)
        let (mut lo, mut hi) = (-step, step);
        let (mut below, mut above) = (slope(lo)?, slope(hi)?);
        let mut d = 0.0;
        for _ in 0..START_STEPS {
            let g = slope(d)?;
            if g > 0.0 {
                (hi, above) = (d, g);
            } else if g < 0.0 {
                (lo, below) = (d, g);
            } else {
                break;
            }
            if hi - lo <= START_SHARE * step {
                break;
            }
            // the secant's zero where it falls inside, held off the ends so both close in
            let secant = lo - below * (hi - lo) / (above - below);
            let room = 0.01 * (hi - lo);
            d = if secant.is_finite() && below < 0.0 && above > 0.0 {
                secant.clamp(lo + room, hi - room)
            } else {
                0.5 * (lo + hi)
            };
        }
        Ok(ChainWay {
            from: self.at(at + if backwards { -d } else { d })?,
            backwards,
        })
    }
}
