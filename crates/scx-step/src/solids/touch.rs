// Written for solidcorex. Apache-2.0.
//! Whether an area that is turned meets its axis at a point, or only comes nearer to it than the
//! document tells apart.
//!
//! The constructor makes one point of both, and joining the area's curves moves an end by as much, so
//! the body and the region say nothing of it. It is asked of the file's own curves: of their ends,
//! the corners of a spline, and the point of a circle nearest the axis. The distance of each from the
//! axis is enclosed: what the numbers of the curve and of the axis are rounded by where they are read
//! and what is computed of them, all of it along that distance alone. Where the part stands along
//! the axis or across its plane has no share in it.
//!
//! What the file says of its own accuracy is not asked: that may tell why a hole is there, and
//! not that there is none.

use std::f64::consts::TAU;

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::CurveRegion;

use crate::import::BuildError;

/// How closely, as a part of the document's zone, a distance of none is to be known.
const KNOWN: f64 = 1e-2;
/// How far (radians) past an end of an arc its point nearest the axis is still taken for one of it:
/// the end is no farther from the axis than that by the square of this, half the radius times.
const PAST: f64 = 1e-8;

/// How an area lies to its axis at one place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Touch {
    /// A point of it there is on the axis, as closely as its numbers are kept.
    Proved,
    /// None there is known to be: its nearest is this far (mm), where that is known.
    Open(Option<f64>),
}

/// The points of an area's curves that come near its axis.
#[derive(Debug)]
pub(super) struct Near {
    /// How far each is from the axis, to the side the area is on, and its height.
    points: Vec<[Ivl; 2]>,
    zone: f64,
}

impl Near {
    /// Those of `pieces`, the curves round `region`, which is turned about the y axis of `frame`;
    /// each point is a unit of `work`.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] past the budget, and [`BuildError::Cancelled`] once `stop` is set.
    pub(super) fn of(
        pieces: &[(Curve, Extent1d)],
        region: &CurveRegion,
        frame: &Frame,
        zone: f64,
        (work, stop): (&mut Budget, &Stop),
    ) -> Result<Self, BuildError> {
        let axes = Axes::new(frame, side(region));
        let mut points = Vec::new();
        for (curve, range) in pieces {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            let of = candidates(curve, *range, &axes);
            work.charge(of.len() as u64)
                .map_err(BuildError::Exhausted)?;
            // The zone twice: by it an end is moved to the one it is joined to, and that to the axis.
            points.extend(of.into_iter().filter(|[x, _]| x.mig() <= 2.0 * zone));
        }
        Ok(Self { points, zone })
    }

    /// How the area lies to the axis at `height`, where the body it is turned to touches itself.
    ///
    /// # Errors
    ///
    /// As [`of`](Self::of): each point is a unit of `work` here too.
    pub(super) fn at(&self, height: f64, work: &mut Budget) -> Result<Touch, BuildError> {
        work.charge(self.points.len() as u64)
            .map_err(BuildError::Exhausted)?;
        let there = |y: Ivl| (y - Ivl::from(height)).mig() <= self.zone;
        let mut least: Option<f64> = None;
        for &[x, _] in self.points.iter().filter(|p| there(p[1])) {
            if x.mig() == 0.0 && x.mag() <= KNOWN * self.zone {
                return Ok(Touch::Proved);
            }
            // One across the axis is no hole.
            if x.is_positive() {
                least = Some(least.unwrap_or(f64::INFINITY).min(x.mid()));
            }
        }
        Ok(Touch::Open(least))
    }
}

/// The side of the axis the area is on: that of the point farthest from it.
fn side(region: &CurveRegion) -> f64 {
    let ends = region.region.outer().segments().iter().flat_map(|s| {
        let of = s.bounds().map(|b| [b.min().x, b.max().x]);
        of.unwrap_or_else(|| [s.start().x, s.end().x])
    });
    let farthest = ends.fold(0.0_f64, |a, b| if b.abs() > a.abs() { b } else { a });
    if farthest < 0.0 { -1.0 } else { 1.0 }
}

/// `x`, rounded some times: within `gamma(n)` of itself, and nothing where it is nothing.
fn about(x: f64, n: usize) -> Ivl {
    Ivl::from(x) * Ivl::new(1.0 - gamma(n), 1.0 + gamma(n))
}

/// The direction `d` of a frame, whose components are each rounded by a little of its length.
fn direction(d: Vec3) -> Vec3<Ivl> {
    d.map(|c| Ivl::from(c) + Ivl::new(-gamma(8), gamma(8)))
}

/// The axis of a frame and the direction from it to an area, enclosed.
struct Axes {
    origin: Point3,
    /// Square to the axis, towards the area.
    out: Vec3<Ivl>,
    /// Along the axis.
    up: Vec3<Ivl>,
}

impl Axes {
    fn new(frame: &Frame, side: f64) -> Self {
        Self {
            origin: frame.origin(),
            out: direction(frame.x().as_vec() * side),
            up: direction(frame.y().as_vec()),
        }
    }

    /// How far out and how far up the point `p` is.
    fn read(&self, p: Point3<Ivl>) -> [Ivl; 2] {
        // A number written twice is one number: nothing of it is rounded away.
        let less = |a: Ivl, b: f64| {
            if a.mig() == b.abs() && a.mag() == b.abs() && a.mid() == b {
                return Ivl::from(0.0);
            }
            let by = gamma(4) * (a.mag() + b.abs());
            a - Ivl::from(b) + Ivl::new(-by, by)
        };
        let o = self.origin;
        let w = Vec3::new(less(p.x, o.x), less(p.y, o.y), less(p.z, o.z));
        [w.dot(self.out), w.dot(self.up)]
    }
}

/// The points of `curve` over `range` at which an area it bounds can meet the axis alone: any other
/// at which a curve comes near it and leaves again is refused by the constructor, or no point of
/// the body.
fn candidates(curve: &Curve, range: Extent1d, axes: &Axes) -> Vec<[Ivl; 2]> {
    let mut points: Vec<_> = [range.min(), range.max()]
        .map(|t| axes.read(curve.point_over(parameter(curve, t))))
        .into();
    match curve {
        Curve::Nurbs(n) => {
            let (knots, degree) = (n.knot_vector().knots(), n.knot_vector().degree());
            for (i, p) in n.points().iter().enumerate() {
                // A point of the curve itself: as many knots as its degree are one.
                let (Some(&a), Some(&b)) = (knots.get(i + 1), knots.get(i + degree)) else {
                    continue;
                };
                if a == b && range.min() <= a && a <= range.max() {
                    points.push(axes.read(Point3::from_array(p.map(Ivl::from))));
                }
            }
        }
        Curve::Circle(c) => points.extend(nearest(c, range, axes)),
        _ => {}
    }
    points
}

/// The parameter `t` of an end of `curve`, with what it was rounded by where a point of the file was
/// put on the curve.
fn parameter(curve: &Curve, t: f64) -> Ivl {
    let along = |at: Point3, d: Vec3| {
        let of = at.x.abs() * d.x.abs() + at.y.abs() * d.y.abs() + at.z.abs() * d.z.abs();
        gamma(8) * of
    };
    let by = match curve {
        Curve::Line(l) => {
            let d = l.direction();
            2.0 * along(l.origin(), d) / d.length_squared()
        }
        Curve::Circle(c) => {
            let (f, r) = (c.frame(), c.radius().mm());
            let of = along(f.origin(), f.x().as_vec()) + along(f.origin(), f.y().as_vec());
            2.0 * of / r + gamma(8) * TAU
        }
        _ => 0.0,
    };
    about(t, 16) + Ivl::new(-by, by)
}

/// The point of `c` nearest the axis, where it is one of `range`.
fn nearest(c: &Circle, range: Extent1d, axes: &Axes) -> Option<[Ivl; 2]> {
    let f = c.frame();
    let towards = |d: Vec3| -direction(d).dot(axes.out).mid();
    let angle = atan2(towards(f.y().as_vec()), towards(f.x().as_vec())) * c.sense().sign();
    let (lo, hi) = (range.min() - PAST, range.max() + PAST);
    let first = angle + ((lo - angle) / TAU).ceil() * TAU;
    if first > hi {
        return None;
    }
    let [x, y] = axes.read(f.origin().map(Ivl::from));
    // A circle that leans out of the plane reaches less far.
    let lean = direction(f.z().as_vec()).dot(axes.out);
    let radius = about(c.radius().mm(), 8) * (Ivl::from(1.0) - lean.square()).sqrt();
    Some([x - radius, y])
}

#[cfg(test)]
mod tests {
    use scx_num::error::ErrorKind;

    use super::*;

    /// A touch is one that is known: not where nothing is near, nor where a distance of none is one
    /// of many, nor for a point across the axis.
    #[test]
    fn a_touch_is_known() {
        let at = |points: &[[Ivl; 2]]| {
            let near = Near {
                points: points.to_vec(),
                zone: 1e-5,
            };
            near.at(3.0, &mut Budget::unlimited()).unwrap()
        };
        let (here, known) = (Ivl::from(3.0), Ivl::new(-1e-12, 1e-12));
        assert_eq!(at(&[]), Touch::Open(None));
        assert_eq!(at(&[[known, here]]), Touch::Proved);
        assert_eq!(at(&[[known, Ivl::from(3.1)]]), Touch::Open(None));
        assert_eq!(at(&[[Ivl::new(-1e-6, 1e-6), here]]), Touch::Open(None));
        assert_eq!(at(&[[Ivl::from(-1e-7), here]]), Touch::Open(None));
        let two = [[Ivl::from(5e-6), here], [Ivl::from(1e-7), here]];
        assert_eq!(at(&two), Touch::Open(Some(1e-7)));
        assert_eq!(at(&[two[0], [known, here]]), Touch::Proved);
        // Each is a unit of the work.
        let near = Near {
            points: two.to_vec(),
            zone: 1e-5,
        };
        let why = near.at(3.0, &mut Budget::new(1)).unwrap_err();
        assert_eq!(why.kind(), ErrorKind::Exhausted);
    }
}
