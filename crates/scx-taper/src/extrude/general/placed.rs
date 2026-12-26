// Written for solidcorex. Apache-2.0.
//! How far a corner's two walls as stored stand from the ones its profile states (row `PF8846`).
//!
//! That a drafted wall crosses its neighbour's plane once at every height is proved in the
//! profile's plane, on the points given ([`scx_planar::moved_crossing`]). The walls written are
//! made of rounded numbers: the plane through a point projected back onto its line, which on a
//! line that starts far away is off by far more than the corner's own coordinates round to, and
//! the wall over placed controls. Both are enclosed here from the numbers stored, so a crossing
//! proved of the one holds of the other within what is answered.

use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{MovedCrossing, Segment};
use scx_surface::Plane;

use super::super::Place;

/// The most a stored wall is off the stated one over a corner's section, in mm.
#[derive(Debug, Clone, Copy)]
pub(super) struct Misplaced {
    /// The line's plane.
    pub(super) plane: f64,
    /// The drafted wall's definition, at the same `uv`.
    pub(super) wall: f64,
}

type V3 = [Ivl; 3];

fn exact(v: Vec3) -> V3 {
    [v.x, v.y, v.z].map(Ivl::from)
}

fn zip(a: V3, b: V3, f: impl Fn(Ivl, Ivl) -> Ivl) -> V3 {
    [f(a[0], b[0]), f(a[1], b[1]), f(a[2], b[2])]
}

fn sum(a: V3, b: V3) -> V3 {
    zip(a, b, |x, y| x + y)
}

fn less(a: V3, b: V3) -> V3 {
    zip(a, b, |x, y| x - y)
}

fn times(a: V3, k: Ivl) -> V3 {
    a.map(|x| x * k)
}

fn dot(a: V3, b: V3) -> Ivl {
    let [x, y, z] = zip(a, b, |x, y| x * y);
    x + y + z
}

fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The greatest length of a vector in `a`.
fn longest(a: V3) -> f64 {
    norm3_upper(a.map(Ivl::mag))
}

/// The controls of a cubic, a conic or a Bézier, its degree, and its greatest weight over its
/// least.
fn controls(s: &Segment) -> Option<(Vec<Point2>, f64, Ivl)> {
    let one = Ivl::from(1.0);
    match *s {
        Segment::Cubic { start, c1, c2, end } => Some((vec![start, c1, c2, end], 3.0, one)),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } if weight > 0.0 => {
            let ratio = Ivl::from(weight.max(1.0)) / Ivl::from(weight.min(1.0));
            Some((vec![start, apex, end], 2.0, ratio))
        }
        Segment::Bezier(b) => {
            #[allow(clippy::cast_precision_loss, reason = "a small degree")]
            let degree = b.degree() as f64;
            Some((b.controls().to_vec(), degree, one))
        }
        _ => None,
    }
}

/// The most the walls of `curve` and `line` as stored stand off the ones stated, over every
/// height up to `top` and all of `curve`, whose walls lean by `slope`. They meet at `joint`, `plane`
/// is the line's as stored, and `crossing` holds the least speed of `curve` where the section
/// runs. `None` where no finite bound is found.
pub(super) fn misplaced(
    place: &Place,
    (slope, top): (f64, f64),
    [curve, line]: [&Segment; 2],
    joint: Point2,
    plane: &Plane,
    crossing: &MovedCrossing,
) -> Option<Misplaced> {
    let (one, two) = (Ivl::from(1.0), Ivl::from(2.0));
    let [x, y, z] = [place.x, place.y, place.z].map(exact);
    let origin = |p: Point3| [p.x, p.y, p.z].map(Ivl::from);
    let foot = |p: Point2| {
        let flat = sum(times(x, Ivl::from(p.x)), times(y, Ivl::from(p.y)));
        let raised = sum(flat, times(z, Ivl::from(place.start)));
        sum(origin(place.origin), raised)
    };
    let (points, degree, weights) = controls(curve)?;
    let (slope, top, g) = (Ivl::from(slope), Ivl::from(top), Ivl::from(place.g));
    let moved = Ivl::from((slope * top).mag());

    // The plane. The stated one is `c (slope h - n . (p - joint)) = 0` in the profile's
    // coordinates, `c` the cosine of its lean; the stored one's signed distance is linear there
    // too, so what they differ by is bounded by its value at the joint and its three slopes.
    let run = [
        Ivl::from(line.end().x) - Ivl::from(line.start().x),
        Ivl::from(line.end().y) - Ivl::from(line.start().y),
    ];
    let long = (run[0].square() + run[1].square()).sqrt();
    let n = [(Ivl::from(0.0) - run[1]) / long, run[0] / long];
    let c = one / (one + slope.square()).sqrt();
    let normal = exact(*plane.frame().z());
    let at_joint = dot(normal, less(foot(joint), origin(plane.frame().origin())));
    let across = [dot(normal, x) + c * n[0], dot(normal, y) + c * n[1]];
    let up = g * dot(normal, z) - c * slope;
    // the section's points lie in the controls' hull, moved by the offset
    let far = |of: fn(Point2) -> f64| {
        let d = |q: &Point2| (Ivl::from(of(*q)) - Ivl::from(of(joint))).mag();
        Ivl::from(points.iter().map(d).fold(0.0, f64::max)) + moved
    };
    let plane = Ivl::from(at_joint.mag())
        + Ivl::from(across[0].mag()) * far(|q| q.x)
        + Ivl::from(across[1].mag()) * far(|q| q.y)
        + Ivl::from(up.mag()) * top;

    // The wall: its generator's controls as placed, each point of it no further off than they
    // are; its derivative no further than the degree times the controls' differences are, times
    // the weights' ratio squared (Floater 1992); so its unit tangent by twice that over the
    // speed, and its unit normal in the profile's plane by twice as much again, with what the
    // frame's axes are off three square unit vectors.
    let off = |p: &Point2| longest(less(origin(place.at(*p, 0.0)), foot(*p)));
    let off = Ivl::from(points.iter().map(off).fold(0.0, f64::max));
    let turns = two * Ivl::from(degree) * weights.square() * off;
    let stretch = |a: V3| (dot(a, a) - one).mag();
    let skew = Ivl::from(stretch(x).max(stretch(y))) + Ivl::from(dot(x, y).mag());
    let square = Ivl::from(longest(less(cross(z, x), y))) + Ivl::from(longest(sum(cross(z, y), x)));
    let rise = Ivl::from(longest(less(exact(*place.up().normalized()?), times(z, g))));
    let tangent = two * turns / Ivl::from(crossing.speed) + skew;
    let turned = two * (tangent + square + rise) + skew;
    let wall = off + moved * turned + top * rise;

    let (plane, wall) = (plane.hi, wall.hi);
    (plane.is_finite() && wall.is_finite()).then_some(Misplaced { plane, wall })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::frame::Frame;
    use scx_planar::moved_crossing;

    use super::*;

    /// A line that ends at the corner misses it by what its far start rounds to: 2^-30 for the
    /// long one, by hand from the binary numbers, nothing to speak of for the same line cut short.
    /// The bound holds the stored plane's distance from the corner, and not much more; turned, too.
    #[test]
    fn a_plane_is_off_its_corner_by_what_its_lines_far_start_rounds_to() {
        let p = Point2::new;
        let (slope, top) = (0.0875, 5.0);
        let arch = Segment::cubic(p(0.0, 0.0), p(-4.0, -2.0), p(-4.0, -6.0), p(0.0, -8.0));
        let turned = Frame::new(
            Point3::ORIGIN,
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap();
        let far = p(67_108_864.0, 8_073_196.339_2);
        for (frame, flat) in [(Frame::WORLD, true), (turned, false)] {
            let place = Place::of(&frame, 0.0, 1.0);
            let read = |start: Point2| {
                let line = Segment::line(start, p(0.0, 0.0));
                let plane = place.line_plane(&line, slope).unwrap();
                let crossing = moved_crossing(&arch, true, 0.1, &line, slope * top).unwrap();
                let at = ((slope, top), [&arch, &line], p(0.0, 0.0));
                let bound = misplaced(&place, at.0, at.1, at.2, &plane, &crossing).unwrap();
                let z = *plane.frame().z();
                let missed = z.dot(Point3::ORIGIN - plane.frame().origin()).abs();
                (missed, bound)
            };
            let (missed, long) = read(far);
            assert!(long.plane >= missed && long.wall < 1e-13, "{long:?}");
            if flat {
                assert!(missed > 9.2e-10 && long.plane < missed + 1e-13, "{long:?}");
            } else {
                assert!(long.plane < 1e-7, "{missed} {long:?}");
            }
            // the same line to the bit, 32 mm long
            let s = 1.0 / 2_097_152.0;
            let (missed, short) = read(p(far.x * s, far.y * s));
            assert!(short.plane >= missed && short.plane < 1e-13, "{short:?}");
        }
    }
}
