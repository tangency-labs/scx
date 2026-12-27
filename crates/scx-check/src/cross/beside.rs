// Written for solidcorex. Apache-2.0.
//! A ball and the wall it is inscribed in, a cylinder's or a cone's, parted by the plane they touch
//! near (row `PF10201`; the `cross` module doc, "A ball and its wall a rounding off").
//!
//! **The reading.** Let `z` be the wall's axis, `c` the ball's centre, `off` its distance from the
//! axis and `rho` the wall's radius at `c`'s height. Every generator of the wall, in a direction
//! `(sin a, cos a)` for the half angle `a`, is met by the ball at two points, one to either side of
//! `c`'s foot on it. A foot is at the height `-rho sin a cos a` from `c`, by at most `off |sin a|`: so
//! up to that slack one of the two circles the pair is read as crossing in stands for the common
//! points above that height, and the other for those below it, however deep the ball stands in the
//! wall. Where the ball misses a generator there is no point on it at all.
//!
//! **What clears a side.** Take the side above; the other is its mirror. A common point `p` of the
//! two faces there goes up its face, the wall's along a generator, the ball's along a meridian about
//! `z`. Up there the face ends: a generator that never left it would run to infinity, or to an apex the
//! face is proved short of, and a meridian to the ball's end `c + r z`, which the face is proved not to
//! hold. So the way leaves the face through a trim, at a point no higher than that trim's edge reaches
//! plus the trim's bound from it ([`trim_within`]). Then `p` is no further from that edge than
//! the climb there over the cosine of the way's steepest lean, plus the bound. Where that is within the
//! allowance for every edge of one of the two faces, in all its loops, no point of both on that side is
//! deeper in that face than the allowance: there is no crossing there to find.
//!
//! The distance of the circles from the height, `sqrt(2 r g)` for a depth `g`, enters nothing here,
//! and neither does how the faces fold along an edge they share.
//!
//! What is not proved is not told, and the circle is searched as before: a face that comes back past
//! the height anywhere round the axis keeps the whole of its side's circle, unless the other face
//! clears it.

use scx_brep::{EdgeShape, Face, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_surface::{Sphere, Surface};

use super::balls::ROUND;
use super::{Halt, WITHIN, seam, spend};
use crate::gaps::trim_within;

/// The two sides of the plane square to the wall's axis that the pair touches near.
pub(super) struct Sides {
    /// The ball's centre, the heights' origin.
    from: Point3,
    axis: UnitVec3,
    /// The plane's height.
    at: f64,
    /// How far past the plane a side's points may lie: what the ball stands off the axis, and
    /// rounding.
    slack: f64,
    /// Whether the side below, and the one above, hold no crossing (module doc).
    clear: [bool; 2],
}

impl Sides {
    /// Whether `c`, one of the circles the closed form reads the pair as crossing in, stands for
    /// a side that holds no crossing. `false` where its side does not show.
    pub(super) fn clears(&self, c: &Curve) -> bool {
        let Curve::Circle(c) = c else {
            return false;
        };
        let h = (c.frame().origin() - self.from).dot(self.axis.as_vec()) - self.at;
        let [below, above] = self.clear;
        (below && h < -self.slack) || (above && h > self.slack)
    }
}

/// How a face climbs along the axis.
enum Way<'a> {
    /// Along a generator, at this cosine to the axis.
    Wall(f64),
    /// Along a meridian of the ball.
    Ball(&'a Sphere),
}

impl Way<'_> {
    /// The least cosine between the way and the axis from the plane at `at` to `rise` past it, on
    /// either side.
    fn least_cos(&self, at: f64, rise: f64) -> f64 {
        match self {
            Self::Wall(cos) => *cos,
            Self::Ball(s) => {
                let sin = (at.abs() + rise) / s.radius().mm();
                ((1.0 - sin) * (1.0 + sin)).max(0.0).sqrt()
            }
        }
    }
}

/// The sides of a ball face and a cylinder's or a cone's, and which of them hold no crossing
/// (module doc); `size` is the largest coordinate the body reaches. `None` for any other pair, and
/// where neither side is proved clear.
// perf: PF10201: a height range each edge of the two faces, one unit and what a net's hulls charge,
// and a trim's gap decided for those that reach the plane. Asked once a pair, for a crossing circle left
// beside a smooth joint, in place of that circle's search where a side is clear.
pub(super) fn sides(
    faces: [Face<'_>; 2],
    (allowed, zone, size): (f64, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Sides>, Halt> {
    let [a, b] = faces;
    let (ball_face, ball, wall_face) = match (a.surface(), b.surface()) {
        (Surface::Sphere(s), Surface::Cylinder(_) | Surface::Cone(_)) => (a, s, b),
        (Surface::Cylinder(_) | Surface::Cone(_), Surface::Sphere(s)) => (b, s, a),
        _ => return Ok(None),
    };
    // The wall's radius at a height `h` along the frame's axis is `radius + slope h`.
    let (frame, radius, slope, half) = match wall_face.surface() {
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0, 0.0),
        Surface::Cone(c) => {
            // The face stops short of the apex, on the side its circle is on.
            let short = wall_face.uv_box().is_some_and(|bx| {
                [bx.y_min(), bx.y_max()]
                    .iter()
                    .all(|v| c.radius().mm() + c.slope() * v > 0.0)
            });
            if !short {
                return Ok(None);
            }
            let way = c.sense().sign();
            let (k, half) = (c.slope() * way, c.half_angle() * way);
            (c.frame(), c.radius().mm(), k, half)
        }
        _ => return Ok(None),
    };
    let (from, axis) = (ball.frame().origin(), frame.z());
    let to = from - frame.origin();
    let h = to.dot(axis.as_vec());
    let rho = radius + slope * h;
    if rho.is_nan() || rho <= 0.0 {
        return Ok(None);
    }
    let (sin, cos) = (fmath::sin(half), fmath::cos(half));
    let at = -rho * sin * cos;
    let off = (to - axis.as_vec() * h).length();
    let slack = off + ROUND * (size + ball.radius().mm() + rho + radius + to.length());
    let mut clear = [false; 2];
    for (face, way) in [(wall_face, Way::Wall(cos)), (ball_face, Way::Ball(ball))] {
        let want = clear.map(|c| !c);
        let ends = ends_by(
            face,
            &way,
            (from, axis),
            (at, slack),
            (allowed, zone),
            want,
            budget,
            stop,
        )?;
        clear = [clear[0] || ends[0], clear[1] || ends[1]];
        if clear == [true; 2] {
            break;
        }
    }
    Ok((clear != [false; 2]).then_some(Sides {
        from,
        axis,
        at,
        slack,
        clear,
    }))
}

/// Whether no point of `face` below the plane at `at`, and above it, is further than `allowed`
/// from an edge of the face (module doc), each asked where `want` says so and `false` elsewhere.
#[allow(clippy::too_many_arguments)]
fn ends_by(
    face: Face<'_>,
    way: &Way<'_>,
    (from, axis): (Point3, UnitVec3),
    (at, slack): (f64, f64),
    (allowed, zone): (f64, f64),
    want: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[bool; 2], Halt> {
    let mut held = want;
    let mut trims = 0usize;
    for u in face.uses() {
        let e = u.edge();
        if seam(e, face) {
            continue;
        }
        spend(budget, stop)?;
        trims += 1;
        // How far below the plane, and above it, the edge reaches.
        let reach = match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                match curve.heights_over(*interval, from, axis, allowed * WITHIN, budget, stop) {
                    Ok(Some(r)) => [at - r.least.lo, r.most.hi - at],
                    Ok(None) => return Ok([false; 2]),
                    Err(CurveError::Stopped) => return Err(Halt::Cancelled),
                    Err(_) => return Err(Halt::Exhausted),
                }
            }
            EdgeShape::Collapsed => {
                let h = (e.start().point() - from).dot(axis.as_vec());
                [at - h, h - at]
            }
        };
        for (held, reach) in held.iter_mut().zip(reach) {
            if !*held {
                continue;
            }
            // The side's points start `slack` short of the plane, and the height's own rounding is
            // in the slack too: with a trim's bound of `by` the climb is `reach + 2 slack + by`.
            let reach = reach + 2.0 * slack;
            // The most `by` may be: none of the trim on this side, or the climb over the cosine,
            // plus `by`, within the allowance. A climb within it is no longer than the allowance.
            let cos = way.least_cos(at, allowed);
            let most = (-reach).max((cos * allowed - reach) / (1.0 + cos));
            *held = trim_within(u, most, zone, budget, stop).map_err(|_| Halt::Cancelled)?;
        }
        if held == [false; 2] {
            return Ok(held);
        }
    }
    // A face with no boundary goes all the way round.
    if trims == 0 {
        return Ok([false; 2]);
    }
    if let Way::Ball(ball) = way {
        for (held, sign) in held.iter_mut().zip([-1.0, 1.0]) {
            if !*held {
                continue;
            }
            spend(budget, stop)?;
            let end = from + axis.as_vec() * (sign * ball.radius().mm());
            // At a pole of the chart the angle round it says nothing.
            let up = ball.frame().z().as_vec();
            let at_pole = (end - from).cross(up).length() <= zone;
            let uv = ball.invert(end, None).foot().at;
            *held = !at_pole && face.contains_uv(uv) == Some(UvSide::Outside);
        }
    }
    Ok(held)
}

#[cfg(test)]
mod tests;
