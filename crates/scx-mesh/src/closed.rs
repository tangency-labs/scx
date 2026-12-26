// Written for solidcorex. Apache-2.0.
//! Closed-form distance enclosures from a point (research 78 R13, task ME11): to a segment
//! and a triangle in interval arithmetic, and to a plane, a cylinder and a circular arc as
//! the stored kinds define them.
//!
//! Each answer is a [`Reach`], a lower and an upper bound on the true distance. The
//! segment and triangle bounds are rigorous over the given corners ([`Ivl`] throughout).
//! The kinds' bounds take a pad from the caller for the rounding in the kinds' own
//! evaluation (a frame's unit axes, a circle's angle), which the caller states once per
//! call (see `distance`'s module).

use scx_curve::Circle;
use scx_num::fmath::{atan2, hypot};
use scx_num::interval::Ivl;
use scx_num::interval::round_up;
use scx_num::vector3d::{Point3, Vec3};

/// An enclosure of a distance: the true distance is at least `lo` and at most `hi`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Reach {
    pub(crate) lo: f64,
    pub(crate) hi: f64,
}

impl Reach {
    /// No point at all: the identity of [`Reach::min`].
    pub(crate) const NONE: Self = Self {
        lo: f64::INFINITY,
        hi: f64::INFINITY,
    };

    /// The enclosure `[lo, hi]`, its lower end clamped at 0.
    pub(crate) fn new(lo: f64, hi: f64) -> Self {
        Self {
            lo: if lo > 0.0 { lo } else { 0.0 },
            hi,
        }
    }

    /// The distance to the union of two sets, from the distances to each.
    pub(crate) fn min(self, o: Self) -> Self {
        Self {
            lo: self.lo.min(o.lo),
            hi: self.hi.min(o.hi),
        }
    }

    /// Widened by `pad` both ways (the lower end kept at least 0).
    pub(crate) fn padded(self, pad: f64) -> Self {
        Self::new(self.lo - pad, round_up(self.hi + pad))
    }
}

fn iv(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `|x|` as an interval.
fn abs(x: Ivl) -> Ivl {
    Ivl::new(x.mig(), x.mag())
}

/// Share the interval geometry with direct triangle queries.
pub(crate) fn to_segment(p: Point3, a: Point3, b: Point3) -> Reach {
    let d = scx_algo::geom::triangle::segment_distance(p, a, b);
    Reach::new(d.lo, d.hi)
}

pub(crate) fn to_triangle(p: Point3, t: &[Point3; 3]) -> Reach {
    let d = scx_algo::geom::triangle::distance(p, *t).bounds;
    Reach::new(d.lo, d.hi)
}

/// The distance from `p` to the plane through `origin` spanned by `x` and `y`, and the
/// foot's `(u, v)` (`origin + u x + v y`).
pub(crate) fn to_plane(p: Point3, origin: Point3, x: Vec3, y: Vec3) -> (Reach, [f64; 2]) {
    let w = iv(p - origin);
    let n = iv(x).cross(iv(y));
    let d = abs(w.dot(n)) / n.norm();
    let f = p - origin;
    (Reach::new(d.lo, d.hi), [f.dot(x), f.dot(y)])
}

/// The distance from `p` to the cylinder of `radius` about the axis through `origin`
/// along the unit `z`, and the distance from the axis.
pub(crate) fn to_cylinder(p: Point3, origin: Point3, z: Vec3, radius: f64) -> (Reach, Ivl) {
    let w = iv(p - origin);
    let z = iv(z);
    let radial = w - z * w.dot(z);
    let rho = radial.norm();
    let d = abs(rho - Ivl::from(radius));
    (Reach::new(d.lo, d.hi), rho)
}

/// Angles closer than this to an arc's end are not trusted to fall on one side of it.
const ANGLE_SLACK: f64 = 1e-9;

/// The distance from `p` to `circle` over the angles `[t0, t1]`, widened by `pad`.
pub(crate) fn to_arc(p: Point3, circle: &Circle, t0: f64, t1: f64, pad: f64) -> Reach {
    let f = circle.frame();
    let r = circle.radius().mm();
    let w = p - f.origin();
    let px = w.dot(*f.x());
    let py = w.dot(*f.y()) * circle.sense().sign();
    let h = w.dot(*f.z());
    let rho = hypot(px, py);
    let full = hypot(rho - r, h);
    let ends = p
        .distance(circle.point(t0))
        .min(p.distance(circle.point(t1)));
    let span = t1 - t0;
    let turn = core::f64::consts::TAU;
    // The foot's angle from `t0`; none on the axis, where every point is as near.
    let foot = (rho > pad).then(|| (atan2(py, px) - t0).rem_euclid(turn));
    let reach = match foot {
        // A whole turn holds the foot, as does an arc whose span it is surely inside.
        Some(at) if span >= turn - ANGLE_SLACK || at <= span - ANGLE_SLACK => {
            Reach::new(full, ends.min(p.distance(circle.point(t0 + at))))
        }
        // The foot is off the arc: the distance grows with the angle from it on either
        // side, so the nearer end is the nearest point.
        Some(at) if at > span + ANGLE_SLACK && at < turn - ANGLE_SLACK => Reach::new(ends, ends),
        // Near an end, or on the axis: the nearest point is somewhere on the arc.
        Some(_) | None => Reach::new(full, ends),
    };
    reach.padded(pad)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn close(r: Reach, d: f64) -> bool {
        r.lo <= d && d <= r.hi && r.hi - r.lo <= 1e-12 * (1.0 + d)
    }

    #[test]
    fn segment_regions() {
        let (a, b) = (p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
        assert!(close(to_segment(p(-3.0, 4.0, 0.0), a, b), 5.0));
        assert!(close(to_segment(p(1.0, 3.0, 4.0), a, b), 5.0));
        assert!(close(to_segment(p(5.0, 0.0, 4.0), a, b), 5.0));
        assert!(close(to_segment(p(2.0, 1.0, 0.0), a, b), 1.0));
    }

    #[test]
    fn arc_regions() {
        use scx_num::frame::{Frame, Sense};
        use scx_num::units::Length;
        let c = Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap();
        let turn = core::f64::consts::TAU;
        // A whole turn: the foot anywhere on it, not only at its ends.
        assert!(close(to_arc(p(0.0, 5.0, 4.0), &c, 0.0, turn, 0.0), 5.0));
        // Inside a quarter arc, and off it (the nearer end).
        assert!(close(
            to_arc(p(3.0, 3.0, 0.0), &c, 0.0, 0.5 * core::f64::consts::PI, 0.0),
            18_f64.sqrt() - 2.0
        ));
        assert!(close(
            to_arc(p(0.0, -4.0, 0.0), &c, 0.0, 0.5 * core::f64::consts::PI, 0.0),
            20_f64.sqrt()
        ));
        // On the axis.
        assert!(close(to_arc(p(0.0, 0.0, 1.5), &c, 0.0, 1.0, 0.0), 2.5));
    }

    #[test]
    fn triangle_regions() {
        let t = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)];
        assert!(close(to_triangle(p(0.25, 0.25, 3.0), &t), 3.0));
        assert!(close(to_triangle(p(0.25, 0.25, -3.0), &t), 3.0));
        assert!(close(to_triangle(p(-1.0, 0.5, 0.0), &t), 1.0));
        assert!(close(
            to_triangle(p(2.0, 2.0, 0.0), &t),
            (1.5_f64 * 1.5 * 2.0).sqrt()
        ));
        assert!(close(to_triangle(p(-3.0, -4.0, 0.0), &t), 5.0));
        // On an edge: the uncertain side still encloses.
        let r = to_triangle(p(0.5, 0.0, 1.0), &t);
        assert!(r.lo <= 1.0 && 1.0 <= r.hi && r.hi - r.lo < 1e-12);
    }
}
