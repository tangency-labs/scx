// Written for solidcorex. Apache-2.0.
//! Two round walls that touch one ball (rows `PF7485`, `PF12092`): two cylinders of one radius, or a
//! cone and a cylinder or two cones, as the pieces of a round are where its radius changes its slope.
//!
//! Such walls meet in two conics, which cross where both walls touch the ball at one place. An edge that
//! ends on both crossings has both conics through its ends, and its ends do not tell which it lies on.
//!
//! Moved by one distance, each wall keeps its axis and its slope and touches the ball of another
//! radius about the same centre: the whole figure, both conics with it, is the old one scaled about
//! that centre ([`Scaled`]). So a place of the old edge, scaled, lies on the edge's own conic, and on
//! the other one only at a crossing: to rounding where both walls have exactly one centre and one
//! radius. Where they have them only within the tolerance, the ratio is the first wall's, and the
//! place lies off the conic by as much as the walls differ, scaled.

use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_surface::{Cylinder, Surface};

use super::equal_rounds;

/// The scaling that takes two walls that touch one ball to the two that replace them.
#[derive(Clone, Copy, Debug)]
pub(super) struct Scaled {
    centre: Point3,
    ratio: f64,
}

impl Scaled {
    /// The scaling from `was` to `now`, where both pairs touch a ball about one centre, within `tol`,
    /// and each wall keeps its axis and slope. Two cylinders do only with one radius to the bit, each
    /// in its unchanged frame ([`equal_rounds`]).
    pub(super) fn of(was: [&Surface; 2], now: [&Surface; 2], tol: f64) -> Option<Self> {
        let rounds = |[a, b]: [&Surface; 2]| -> Option<[Cylinder; 2]> {
            match (a, b) {
                (Surface::Cylinder(a), Surface::Cylinder(b)) => Some([*a, *b]),
                _ => None,
            }
        };
        if let Some(was) = rounds(was) {
            let now = rounds(now)?;
            if !equal_rounds(was.each_ref(), now.each_ref()) {
                return None;
            }
        }
        let [a, b] = [Wall::of(was[0])?, Wall::of(was[1])?];
        let [c, d] = [Wall::of(now[0])?, Wall::of(now[1])?];
        if !(a.keeps_its_axis(c) && b.keeps_its_axis(d)) {
            return None;
        }
        let centre = a.meets(b)?;
        let one = |[a, b]: [Wall; 2]| -> Option<f64> {
            let (r, s) = (a.ball(centre, tol)?, b.ball(centre, tol)?);
            ((r - s).abs() <= tol && r > tol).then_some(r)
        };
        let (old, new) = (one([a, b])?, one([c, d])?);
        Some(Self {
            centre,
            ratio: new / old,
        })
    }

    /// Where the scaling takes `p`.
    pub(super) fn place(self, p: Point3) -> Point3 {
        self.centre + (p - self.centre) * self.ratio
    }
}

/// A cylinder or cone: its frame, its radius there, and how fast that grows along its axis.
#[derive(Clone, Copy)]
struct Wall {
    frame: Frame,
    radius: f64,
    slope: f64,
}

impl Wall {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Cylinder(c) => Some(Self {
                frame: *c.frame(),
                radius: c.radius().mm(),
                slope: 0.0,
            }),
            Surface::Cone(c) => Some(Self {
                frame: *c.frame(),
                radius: c.radius().mm(),
                slope: c.slope_along_z(),
            }),
            _ => None,
        }
    }

    /// Whether `now` turns about the same line with the same slope: its frame moved along it at most.
    fn keeps_its_axis(self, now: Self) -> bool {
        let (z, by) = (
            self.frame.z().as_vec(),
            now.frame.origin() - self.frame.origin(),
        );
        let size = self.frame.origin().to_vec().length() + by.length();
        self.frame.z() == now.frame.z()
            && self.slope == now.slope
            && by.cross(z).length() <= 64.0 * f64::EPSILON * size
    }

    /// Where its axis passes `other`'s: the place on it nearest to that line. `None` where they
    /// are parallel.
    fn meets(self, other: Self) -> Option<Point3> {
        let (p, q) = (self.frame.origin(), other.frame.origin());
        let (u, w) = (self.frame.z().as_vec(), other.frame.z().as_vec());
        let across = u.cross(w);
        let square = across.dot(across);
        (square > 0.0).then(|| p + u * ((q - p).cross(w).dot(across) / square))
    }

    /// The radius of the ball about `p` that it touches along a circle; `None` where `p` is
    /// farther than `tol` from its axis, or past its apex.
    fn ball(self, p: Point3, tol: f64) -> Option<f64> {
        let (z, from) = (self.frame.z().as_vec(), p - self.frame.origin());
        let v = from.dot(z);
        let off = (from - z * v).length();
        let r = (self.radius + self.slope * v) / hypot(1.0, self.slope);
        (off <= tol && r >= 0.0).then_some(r)
    }
}

#[cfg(test)]
#[path = "one_ball_tests.rs"]
mod tests;
