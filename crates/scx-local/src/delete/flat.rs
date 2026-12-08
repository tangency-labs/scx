// Written for solidcorex. Apache-2.0.
//! A plane face held in its own plane: the face's uv box placed by the plane's frame, grown by
//! the face's accuracy and the resolution's zone as its stored box is
//! ([`scx_brep::Face::bounding_box`]). The stored box follows the axes, so a face on a plane
//! the axes do not follow (a body turned in space, PF808) holds a box far larger than the face,
//! which meets the heal's reach where the face does not. The flat box is decided by the face
//! alone and is no larger than the face plus that growth, however the body lies.
//!
//! [`Flat::misses`] is the separating axis test of the flat box against an axis box: the boxes
//! are apart when, along one of the fifteen axes (the three of each box and the nine
//! products of one of each), their spans keep apart. On a plane that follows the axes the
//! spans along the coordinate axes are those of the stored box, so the test clears no face
//! the stored box keeps there.

use scx_brep::{Face, Finished};
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::Held;

/// A face's box in its plane's frame: the centre, the frame's three axes and the half sizes
/// along them.
#[derive(Debug, Clone, Copy)]
pub(super) struct Flat {
    centre: Point3,
    axes: [Vec3; 3],
    half: [f64; 3],
}

impl Flat {
    /// The flat box of a plane face, grown by `zone` and the face's accuracy; `None` for any
    /// other surface or a face with no bounded uv box.
    pub(super) fn of(face: Face<'_, Finished>, zone: f64) -> Option<Self> {
        let Surface::Plane(p) = face.surface() else {
            return None;
        };
        let uv = face.uv_box()?;
        let grow = face.accuracy().map_or(0.0, |a| a.reveal_length().mm()) + zone;
        let f = p.frame();
        let (lo, hi) = (uv.min(), uv.max());
        let centre = p.point(Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y)));
        let half = [0.5 * (hi.x - lo.x) + grow, 0.5 * (hi.y - lo.y) + grow, grow];
        half.iter().all(|h| h.is_finite()).then_some(Self {
            centre,
            axes: [*f.x(), *f.y(), *f.z()],
            half,
        })
    }

    /// The flat box held in the reach's frame ([`Held`]): its centre and axes turned.
    pub(super) fn held(self, held: Held) -> Self {
        Self {
            centre: held.point(self.centre),
            axes: self.axes.map(|a| held.vec(a)),
            half: self.half,
        }
    }

    /// Whether the flat box and `b` are apart by more than `by` (a negative `by` takes an
    /// overlap of less than `-by` for none, as [`Extent3d::are_disjoint`] does) along one of
    /// the fifteen separating axes. Each span is widened by the rounding of its sums, so a
    /// separation the rounding could make is not taken for one.
    pub(super) fn misses(&self, b: &Extent3d, by: f64) -> bool {
        let o = Point3::ORIGIN;
        let c0 = self.centre - o;
        let far = (b.min() - o).length().max((b.max() - o).length());
        let scale = c0.length() + self.half.iter().sum::<f64>() + far;
        // A few ulps of each sum of up to seven terms no larger than `scale`.
        let slack = 16.0 * f64::EPSILON * scale;
        let apart = |a: Vec3| {
            let len = a.length();
            if !(len > 0.0 && len.is_finite()) {
                return false;
            }
            let c = c0.dot(a);
            let r: f64 = self
                .axes
                .iter()
                .zip(&self.half)
                .map(|(x, h)| h * x.dot(a).abs())
                .sum();
            let [lo, hi] = b.span_along(o, a);
            (c - r - hi).max(lo - c - r) > (by + slack) * len
        };
        let world = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        world.iter().chain(&self.axes).any(|&a| apart(a))
            || world
                .iter()
                .any(|w| self.axes.iter().any(|x| apart(w.cross(*x))))
    }
}
