// Written for solidcorex. Apache-2.0.
//! Where a profile lands on a cylinder's wall (PF6541).
//!
//! The prism of a profile stands square to the wall at the profile's centroid, so it meets the
//! wall in the profile's shape seen along the wall's radius there: a point `s` across and `h` along
//! the axis from the centroid lands `sqrt(r^2 - s^2)` out from the axis plane. [`Placed`] is that
//! one frame, for the prism and for every reading of the fit.

use scx_bodyq::BodyqError;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use super::wrap::{reach, segments};

/// Why a profile's fit was not read.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Unread {
    /// The work ran out, was stopped, or a query of the body failed.
    Query(BodyqError),
    /// A curve with no bound on how far it bends, or one the numbers cannot split further.
    Unsettled,
}

impl<E: Into<BodyqError>> From<E> for Unread {
    fn from(e: E) -> Self {
        Self::Query(e.into())
    }
}

/// Where a profile is laid on a wall: its centroid on the wall, and the sketch's axes turned onto
/// the wall's. The prism is made in this frame, so the fit is read in it too.
#[derive(Debug, Clone, Copy)]
pub(super) struct Placed {
    /// The profile's centroid, on the sketch.
    pub centre: Point2,
    /// The sketch's x runs along the axis (its y across), rather than across it.
    pub along_axis: bool,
    /// The sign of the sketch's axial direction along the wall's axis.
    pub sign: f64,
    /// The point of the axis level with the centroid.
    pub foot: Point3,
    /// The wall's axis.
    pub axis: Vec3,
    /// Square to the axis, through the centroid.
    pub radial: Vec3,
    /// Across the wall at the centroid, square to both.
    pub tangent: Vec3,
    /// The wall's radius.
    pub radius: f64,
}

impl Placed {
    /// The sketch directions across the wall and along its axis.
    fn directions(&self) -> (Vec2, Vec2) {
        let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        if self.along_axis {
            (y, x * self.sign)
        } else {
            (x, y * self.sign)
        }
    }

    /// How far a sketch point is across the wall and along its axis from the centroid.
    pub(super) fn local(&self, p: Point2) -> Point2 {
        let (across, along) = self.directions();
        let d = p - self.centre;
        Point2::new(d.dot(across), d.dot(along))
    }

    /// A sketch point on the plane touching the wall at the centroid, as the prism is laid.
    pub(super) fn on_plane(&self, p: Point2) -> Point3 {
        let d = self.local(p);
        self.foot + self.radial * self.radius + self.tangent * d.x + self.axis * d.y
    }

    /// A profile's box in [`Placed::local`]'s coordinates, which holds it.
    pub(super) fn extent(&self, region: &Region) -> (Point2, Point2) {
        let (across, along) = self.directions();
        let c = self.centre - Point2::ORIGIN;
        let over = |d: Vec2| {
            region
                .outer()
                .segments()
                .iter()
                .map(|s| reach(s, d))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), (a, b)| {
                    (l.min(a - c.dot(d)), h.max(b - c.dot(d)))
                })
        };
        let ((s0, s1), (h0, h1)) = (over(across), over(along));
        (Point2::new(s0, h0), Point2::new(s1, h1))
    }
}

/// `|v . d|` at most, over a box of vectors.
fn along2(v: Vec2<Ivl>, d: Vec2) -> f64 {
    (v.x * Ivl::new(d.x, d.x) + v.y * Ivl::new(d.y, d.y)).mag()
}

/// How far across the wall a profile is known to reach, and the point of it that far out: none is
/// further than half of `tol` past it. One unit of `budget` a piece of its boundary.
///
/// # Errors
///
/// [`Unread::Query`] when `budget` runs out or `stop` is set; [`Unread::Unsettled`] for a segment
/// with no curve or no bound.
pub(super) fn known_reach(
    region: &Region,
    laid: &Placed,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Point2), Unread> {
    let mut out = (0.0_f64, laid.centre);
    let mut reached = |p: Point2| {
        let far = laid.local(p).x.abs();
        if far > out.0 {
            out = (far, p);
        }
    };
    for seg in segments(region) {
        budget.charge(1)?;
        stop.check()?;
        if let Segment::Line { start, end } = *seg {
            reached(start);
            reached(end);
            continue;
        }
        let (curve, over) = seg.to_curve().map_err(|_| Unread::Unsettled)?;
        let mut open = vec![(over.min(), over.max())];
        while let Some((lo, hi)) = open.pop() {
            budget.charge(1)?;
            stop.check()?;
            let bend = curve.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d[1];
            // a curve leaves its chord by at most the parameter's square over 8 by its bend
            let k = 0.125 * (hi - lo) * (hi - lo);
            let off = fmath::hypot(
                k * along2(bend, Vec2::new(1.0, 0.0)),
                k * along2(bend, Vec2::new(0.0, 1.0)),
            );
            let mid = 0.5 * (lo + hi);
            if off <= 0.5 * tol {
                reached(curve.point(lo));
                reached(curve.point(hi));
            } else if off.is_nan() || mid <= lo || mid >= hi {
                return Err(Unread::Unsettled);
            } else {
                open.extend([(mid, hi), (lo, mid)]);
            }
        }
    }
    Ok(out)
}
