// Written for solidcorex. Apache-2.0.
//! A plain sweep whose path runs in the profile's own plane (PF5046, the pin adapter's
//! `in_path_plane_check`, #29057): the profile carried along such a path stays in that
//! plane at every station and sweeps no volume.
//!
//! The pin's adapter refuses it up front in words of its own: first `turning_check`, a
//! profile the path starts in (the start inside the profile or on its outline) whose plane
//! holds the start's direction ("lies along the path"); then `in_path_plane_check`, a path
//! whose every direction of travel is square to the plane's normal (32 samples a segment,
//! sine 1e-6). Here the sweep decides the refusal itself (its oblique walls are proved to
//! cross the carried plane one way or refused [`LawFault::Crossing`]); this module only
//! names that refusal's reason, in the pin's order: a profile the path starts in keeps
//! [`LawFault::Crossing`], and one off the path whose plane the whole path stays in, within
//! the resolution's zone, is [`LawFault::InPathPlane`]. The path's heights over the plane
//! are read in closed form (a line's ends, an arc's sinusoid at its ends and its extremes),
//! not sampled, and the start is placed against the profile by [`Region::classify`].

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Place, Region};

use super::LawFault;
use crate::error::{MakeError, Refusal};
use crate::frames::{Path, Piece};

/// `e` with a [`LawFault::Crossing`] refusal of the plain sweep of `profile` (on `plane`)
/// along `path` named [`LawFault::InPathPlane`] where [`in_path_plane`] holds; `e` as it
/// is otherwise. Read only once the sweep has refused: it changes no outcome, only the
/// reason.
pub(super) fn named(
    e: MakeError,
    profile: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> MakeError {
    match e {
        MakeError::Refused(Refusal::Law(LawFault::Crossing { .. }))
            if in_path_plane(profile, plane, path, zone) =>
        {
            MakeError::Refused(Refusal::Law(LawFault::InPathPlane))
        }
        e => e,
    }
}

/// Whether `path` stays within `zone` of the plane through its start parallel to `plane`
/// all the way, and does not start in `profile` (its start off `plane` by more than `zone`,
/// or proved outside the region by [`Region::classify`]). A helix piece is never in the
/// plane (it rises along its axis); a start whose place is not decided is taken as in the
/// profile (the pin's `path_starts_in` counts a start near the outline as in).
#[must_use]
pub(super) fn in_path_plane(profile: &Region, plane: &Frame, path: &Path, zone: f64) -> bool {
    let Some(start) = path.joints().next().map(|(p, ..)| p.start()) else {
        return false;
    };
    let n = plane.z().as_vec();
    let height = |q: Point3| n.dot(q - start);
    let flat = path.joints().all(|(piece, ..)| match *piece {
        Piece::Line { from, to } => height(from).abs() <= zone && height(to).abs() <= zone,
        Piece::Arc {
            centre,
            axis,
            start: a0,
            angle,
        } => {
            // h(t) = k + c cos t + s sin t over the turn t in [0, angle]: its extremes are at
            // the ends or where its derivative vanishes, t = atan2(s, c) + j pi
            let a = axis.as_vec();
            let r = a0 - centre;
            let along = a * a.dot(r);
            let radial = r - along;
            let k = height(centre + along);
            let (c, s) = (n.dot(radial), n.dot(a.cross(radial)));
            let h = |t: f64| {
                let (sin, cos) = fmath::sin_cos(t);
                k + c * cos + s * sin
            };
            let phi = fmath::atan2(s, c);
            [0.0, angle]
                .into_iter()
                .chain(
                    (-2..=3)
                        .map(|j| phi + f64::from(j) * core::f64::consts::PI)
                        .filter(|t| (0.0..=angle).contains(t)),
                )
                .all(|t| h(t).abs() <= zone)
        }
        Piece::Helix { .. } => false,
    });
    if !flat {
        return false;
    }
    let d = start - plane.origin();
    let starts_in = n.dot(d).abs() <= zone
        && !matches!(
            profile.classify(Point2::new(
                d.dot(plane.x().as_vec()),
                d.dot(plane.y().as_vec())
            )),
            Ok(Place::Outside)
        );
    !starts_in
}
