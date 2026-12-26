// Written for solidcorex. Apache-2.0.
//! [`shell_side`]: which side of one closed shell a point lies on (PT304), the ray step of
//! [`classify_point`](crate::classify_point) against that shell's faces alone.
//!
//! The pin asks the same of a shell (`is_inner_shell_of`, `find_infinite_region`, the ray
//! votes of `orient_body`): rays from a sample of one shell, against another, the first ray
//! that decides wins, and a ray that meets a crossing it cannot certify (the pin's limit
//! root, its newest form) decides nothing and the next is tried. Here the rays are
//! [`RAYS`](crate::RAYS) in order and a ray decides only where its nearest hit on the shell
//! is clean by [`classify_point`](crate::classify_point)'s rules (a transversal crossing, no
//! second hit and no edge or vertex within coincidence before it); the nearest hit is the
//! nearest by distance along the ray, as the pin's newest form picks it. So every answer is
//! certified, on analytic and NURBS faces alike, and a point no ray decides is `None`, never a
//! guess.

use scx_brep::{Brep, FaceId, RegionId, ShellId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Axis, Point3, UnitVec3};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::ABOVE;
use crate::on::on_kinds;
use crate::rays::{Cast, RAYS, cast_in};

/// Which side of a closed shell a point lies on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ShellSide {
    /// On the side of the shell's faces that is this region: the region beside the shell's
    /// nearest face, toward the point.
    Of(RegionId),
    /// On the side that reaches infinity: no face of the shell is met (outside its box, or a
    /// ray that leaves it).
    Unbounded,
}

/// Which side of the closed shell `shell` the point `p` lies on, the body's other shells not
/// read; `None` when no ray of [`RAYS`](crate::RAYS) decides (the point within coincidence of
/// the shell, or every ray grazing it or meeting an edge).
///
/// The shell's box is the union of its faces' boxes, each holding its face grown by its
/// accuracy and the resolution, so a point outside it is [`ShellSide::Unbounded`] without a
/// ray. A ray that meets nothing of a closed shell has left it, so it too is `Unbounded`.
///
/// # Errors
///
/// [`BodyqRefusal::NotFinite`] for a point with a coordinate that is not finite;
/// [`BodyqRefusal::NoShell`] for a shell the body does not have; [`BodyqDefect::NoFaceBox`]
/// for a face of the shell that cannot be enclosed; and as
/// [`classify_point`](crate::classify_point) for the budget, the stop flag and a face the
/// intersection refuses.
pub fn shell_side(
    body: &Brep,
    shell: ShellId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ShellSide>, BodyqError> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    stop.check()?;
    let b = shell_box(body, shell)?;
    let Some(b) = b else {
        return Ok(Some(ShellSide::Unbounded));
    };
    if !b.contains_point(p, 0.0) {
        return Ok(Some(ShellSide::Unbounded));
    }
    // A ray that starts on the shell's far side of a touch leaves it clean: a point the shell passes
    // within the coincidence, on either side, tells nothing (PF8415).
    // perf: a foot on each face of the shell whose box holds the point, before the rays.
    if on_kinds(body, Some(shell), p, true, budget, stop)?.is_some() {
        return Ok(None);
    }
    let len = b.max_distance_to_point(p) * 1.0625 + 1.0;
    for &d in &RAYS {
        if let Cast::Clean(r) = cast_in(body, Some(shell), p, d, len, budget, stop)? {
            return Ok(Some(r.map_or(ShellSide::Unbounded, ShellSide::Of)));
        }
    }
    Ok(None)
}

/// What the pin's ray fire read of a closed shell ([`outside_of_shell`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Outside {
    /// The region on the outside of the shell: on the ray start's side of the nearest clean
    /// hit. `None` when no ray of the pin's three decided.
    pub region: Option<RegionId>,
    /// Whether the pin's first ray decided nothing and a later one was cast: the pin's own
    /// retry (`Owed::PinRetry`, RD91, removed by PF3632), which the caller records on its result.
    pub retried: bool,
}

/// The Sample arm of [`Owed::VolumeSign`](scx_num::cert::Owed::VolumeSign) (row PF3500): the
/// pin's ray fire for the outside of a closed shell, `find_infinite_region` (solidcore
/// `topology::brep::p9`), as its stitch (`stitch_into_solid`) reads which side of a closed
/// stitched sheet is material.
///
/// The pin's rays, in its order: from the shell's box's high corner moved out by half the box's
/// diagonal, at the point of the shell nearest it, then at the next nearest; then from the low
/// corner moved out the same way, at the point nearest that. The pin aims at points of the
/// shell's edges; here a face's point at its uv box's middle (where that lies inside the face),
/// since [`classify_point`](crate::classify_point)'s clean-hit rule reads an edge near the ray
/// as unclean. The first ray whose nearest hit on the shell is clean decides: the region on the
/// start's side of that hit is the outside. Rays after the first are the pin's own retry
/// (`Owed::PinRetry`, [`Outside::retried`]). No thin test: the pin's has none.
///
/// # Errors
///
/// [`BodyqRefusal::NoShell`] for a shell the body does not have, [`BodyqDefect::NoFaceBox`]
/// for a face that cannot be enclosed, and as [`classify_point`](crate::classify_point) for
/// the budget, the stop flag and a face the intersection refuses.
pub fn outside_of_shell(
    licence: &Licence<'_>,
    body: &Brep,
    shell: ShellId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Outside>, BodyqError> {
    let none = |retried| {
        licence.unproved(Outside {
            region: None,
            retried,
        })
    };
    stop.check()?;
    let Some(b) = shell_box(body, shell)? else {
        return Ok(none(false));
    };
    let s = body
        .shell(shell)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoShell { shell }))?;
    // One point of each face, in face id order: its uv box's middle, where that is inside it.
    let mut faces: Vec<(FaceId, Point3)> = Vec::new();
    for (f, _) in s.faces() {
        if faces.iter().any(|&(g, _)| g == f.id()) {
            continue;
        }
        let Some(uv) = f.uv_box().map(|x| x.mid()) else {
            continue;
        };
        if f.contains_uv(uv) == Some(UvSide::Inside) {
            faces.push((f.id(), f.surface().point(uv)));
        }
    }
    faces.sort_by_key(|&(f, _)| f);
    let corner = |high: bool| {
        let at = |a: Axis| {
            let (lo, hi) = (b.min_at(a), b.max_at(a));
            if high {
                hi + (hi - lo) * 0.5
            } else {
                lo - (hi - lo) * 0.5
            }
        };
        Point3::new(at(Axis::X), at(Axis::Y), at(Axis::Z))
    };
    // The targets nearest `start`, nearest first (ties by face id).
    let nearest = |start: Point3| {
        let mut by: Vec<(f64, FaceId, Point3)> = faces
            .iter()
            .map(|&(f, p)| ((p - start).length(), f, p))
            .collect();
        by.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        by
    };
    let (high, low) = (corner(true), corner(false));
    let from_high = nearest(high);
    let from_low = nearest(low);
    let rays = [
        (high, from_high.first()),
        (high, from_high.get(1)),
        (low, from_low.first()),
    ];
    let reach = b.size().length();
    let mut cast = 0;
    for (start, target) in rays {
        let Some(&(dist, _, p)) = target else {
            continue;
        };
        let Some(d) = (p - start).normalized().map(UnitVec3::as_vec) else {
            continue;
        };
        cast += 1;
        if let Cast::Clean(Some(r)) =
            cast_in(body, Some(shell), start, d, dist + reach, budget, stop)?
        {
            return Ok(licence.unproved(Outside {
                region: Some(r),
                retried: cast > 1,
            }));
        }
    }
    Ok(none(cast > 1))
}

/// The most faces [`beyond_shell`] aims at.
const AIMS: usize = 8;

/// The most work of one ray of [`beyond_shell`]. A ray through a pole or along a sliver of a
/// net has no end to its search in reasonable time.
const RAY_WORK: u64 = 1 << 16;

/// The region on the side of the closed shell `shell` that reaches infinity, the body's other
/// shells not read; `None` when no ray decides, as of a shell so thin that each one lies within
/// coincidence of an edge or leaves it within coincidence of entering.
///
/// Each ray starts outside the shell's box and runs along the normal of one of the shell's
/// faces through a point inside it, from either end: the way that stands furthest off the
/// face's edges. The start is on the side that reaches infinity, and so is all of the ray up
/// to the first face it meets: the region on that face's near side is the answer. The hits are
/// certified as [`shell_side`]'s are, so no volume is measured and none need be large enough to
/// measure. The first clean one ends it: two of a closed shell never disagree.
///
/// # Errors
///
/// As [`shell_side`].
pub fn beyond_shell(
    body: &Brep,
    shell: ShellId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RegionId>, BodyqError> {
    stop.check()?;
    let Some(b) = shell_box(body, shell)? else {
        return Ok(None);
    };
    let s = body
        .shell(shell)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoShell { shell }))?;
    let mut faces: Vec<_> = s.faces().map(|(f, _)| f).collect();
    faces.sort_unstable_by_key(|f| f.id());
    faces.dedup_by_key(|f| f.id());
    let aims = faces.into_iter().filter_map(|f| {
        let uv = f.inner_uv()?;
        Some((
            f.surface().point(uv),
            f.surface().normal(uv, ABOVE)?.as_vec(),
        ))
    });
    for (p, n) in aims.take(AIMS) {
        let reach = b.max_distance_to_point(p) * 1.0625 + 1.0;
        for d in [n, -n] {
            let start = p - d * reach;
            // Each ray has its share, and one that spends it decides nothing.
            let mut share = Budget::new(RAY_WORK.min(budget.remaining()));
            let read = cast_in(body, Some(shell), start, d, 2.0 * reach, &mut share, stop);
            budget.charge(share.used())?;
            match read {
                Ok(Cast::Clean(Some(r))) => return Ok(Some(r)),
                Ok(_) | Err(BodyqError::Exhausted { .. }) => {}
                Err(e) => return Err(e),
            }
        }
    }
    Ok(None)
}

/// The box of `shell`'s faces (`None` for a shell of none).
///
/// # Errors
///
/// [`BodyqRefusal::NoShell`] for a shell the body does not have, [`BodyqDefect::NoFaceBox`]
/// for a face that cannot be enclosed.
pub fn shell_box(body: &Brep, shell: ShellId) -> Result<Option<Extent3d>, BodyqError> {
    let s = body
        .shell(shell)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoShell { shell }))?;
    let mut b: Option<Extent3d> = None;
    for (f, _) in s.faces() {
        let fb = f
            .bounding_box()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoFaceBox { face: f.id() }))?;
        b = Some(b.map_or(fb, |b| b.union(fb)));
    }
    Ok(b)
}
