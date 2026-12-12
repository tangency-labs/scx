// Written for solidcorex. Apache-2.0.
//! A plain profile drawn part way along a path with a corner or round a closed one (or one by
//! shape laws square to the path, PF1804, along any path of lines and arcs), carried
//! back to the path's start (SolidCraft's `smlib_sweeps::at_path_start` with
//! `carried_through`; kernel-crate audit KC-2).
//!
//! The walls sweep from the path's start ([`Refusal::Placement`] for a profile elsewhere).
//! A profile whose plane misses the start but crosses the path is carried back from the
//! crossing nearest it (the mean of its segments' middles) to the start by the sweep's own
//! motion, inverted: the path's rotation-minimising frame, turned through each corner (as
//! SolidCraft's `carried_through` turns it, by the least turn between the directions). The
//! swept body then follows the whole path and passes through the profile where it lies.
//!
//! The crossings are exact: a line's by its ends' heights, an arc's by the circle's two
//! roots of `h(c) + r (A cos t + B sin t) = 0` within its angle (SolidCraft samples each
//! piece at 64 points and bisects). The carried plane holds the start; the profile is then
//! moved in it so the plane's origin is the start ([`re_origin`]), every point where it was.
//!
//! Not ported: a profile whose plane misses the path altogether, which SolidCraft carries back
//! from the path's nearest point to travel beside it; the walls need the profile's plane through
//! the start, so it stays [`Refusal::Placement`].

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

use crate::error::{Defect, MakeError};
use crate::frames::{G1_TANGENTS, Path, Piece, Rotation, Stop, frames};
use crate::sweep::walls::Profile;

/// `region` and `plane` moved so the plane's origin is `start`, where `start` lies on the
/// plane (within `zone`) but more than `zone` from its origin: the region translated in its
/// plane by as much the other way, every point of the profile where it was (the pin's
/// `profile_at_path_start`, #1450). `None` where nothing moves or `start` is off the plane.
///
/// # Errors
///
/// The region's refusal of the moved loops ([`MakeError::Refused`]), or a
/// [`Defect::PlaneFrame`].
pub fn re_origin(
    region: &Region,
    plane: &Frame,
    start: Point3,
    zone: f64,
) -> Result<Option<(Region, Frame)>, MakeError> {
    match shift(plane, start, zone)? {
        Some(Moved { by, plane }) => Ok(Some((moved_region(region, by)?, plane))),
        None => Ok(None),
    }
}

/// [`re_origin`] for the chain `chain` (an open sweep's profile, [`sweep_open`](crate::sweep_open)).
///
/// # Errors
///
/// The chain's refusal of the moved segments ([`MakeError::Refused`]), or a
/// [`Defect::PlaneFrame`].
pub fn re_origin_chain(
    chain: &Polycurve,
    plane: &Frame,
    start: Point3,
    zone: f64,
) -> Result<Option<(Polycurve, Frame)>, MakeError> {
    match shift(plane, start, zone)? {
        Some(Moved { by, plane }) => Ok(Some((moved_chain(chain, by)?, plane))),
        None => Ok(None),
    }
}

/// `region` drawn in `plane` part way along `path`, its plane crossing it, carried back to
/// the path's start by the sweep's own motion inverted ([`carried_back`], KC-2), moved in the
/// carried plane so its origin is the start; in a plane through the start, only moved in it
/// ([`re_origin`]). `None` where nothing moves or the plane misses the path. The plain sweep
/// and the sweep by shape laws square to the path take it alike (PF1804): the laws then run
/// from the start, the profile as drawn being the start's section, as the pin carries it
/// (`at_path_start` with `carried_through`).
///
/// # Errors
///
/// [`carried_back`]'s, or the region's refusal of the moved loops ([`MakeError::Refused`]).
pub fn carry_back(
    region: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<Option<(Region, Frame)>, MakeError> {
    match carried_back(Profile::Region(region), plane, path, zone)? {
        Some(Moved { by, plane }) => Ok(Some((moved_region(region, by)?, plane))),
        None => Ok(None),
    }
}

/// The chain `chain` in `plane` drawn again in the frame square to `path` at its start:
/// [`square_chain`] at the start of `path`'s first piece ([`start_of`]). `None` for a path
/// starting on a helix piece, or as [`square_chain`].
///
/// # Errors
///
/// [`square_chain`]'s.
pub(super) fn squared(
    chain: &Polycurve,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<Option<(Polycurve, Frame)>, MakeError> {
    match start_of(path) {
        Some(start) => square_chain(chain, plane, start, zone),
        None => Ok(None),
    }
}

/// The chain `chain` in `plane` drawn again in the frame square to a path at its start
/// `(at, t)` (`t` the unit tangent), where `plane` stands at the start (within `zone`), holds
/// the start's tangent (its normal square to it by the frames' G1 rule) and the chain is
/// lines on the line where the two planes meet: the same points, so the same sheet, as
/// SolidCraft sweeps it (kc-make8: the line `(0, 0)-(10, 0)` in the plane through `x` and
/// the path's direction builds what it builds square to the path; PF3058: the same along a
/// free-form path, `scx_paths`). The new frame's `x` runs along that line, its sense
/// `plane`'s `x` (else `y`) where that has a part along it. `None` for any other chain or
/// plane.
///
/// # Errors
///
/// The chain's refusal of the moved segments ([`MakeError::Refused`]), or a
/// [`Defect::PlaneFrame`].
pub fn square_chain(
    chain: &Polycurve,
    plane: &Frame,
    (at, t): (Point3, Vec3),
    zone: f64,
) -> Result<Option<(Polycurve, Frame)>, MakeError> {
    // lines only, decided first
    if !chain
        .segments()
        .iter()
        .all(|s| matches!(s, Segment::Line { .. }))
    {
        return Ok(None);
    }
    let n = plane.z().as_vec();
    if plane.origin().distance(at) > zone || n.dot(t).abs() > G1_TANGENTS {
        return Ok(None);
    }
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let Some(along) = n.cross(t).normalized() else {
        return Ok(None);
    };
    let mut d = along.as_vec();
    let lead = if d.dot(x).abs() > G1_TANGENTS {
        d.dot(x)
    } else {
        d.dot(y)
    };
    if lead < 0.0 {
        d = -d;
    }
    // each point's offset from the origin, which must lie on the line (square to `t`)
    let lift = |q: Point2| x * q.x + y * q.y;
    let mut lines = Vec::with_capacity(chain.segments().len());
    for s in chain.segments() {
        let Segment::Line { start, end } = *s else {
            return Ok(None);
        };
        let (a, b) = (lift(start), lift(end));
        if a.dot(t).abs() > zone || b.dot(t).abs() > zone {
            return Ok(None);
        }
        lines.push(Segment::line(
            Point2::new(a.dot(d), 0.0),
            Point2::new(b.dot(d), 0.0),
        ));
    }
    let square = Frame::new(plane.origin(), t, d).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    Ok(Some((Polycurve::new(lines, chain.resolution())?, square)))
}

/// Whether a section with in-plane axes `x` and `y` (a profile drawn in its plane and carried
/// rigidly from where it lies: an oblique section, kc-make6 and PF2693), moved along a straight
/// piece of unit direction `t`, has a line segment whose wall collapses: one lying within `zone`
/// of a line along `t` (PF3158). The wall is the segment translated along `t`, its width across
/// the path the segment's `|e x t|`; within the zone it is an edge, not a face (an L-chain whose
/// leg runs along the path in a plane a hair off holding it: a face 1e-10 wide that fails the
/// Full check). The carry keeps every profile direction's angle to the tangent (the
/// rotation-minimising frame turns about the binormal, a corner turns `t1` onto `t2`), so the
/// width is the same on every straight piece. A plane holding the tangent exactly is refused
/// before this, as the same plane is.
pub fn collapsed_wall<'a>(
    segments: impl IntoIterator<Item = &'a Segment>,
    (x, y): (Vec3, Vec3),
    t: Vec3,
    zone: f64,
) -> bool {
    segments.into_iter().any(|s| match *s {
        Segment::Line { start, end } => {
            let e = x * (end.x - start.x) + y * (end.y - start.y);
            e.cross(t).length() <= zone
        }
        _ => false,
    })
}

/// The path's start and unit tangent there, read off its first piece (no station placed);
/// `None` for a helix piece or one with no direction.
pub(super) fn start_of(path: &Path) -> Option<(Point3, Vec3)> {
    let (piece, ..) = path.joints().next()?;
    // a line's direction; an arc's at its start, the turn about its axis (positive angle)
    let (at, d) = match *piece {
        Piece::Line { from, to } => (from, to - from),
        Piece::Arc {
            centre,
            axis,
            start,
            ..
        } => (start, axis.as_vec().cross(start - centre)),
        Piece::Helix { .. } => return None,
    };
    Some((at, d.normalized()?.as_vec()))
}

/// How a profile drawn in a plane is moved to sweep from the path's start
/// ([`carried_back`], [`re_origin`]): translated in its own plane by `by` (`None`: not
/// translated), then drawn in `plane`, every point where it was (or where the carry back put
/// it).
pub(super) struct Moved {
    pub(super) by: Option<Vec2>,
    pub(super) plane: Frame,
}

/// [`re_origin`]'s move of the plane alone: `None` where nothing moves or `start` is off it.
fn shift(plane: &Frame, start: Point3, zone: f64) -> Result<Option<Moved>, MakeError> {
    let d = start - plane.origin();
    let (a, b) = (d.dot(plane.x().as_vec()), d.dot(plane.y().as_vec()));
    if d.dot(plane.z().as_vec()).abs() > zone || fmath::hypot(a, b) <= zone {
        return Ok(None);
    }
    let origin = plane.origin() + plane.x().as_vec() * a + plane.y().as_vec() * b;
    let plane = Frame::new(origin, plane.z().as_vec(), plane.x().as_vec())
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    Ok(Some(Moved {
        by: Some(Vec2::new(-a, -b)),
        plane,
    }))
}

/// `region` translated in its plane by `by` (`None`: as it is).
///
/// # Errors
///
/// The region's refusal of the moved loops ([`MakeError::Refused`]).
pub(super) fn moved_region(region: &Region, by: Option<Vec2>) -> Result<Region, MakeError> {
    let Some(by) = by else {
        return Ok(region.clone());
    };
    let moved = |l: &[Segment]| l.iter().map(|s| s.translated(by)).collect::<Vec<_>>();
    let holes = region.holes().iter().map(|h| moved(h.segments())).collect();
    let outer = moved(region.outer().segments());
    // a pinch moves with its loops: each loop's point there is moved alike, to the bit
    Ok(if region.pinches().is_empty() {
        Region::new(outer, holes, region.resolution())?
    } else {
        Region::with_pinches(outer, holes, region.resolution())?
    })
}

/// The chain `chain` translated in its plane by `by` (`None`: as it is).
///
/// # Errors
///
/// The chain's refusal of the moved segments ([`MakeError::Refused`]).
pub(super) fn moved_chain(chain: &Polycurve, by: Option<Vec2>) -> Result<Polycurve, MakeError> {
    let Some(by) = by else {
        return Ok(chain.clone());
    };
    let moved = chain.segments().iter().map(|s| s.translated(by)).collect();
    Ok(Polycurve::new(moved, chain.resolution())?)
}

/// Where `plane` crosses `piece`, as fractions of the piece's length.
fn crossings(piece: &Piece, plane: &Frame) -> Vec<f64> {
    let (o, n) = (plane.origin(), plane.z().as_vec());
    let height = |q: Point3| (q - o).dot(n);
    match *piece {
        Piece::Line { from, to } => {
            let (h0, h1) = (height(from), height(to));
            if (h0 <= 0.0) != (h1 <= 0.0) || h0 == 0.0 {
                let t = if h0 == h1 { 0.0 } else { h0 / (h0 - h1) };
                vec![t.clamp(0.0, 1.0)]
            } else {
                Vec::new()
            }
        }
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let w = start - centre;
            let r = w.length();
            let Some(u) = w.normalized() else {
                return Vec::new();
            };
            let u = u.as_vec();
            let v = axis.as_vec().cross(u);
            let (a, b) = (u.dot(n), v.dot(n));
            let big = fmath::hypot(a, b) * r;
            let hc = height(centre);
            if big.is_nan() || big <= 0.0 || hc.abs() > big {
                return Vec::new();
            }
            let base = fmath::atan2(b, a);
            let spread = fmath::acos((-hc / big).clamp(-1.0, 1.0));
            let mut out = Vec::new();
            for t in [base - spread, base + spread] {
                let t = t.rem_euclid(core::f64::consts::TAU);
                if t <= angle {
                    out.push(t / angle);
                }
            }
            out
        }
        // a helix piece is refused by the walls before any placement matters
        Piece::Helix { .. } => Vec::new(),
    }
}

/// The profile carried back to `path`'s start from the crossing of its `plane` nearest it
/// (module docs), moved in the carried plane so its origin is the start; a profile in a
/// plane through the start only moved in it; `None` where nothing moves or the plane misses
/// the path.
///
/// # Errors
///
/// A [`Defect`] when a station does not place or a frame is not made, or [`re_origin`]'s.
pub(super) fn carried_back(
    profile: Profile<'_>,
    plane: &Frame,
    path: &Path,
    zone: f64,
) -> Result<Option<Moved>, MakeError> {
    let station = |f: f64| {
        frames(path, &[Stop::At(f)])
            .map_err(|e| MakeError::Defect(Defect::Station(e)))?
            .first()
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    };
    let start = station(0.0)?.at;
    if (start - plane.origin()).dot(plane.z().as_vec()).abs() <= zone {
        // drawn in a plane through the start: only moved in it
        return shift(plane, start, zone);
    }
    // the profile's middle: the mean of its segments' middles, as SolidCraft takes it
    let segs: Vec<&Segment> = profile
        .loops()
        .into_iter()
        .flat_map(|(segments, ..)| segments)
        .collect();
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let mut sum = Vec3::ZERO;
    for s in &segs {
        let q = s.point_at(0.5);
        sum += x * q.x + y * q.y;
    }
    let count = f64::from(u32::try_from(segs.len().max(1)).unwrap_or(u32::MAX));
    let centre = plane.origin() + sum * (1.0 / count);
    let total: f64 = path.joints().map(|(p, _, _)| p.length()).sum();
    let mut best: Option<(f64, f64)> = None;
    let mut before = 0.0;
    for (p, _, _) in path.joints() {
        let len = p.length();
        for t in crossings(p, plane) {
            let f = ((before + t * len) / total).clamp(0.0, 1.0);
            let d = station(f)?.at.distance(centre);
            if best.is_none_or(|(_, b)| d < b) {
                best = Some((f, d));
            }
        }
        before += len;
    }
    let Some((f, _)) = best else {
        return Ok(None);
    };
    let st = station(f)?;
    let back: Rotation = st.turn.inverse();
    let origin = start + back.apply(plane.origin() - st.at);
    let carried = Frame::new(origin, back.apply(plane.z().as_vec()), back.apply(x))
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    shift(&carried, start, zone).map(|moved| {
        Some(moved.unwrap_or(Moved {
            by: None,
            plane: carried,
        }))
    })
}
