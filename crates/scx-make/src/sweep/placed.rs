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
//! Of crossings equally near, to within the resolution, a chain is carried from the start where the
//! plane holds it, else from the first along the path: a profile midway between two legs says of
//! neither that it was drawn there, and that choice can be refused (`MitresMeet`) where the other
//! would build. A region is carried from the nearest, however little nearer it is ([`Pick`]).
//!
//! A region whose plane misses the path altogether (PF3443) is carried back the same way from
//! the path's point nearest its middle ([`nearest_on_path`], exact for lines and arcs; the
//! pin's `nearest_on_path` samples 64 points a piece and narrows), so it travels beside the
//! whole path, square to it, keeping its distance and side, as the pin's `at_path_start`
//! carries it. Its carried plane misses the start; the walls carry it rigidly from there (the
//! oblique route, PF1046), so only the plain sweep along a smooth open path asks for it
//! ([`Beside::Carried`]); round a corner or a closed path the walls refuse a profile off the
//! start whichever way ([`Refusal::Placement`]), and so does the pin where it was checked
//! (`sweep::a_profile_whose_plane_misses_a_cornered_path_is_refused`). A chain is not carried
//! from beside the path: the pin's sheet sweep sweeps it where it lies.

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{LoopId, Polycurve, Region, Segment, SegmentRef};

use crate::error::{Defect, MakeError, Unsupported};
use crate::frames::{G1_TANGENTS, Path, Piece, Rotation, Station, Stop, frames};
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
    let Some(Moved { by, plane }) = shift(plane, start, zone)? else {
        return Ok(None);
    };
    let moved = moved_region(region, by).map_err(|e| crate::pieces::error_of_region(e, region))?;
    Ok(Some((moved.through(region), plane)))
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
        Some(Moved { by, plane }) => Ok(Some((moved_chain(chain, by)?.through(chain), plane))),
        None => Ok(None),
    }
}

/// `region` drawn in `plane` part way along `path`, its plane crossing it, carried back to
/// the path's start by the sweep's own motion inverted ([`carried_back`], KC-2), moved in the
/// carried plane so its origin is the start; in a plane through the start, only moved in it
/// ([`re_origin`]). A plane missing the path is carried back from the path's nearest point
/// where `beside` is [`Beside::Carried`] (PF3443). `None` where nothing moves. The plain sweep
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
    beside: Beside,
) -> Result<Option<(Region, Frame)>, MakeError> {
    let moved = carried_to_start(region, plane, path, zone, beside)
        .map_err(|e| crate::pieces::error_of_region(e, region))?;
    Ok(moved.map(|(moved, plane)| (moved.through(region), plane)))
}

/// [`carry_back`], the region numbered by the segments `region` holds.
pub(super) fn carried_to_start(
    region: &Region,
    plane: &Frame,
    path: &Path,
    zone: f64,
    beside: Beside,
) -> Result<Option<(Region, Frame)>, MakeError> {
    // a region's search is not paid for: one read of each piece and one walk along the path
    let free = &mut |_| Ok(());
    let how = (beside, false);
    match carried_back(Profile::Region(region), plane, path, zone, how, free)? {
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

/// The unit direction in which `path` carries the middle of the area of the closed chain
/// `profile`, drawn in `plane` at the path's start, as it sets out, and an allowance for how
/// far off that is by rounding ([`Polycurve::centroid_within`]). An arc turns each point about its axis, so one beside the start, or beyond the axis,
/// does not go the way the path does; and the space a section sweeps out in a turn is its area
/// times how far that middle goes across it (Pappus), whichever way its other points go. No
/// direction, zero, for a middle on the axis; `None` for a path that starts on a helix piece.
pub(super) fn carried_along(
    profile: &Polycurve,
    plane: &Frame,
    path: &Path,
) -> Option<(Vec3, f64)> {
    let nowhere = Some((Vec3::ZERO, 0.0));
    match *path.joints().next()?.0 {
        Piece::Line { from, to } => (to - from)
            .normalized()
            .map_or(nowhere, |d| Some((d.as_vec(), 0.0))),
        Piece::Arc { centre, axis, .. } => {
            let Some((c, c_off)) = profile.centroid_within() else {
                return nowhere;
            };
            let middle = plane.origin() + plane.x().as_vec() * c.x + plane.y().as_vec() * c.y;
            let goes = axis.as_vec().cross(middle - centre);
            let size = (middle - Point3::ORIGIN).length() + (centre - Point3::ORIGIN).length();
            let miss = c_off + gamma(8) * (size + c.x.abs() + c.y.abs());
            let off = 2.0 * miss / goes.length();
            goes.normalized()
                .map_or(nowhere, |d| Some((d.as_vec(), off)))
        }
        Piece::Helix { .. } => None,
    }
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

/// `region` translated in its plane by `by` (`None`: where it is), numbered by the segments it holds.
///
/// # Errors
///
/// The region's refusal of the moved loops ([`MakeError::Refused`]).
pub(super) fn moved_region(region: &Region, by: Option<Vec2>) -> Result<Region, MakeError> {
    let Some(by) = by else {
        return Ok(region.clone().renumbered());
    };
    let moved = |l: &[Segment]| l.iter().map(|s| s.translated(by)).collect::<Vec<_>>();
    let holes = region.holes().iter().map(|h| moved(h.segments())).collect();
    let outer = moved(region.outer().segments());
    // a pinch moves with its loops: each loop's point there is moved alike, to the bit
    let moved = if region.pinches().is_empty() {
        Region::new(outer, holes, region.resolution())
    } else {
        Region::with_pinches(outer, holes, region.resolution())
    };
    moved.map_err(|e| crate::pieces::error_of_held(e.into(), region))
}

/// The chain `chain` translated in its plane by `by` (`None`: where it is), numbered by the segments
/// it holds.
///
/// # Errors
///
/// The chain's refusal of the moved segments ([`MakeError::Refused`]).
pub(super) fn moved_chain(chain: &Polycurve, by: Option<Vec2>) -> Result<Polycurve, MakeError> {
    let Some(by) = by else {
        return Ok(chain.clone().renumbered());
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

/// What [`carry_back`] does with a profile whose plane misses the path altogether.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Beside {
    /// Leave it where it lies: the pin's sheet sweep; and where the walls cannot take a
    /// profile off the start anyway (a path with a corner or closed, or shape laws: refused
    /// [`Refusal::Placement`] or carried from where it lies, as before PF3443).
    Stays,
    /// Carry it back from the path's point nearest its middle (the pin's `at_path_start`,
    /// PF3443): the plain sweep along a smooth open path.
    Carried,
}

/// The profile carried back to `path`'s start from the crossing of its `plane` nearest it
/// (module docs), moved in the carried plane so its origin is the start; a profile in a
/// plane through the start only moved in it. A plane missing the path is carried back from
/// the path's point nearest the profile's middle where `missed` is [`Beside::Carried`]
/// (PF3443), else left. `None` where nothing moves.
///
/// With `round` (a chain round a closed path) a plane through the start that crosses the path
/// again nearer the profile, by more than `zone`, is carried back from there: a ring's profile drawn half a turn on is
/// across the axis from the start, where the walls cannot take it, and sweeps the ring it sweeps
/// drawn a hair before or after (PF11954).
///
/// `pay` is asked before each part of the work: a unit for each segment, and two for each piece of
/// the path (its crossings, and the one walk that lays their stations).
///
/// # Errors
///
/// `pay`'s; a [`Defect`] when a station does not place or a frame is not made, or [`re_origin`]'s.
pub(super) fn carried_back(
    profile: Profile<'_>,
    plane: &Frame,
    path: &Path,
    zone: f64,
    (missed, round): (Beside, bool),
    pay: Pay<'_>,
) -> Result<Option<Moved>, MakeError> {
    let station = |f: f64| {
        frames(path, &[Stop::At(f)])
            .map_err(|e| MakeError::Defect(Defect::Station(e)))?
            .first()
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    };
    let first = station(0.0)?;
    let start = first.at;
    let normal = plane.z().as_vec();
    let on_start = (start - plane.origin()).dot(normal).abs() <= zone;
    if on_start && !(round && normal.dot(first.tangent.as_vec()).abs() > G1_TANGENTS) {
        // drawn in a plane through the start: only moved in it
        return shift(plane, start, zone);
    }
    // the profile's middle: the mean of its segments' middles, as SolidCraft takes it
    let loops = profile.loops();
    let segments = loops.iter().map(|(segments, ..)| segments.len()).sum();
    pay(segments)?;
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let mut sum = Vec3::ZERO;
    for s in loops.iter().flat_map(|(segments, ..)| *segments) {
        let q = s.point_at(0.5);
        sum += x * q.x + y * q.y;
    }
    let count = f64::from(u32::try_from(segments.max(1)).unwrap_or(u32::MAX));
    let centre = plane.origin() + sum * (1.0 / count);
    let pick = match profile {
        Profile::Region(_) => Pick::Nearest,
        Profile::Chain(_) => Pick::FirstWithin(zone),
    };
    let near = nearest_crossing(path, plane, centre, pick, pay)?;
    if on_start && near.is_none_or(|(_, least)| start.distance(centre) <= least + zone) {
        // the start itself, or no nearer than it
        return shift(plane, start, zone);
    }
    // perf: a plane missing the path reads each piece's nearest point once (closed form)
    let st = match (near, missed) {
        (Some((st, _)), _) => st,
        (None, Beside::Carried) => {
            pay(path.joints().count())?;
            let Some(f) = nearest_on_path(path, centre, path.length()) else {
                return Ok(None);
            };
            station(f)?
        }
        (None, Beside::Stays) => return Ok(None),
    };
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

/// How the search along a path asks for its work, before it is done.
pub(super) type Pay<'a> = &'a mut dyn FnMut(usize) -> Result<(), MakeError>;

/// How many pieces of a path are read between two calls of [`Pay`].
const PIECES_AT_ONCE: usize = 64;

/// Which of the places where a plane crosses a path a profile is carried from.
#[derive(Clone, Copy)]
enum Pick {
    /// A region's: the nearest, however little nearer; of equals the first as the pieces give their
    /// crossings, an arc's two in the order of its roots.
    Nearest,
    /// A chain's: of those within this of the nearest the first along the path.
    FirstWithin(f64),
}

/// The station where `plane` crosses `path` nearest `q`, as `pick` says, and how far the nearest
/// crossing is. Each piece is read once, and every crossing's station is laid on one walk.
fn nearest_crossing(
    path: &Path,
    plane: &Frame,
    q: Point3,
    pick: Pick,
    pay: Pay<'_>,
) -> Result<Option<(Station, f64)>, MakeError> {
    let mut found: Vec<(f64, usize)> = Vec::new();
    let mut before = 0.0;
    let count = path.joints().count();
    for (i, (p, _, _)) in path.joints().enumerate() {
        if i % PIECES_AT_ONCE == 0 {
            pay(PIECES_AT_ONCE.min(count - i))?;
        }
        let len = p.length();
        let p = match pick {
            Pick::Nearest => *p,
            Pick::FirstWithin(_) => level(p),
        };
        for t in crossings(&p, plane) {
            let f = ((before + t * len) / path.length()).clamp(0.0, 1.0);
            found.push((f, found.len()));
        }
        before += len;
    }
    if found.is_empty() {
        return Ok(None);
    }
    pay(count)?;
    // perf: ascending, so that one walk lays them all
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    let stops: Vec<Stop> = found.iter().map(|&(f, _)| Stop::At(f)).collect();
    let stations = frames(path, &stops).map_err(|e| MakeError::Defect(Defect::Station(e)))?;
    let far: Vec<(f64, usize, Station)> = (stations.into_iter().zip(&found))
        .map(|(s, &(_, given))| (s.at.distance(q), given, s))
        .collect();
    let least = far.iter().fold(f64::INFINITY, |m, c| m.min(c.0));
    let taken = match pick {
        Pick::Nearest => (far.iter()).min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1))),
        Pick::FirstWithin(zone) => far.iter().find(|c| c.0 <= least + zone),
    };
    Ok(taken.map(|c| (c.2, least)))
}

/// `piece`, an arc's centre level with its start on the axis, where the arc turns about it.
fn level(piece: &Piece) -> Piece {
    match *piece {
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let k = axis.as_vec();
            Piece::Arc {
                centre: centre + k * (start - centre).dot(k),
                axis,
                start,
                angle,
            }
        }
        other => other,
    }
}

/// The fraction of `path` (`total` long) at its point nearest `q`: each piece's nearest point
/// in closed form (a line's foot clamped to it; an arc's point at `q`'s angle about the axis,
/// else its nearer end), the first piece's where two are as near, as the pin's `nearest_piece`
/// keeps the first. `None` for a path with a helix piece (refused or skinned before any
/// placement matters) or of no length.
fn nearest_on_path(path: &Path, q: Point3, total: f64) -> Option<f64> {
    if !(total > 0.0 && total.is_finite()) {
        return None;
    }
    let mut best: Option<(f64, f64)> = None;
    let mut before = 0.0;
    for (piece, _, _) in path.joints() {
        let len = piece.length();
        let (at, t) = match *piece {
            Piece::Line { from, to } => {
                let d = to - from;
                let dd = d.dot(d);
                let t = if dd > 0.0 {
                    ((q - from).dot(d) / dd).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (from + d * t, t)
            }
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                let k = axis.as_vec();
                // the circle's centre: the start's foot on the axis
                let foot = centre + k * (start - centre).dot(k);
                let w = start - foot;
                let u = w.normalized()?.as_vec();
                let v = k.cross(u);
                let r = w.length();
                let point = |a: f64| {
                    let (s, c) = fmath::sin_cos(a);
                    foot + (u * c + v * s) * r
                };
                let e = q - foot;
                let (a, b) = (e.dot(u), e.dot(v));
                let theta = fmath::atan2(b, a).rem_euclid(core::f64::consts::TAU);
                if theta <= angle {
                    (point(theta), theta / angle)
                } else {
                    let end = point(angle);
                    if end.distance(q) < start.distance(q) {
                        (end, 1.0)
                    } else {
                        (start, 0.0)
                    }
                }
            }
            Piece::Helix { .. } => return None,
        };
        let d = at.distance(q);
        if best.is_none_or(|(_, b)| d < b) {
            best = Some((((before + t * len) / total).clamp(0.0, 1.0), d));
        }
        before += len;
    }
    best.map(|(f, _)| f)
}

/// Segment `g` mirrored across the line `x = 0` of its plane, exactly (each coordinate's
/// sign): a line, an arc and a whole circle in closed form (an arc's sense reversed), any
/// other curve as the mirror's image (`skin::mapped`); `None` where that does not map.
fn mirrored_segment(g: &Segment) -> Option<Segment> {
    let m = |q: Point2| Point2::new(-q.x, q.y);
    match *g {
        Segment::Line { start, end } => Some(Segment::line(m(start), m(end))),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Some(Segment::arc(m(centre), m(start), m(end), sense.reversed())),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let v = seam.as_vec();
            let seam = Vec2::new(-v.x, v.y).normalized()?;
            Some(Segment::circle_from(
                m(centre),
                radius,
                seam,
                sense.reversed(),
            ))
        }
        _ => {
            let flip = Affine::from_axes(
                Vec3::new(-1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Point3::ORIGIN,
            );
            super::skin::mapped(core::slice::from_ref(g), &flip)
                .ok()
                .and_then(|mut v| v.pop())
        }
    }
}

/// `region` mirrored across the line `x = 0` of its plane, each segment by
/// [`mirrored_segment`], its loops reoriented by [`Region::new`]. A segment whose image does
/// not map is `undecided` of it (as stored).
pub(super) fn mirrored(
    region: &Region,
    res: scx_num::units::Resolution,
    undecided: impl Fn(SegmentRef) -> MakeError,
) -> Result<Region, MakeError> {
    let segs = |l: &scx_planar::Loop, in_loop| -> Result<Vec<Segment>, MakeError> {
        l.segments()
            .iter()
            .enumerate()
            .map(|(segment, g)| {
                mirrored_segment(g).ok_or_else(|| undecided(SegmentRef { in_loop, segment }))
            })
            .collect()
    };
    let holes = region
        .holes()
        .iter()
        .enumerate()
        .map(|(k, h)| segs(h, LoopId::Hole(k)))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Region::new(
        segs(region.outer(), LoopId::Outer)?,
        holes,
        res,
    )?)
}

/// `plane` with its `x` and `z` reversed: the plane a profile mirrored across its `x = 0`
/// line ([`mirrored`]) is drawn on to stand where it stood.
pub(super) fn turned_over(plane: &Frame) -> Result<Frame, MakeError> {
    Frame::new(
        plane.origin(),
        plane.z().as_vec() * -1.0,
        plane.x().as_vec() * -1.0,
    )
    .ok_or(MakeError::Defect(Defect::PlaneFrame))
}

/// `region` and `plane` drawn again facing on along a path whose unit tangent at the start is
/// `t`, where `plane` is square to it but faces back along it (its normal within the frames'
/// G1 rule of `-t`, PF3091: SolidCraft's band drawn on the plane with `x` along `x` and `y`
/// up round a closed spline leaving along `+y`): the region mirrored across its `x = 0` line
/// in the plane with `x` and `z` reversed, the same points, so the same sweep as the pin
/// carries it from where it lies. `None` for any other plane.
///
/// # Errors
///
/// [`Unsupported::Segment`] for a segment whose mirror image does not map, the region's
/// refusal of the mirrored loops ([`MakeError::Refused`]), or a [`Defect::PlaneFrame`].
pub fn facing_on(
    region: &Region,
    plane: &Frame,
    t: Vec3,
) -> Result<Option<(Region, Frame)>, MakeError> {
    if (plane.z().as_vec() + t).length() > G1_TANGENTS {
        return Ok(None);
    }
    let mirror = mirrored(region, region.resolution(), |at| {
        MakeError::Unsupported(Unsupported::Segment(at))
    })
    .map_err(|e| crate::pieces::error_of_region(crate::pieces::error_of_held(e, region), region))?;
    Ok(Some((mirror.through(region), turned_over(plane)?)))
}

/// [`facing_on`] for the chain `chain`: its segments mirrored in their order, so the chain
/// runs as it did.
///
/// # Errors
///
/// As [`facing_on`], with the chain's refusal of the mirrored segments.
pub fn facing_on_chain(
    chain: &Polycurve,
    plane: &Frame,
    t: Vec3,
) -> Result<Option<(Polycurve, Frame)>, MakeError> {
    if (plane.z().as_vec() + t).length() > G1_TANGENTS {
        return Ok(None);
    }
    let segments = chain
        .segments()
        .iter()
        .enumerate()
        .map(|(segment, g)| {
            mirrored_segment(g).ok_or(MakeError::Unsupported(Unsupported::Segment(SegmentRef {
                in_loop: LoopId::Outer,
                segment,
            })))
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some((
        Polycurve::new(segments, chain.resolution())?.through(chain),
        turned_over(plane)?,
    )))
}

#[cfg(test)]
mod tests;
