// Written for solidcorex. Apache-2.0.
//! [`meet_at_rims_on_a_plane`]: whether two curved faces lie on either side of a plane, so that
//! they meet nowhere but where the rims of both run along it.
//!
//! Two runs of a sweep cut at a mitre, or two halves of a body cut by one plane, have such faces.
//! Their surfaces run on past the plane and cross there, and beside it: two tubes of one radius
//! round arcs of opposite bend, which meet at a corner of `t` radians, cross again
//! `2 t / (1 / R1 + 1 / R2)` from the joint and touch at the top and the bottom of both crossings.
//! At a small corner these places are too near each other to be told apart, though no point of
//! either face is there. The faces are bounded, and the plane between them says so at once.
//!
//! **The proof.** Let `h` be the height over the plane, the first face on or below it.
//! - *The rim.* `h` is at most `e` on the face's rim: each edge's curve by its own enclosed
//!   heights ([`Curve::heights_over`](scx_curve::Curve::heights_over)), and the pcurve's image,
//!   where the face ends, by its certified distance from the curve
//!   ([`scx_surface::pcurve_edge_gap`]). No record is read.
//! - *The climb.* Over the face's uv box, wherever the surface is not proved lower than `-e'`
//!   (`e'` the other face's `e`), its height climbs by at least `c` a unit of length in some
//!   direction. So `h` has no greatest value inside the face, and is at most `e` on all of it.
//! - A common point lies at a height `h` with `-e' <= h <= e`. From there the way up the first face
//!   climbs `c` a unit of length and cannot pass `e`, so it ends at that face's rim within
//!   `(e - h) / c`; the way down the other ends at its rim within `(h + e') / c`. The nearer of the
//!   two rims is within half the sum, `(e + e') / (2 c)`.
//!
//! What is not proved is not told.
//!
//! **How near.** The edges of both rims must lie on the plane within the reach asked for, and the
//! distance above must be within it too. Two rims each as far off as the reach leave no room for a
//! climb under 1. There a climb of [`SQUARE`] is enough, and the distance is told as it is, up to
//! `(1 + IMAGE) / SQUARE = 1.18` of the reach. The nearer rim is within the reach of the other face
//! even so: both ways climb at `SQUARE`, so they are at most `2 acos(SQUARE)` apart, 52 degrees, and
//! the end of the one is within `1.18 sin 52 = 0.93` of the reach of the surface the other runs on.
//!
//! **Which faces.** Cylinders, cones, spheres and tori, which are smooth where both partials are
//! not zero. The planes tried are those of the plane faces across the rims of the two, and those
//! that the curved edges the two share lie in.

use scx_brep::{Edge, EdgeShape, Face, Use, UseGeom, UvSide};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Aim, GapError, Short, Surface};

use crate::error::BodyqError;

/// The most cells of one face's uv box the climb is read over. A torus of up to half a turn takes a
/// few dozen; a face that needs more is not proved.
const MOST_CELLS: u32 = 512;

/// The climb of a wall that leaves the plane nearly squarely ([module](self), "How near").
const SQUARE: f64 = 0.9;

/// How much of the reach the images of two rims on their surfaces may add to them, where both edges
/// lie the whole reach off the plane.
const IMAGE: f64 = 1.0 / 16.0;

/// How finely a rim's heights and a pcurve's distance from its edge are read: this share of the
/// distance asked for.
const FINE: f64 = 1.0 / 64.0;

/// Rounding of a height read from coordinates of size one: a few products and sums of doubles.
const ROUND: f64 = 64.0 * f64::EPSILON;

/// A plane by a point of it and its normal.
type Level = (Point3, UnitVec3);

/// A bound on the distance from a common point of `a` and `b` to the nearer of their two rims, where
/// the faces are proved to lie on either side of a plane that both rims lie on within `reach`
/// ([module](self)). The bound is within `reach`, or past it by a fifth at most, and then that rim is
/// still within `reach` of the other face's surface.
///
/// Faces that only touch there are not told from faces that share a rim: the answer is that they do
/// not cross. `None` where nothing is proved, and for other kinds of surface.
///
/// perf: for each plane tried a few points of each rim, and for the one they lie either side of, the
/// heights and the distance from its pcurve of each edge of the two and up to [`MOST_CELLS`] cells
/// of each face, one unit a cell and an edge.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`].
pub fn meet_at_rims_on_a_plane(
    a: Face<'_>,
    b: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let read = |f: Face<'_>| {
        matches!(
            f.surface(),
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
        )
    };
    if !(read(a) && read(b) && reach.is_finite() && reach > 0.0) {
        return Ok(None);
    }
    for (o, n) in levels(a, b) {
        stop.check().map_err(|_| BodyqError::Cancelled)?;
        let (Some([a_lo, a_hi]), Some([b_lo, b_hi])) = (seen(a, (o, n)), seen(b, (o, n))) else {
            continue;
        };
        // which of the two is the lower one, by a few points of the rims
        let up = if a_hi <= reach && b_lo >= -reach {
            n
        } else if a_lo >= -reach && b_hi <= reach {
            -n
        } else {
            continue;
        };
        let near = parted(a, b, (o, up), reach, budget, stop)?;
        if near.is_some() {
            return Ok(near);
        }
    }
    Ok(None)
}

/// [`meet_at_rims_on_a_plane`] for one plane `(o, up)`, `a` on or below it and `b` on or above it.
fn parted(
    a: Face<'_>,
    b: Face<'_>,
    (o, up): Level,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let faces = [(a, up), (b, -up)];
    let mut past = [0.0; 2];
    for ((face, up), past) in faces.into_iter().zip(&mut past) {
        let Some(top) = rim_top(face, (o, up), reach, budget, stop)? else {
            return Ok(None);
        };
        *past = top;
    }
    let half = (Ivl::from(past[0]) + Ivl::from(past[1])).hi / 2.0;
    if half > reach * (1.0 + IMAGE) {
        return Ok(None);
    }
    // the climb that keeps a common point within the reach of the nearer rim
    let needed = (Ivl::from(half) / Ivl::from(reach)).hi;
    let (least, near) = if needed <= SQUARE {
        (needed, reach)
    } else {
        (SQUARE, (Ivl::from(half) / Ivl::from(SQUARE)).hi)
    };
    for ((face, up), other) in faces.into_iter().zip([past[1], past[0]]) {
        if !climbs(face, (o, up), -other, least, budget, stop)? {
            return Ok(None);
        }
    }
    Ok(Some(near))
}

/// The edges `face` ends at: all but its seams, which it uses on both sides.
fn rim(face: Face<'_>) -> impl Iterator<Item = Use<'_>> {
    face.uses().filter(move |u| {
        let on = u.edge().fins().filter(|f| f.face == face.id()).count();
        on < 2
    })
}

/// The planes tried ([module](self), "Which faces").
fn levels(a: Face<'_>, b: Face<'_>) -> Vec<Level> {
    let mut out: Vec<Level> = Vec::new();
    let mut add = |level: Level| {
        if !out.contains(&level) {
            out.push(level);
        }
    };
    for face in [a, b] {
        for u in rim(face) {
            for beside in u.edge().uses().map(Use::face) {
                if let Surface::Plane(p) = beside.surface() {
                    add((p.frame().origin(), p.frame().z()));
                }
            }
        }
    }
    for u in rim(a) {
        let edge = u.edge();
        if edge.uses().any(|v| v.face().id() == b.id())
            && let Some(level) = level_of(edge)
        {
            add(level);
        }
    }
    out
}

/// The plane an edge's curve bends in: through its first hull point, across the polygon of them
/// all. A guess: the proof reads the heights over it. `None` for a straight edge.
fn level_of(edge: Edge<'_>) -> Option<Level> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (points, _) = curve.hull_points(interval.min(), interval.max())?;
    let first = *points.first()?;
    let across = points
        .windows(2)
        .filter_map(|w| match w {
            [p, q] => Some((*p - first).cross(*q - first)),
            _ => None,
        })
        .fold(Vec3::ZERO, |n, x| n + x);
    Some((first, across.normalized()?))
}

/// The heights of the ends and the middle of each edge of `face`'s rim, least and greatest.
fn seen(face: Face<'_>, (o, n): Level) -> Option<[f64; 2]> {
    let mut held: Option<[f64; 2]> = None;
    for u in rim(face) {
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        for t in [interval.min(), interval.mid(), interval.max()] {
            let h = (curve.point(t) - o).dot(n.as_vec());
            held = Some(held.map_or([h, h], |[lo, hi]| [lo.min(h), hi.max(h)]));
        }
    }
    held
}

/// How far over the plane the rim of `face` reaches at most, no less than 0: its edges' curves, and
/// the pcurves' images. `None` where that is not enclosed, or a curve or its image is past `reach`.
fn rim_top(
    face: Face<'_>,
    (o, up): Level,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let mut top = 0.0_f64;
    for u in rim(face) {
        let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: image, .. }) =
            (u.edge().shape(), u.geom())
        else {
            return Ok(None);
        };
        budget.charge(1).map_err(BodyqError::of_budget)?;
        let heights = match curve.heights_over(*interval, o, up, reach * FINE, budget, stop) {
            Ok(Some(h)) => h.most.hi,
            Err(CurveError::Exhausted(x)) => return Err(BodyqError::of_budget(x)),
            Err(CurveError::Stopped) => return Err(BodyqError::Cancelled),
            Ok(None) | Err(_) => return Ok(None),
        };
        let aim = Aim::Width(reach * FINE);
        let off = match scx_surface::pcurve_edge_gap(
            face.surface(),
            image,
            curve,
            interval,
            aim,
            budget,
            stop,
        ) {
            Ok(gap) => gap.upper(),
            Err(GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            }) => return Err(BodyqError::of_budget(x)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => return Err(BodyqError::Cancelled),
            Err(_) => return Ok(None),
        };
        if !(heights <= reach && off <= reach) {
            return Ok(None);
        }
        top = top.max((Ivl::from(heights) + Ivl::from(off)).hi);
    }
    Ok(Some(top))
}

/// Whether the height of `face` over the plane climbs by at least `least` a unit of length wherever
/// it is not proved lower than `low`, and never stands still there.
fn climbs(
    face: Face<'_>,
    (o, up): Level,
    low: f64,
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let (Some(over), surface) = (face.uv_box(), face.surface()) else {
        return Ok(false);
    };
    let n = up.as_vec();
    let dot = |v: Vec3<Ivl>| v.x * Ivl::from(n.x) + v.y * Ivl::from(n.y) + v.z * Ivl::from(n.z);
    let level = dot(Vec3::new(Ivl::from(o.x), Ivl::from(o.y), Ivl::from(o.z)));
    let mut sides = face.cell_sides();
    let mut cells = vec![over];
    let mut read = 0;
    while let Some(cell) = cells.pop() {
        read += 1;
        if read > MOST_CELLS {
            return Ok(false);
        }
        budget.charge(1).map_err(BodyqError::of_budget)?;
        stop.check().map_err(|_| BodyqError::Cancelled)?;
        let Some(height) = surface.range_along(n, cell) else {
            return Ok(false);
        };
        // the unit normal's length is one to a few ulps, and the plane's height is told from
        // `low` by more than that
        let room = ROUND * height.mag().max(level.mag()).max(1.0);
        if (height - level).hi < low - room {
            continue;
        }
        let Some((su, sv)) = surface.partials_over(cell) else {
            return Ok(false);
        };
        let size = |s: Vec3<Ivl>| (s.x * s.x + s.y * s.y + s.z * s.z).sqrt();
        let (lu, lv) = (size(su), size(sv));
        let climb = |s: Vec3<Ivl>, l: Ivl| (Ivl::from(dot(s).mig()) / Ivl::from(l.hi)).lo;
        let regular = lu.lo > 0.0 && lv.lo > 0.0;
        if regular && climb(su, lu).max(climb(sv, lv)) > least + ROUND {
            continue;
        }
        if sides.side_of(cell) == Some(UvSide::Outside) {
            continue;
        }
        let Some(halves) = halved(cell, lu.hi * cell.x_length() >= lv.hi * cell.y_length()) else {
            return Ok(false);
        };
        cells.extend(halves);
    }
    Ok(true)
}

/// `cell` in two, across `u` or across `v`; `None` where it is too small to halve.
fn halved(cell: Extent2d, across_u: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi, mid) = (cell.min(), cell.max(), cell.mid());
    let (one, other) = if across_u {
        (Point2::new(mid.x, hi.y), Point2::new(mid.x, lo.y))
    } else {
        (Point2::new(hi.x, mid.y), Point2::new(lo.x, mid.y))
    };
    let halves = [
        Extent2d::from_corners(lo, one)?,
        Extent2d::from_corners(other, hi)?,
    ];
    let smaller = |h: &Extent2d| h.x_length() < cell.x_length() || h.y_length() < cell.y_length();
    halves.iter().all(smaller).then_some(halves)
}
