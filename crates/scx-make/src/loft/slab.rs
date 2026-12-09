// Written for solidcorex. Apache-2.0.
// After solidcore at commit 08ddd4cd09:
// `solidcore-kernel/src/primitive/primitive_creation/p3/construct.rs` (`SectionPlanes` and its
// use in `create_skin_from_faces_traced`).
// Upstream record (verbatim from there): Not upstream: section faces that are planes, three or
// more, all parallel to the first (within `EFF_ZERO_DEG`) and strictly in order along its normal.
// Changes: where the heights reach farther and the chord-length skin is proved to come back
// through an end section, the loft is refused (the pin keeps that skin and its check refuses the
// body after). A section that is a point (a loft's apex) is a row at its own height. A sheet through
// closed plane sections takes the same rule as the solid (the pin's sheet has no section faces
// and always takes chord lengths).

//! The parameters a skin takes across its sections ([`skinned`]).
//!
//! The skin is made at the sections' chord lengths. Between parallel planes that skin can leave
//! the slab between the first and the last: a section that steps far sideways for a small rise
//! gets a long step in `v`, and the height's interpolant overshoots. At the planes' heights every
//! wall's height is linear in `v` and the skin stays in the slab, but its other coordinates can
//! swing far out (a waist near its first section turns through its own axis). So the heights are
//! tried only where the chord-length skin leaves the slab, and kept only where they reach less far
//! out of the slab and of the sections' box. Both are read on control points: a skin of positive
//! weights lies in their convex hull.
//!
//! Where the heights reach farther, a chord-length skin that leaves an end section, turns and
//! comes back through that section's inside crosses the solid's end face there
//! ([`Slab::crosses`]); neither skin is a loft of the sections then, and the loft is refused
//! ([`LoftRefusal::BackThroughEnd`]). The pin keeps such a skin (`bug:loft-crosses-its-own-end`);
//! its check refuses the body after, where it finds the crossing (#24030).
//!
//! **Proved closer (#27281).** The control points overstate a skin's reach: a plane-distance
//! skin whose net swings out can still lie closer to the sections than a chord-length skin that
//! does leave the slab. Where the nets do not show the heights reaching less far, the walls are
//! read on certified hulls instead ([`Slab::certified_closer`]): each Bézier patch cut into
//! eighths across the sections, the heights' skin proved within the zone of the slab
//! everywhere, its reach out of the slab and the sections' box bounded above, and a point of the
//! chord-length skin (a patch corner, which is on the surface) proved farther out of the slab
//! than that bound; the heights' skin must also be proved regular, as it can stay in the box and
//! pinch to a point. Circles widening sharply over the first step (SolidCraft#27243) are kept
//! between their end planes so.
//!
//! **Chord lengths.** The parameters are the mean over the columns of control points. A closed
//! section's first point is also its last, so one point counts twice: the last piece's start, the
//! corner before the first one given, as in the pin.

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::Param;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::grid_parameters;
use scx_nurbs_surface::hull::Hull;
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis, Regularity};
use scx_surface::Surface;

use super::error::{LoftDefect, LoftError, LoftRefusal};

/// The angle (radians) below which two sections' planes are parallel: the pin's `EFF_ZERO_DEG`,
/// `1e-4` degrees.
const PARALLEL_PLANES: f64 = 1e-4 * core::f64::consts::PI / 180.0;

/// How often an interval or a curve is halved before the search is given up.
const HALVINGS: usize = 40;

/// The fewest sections the heights are tried for: two have the parameters 0 and 1 either way.
const FEWEST: usize = 3;

/// A section's plane: a point of it and its normal. A section that is a point has no normal.
pub(super) type SectionPlane = (Point3, Option<Vec3>);

/// A skin and the parameters its sections are at.
pub(super) type At = (Vec<f64>, Skinned<3>);

/// The skin `skin` makes through `wires`, at their chord lengths or at the heights of their
/// planes (the [module](self)'s rule). `planes` are the sections' planes, `None` when one is not
/// in a plane.
pub(super) fn skinned(
    wires: &CompatibleCurves<3>,
    planes: Option<&[SectionPlane]>,
    closed: bool,
    zone: f64,
    mut skin: impl FnMut(&[f64]) -> Result<Skinned<3>, LoftError>,
) -> Result<At, LoftError> {
    let columns = wires.knot_vector().point_count();
    let mut points = wires.points().to_vec();
    if closed {
        let twice = last_start(wires.knot_vector());
        for row in points.chunks_exact_mut(columns) {
            if let Some(&p) = row.get(twice)
                && let Some(end) = row.last_mut()
            {
                *end = p;
            }
        }
    }
    let net = Net::new(wires.count(), columns, points)?;
    let v = grid_parameters(&net, Param::ChordLength)
        .map_err(|e| LoftError::Defect(LoftDefect::Fit(e)))?
        .0;
    let chords = skin(&v)?;
    let Some(slab) = planes.and_then(Slab::of) else {
        return Ok((v, chords));
    };
    if !slab.left_by(&chords.surface, zone) {
        return Ok((v, chords));
    }
    // Heights that make no skin (a rise too small to solve with) leave the first one.
    let Ok(level) = skin(&slab.heights) else {
        return Ok((v, chords));
    };
    let sections = corners(wires.points());
    let reach = |s: &Skinned<3>| slab.reach(&s.surface, sections);
    if reach(&level) < reach(&chords)
        || slab.certified_closer(&chords.surface, &level.surface, sections, zone)
    {
        return Ok((slab.heights, level));
    }
    if slab.crosses(wires, &chords.surface, &v, zone) {
        return Err(LoftError::Refused(LoftRefusal::BackThroughEnd));
    }
    Ok((v, chords))
}

/// The slab between the first and the last of three or more parallel planes, the others between
/// them in order.
struct Slab {
    origin: Point3,
    /// The first plane's unit normal.
    n: Vec3,
    /// The last plane's height, of either sign.
    last: f64,
    /// Each plane's height over the last's.
    heights: Vec<f64>,
    /// A point and the outward unit normal of each end plane, the first's and the last's own
    /// (each within [`PARALLEL_PLANES`] of `n`; a last section that is a point takes `n`).
    ends: [(Point3, Vec3); 2],
}

impl Slab {
    /// `None` for fewer planes, planes not parallel, and planes not strictly in order.
    fn of(planes: &[SectionPlane]) -> Option<Self> {
        if planes.len() < FEWEST {
            return None;
        }
        let &(origin, _) = planes.first()?;
        let n: Vec3 = planes.iter().find_map(|&(_, n)| n)?.normalized()?.into();
        let h: Vec<f64> = planes
            .iter()
            .map(|&(p, m)| {
                m.is_none_or(|m| m.cross(n).length() < PARALLEL_PLANES * m.length())
                    .then(|| (p - origin).dot(n))
            })
            .collect::<Option<_>>()?;
        let last = *h.last()?;
        let toward = if last < 0.0 { -n } else { n };
        let &(end, m) = planes.last()?;
        let m: Vec3 = m.and_then(Vec3::normalized).map_or(toward, Into::into);
        let m = if m.dot(toward) < 0.0 { -m } else { m };
        let ordered = h.windows(2).all(|w| matches!(w, [a, b] if b > a))
            || h.windows(2).all(|w| matches!(w, [a, b] if b < a));
        (ordered && last.is_finite()).then(|| Self {
            origin,
            n,
            last,
            heights: h.iter().map(|x| x / last).collect(),
            ends: [(origin, -toward), (end, m)],
        })
    }

    /// An interval holding how far beyond either end plane a point in the box `p` lies (the
    /// larger of its signed distances past them, negative inside).
    fn beyond(&self, p: &[Ivl; 3]) -> Ivl {
        let [a, b] = self.ends.map(|(o, n)| {
            let [x, y, z] = p;
            (*x - Ivl::from(o.x)) * Ivl::from(n.x)
                + (*y - Ivl::from(o.y)) * Ivl::from(n.y)
                + (*z - Ivl::from(o.z)) * Ivl::from(n.z)
        });
        Ivl::new(a.lo.max(b.lo), a.hi.max(b.hi))
    }

    /// Whether the skin `level` (at the heights) is proved to lie within `zone` of the slab, to
    /// reach less far out of it and of the box `(lo, hi)` than `chords` (at the chord lengths)
    /// reaches out of the slab at a point of its own, and to be regular (the [module](self)'s
    /// "Proved closer"; the pin's `SectionPlanes::certified_closer`). Read on the certified
    /// hulls of each surface's Bézier patches cut into eighths across the sections; `false` is
    /// no answer.
    fn certified_closer(
        &self,
        chords: &NurbsSurface<3>,
        level: &NurbsSurface<3>,
        (lo, hi): (Point3, Point3),
        zone: f64,
    ) -> bool {
        let Some(hulls) = strip_hulls(level) else {
            return false;
        };
        let mut reach = 0.0_f64;
        for p in hulls.iter().flat_map(Hull::points) {
            let past = self.beyond(p).hi;
            if past.is_nan() || past > zone {
                return false;
            }
            let [x, y, z] = p;
            reach = reach
                .max(past)
                .max(outside(*x, lo.x, hi.x))
                .max(outside(*y, lo.y, hi.y))
                .max(outside(*z, lo.z, hi.z));
        }
        let bound = reach.max(zone);
        // A corner control point of a Bézier patch is a point of the surface.
        let witnessed = strip_hulls(chords).is_some_and(|hulls| {
            hulls.iter().any(|h| {
                corners_of(h.points().len(), chords)
                    .into_iter()
                    .filter_map(|k| h.points().get(k))
                    .any(|p| self.beyond(p).lo > bound)
            })
        });
        witnessed && matches!(level.certify_regular(), Ok(Regularity::Regular))
    }

    /// Whether the skin `s` of `wires` at `v` is proved to come back through its first or its last
    /// section: to have a point off that section's row, in its plane and inside it by more than
    /// `zone`. Looked for on the isocurves at the knots along the sections and midway between
    /// them; `false` is no answer.
    ///
    /// The sections are in order, so an isocurve that leaves the slab beside an end section meets
    /// the section's plane again before the next one.
    fn crosses(
        &self,
        wires: &CompatibleCurves<3>,
        s: &NurbsSurface<3>,
        v: &[f64],
        zone: f64,
    ) -> bool {
        let (&[v0, v1, ..], &[.., w1, w0]) = (v, v) else {
            return false;
        };
        let ends = [(0, 0.0, v0, v1), (wires.count() - 1, self.last, w0, w1)];
        let mut us = s.knots(ParamAxis::U).to_vec();
        us.dedup();
        let middles: Vec<f64> = us
            .windows(2)
            .filter_map(|w| Some(f64::midpoint(*w.first()?, *w.last()?)))
            .collect();
        us.extend(middles);
        us.into_iter().any(|u| {
            let Ok(iso) = s.iso(ParamAxis::U, u) else {
                return false;
            };
            ends.iter().any(|&(end, height, at, next)| {
                wires.curve(end).is_some_and(|section| {
                    self.back(&iso, height, [at, next])
                        .is_some_and(|p| inside(&section, p, self.n, zone))
                })
            })
        })
    }

    /// Where `iso`, which is on the end plane at `height` at `at`, meets that plane again before
    /// `next`, after a part outside the slab that starts at `at`.
    fn back(&self, iso: &NurbsCurve<3>, height: f64, [at, next]: [f64; 2]) -> Option<Point3> {
        let on = |v: f64| {
            let p = Point3::from_array(iso.point(v, Approach::Above).ok()?);
            Some((p, (p - self.origin).dot(self.n) - height))
        };
        let within = on(next)?.1;
        let mut out = f64::midpoint(at, next);
        let mut halvings = 0;
        while on(out)?.1 * within >= 0.0 {
            halvings += 1;
            if halvings == HALVINGS {
                return None;
            }
            out = f64::midpoint(at, out);
        }
        let mut back = next;
        loop {
            let mid = f64::midpoint(out, back);
            if mid == out || mid == back {
                return Some(on(mid)?.0);
            }
            if on(mid)?.1 * within < 0.0 {
                out = mid;
            } else {
                back = mid;
            }
        }
    }

    /// How far outside the slab `p` is, 0 within it.
    fn outside(&self, p: Point3) -> f64 {
        let h = (p - self.origin).dot(self.n);
        out(h, self.last.min(0.0), self.last.max(0.0))
    }

    /// Whether a control point of `s` is farther than `zone` outside the slab.
    fn left_by(&self, s: &NurbsSurface<3>, zone: f64) -> bool {
        points(s).any(|p| self.outside(p) > zone)
    }

    /// The farthest a control point of `s` is outside the slab or, on one axis, outside the box
    /// between the corners `lo` and `hi`.
    fn reach(&self, s: &NurbsSurface<3>, (lo, hi): (Point3, Point3)) -> f64 {
        points(s).fold(0.0, |far: f64, p| {
            far.max(self.outside(p))
                .max(out(p.x, lo.x, hi.x))
                .max(out(p.y, lo.y, hi.y))
                .max(out(p.z, lo.z, hi.z))
        })
    }
}

/// The eighths of a skin's span across the sections (`v`) at which [`strip_hulls`] cuts its
/// patches: a cubic can dip and come back within the first quarter (the pin's `skin_strips`).
const STRIPS: u32 = 8;

/// The certified hulls of `s`'s Bézier patches, each cut at the [`STRIPS`] across the sections;
/// `None` where one has none (a weight not proved positive, a value not finite).
fn strip_hulls(s: &NurbsSurface<3>) -> Option<Vec<Hull>> {
    let surface = Surface::Nurbs(Arc::new(s.clone()));
    let d = s.domain();
    let (v0, v1) = (d.y_min(), d.y_max());
    let at = |k: u32| v0 + (v1 - v0) * f64::from(k) / f64::from(STRIPS);
    let mut out = Vec::new();
    for patch in surface.bezier_patches()? {
        for k in 0..STRIPS {
            let strip = Extent2d::from_bounds(d.x_min(), at(k), d.x_max(), at(k + 1))?;
            if let Some(part) = patch.clipped(&strip) {
                out.push(part.hull()?);
            }
        }
    }
    Some(out)
}

/// The indices of a Bézier patch's four corner control points in its hull's points
/// (`i (q + 1) + j`), `q` the degree of `s` in `v`.
fn corners_of(count: usize, s: &NurbsSurface<3>) -> [usize; 4] {
    let row = s.degree(ParamAxis::V) + 1;
    let last = count.saturating_sub(1);
    [0, row - 1, last + 1 - row, last]
}

/// An upper bound of how far the interval `x` reaches outside `[lo, hi]`, 0 within it.
fn outside(x: Ivl, lo: f64, hi: f64) -> f64 {
    let below = Ivl::from(lo) - x;
    let above = x - Ivl::from(hi);
    below.hi.max(above.hi).max(0.0)
}

/// The control point at which the last of the curves' pieces, each 1 long, starts.
fn last_start(knots: &KnotVector) -> usize {
    let (_, end) = knots.ends();
    let before = knots.knots().partition_point(|&k| k < end - 1.0);
    before.saturating_sub(1)
}

/// Whether `p`, a point of the plane of normal `n` that holds the closed curve `c`, is proved to
/// be inside `c` and farther than `zone` from it. `false` is no answer.
fn inside(c: &NurbsCurve<3>, p: Point3, n: Vec3, zone: f64) -> bool {
    p.is_finite()
        && winding(c, p, n, zone, HALVINGS).is_some_and(|w| w.abs() > core::f64::consts::PI)
}

/// The angle `c` turns through about `p`. A piece whose control points are all farther than `zone`
/// to one side of `p` turns through the angle between its ends; any other is halved, unless it
/// starts within the zone.
fn winding(c: &NurbsCurve<3>, p: Point3, n: Vec3, zone: f64, halvings: usize) -> Option<f64> {
    let legs: Vec<Vec3> = c
        .points()
        .iter()
        .map(|&q| Point3::from_array(q) - p)
        .collect();
    let (a, b) = (*legs.first()?, *legs.last()?);
    if let Some(side) = (a + b).normalized()
        && legs.iter().all(|&q| q.dot(side.into()) > zone)
    {
        return Some(fmath::atan2(n.dot(a.cross(b)), a.dot(b)));
    }
    if a.length() <= zone {
        return None;
    }
    let halvings = halvings.checked_sub(1)?;
    let (lo, hi) = c.knot_vector().ends();
    let (c, d) = c.split(f64::midpoint(lo, hi)).ok()?;
    Some(winding(&c, p, n, zone, halvings)? + winding(&d, p, n, zone, halvings)?)
}

/// How far `x` is outside `[lo, hi]`, 0 within it.
fn out(x: f64, lo: f64, hi: f64) -> f64 {
    (lo - x).max(x - hi).max(0.0)
}

fn points(s: &NurbsSurface<3>) -> impl Iterator<Item = Point3> + '_ {
    s.points().rows().flatten().copied().map(Point3::from_array)
}

/// The least and greatest corners of the box of `points`.
fn corners(points: &[[f64; 3]]) -> (Point3, Point3) {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for q in points {
        for ((l, h), &x) in lo.iter_mut().zip(&mut hi).zip(q) {
            *l = l.min(x);
            *h = h.max(x);
        }
    }
    (Point3::from_array(lo), Point3::from_array(hi))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::*;

    type P = [f64; 3];

    const ZONE: f64 = 1e-5;
    /// Three sections, each from its point to 1 along x: their box is 2 by 0 by 10.
    const SECTIONS: [P; 3] = [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 0.0, 10.0]];
    const LEVEL: [f64; 3] = [0.0, 0.1, 1.0];
    const STILL: P = [0.0; 3];
    /// 1 above the last plane.
    const FAR: P = [0.0, 0.0, 1.0];

    fn knots() -> KnotVector {
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap()
    }

    /// The flat surface over the sections' box, its last corner moved by `by`.
    fn moved(by: P) -> Skinned<3> {
        let corner = [2.0 + by[0], by[1], 10.0 + by[2]];
        let points = vec![STILL, [2.0, 0.0, 0.0], [0.0, 0.0, 10.0], corner];
        let net = Net::new(2, 2, points).unwrap();
        Skinned {
            surface: NurbsSurface::new(knots(), knots(), net, None).unwrap(),
            through: 0.0,
        }
    }

    /// The parameters taken and the skins made, where the first skin has its corner moved by
    /// `first` and the second by `second`, or fails.
    fn taken(planes: Option<&[SectionPlane]>, first: P, second: Option<P>) -> (Vec<f64>, usize) {
        let points = SECTIONS
            .iter()
            .flat_map(|&[x, y, z]| [[x, y, z], [x + 1.0, y, z]]);
        let wires = CompatibleCurves::new(knots(), 3, points.collect(), None).unwrap();
        let mut count = 0;
        let (v, made) = skinned(&wires, planes, false, ZONE, |_| {
            count += 1;
            let by = if count == 1 { Some(first) } else { second };
            by.map(moved).ok_or(LoftError::Defect(LoftDefect::Matching))
        })
        .unwrap();
        let kept = if v == LEVEL { second.unwrap() } else { first };
        assert_eq!(made, moved(kept));
        (v, count)
    }

    fn chords() -> Vec<f64> {
        let (a, b) = (2.0_f64.sqrt(), 82.0_f64.sqrt());
        vec![0.0, a / (a + b), 1.0]
    }

    fn level(heights: &[f64]) -> Vec<SectionPlane> {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let at = |&h: &f64| (Point3::new(0.0, 0.0, h), Some(z));
        heights.iter().map(at).collect()
    }

    /// Whether the heights of `planes` are tried for a skin that leaves the slab.
    fn tried(planes: &[SectionPlane]) -> bool {
        let (v, count) = taken(Some(planes), FAR, Some(STILL));
        assert_eq!(count == 2, v != chords());
        count == 2
    }

    #[test]
    fn heights_are_tried_only_past_the_zone_outside_the_slab() {
        let planes = level(&[0.0, 1.0, 10.0]);
        let count = |by| taken(Some(&planes), by, Some(STILL)).1;
        for (by, want) in [
            (STILL, 1),
            ([0.0, 0.0, 0.9 * ZONE], 1),
            ([0.0, 0.0, 1.1 * ZONE], 2),
            ([0.0, 0.0, -10.0 - 0.9 * ZONE], 1),
            ([0.0, 0.0, -10.0 - 1.1 * ZONE], 2),
            // Out of the sections' box sideways is not out of the slab.
            ([50.0, -50.0, 0.0], 1),
        ] {
            assert_eq!(count(by), want, "{by:?}");
        }
    }

    #[test]
    fn heights_are_kept_only_where_they_reach_less_far() {
        let planes = level(&[0.0, 1.0, 10.0]);
        let kept = |second| taken(Some(&planes), FAR, second).0 == LEVEL;
        for (second, want) in [
            ([0.0, 0.0, 0.9], true),
            ([0.0, 0.0, 1.1], false),
            ([0.9, -0.9, 0.0], true),
            ([1.1, 0.0, 0.0], false),
            ([0.0, 1.1, 0.0], false),
            ([0.0, -1.1, 0.0], false),
            ([-3.1, 0.0, 0.0], false),
            // As far is a tie, and the chord lengths keep it.
            (FAR, false),
            ([1.0, 0.0, 0.0], false),
        ] {
            assert_eq!(kept(Some(second)), want, "{second:?}");
        }
    }

    #[test]
    fn heights_that_make_no_skin_leave_the_chord_lengths() {
        let planes = level(&[0.0, 1.0, 10.0]);
        assert_eq!(taken(Some(&planes), FAR, None), (chords(), 2));
    }

    #[test]
    fn heights_need_three_planes_strictly_in_order() {
        assert_eq!(taken(None, FAR, Some(STILL)), (chords(), 1));
        assert!(!tried(&level(&[0.0, 10.0])));
        assert!(tried(&level(&[0.0, 1.0, 10.0])));
        // Down the first normal as well as up it.
        let mut down = level(&[10.0, 9.0, 0.0]);
        for (p, _) in &mut down {
            p.z -= 10.0;
        }
        assert_eq!(Slab::of(&down).unwrap().heights, LEVEL);
        assert!(!tried(&level(&[0.0, 0.0, 10.0])));
        assert!(!tried(&level(&[0.0, 11.0, 10.0])));
        assert!(!tried(&level(&[0.0, -1.0, 10.0])));
        assert!(!tried(&level(&[0.0, f64::NAN, 10.0])));
        assert!(!tried(&level(&[-1e308, 0.0, 1e308])));
    }

    #[test]
    fn planes_are_parallel_within_a_ten_thousandth_of_a_degree() {
        let with = |n: Option<Vec3>| {
            let mut planes = level(&[0.0, 1.0, 10.0]);
            planes[1].1 = n;
            tried(&planes)
        };
        let tilted = |degrees: f64| Some(Vec3::new(degrees.to_radians(), 0.0, 1.0));
        assert!(with(tilted(0.9e-4)));
        assert!(!with(tilted(1.1e-4)));
        assert!(with(tilted(0.9e-4).map(|n| -n * 7.0)));
        assert!(!with(tilted(1.1e-4).map(|n| -n * 7.0)));
        // A section that is a point is on a plane at any angle.
        assert!(with(None));
    }

    #[test]
    fn a_point_is_inside_only_farther_than_the_zone_from_the_curve() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let corners = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]];
        let section = |flip: bool| {
            let mut points = corners.map(|[x, y]| [x, y, 0.0]).to_vec();
            if flip {
                points.reverse();
            }
            let knots = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
            NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
        };
        for c in [section(false), section(true)] {
            let holds = |x, y| inside(&c, Point3::new(x, y, 0.0), z, ZONE);
            for (d, want) in [
                (1.0, true),
                (1.1 * ZONE, true),
                (0.9 * ZONE, false),
                (0.0, false),
                (-1.0, false),
            ] {
                assert_eq!(holds(1.3, d), want, "{d}");
                assert_eq!(holds(1.3, 4.0 - d), want, "{d}");
            }
            assert!(!holds(0.0, 0.0) && !holds(f64::NAN, 1.0) && !holds(9.0, 1.0));
            // No section is inside one that is a point.
            let dot = NurbsCurve::new(c.knot_vector().clone(), vec![[1.0, 1.0, 0.0]; 5], None);
            assert!(!inside(&dot.unwrap(), Point3::new(0.0, 0.0, 0.0), z, ZONE));
        }
    }
}
