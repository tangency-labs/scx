// Written for solidcorex. Apache-2.0.
//! The base tests 1, 4, 5 and 6 of the pin's `SmSurface::AssertValid` on a NURBS surface
//! (row `PT44b`): a flat corner, a crease across a knot, a nearly singular side, and an
//! open surface whose opposite sides partly coincide.

use std::sync::Arc;

use scx_curve::Curve;
use scx_curve::proximity::Overlap;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::{EPS_LEN, ZONE_DEFAULT};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{Flaw, NET_TOL};
use crate::{Short, Surface};
use scx_nurbs_surface::closure::{Tol, closes, join_lines};

/// `SM_ANG_TOL_DEG`: the angle under which `Su` and `Sv` at a corner are parallel (test 1).
const FLAT_CORNER_DEG: f64 = 0.5;

/// The cosine of the curve continuity angle, half a degree: one-sided tangents of an iso line
/// closer than this are one direction (test 4).
const COS_HALF_DEG: f64 = 0.999_961_923_064_171_3;

/// The cosine of one degree: one-sided normals closer than this make a smooth join (test 4,
/// "our standard angle limit").
const COS_ONE_DEG: f64 = 0.999_847_695_156_391_3;

/// One degree, in radians: what a crease must add to one that was there ([`sharpest_crease`]).
const ONE_DEG: f64 = core::f64::consts::PI / 180.0;

/// Turns this close to the largest, in radians, are as sharp as it ([`sharpest_crease`]).
const SAME_TURN: f64 = 1e-9;

/// Coordinates this close to the least, in mm, are the least ([`sharpest_crease`]): a tenth of the
/// resolution.
const SAME_PLACE: f64 = 1e-6;

/// The section tolerance of the default zone, `2 SM_ZONE_TOL_3D`: below it a vector is zero
/// (test 1's degenerate partials).
const XSECT: f64 = super::SECTION_TOL;

/// The approximation tolerance of the default zone, `SM_ZONE_TOL_3D / 2` (tests 5 and 6).
const APPROX: f64 = 0.5 * ZONE_DEFAULT;

/// Samples along a side (test 5) and along a boundary (test 6).
const SIDE_SAMPLES: usize = 5;

fn ends(s: &NurbsSurface<3>, axis: ParamAxis) -> (f64, f64) {
    s.knot_vector(axis).ends()
}

fn uv_of(axis: ParamAxis, along: f64, across: f64) -> [f64; 2] {
    match axis {
        ParamAxis::U => [along, across],
        ParamAxis::V => [across, along],
    }
}

fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

fn index(axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => 0,
        ParamAxis::V => 1,
    }
}

fn partials_from(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> Option<[Vec3; 2]> {
    let jet = s.jet::<1>(uv, side).ok()?;
    Some([
        Vec3::from_array(jet.get(1, 0)?),
        Vec3::from_array(jet.get(0, 1)?),
    ])
}

fn point_at(s: &NurbsSurface<3>, uv: [f64; 2], side: [Approach; 2]) -> Option<Point3> {
    s.point(uv, side).ok().map(Point3::from_array)
}

/// The approach from inside the domain at `t` of `[t0, t1]`.
fn inward(t: f64, t1: f64) -> Approach {
    if t >= t1 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// Whether the partials `su` and `sv` at a corner make it flat (test 1's corner test): both
/// longer than the section tolerance and parallel within half a degree, so the surface has no
/// normal there. A maker that knows a corner's partials before it builds (a Coons or Gordon
/// patch's are its sides' tangents there) reads the same test.
#[must_use]
pub fn partials_flat(su: Vec3, sv: Vec3) -> bool {
    su.length() > XSECT
        && sv.length() > XSECT
        && su.is_parallel_to(sv, FLAT_CORNER_DEG.to_radians())
}

/// Test 1, `GetFlatCorners`: the first natural corner whose partials are both non-zero and
/// parallel within half a degree, corners in the pin's order `(u0, v0)`, `(u0, v1)`,
/// `(u1, v0)`, `(u1, v1)`.
pub(super) fn flat_corner(s: &NurbsSurface<3>) -> Option<Flaw> {
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    [(false, false), (false, true), (true, false), (true, true)]
        .into_iter()
        .find(|&(at_u1, at_v1)| {
            let (u, v) = (if at_u1 { u1 } else { u0 }, if at_v1 { v1 } else { v0 });
            let Some([su, sv]) = partials_from(s, [u, v], [inward(u, u1), inward(v, v1)]) else {
                return false;
            };
            partials_flat(su, sv)
        })
        .map(|(u_max, v_max)| Flaw::FlatCorner { u_max, v_max })
}

/// The ends of a direction of a surface's natural domain: a range's, or one period's from its
/// base; `None` for a direction without both.
fn natural_ends(d: ParamDomain) -> Option<(f64, f64)> {
    match d {
        ParamDomain::Bounded(e) => Some((e.min(), e.max())),
        ParamDomain::Periodic { period, base, .. } => Some((base, base + period)),
        _ => None,
    }
}

/// The flat corners of surface `s` (the pin's `Surface::flat_corners` with its points, which
/// test 1 reads): the corners of its natural domain where `Su` and `Sv`, read from inside the
/// domain, are both longer than the section tolerance and parallel within half a degree, so
/// the surface has no normal there. Their points, in the pin's corner order `(u0, v0)`,
/// `(u0, v1)`, `(u1, v0)`, `(u1, v1)`, each tested (the pin's WR-384 reads every corner). A
/// domain with a direction that has no two ends has no corners, and a corner where a partial
/// vanishes (a pole) is not flat.
#[must_use]
pub fn flat_corners(s: &Surface) -> Vec<Point3> {
    flat_corner_params(s)
        .into_iter()
        .map(|uv| s.point(uv))
        .collect()
}

/// The parameters of [`flat_corners`], in the same order: the corners of the natural domain
/// where the surface has no normal.
#[must_use]
pub fn flat_corner_params(s: &Surface) -> Vec<Point2> {
    let dom = s.domain();
    let (Some((u0, u1)), Some((v0, v1))) = (natural_ends(dom.u), natural_ends(dom.v)) else {
        return Vec::new();
    };
    [(u0, v0), (u0, v1), (u1, v0), (u1, v1)]
        .into_iter()
        .filter_map(|(u, v)| {
            let uv = Point2::new(u, v);
            let jet = s.jet::<1>(uv, [inward(u, u1), inward(v, v1)]);
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            partials_flat(su, sv).then_some(uv)
        })
        .collect()
}

/// Test 4, `CalculateContinuities` of both directions at least G1: at each interior knot
/// of `axis` repeated at least the degree (a lower multiplicity keeps the iso lines C1, so
/// their tangents turn only where they vanish, which tests 3 and the B-spline tests read),
/// at the lines [`join_lines`] reads (the pin's samples of the other direction, an iso line
/// that is a point skipped, PF1069), the iso line's one-sided tangents turn by
/// more than half a degree and the one-sided normals by more than one degree. U knots
/// first; the first crease found ([`Flaw::Crease`]). Sampled as [`creased_at`] is (owed
/// [`Owed::SurfaceHealth`](scx_num::cert::Owed::SurfaceHealth)).
#[must_use]
pub fn crease(s: &NurbsSurface<3>) -> Option<Flaw> {
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        let knots = full_knots(s, axis);
        if knots.is_empty() {
            return None;
        }
        // the lines are the same at every knot: read once per axis, not once per knot (each
        // takes iso lines of the whole net; row PF1615)
        let lines = join_lines(s, axis);
        knots
            .into_iter()
            .find(|&knot| creased_on(s, axis, knot, &lines))
            .map(|knot| Flaw::Crease { axis, knot })
    })
}

/// The interior knots of `axis` repeated at least the degree, increasing: where test 4 reads
/// `s` ([`crease`]).
fn full_knots(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let p = s.degree(axis);
    let (t0, t1) = ends(s, axis);
    s.knot_vector(axis)
        .breakpoints()
        .filter(|&(t, m)| t0 < t && t < t1 && m >= p)
        .map(|(t, _)| t)
        .collect()
}

/// Whether `s` creases across the iso line at `knot` of `axis` as test 4 reads it ([`crease`]):
/// at one of the lines [`join_lines`] reads, the one-sided tangents along `axis` turn by more
/// than half a degree and the one-sided normals by more than one degree. Sampled as the pin's
/// `CalculateContinuities` is (owed [`Owed::SurfaceHealth`](scx_num::cert::Owed::SurfaceHealth)):
/// a crease between the lines read is not seen. A knot that is not a full one is never creased
/// (its iso lines are C1).
#[must_use]
pub fn creased_at(s: &NurbsSurface<3>, axis: ParamAxis, knot: f64) -> bool {
    if !full_knots(s, axis).contains(&knot) {
        return false;
    }
    creased_on(s, axis, knot, &join_lines(s, axis))
}

/// [`creased_at`] at a full knot `knot` of `axis`, read on the lines `lines` ([`join_lines`]
/// of `s` along `axis`).
fn creased_on(s: &NurbsSurface<3>, axis: ParamAxis, knot: f64, lines: &[f64]) -> bool {
    let (_, w1) = ends(s, other(axis));
    lines
        .iter()
        .any(|&w| normals_creased(s, axis, knot, w, inward(w, w1)).is_some())
}

/// The one-sided normals (neither of unit length) of `s` below and above its full knot `knot` of
/// `axis`, at `w` of the other direction come to from `from`, where test 4 reads it creased there
/// ([`crease`]).
fn normals_creased(
    s: &NurbsSurface<3>,
    axis: ParamAxis,
    knot: f64,
    w: f64,
    from: Approach,
) -> Option<[Vec3; 2]> {
    let side = |a| {
        let mut sides = [a, a];
        if let Some(x) = sides.get_mut(index(other(axis))) {
            *x = from;
        }
        sides
    };
    let uv = uv_of(axis, knot, w);
    let below = partials_from(s, uv, side(Approach::Below))?;
    let above = partials_from(s, uv, side(Approach::Above))?;
    let k = index(axis);
    let (&tb, &ta) = (below.get(k)?, above.get(k)?);
    let (lb, la) = (tb.length(), ta.length());
    if lb <= EFF_ZERO || la <= EFF_ZERO || tb.dot(ta) > COS_HALF_DEG * lb * la {
        return None;
    }
    let [bu, bv] = below;
    let [au, av] = above;
    let (nb, na) = (bu.cross(bv), au.cross(av));
    let (mb, ma) = (nb.length(), na.length());
    (mb > EFF_ZERO && ma > EFF_ZERO && nb.dot(na) <= COS_ONE_DEG * mb * ma).then_some([nb, na])
}

/// A place where a surface is creased, as [`sharpest_crease`] reads it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct CreasePlace {
    /// The direction whose knot the crease runs along.
    pub axis: ParamAxis,
    /// The knot.
    pub knot: f64,
    /// The place on the surface.
    pub at: Point3,
    /// The angle between the normals on the two sides there, in radians.
    pub angle: f64,
}

/// The sharpest crease of `now`, the surface an edit made of `was`, that `was` has not: of all places
/// read where test 4 finds `now` creased ([`crease`]), the one with the largest angle between the
/// two normals, those left out where `was` turned by as much there, to within one degree. Test 4
/// sees no turn under one degree, so an old one of 0.9 degrees counts as none, and made 1.1 it is
/// told.
///
/// A knot of `now` is the knot of `was` that is the same number, and no other, however close: an edit
/// keeps each knot of the surface it is made on bit for bit
/// ([`OffsetField::apply`](scx_nurbs_surface::offset_field::OffsetField::apply)), so one that `was`
/// has not is one the edit put in, where `was` runs on smoothly.
///
/// Of the places as sharp as the sharpest, to within 1e-9 radians, the one of least x is named, then
/// of least y, then z: the answer does not depend on the way the surface's directions run.
///
/// Each full knot is read at the Greville abscissa of every control point across it, where that
/// point weighs most, not at the few lines the test takes of a large net: a crease one point makes
/// is read at that point, from both sides of it, each against the same side of `was`. Sampled all
/// the same (owed [`Owed::SurfaceHealth`](scx_num::cert::Owed::SurfaceHealth)): the place is the
/// sharpest of those read, and `None` is no proof that there is no crease.
///
/// A unit of `budget` is paid for each knot looked through, for each comparison of the two normals
/// across a knot (one surface, one place, come to from one side: two evaluations), and for each
/// place as sharp as the sharpest, whose point is read. Each is paid before it is done.
///
/// # Errors
///
/// [`Short::Exhausted`] and [`Short::Stopped`].
pub fn sharpest_crease(
    was: &NurbsSurface<3>,
    now: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CreasePlace>, Short> {
    let mut most = ONE_DEG;
    let mut sharp: Vec<(ParamAxis, f64, f64, f64)> = Vec::new();
    for axis in [ParamAxis::U, ParamAxis::V] {
        stop.check().map_err(|_| Short::Stopped)?;
        let across = other(axis);
        let knots = now.knots(across);
        let looks = now.knots(axis).len() + knots.len();
        budget.charge(looks as u64).map_err(Short::Exhausted)?;
        let (w0, w1) = ends(now, across);
        let p = now.degree(across);
        let inner = knots
            .get(1..knots.len().saturating_sub(1))
            .unwrap_or_default();
        for knot in full_knots(now, axis) {
            // a control point's Greville abscissa is the mean of the knots inside its span
            for own in inner.windows(p) {
                let (Some(&first), Some(&last)) = (own.first(), own.last()) else {
                    continue;
                };
                #[allow(clippy::cast_precision_loss)] // a degree
                let mean = own.iter().sum::<f64>() / p as f64;
                // on a full knot across, that knot itself and not a rounding beside it
                let w = mean.clamp(first, last);
                for (from, inside) in [(Approach::Below, w > w0), (Approach::Above, w < w1)] {
                    if !inside {
                        continue;
                    }
                    let angle = turn_at(now, axis, knot, w, from, budget, stop)?;
                    if angle <= ONE_DEG || angle < most - SAME_TURN {
                        continue;
                    }
                    if angle <= turn_at(was, axis, knot, w, from, budget, stop)? + ONE_DEG {
                        continue;
                    }
                    most = most.max(angle);
                    sharp.push((axis, knot, w, angle));
                }
            }
        }
    }
    sharp.retain(|&(.., angle)| angle >= most - SAME_TURN);
    budget
        .charge(sharp.len() as u64)
        .map_err(Short::Exhausted)?;
    let mut places = Vec::with_capacity(sharp.len());
    for (axis, knot, w, angle) in sharp {
        stop.check().map_err(|_| Short::Stopped)?;
        let from = [Approach::Below; 2];
        places.extend(
            point_at(now, uv_of(axis, knot, w), from).map(|at| CreasePlace {
                axis,
                knot,
                at,
                angle,
            }),
        );
    }
    // each coordinate against the least of those left, never one place against the next
    let coordinates: [fn(Point3) -> f64; 3] = [|p| p.x, |p| p.y, |p| p.z];
    for coordinate in coordinates {
        let least = places
            .iter()
            .map(|c| coordinate(c.at))
            .fold(f64::INFINITY, f64::min);
        places.retain(|c| coordinate(c.at) <= least + SAME_PLACE);
    }
    Ok(places.first().copied())
}

/// The angle between the normals on the two sides of the line `knot` of `axis`, at `w` of the other
/// direction come to from `from`, where test 4 reads `s` creased there; 0 where it does not, as at a
/// knot `s` has not or under one degree. One unit of `budget`.
fn turn_at(
    s: &NurbsSurface<3>,
    axis: ParamAxis,
    knot: f64,
    w: f64,
    from: Approach,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Short> {
    stop.check().map_err(|_| Short::Stopped)?;
    budget.charge(1).map_err(Short::Exhausted)?;
    Ok(
        normals_creased(s, axis, knot, w, from).map_or(0.0, |[a, b]| {
            scx_num::fmath::atan2(a.cross(b).length(), a.dot(b))
        }),
    )
}

/// The mean partial lengths over the pin's 4 x 4 grid (`ApproxDerivativeLengths`).
fn mean_partials(s: &NurbsSurface<3>) -> [f64; 2] {
    const AT: [f64; 4] = [0.15, 0.35, 0.65, 0.85];
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let (mut sum, mut n) = ([0.0, 0.0], 0.0);
    for a in AT {
        for b in AT {
            let uv = [u0 + a * (u1 - u0), v0 + b * (v1 - v0)];
            if let Some([su, sv]) = partials_from(s, uv, [Approach::Below; 2]) {
                sum = [sum[0] + su.length(), sum[1] + sv.length()];
                n += 1.0;
            }
        }
    }
    if n == 0.0 {
        [0.0, 0.0]
    } else {
        [sum[0] / n, sum[1] / n]
    }
}

/// Test 5, `GetSingularities`: the first natural side (`u0`, `v0`, `u1`, `v1`, the pin's
/// order) that is approximately singular (its 5 samples' speed along it times its length
/// and its box within the approximation tolerance) but not singular (speeds within
/// `10 sqrt(EFF_ZERO)` of the surface's size and box within the scaled zero).
pub(super) fn nearly_singular(s: &NurbsSurface<3>) -> Option<Flaw> {
    let mean = mean_partials(s);
    let (u0, u1) = ends(s, ParamAxis::U);
    let (v0, v1) = ends(s, ParamAxis::V);
    let size = [mean[0] * (u1 - u0), mean[1] * (v1 - v0)];
    let deriv_tol = (size[0] * size[0] + size[1] * size[1]).sqrt().max(1.0) * EFF_ZERO_SQRT * 10.0;
    // (constant axis, at its max end): u0, v0, u1, v1
    [
        (ParamAxis::U, false),
        (ParamAxis::V, false),
        (ParamAxis::U, true),
        (ParamAxis::V, true),
    ]
    .into_iter()
    .find(|&(axis, at_max)| {
        let along = other(axis);
        let (c0, c1) = ends(s, axis);
        let c = if at_max { c1 } else { c0 };
        let (a0, a1) = ends(s, along);
        let len = a1 - a0;
        let mut singular = true;
        let mut pts = Vec::with_capacity(SIDE_SAMPLES);
        for j in 0..SIDE_SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let f = j as f64 / (SIDE_SAMPLES - 1) as f64;
            let t = a0 + f * len;
            let uv = uv_of(along, t, c);
            let Some(d) = partials_from(s, uv, [Approach::Below; 2]) else {
                return false;
            };
            let Some(p) = point_at(s, uv, [Approach::Below; 2]) else {
                return false;
            };
            let speed = d.get(index(along)).map_or(0.0, |v| v.length());
            if len * speed > APPROX {
                return false;
            }
            singular &= len * speed <= deriv_tol;
            pts.push(p);
        }
        let Some(b) = Extent3d::hull(pts) else {
            return false;
        };
        if b.max_length() > APPROX {
            return false;
        }
        let size_along = size.get(index(along)).copied().unwrap_or(0.0);
        !(singular && b.max_length() <= EFF_ZERO * (1.0 + size_along))
    })
    .map(|(axis, at_max)| Flaw::NearlySingular { axis, at_max })
}

/// The pieces of `c` over its domain that each have one hull (a NURBS curve's knot spans,
/// [`Curve::hull_breaks`]), each with its interval and the box of its hull grown by the
/// hull's rounding. `None` where the curve has no hull.
fn hulled_pieces(c: &Curve) -> Option<Vec<(Extent1d, Extent3d)>> {
    let Curve::Nurbs(n) = c else {
        return None;
    };
    let d = n.domain();
    let breaks = c.hull_breaks(d.min(), d.max())?;
    breaks
        .windows(2)
        .filter_map(|w| match w {
            [a, b] if a < b => Some((*a, *b)),
            _ => None,
        })
        .map(|(a, b)| {
            let (points, slack) = c.hull_points(a, b)?;
            let hull = Extent3d::hull(points)?.expanded(slack)?;
            Some((Extent1d::new(a, b)?, hull))
        })
        .collect()
}

/// Test 6, the opposite natural sides of an open direction do not partly coincide: for
/// each direction (U then V) not closed, with neither side point sized, the two sides (the
/// iso curves at the direction's ends, exactly) run together over a stretch within the
/// section tolerance, proved ([`Curve::proved_overlap`]), while the sides are not one (that
/// is a closed direction). The pin's coincidence checker's `RangeOfValues`
/// (`global_coincidence_checker` on `create_iso_boundaries`): each side is cut in three
/// while a piece turns a half turn or more ([`Curve::coincidence_pieces`]), and two pieces
/// overlap where the drops of their own ends on each other bound a run along which they
/// are proved together
/// ([`Curve::proved_overlap`]). Two sides that only meet (at a corner, or at both ends,
/// parting between) have no such run, as the pin finds none. Beyond the pin (the
/// coordinator's PF2121 ruling, truth over the pin), sides that coincide over a stretch
/// whose ends are no such drops, as sides that coincide from a shared corner, are found
/// span by span ([`hulled_pieces`]: a run of two NURBS curves that agree ends at an end of
/// a knot span of each) at the length resolution ([`EPS_LEN`]). Not at the section
/// tolerance: sides that part from where they meet lie within it over a stretch that
/// shrinks to the meeting point with the radius, which a span next to it may hold whole
/// (row PF5853: a blend's rails at its two vanishing ends, flagged or not by where the
/// march put its knots). A side that cannot be read as a curve (an unclamped end) is not
/// tested, as before.
pub(super) fn sides_overlap(s: &NurbsSurface<3>) -> Option<Flaw> {
    // the pin's section tolerance of two boundaries of the default zone: their zones summed
    let x_tol = XSECT;
    [ParamAxis::U, ParamAxis::V].into_iter().find_map(|axis| {
        if closes(s, axis, Tol::Within(NET_TOL)) {
            return None;
        }
        let (c0, c1) = ends(s, axis);
        let side = |c: f64| s.iso(axis, c).ok().map(|n| Curve::Nurbs(Arc::new(n)));
        let (first, second) = (side(c0)?, side(c1)?);
        let (p1, p2) = (hulled_pieces(&first)?, hulled_pieces(&second)?);
        let size = |p: &[(Extent1d, Extent3d)]| {
            p.iter()
                .map(|(_, h)| *h)
                .reduce(Extent3d::union)
                .map_or(0.0, |h| h.max_length())
        };
        // the pin's degenerate side (a point) is not compared
        if size(&p1) <= APPROX || size(&p2) <= APPROX {
            return None;
        }
        // the search is bounded by the pieces of each pair (`proved_overlap`'s own cap);
        // the health check takes no budget from its caller
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        // the pin's range (rows PF2121, PF5853): each side cut in three while a piece turns
        // a half turn or more, and two pieces overlap where the drops of their own ends
        // bound a run along which they lie together at the section tolerance
        let bounded = |c: &Curve| match c.domain() {
            ParamDomain::Bounded(d) => Some(d),
            _ => None,
        };
        let (d1, d2) = (bounded(&first)?, bounded(&second)?);
        let (Some(u1), Some(u2)) = (
            first.coincidence_pieces(d1, x_tol),
            second.coincidence_pieces(d2, x_tol),
        ) else {
            // as the pin's, a comparison that fails fails the test
            return Some(Flaw::SidesOverlap { axis });
        };
        let ranged = u1.iter().any(|i1| {
            u2.iter().any(|i2| {
                matches!(
                    first.proved_overlap(i1, &second, i2, x_tol, &mut budget, &stop),
                    Ok(Overlap::Proved(_)) | Err(_)
                )
            })
        });
        if ranged {
            return Some(Flaw::SidesOverlap { axis });
        }
        // beyond the pin (the coordinator's PF2121 ruling, truth over the pin): sides that
        // coincide over a stretch whose ends are no drops of the pieces' ends, as sides that
        // coincide from a shared corner, compared span by span at the length resolution.
        // Not at the section tolerance: sides that only meet (at a corner, or at both ends
        // as a blend's rails at its vanishing ends) part from the meeting point within the
        // tolerance over a stretch that shrinks to it with the radius, and a span next to
        // it may lie wholly in that stretch
        let radius = EPS_LEN * (1.0 + size(&p1).max(size(&p2)));
        let overlaps = p1.iter().any(|(i1, h1)| {
            p2.iter().any(|(i2, h2)| {
                h1.expanded(radius)
                    .and_then(|h| h.intersect(*h2))
                    .is_some()
                    // as the pin's, a comparison that fails fails the test
                    && matches!(
                        first.proved_overlap(i1, &second, i2, radius, &mut budget, &stop),
                        Ok(Overlap::Proved(_)) | Err(_)
                    )
            })
        });
        overlaps.then_some(Flaw::SidesOverlap { axis })
    })
}
