// Written for solidcorex. Apache-2.0.
//! The kernel's curves and surfaces as ISO 10303-42 data, ready for `scx_p21::part42::write`.
//! Public: `scx-iges` writes the same data as IGES entities, so both formats share one mapping.
//!
//! A kind's STEP form states the same points at the same parameter, so a curve keeps its
//! parameter and `EDGE_CURVE.same_sense` is always true. A [`Sense::Reversed`] conic or surface
//! is the same set of points with its frame's z turned over (its y term and its height run the
//! other way): the placement is written with that z, and the face says which way its normal
//! points ([`surface_normal_agrees`]).
//!
//! A rational spline is written with the control points its evaluation reads, which at very
//! little weight are not the ones it was given ([`evaluated`]), and with weights a reader can
//! multiply by ([`lifted`]).

use std::borrow::Cow;

use scx_curve::Curve;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, weights_near_one};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_p21::part42::geom::{
    self as g, BSplineCurve, BSplineSurface, CurveForm, KnotSpec, Logical, Placement, SurfaceForm,
    Vector,
};
use scx_surface::Surface;

use super::error::Unwritable;

pub(crate) fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

pub(crate) fn pt(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The frame's origin with its z axis times `sign` and its x axis: STEP's y is then `z x x`.
fn placement(f: &Frame, sign: f64) -> Placement {
    Placement {
        origin: pt(f.origin()),
        axis: Some(arr(*f.z() * sign)),
        ref_direction: Some(arr(*f.x())),
    }
}

/// Distinct knots with their multiplicities, from a full knot vector.
fn distinct(full: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let (mut knots, mut mults) = (Vec::new(), Vec::new());
    count_knots(full, &mut knots, &mut mults);
    (knots, mults)
}

/// Adds `more` of a full knot vector to its distinct `knots` and their multiplicities.
fn count_knots(more: &[f64], knots: &mut Vec<f64>, mults: &mut Vec<usize>) {
    for &k in more {
        match (knots.last(), mults.last_mut()) {
            (Some(&last), Some(m)) if last == k => *m += 1,
            _ => {
                knots.push(k);
                mults.push(1);
            }
        }
    }
}

/// The finest resolution, in mm, that a file of this mapping states by default: IGES's 1e-6. STEP
/// states the document's zone, 1e-5 by default.
const FINEST_STATED: f64 = 1e-6;

/// The control points `P` of a rational spline as its points are evaluated, or `None` where they
/// are written as they are.
///
/// The kernel keeps `P` and the rounded products `H = w P`, and evaluates from `H`. With little
/// weight a product runs out of digits, and `H / w` is any distance from `P`: 2e-5 mm at a
/// weight of 2^-1060, 0.4 mm at 2^-1074. A file of such a `P` is of another shape than the body,
/// off its own vertices and with another area than it states, so there `H / w` is written (as
/// the pin writes every point): of each coordinate alone, wherever `H` is below the least normal
/// number, or 0, and `H / w` is not `P`. How far off it is does not count: 2^35 mm and 2^-16
/// lose the 2^-16, less than four roundings of the whole and more than a file states.
///
/// An `H` with all its digits is a rounding or so off, and `P` stays. Not where the two are more
/// than four roundings apart, or more than half of [`FINEST_STATED`], which one rounding is from
/// 2^32 mm on: with that at most on each axis the point is within the resolution the file states.
///
/// The limit of this rule: it is not told the file's resolution. A STEP document whose own zone
/// is under [`FINEST_STATED`] can have a point written up to half of that from the evaluated one
/// on each axis, which its zone may not cover.
fn evaluated(points: &[[f64; 3]], weighted: &[[f64; 3]], weights: &[f64]) -> Option<Vec<[f64; 3]>> {
    const ROUNDINGS: f64 = 4.0 * f64::EPSILON;
    let mut moved = false;
    let of = points.iter().zip(weighted).zip(weights);
    let points = of
        .map(|((p, h), w)| {
            let mut p = *p;
            for (p, h) in p.iter_mut().zip(h) {
                let q = h / w;
                let lost = h.abs() < f64::MIN_POSITIVE && q != *p;
                let near = (ROUNDINGS * p.abs()).min(0.5 * FINEST_STATED);
                if lost || (q - *p).abs() > near {
                    *p = q;
                    moved = true;
                }
            }
            p
        })
        .collect();
    moved.then_some(points)
}

/// The weights a rational spline is written with where its own are all so small that a product
/// with a coordinate may lose digits, `None` where they are not: all of them times one power of
/// two, which is exact and moves no point. A reader's own products then keep theirs. As they
/// were, scx's IGES reader refuses the curve, and its STEP reader finds no bound for the face.
fn lifted(weights: &[f64]) -> Option<Vec<f64>> {
    /// 2^-970. A coordinate of 2^-52 mm times this is the least normal number.
    const LIGHT: f64 = f64::from_bits((1023 - 970) << 52);
    /// 2^537, half way up from the least number there is.
    const UP: f64 = f64::from_bits((1023 + 537) << 52);
    if weights.iter().any(|&w| w >= LIGHT) {
        return None;
    }
    let up: Vec<f64> = weights.iter().map(|w| w * UP).collect();
    // `up` itself where the weights are too far apart for one scale near 1.
    let near = weights_near_one(&up).map(Cow::into_owned);
    Some(near.unwrap_or(up))
}

/// The control points and weights a rational spline is written with, where they are not its own
/// ([`evaluated`], [`lifted`]).
fn rewritten(
    points: &[[f64; 3]],
    weighted: &[[f64; 3]],
    weights: &[f64],
) -> Option<(Vec<[f64; 3]>, Vec<f64>)> {
    match (evaluated(points, weighted, weights), lifted(weights)) {
        (None, None) => None,
        (p, w) => Some((
            p.unwrap_or_else(|| points.to_vec()),
            w.unwrap_or_else(|| weights.to_vec()),
        )),
    }
}

/// `n` with the control points and weights it is written with ([`rewritten`]).
fn curve_written(n: &NurbsCurve<3>) -> Result<Cow<'_, NurbsCurve<3>>, Unwritable> {
    let own = n.weighted_points().zip(n.weights());
    let Some((points, weights)) = own.and_then(|(h, w)| rewritten(n.points(), h, w)) else {
        return Ok(Cow::Borrowed(n));
    };
    let n = NurbsCurve::new(n.knot_vector().clone(), points, Some(weights));
    n.map(Cow::Owned).map_err(|_| Unwritable::Curve)
}

/// As [`curve_written`], of a surface.
fn surface_written(n: &NurbsSurface<3>) -> Result<Cow<'_, NurbsSurface<3>>, Unwritable> {
    let net = n.points();
    let own = n.weighted_points().zip(n.weights());
    let new = own.and_then(|(h, w)| rewritten(net.points(), h.points(), w.points()));
    let Some((points, weights)) = new else {
        return Ok(Cow::Borrowed(n));
    };
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| n.knot_vector(axis).clone());
    let (rows, cols) = (net.nrows(), net.ncols());
    let n = Net::new(rows, cols, points)
        .and_then(|p| Ok((p, Net::new(rows, cols, weights)?)))
        .and_then(|(p, w)| NurbsSurface::new(u, v, p, Some(w)));
    n.map(Cow::Owned).map_err(|_| Unwritable::Surface)
}

/// The parameters from `a` to `b` at which [`least`] looks at a line. No line wound evenly some
/// few times round is back at its start at all of them.
fn parts((a, b): (f64, f64)) -> [f64; 3] {
    [0.236, 0.618, 0.854].map(|t| (1.0 - t) * a + t * b)
}

/// How far the line `at`, its parameter in `ends`, goes from its start at least, mm: to the
/// farthest of three points of its own, less what a point is evaluated to on a net whose largest
/// coordinate is `far`. Its control points say nothing of that, for one of little weight may be
/// any distance off the line.
fn least(ends: (f64, f64), far: f64, at: impl Fn(f64) -> Option<[f64; 3]>) -> f64 {
    // Far above the rounding of a point, a convex sum of the control points, at any degree.
    const EVALUATED: f64 = 1e-12;
    let Some(start) = at(ends.0).map(Point3::from) else {
        return 0.0;
    };
    let gone = parts(ends).map(|t| at(t).map_or(0.0, |p| start.distance(Point3::from(p))));
    (gone.into_iter().fold(0.0, f64::max) - EVALUATED * far).max(0.0)
}

/// How far a line of `n` along `axis` goes from its start at most, mm, all of its lines looked
/// at.
///
/// Every weight is positive, so a point of the surface is a mean of the control points. Where
/// the weights are products of one along and one across, as on a polynomial surface, a line's
/// start and its other points give each line of the net the same share, so none is farther from
/// the start than a control point is from the first one of its line of the net. Where a weight
/// is off such a product by a part `e` of it at most, the shares differ by `2 e / (1 - e)` of
/// themselves at most. That moves a mean of the first control points by that part of their
/// spread, and never by more than twice the spread.
fn most(n: &NurbsSurface<3>, axis: ParamAxis) -> f64 {
    let (net, weights) = (n.points(), n.weights());
    let (lines, steps) = match axis {
        ParamAxis::U => (net.ncols(), net.nrows()),
        ParamAxis::V => (net.nrows(), net.ncols()),
    };
    let place = |line: usize, step: usize| match axis {
        ParamAxis::U => (step, line),
        ParamAxis::V => (line, step),
    };
    let point = |line: usize, step: usize| {
        let (i, j) = place(line, step);
        net.get(i, j).map(|&p| Point3::from(p))
    };
    // A weight as a part of the first one of its line.
    let share = |line: usize, step: usize| {
        let Some(w) = weights else { return 1.0 };
        let ((i, j), (k, l)) = (place(line, step), place(line, 0));
        let of = w.get(i, j).zip(w.get(k, l));
        of.map_or(f64::NAN, |(a, b)| a / b)
    };
    let (mut along, mut spread, mut uneven) = (0.0_f64, 0.0_f64, 0.0_f64);
    for line in 0..lines {
        let (Some(first), Some(start)) = (point(0, 0), point(line, 0)) else {
            return f64::INFINITY;
        };
        spread = spread.max(start.distance(first));
        for step in 1..steps {
            let Some(p) = point(line, step) else {
                return f64::INFINITY;
            };
            along = along.max(start.distance(p));
            let e = (share(line, step) / share(0, step) - 1.0).abs();
            // Not a number, two ratios that ran out of range, says nothing either.
            uneven = if e < 0.5 {
                uneven.max(e)
            } else {
                f64::INFINITY
            };
        }
    }
    let moved = if uneven < 0.5 {
        2.0 * uneven / (1.0 - uneven)
    } else {
        2.0
    };
    along + moved * spread
}

/// Whether two ends of a line are one point, by the rule that they are where they are no
/// farther apart than 1e-12 of how far the line goes from its start, and than the zone. Known
/// of the line is only that it goes `least` mm out and at most `most`, and of the ends that they
/// are no farther apart than `within`, where given, and at least `apart`. So `.T.` and `.F.` are
/// written where that proves them, and `.U.` where it does not.
///
/// `.F.` needs the ends farther apart too than a net of the largest coordinate `far` is rounded
/// by: one a kilometre off is carried there to some 1e-10 mm, and ends that near each other may
/// have been one point.
fn one_point([least, most]: [f64; 2], far: f64, within: Option<f64>, apart: f64) -> Logical {
    // The roundings of two points taken through a placement, of the largest coordinate.
    const ROUNDINGS: f64 = 16.0 * f64::EPSILON;
    // Above the roundings of the two lengths and below anything 1e-12 of them tells apart.
    const SLACK: f64 = 1e-9;
    let measure = |length: f64| (1e-12 * length).min(ZONE_DEFAULT);
    if within.is_some_and(|gap| gap <= measure(least * (1.0 - SLACK))) {
        Logical::True
    } else if apart > measure(most * (1.0 + SLACK)).max(ROUNDINGS * far) {
        Logical::False
    } else {
        Logical::Unknown
    }
}

/// The largest coordinate of `points`.
fn largest<'a>(points: impl Iterator<Item = &'a [f64; 3]>) -> f64 {
    points.flatten().fold(0.0, |m, x| m.max(x.abs()))
}

/// `closed_curve` of a spline curve: whether its ends, its first and its last control point where
/// the knots are clamped, are one point ([`one_point`]). It goes no farther from its start than
/// its control points do. Anything else is not known without searching the curve and is written
/// `.U.`.
///
/// `None` where `pay` ends it ([`spline`]).
fn closed_flag(n: &NurbsCurve<3>, pay: &mut dyn FnMut(usize) -> bool) -> Option<Logical> {
    let (Some(&first), Some(&last)) = (n.points().first(), n.points().last()) else {
        return Some(Logical::Unknown);
    };
    if !n.knot_vector().is_clamped() {
        return Some(Logical::Unknown);
    }
    let from = |p: &[f64; 3]| Point3::from(first).distance(Point3::from(*p));
    let (mut far, mut most) = (0.0_f64, 0.0_f64);
    for some in n.points().chunks(BLOCK) {
        pay(some.len()).then_some(())?;
        far = far.max(largest(some.iter()));
        most = some.iter().map(from).fold(most, f64::max);
    }
    let least = least(n.knot_vector().ends(), far, |t| {
        n.point(t, Approach::Above).ok()
    });
    let gap = from(&last);
    Some(one_point([least, most], far, Some(gap), gap))
}

/// How many knots, weights or control points of a spline are gone through at a time.
const BLOCK: usize = 1_024;

/// The STEP form of a spline ([`curve`]). `pay` is told how many knots, weights or control points
/// come next, before they are looked at, and says whether to go on: `None` where it says no.
///
/// They come [`BLOCK`] at a time, but for the points and weights of a rational spline, which are
/// also looked at once whole ([`curve_written`]).
pub(crate) fn spline(
    n: &NurbsCurve<3>,
    pay: &mut dyn FnMut(usize) -> bool,
) -> Option<Result<BSplineCurve, Unwritable>> {
    // The points, the products and the weights, and as many again where they are rewritten.
    if n.weights().is_some() && !pay(6 * n.points().len()) {
        return None;
    }
    let n = match curve_written(n) {
        Ok(n) => n,
        Err(why) => return Some(Err(why)),
    };
    let (mut knots, mut multiplicities) = (Vec::new(), Vec::new());
    for some in n.knots().chunks(BLOCK) {
        pay(some.len()).then_some(())?;
        count_knots(some, &mut knots, &mut multiplicities);
    }
    let mut points = Vec::new();
    for some in n.points().chunks(BLOCK) {
        pay(some.len()).then_some(())?;
        points.extend_from_slice(some);
    }
    let mut weights = n.weights().map(|_| Vec::new());
    if let (Some(all), Some(own)) = (&mut weights, n.weights()) {
        for some in own.chunks(BLOCK) {
            pay(some.len()).then_some(())?;
            all.extend_from_slice(some);
        }
    }
    let closed = closed_flag(&n, pay)?;
    Some(Ok(BSplineCurve {
        degree: n.degree(),
        // A straight segment never crosses itself; any other is not known without a search.
        self_intersect: if n.degree() == 1 && points.len() == 2 {
            Logical::False
        } else {
            Logical::Unknown
        },
        weights,
        points,
        knots,
        multiplicities,
        form: CurveForm::Unspecified,
        closed,
        knot_spec: KnotSpec::Unspecified,
    }))
}

/// `[u_closed, v_closed]` of a surface, by [`closed_flag`]'s measure of its lines in that
/// direction, the longest of them (the pin's `BSplineSurface::closure`, which takes the model's
/// tolerance). The two ends are no farther apart than [`NurbsSurface::cut_gap`]'s bound, and as
/// far as a corner of the net, clamped both ways a point of the surface, is from the corner
/// across.
fn closed_flags(n: &NurbsSurface<3>) -> [Logical; 2] {
    let net = n.points();
    let (row, col) = (net.nrows().saturating_sub(1), net.ncols().saturating_sub(1));
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| n.knot_vector(axis));
    let clamped = u.is_clamped() && v.is_clamped();
    let far = largest(net.rows().flatten());
    let at = |s: f64, t: f64| n.point([s, t], [Approach::Above; 2]).ok();
    let longest = |lines: [f64; 3]| lines.into_iter().fold(0.0, f64::max);
    let along_u = longest(parts(v.ends()).map(|t| least(u.ends(), far, |s| at(s, t))));
    let along_v = longest(parts(u.ends()).map(|s| least(v.ends(), far, |t| at(s, t))));
    [
        (
            ParamAxis::U,
            along_u,
            [[(0, 0), (row, 0)], [(0, col), (row, col)]],
        ),
        (
            ParamAxis::V,
            along_v,
            [[(0, 0), (0, col)], [(row, 0), (row, col)]],
        ),
    ]
    .map(|(axis, least, across)| {
        let gap = |[(i, j), (k, l)]: [(usize, usize); 2]| {
            let corners = net.get(i, j).zip(net.get(k, l));
            corners.map_or(0.0, |(&a, &b)| Point3::from(a).distance(Point3::from(b)))
        };
        let apart = if clamped {
            across.map(gap).into_iter().fold(0.0, f64::max)
        } else {
            0.0
        };
        one_point([least, most(n, axis)], far, n.cut_gap(axis), apart)
    })
}

/// The STEP curve of an edge's curve, over the same parameter.
pub fn curve(c: &Curve) -> Result<g::Curve, Unwritable> {
    Ok(match c {
        Curve::Line(l) => {
            let d = l.direction();
            let n = d.length();
            g::Curve::Line {
                origin: pt(l.origin()),
                vector: Vector {
                    orientation: arr(d / n),
                    magnitude: n,
                    scale: [1.0; 3],
                },
            }
        }
        Curve::Circle(k) => g::Curve::Circle {
            position: placement(k.frame(), k.sense().sign()),
            radius: k.radius().mm(),
        },
        Curve::Ellipse(k) => {
            let (a, b) = (k.semi_x().mm(), k.semi_y().mm());
            let mut position = placement(k.frame(), k.sense().sign());
            if a >= b {
                g::Curve::Ellipse {
                    position,
                    semi_axis_1: a,
                    semi_axis_2: b,
                }
            } else {
                // `o + a cos t x + b sin t y'` (`y'` the written axis `z' x x`) is
                // `o + b cos s y' + a sin s (-x)` at `s = t - pi/2`: the major axis along `y'`,
                // the same curve in the same direction, so `semi_axis_1 >= semi_axis_2` as readers
                // that take the longer axis first need (the pin turns it the same way).
                let z = *k.frame().z() * k.sense().sign();
                position.ref_direction = Some(arr(z.cross(*k.frame().x())));
                g::Curve::Ellipse {
                    position,
                    semi_axis_1: b,
                    semi_axis_2: a,
                }
            }
        }
        Curve::Parabola(k) => g::Curve::Parabola {
            position: placement(k.frame(), k.sense().sign()),
            focal_dist: k.focal().mm(),
        },
        Curve::Hyperbola(k) => g::Curve::Hyperbola {
            position: placement(k.frame(), k.sense().sign()),
            semi_axis: k.semi_x().mm(),
            semi_imag_axis: k.semi_y().mm(),
        },
        Curve::Nurbs(n) => {
            // Nothing ends it here.
            let made = spline(n, &mut |_| true).unwrap_or(Err(Unwritable::Curve));
            g::Curve::BSpline(Box::new(made?))
        }
        _ => return Err(Unwritable::Curve),
    })
}

/// The STEP surface of a face's surface, the geometric set of points (the face's `same_sense`
/// carries the normal, [`surface_normal_agrees`]). A cone that narrows along its axis is the
/// cone that widens along the opposite axis, which STEP's positive semi-angle needs.
pub fn surface(s: &Surface) -> Result<g::Surface, Unwritable> {
    Ok(match s {
        Surface::Plane(p) => g::Surface::Plane {
            position: placement(p.frame(), 1.0),
        },
        Surface::Cylinder(c) => g::Surface::Cylinder {
            position: placement(c.frame(), 1.0),
            radius: c.radius().mm(),
        },
        Surface::Sphere(c) => g::Surface::Sphere {
            position: placement(c.frame(), 1.0),
            radius: c.radius().mm(),
        },
        // A horn torus (equal radii) is the degenerate torus's outer part; the plain
        // `TOROIDAL_SURFACE` is a ring torus only, which a reader refuses at `minor >= major`.
        Surface::Torus(c) if c.pole().is_some() => g::Surface::DegenerateTorus {
            position: placement(c.frame(), 1.0),
            major_radius: c.major().mm(),
            minor_radius: c.minor().mm(),
            select_outer: true,
        },
        Surface::Torus(c) => g::Surface::Torus {
            position: placement(c.frame(), 1.0),
            major_radius: c.major().mm(),
            minor_radius: c.minor().mm(),
        },
        Surface::Cone(c) => {
            // The radius at height `h` along the frame's z is `r + k s h`, `s` the sense.
            let slope = c.half_angle() * c.sense().sign();
            g::Surface::Cone {
                position: placement(c.frame(), if slope < 0.0 { -1.0 } else { 1.0 }),
                radius: c.radius().mm(),
                semi_angle: slope.abs(),
            }
        }
        Surface::Nurbs(n) => {
            let n = &*surface_written(n)?;
            let net = n.points();
            let (ud, vd) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
            let (uk, um) = distinct(n.knots(ParamAxis::U));
            let (vk, vm) = distinct(n.knots(ParamAxis::V));
            let [u_closed, v_closed] = closed_flags(n);
            g::Surface::BSpline(Box::new(BSplineSurface {
                u_degree: ud,
                v_degree: vd,
                points: net.rows().map(<[_]>::to_vec).collect(),
                weights: n.weights().map(|w| w.rows().map(<[_]>::to_vec).collect()),
                u_knots: uk,
                u_multiplicities: um,
                v_knots: vk,
                v_multiplicities: vm,
                form: SurfaceForm::Unspecified,
                u_closed,
                v_closed,
                self_intersect: Logical::Unknown,
                knot_spec: KnotSpec::Unspecified,
            }))
        }
        _ => return Err(Unwritable::Surface),
    })
}

/// Whether the face's natural normal is the written STEP surface's own normal
/// (`∂S/∂u × ∂S/∂v` of STEP's parameters). A plane and a B-spline surface have the same
/// normal in both; every other kind's STEP normal points away from its axis, which is the
/// natural normal of a [`Sense::Forward`] surface only.
pub fn surface_normal_agrees(s: &Surface) -> bool {
    match s {
        Surface::Cylinder(c) => c.sense() == Sense::Forward,
        Surface::Sphere(c) => c.sense() == Sense::Forward,
        Surface::Torus(c) => c.sense() == Sense::Forward,
        Surface::Cone(c) => c.sense() == Sense::Forward,
        _ => true,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_p21::exchange::Header;
    use scx_p21::part42::read::Reader;
    use scx_p21::units::Units;
    use scx_p21::{Exchange, Writer, part42::write as p42};

    use super::*;

    const MM: Units = Units { len: 1.0, ang: 1.0 };

    fn through(write: impl FnOnce(&mut Writer) -> u64) -> (Exchange, u64) {
        let mut w = Writer::new();
        let id = write(&mut w);
        (Exchange::new(Header::default(), w.finish(None)), id)
    }

    /// The control points written are the given ones wherever a product with the weight keeps its
    /// digits, and the evaluated ones where it lost them.
    #[test]
    fn control_points_are_written_as_given_until_the_weight_loses_them() {
        let of = |points: &[[f64; 3]], w: f64| {
            let h: Vec<[f64; 3]> = points.iter().map(|p| p.map(|x| x * w)).collect();
            evaluated(points, &h, &vec![w; points.len()])
        };
        for size in [1e-9, 1.0, 1e9] {
            let points = [[0.1, 0.2, 0.3], [-0.7, 1.1, 1e-17]].map(|p| p.map(|x| x * size));
            for w in [1e-280, 1e-3, 0.7, 1.0 / 3.0, 3.0, 1e150] {
                assert_eq!(of(&points, w), None, "{size} {w}");
            }
        }
        // 2^-1060 keeps a coordinate to 2^-14 mm, 2^-1074 to 1 mm.
        let (light, least) = (f64::from_bits(1 << 14), f64::from_bits(1));
        assert_eq!(of(&[[5.0, 0.0, 0.25]], light), None);
        let lost = [[5.0, 0.0, 2e-5], [0.0, 1.0, 0.25]];
        let kept = [[5.0, 0.0, 0.0], [0.0, 1.0, 0.25]];
        assert_eq!(of(&lost, light), Some(kept.to_vec()));
        let near = of(&[[5.0, 0.4, 0.6]], least);
        assert_eq!(near, Some(vec![[5.0, 0.0, 1.0]]));
        // Less than four roundings of the coordinate itself (t2, 1305P).
        let far = f64::from_bits((1023 + 35) << 52);
        let own = of(&[[far + 1.0 / 65536.0, 0.0, 0.0]], light);
        assert_eq!(own, Some(vec![[far, 0.0, 0.0]]));
    }

    /// From 2^32 mm on one rounding is more than half of what IGES states, at any weight: the
    /// points written are the evaluated ones to that half on each axis (t2, 1307Q).
    #[test]
    fn far_control_points_are_written_within_the_finest_resolution_stated() {
        let mut moved = 0;
        for power in 30..45 {
            let far = f64::from_bits((1023 + power) << 52);
            for k in 1..200 {
                let x = far * (1.0 + 1e-3 * f64::from(k));
                let w = 0.9;
                let p = [x, -x, 1.0];
                let h = p.map(|x| x * w);
                let written = evaluated(&[p], &[h], &[w]);
                let of = written.as_ref().map_or(p, |v| v[0]);
                for (x, h) in of.iter().zip(h) {
                    assert!((x - h / w).abs() <= 0.5 * FINEST_STATED, "{power} {k}");
                }
                moved += usize::from(written.is_some());
                assert!(power >= 32 || written.is_none(), "{power} {k}");
            }
        }
        assert!(moved > 0);
    }

    /// What a coordinate lost is found beside one of any size, on each axis, in a curve and in a
    /// surface: next to 2^35 mm, 3e-5 mm is less than four roundings (t2, 1304E). The products with 2^35 and 2^35 + 5 are exact.
    #[test]
    fn a_far_coordinate_hides_no_loss_in_another() {
        let light = f64::from_bits(1 << 14);
        let far = f64::from_bits((1023 + 35) << 52);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        for height in [2e-5, -3e-5] {
            for (along, up) in [(0, 2), (1, 0), (2, 1), (0, 1), (1, 2), (2, 0)] {
                let across = 3 - along - up;
                let point = |x: f64, y: f64, z: f64| {
                    let mut p = [0.0; 3];
                    (p[along], p[across], p[up]) = (x, y, z);
                    p
                };
                let ends = |z: f64| vec![point(far, 0.0, z), point(far + 5.0, 0.0, z)];
                let n = NurbsCurve::new(knots(), ends(height), Some(vec![light; 2])).unwrap();
                assert_eq!(n.point(1.0, Approach::Below).unwrap(), ends(0.0)[1]);
                let c = curve(&Curve::Nurbs(Arc::new(n))).unwrap();
                let g::Curve::BSpline(b) = &c else {
                    panic!("{c:?}")
                };
                assert_eq!(b.points, ends(0.0), "{height} {along} {up}");
                assert_eq!(b.weights, Some(vec![1.0; 2]));

                let net = |z: f64| {
                    let row = |x: f64| [point(x, 0.0, 0.0), point(x, 10.0, z)];
                    [row(far), row(far + 5.0)].concat()
                };
                let points = Net::new(2, 2, net(height)).unwrap();
                let weights = Net::new(2, 2, vec![light; 4]).unwrap();
                let n = NurbsSurface::new(knots(), knots(), points, Some(weights)).unwrap();
                let written = surface(&Surface::Nurbs(Arc::new(n))).unwrap();
                let g::Surface::BSpline(b) = &written else {
                    panic!("{written:?}")
                };
                assert_eq!(b.points.concat(), net(0.0), "{height} {along} {up}");
            }
        }
    }

    /// Weights a product loses digits with are written times a power of two, each its own part of
    /// the others still; common ones, and any beside a common one, as they are.
    #[test]
    fn weights_are_written_as_given_until_products_with_them_lose_digits() {
        for w in [&[1.0, 0.7][..], &[1e-290], &[1e300, 1e-300], &[5e-324, 1.0]] {
            assert_eq!(lifted(w), None, "{w:?}");
        }
        let bits = |b: u64| f64::from_bits(b);
        assert_eq!(lifted(&[bits(1), bits(3)]), Some(vec![0.5, 1.5]));
        assert_eq!(lifted(&[bits(1 << 14); 2]), Some(vec![1.0; 2]));
        let near = lifted(&[1e-300, 3e-300]).unwrap();
        assert!((1.0..2.0).contains(&near[1]), "{near:?}");
        assert_eq!(near[1] / near[0], 3e-300 / 1e-300);
    }

    /// A rational NURBS curve is written as the file's B-spline and read back with its
    /// degree, points, weights and knots bit for bit.
    #[test]
    fn a_nurbs_curve_is_written_as_the_b_spline_it_is() {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 2.0, 1.0],
            [3.0, 0.0, 1.0],
        ];
        let weights = vec![1.0, 2.0, 1.0, 3.0];
        let c = NurbsCurve::new(kv, pts.clone(), Some(weights.clone())).unwrap();
        let written = curve(&Curve::Nurbs(Arc::new(c))).unwrap();
        let (ex, id) = through(|w| p42::curve(w, &written).unwrap());
        let read = Reader::new(&ex, MM).curve(id).unwrap();
        let g::Curve::BSpline(b) = &*read else {
            panic!("{read:?}")
        };
        assert_eq!(b.degree, 2);
        assert_eq!(b.points, pts);
        assert_eq!(b.weights.as_deref(), Some(&weights[..]));
        assert_eq!(b.knots, vec![0.0, 1.0, 2.0]);
        assert_eq!(b.multiplicities, vec![3, 1, 3]);
        // Clamped, starting and ending at different points: not closed.
        assert_eq!(b.closed, Logical::False);
    }

    /// A profile `(radius, height, weight)` of one Bézier piece turned about z, the angle first or
    /// (`swapped`) second.
    fn turned(profile: &[[f64; 3]], swapped: bool) -> NurbsSurface<3> {
        const HALF: f64 = core::f64::consts::FRAC_1_SQRT_2;
        let around: [[f64; 2]; 9] = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [-1.0, -1.0],
            [0.0, -1.0],
            [1.0, -1.0],
            [1.0, 0.0],
        ];
        let round = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let round = KnotVector::new(2, round).unwrap();
        let up = [vec![0.0; profile.len()], vec![1.0; profile.len()]].concat();
        let up = KnotVector::new(profile.len() - 1, up).unwrap();
        let point = |i: usize, j: usize| {
            let ([x, y], [r, z, w]) = (around[i], profile[j]);
            ([r * x, r * y, z], w * if i % 2 == 1 { HALF } else { 1.0 })
        };
        let (n, m) = (around.len(), profile.len());
        let (rows, cols) = if swapped { (m, n) } else { (n, m) };
        let (points, weights) = (0..rows * cols)
            .map(|k| (k / cols, k % cols))
            .map(|(i, j)| if swapped { point(j, i) } else { point(i, j) })
            .unzip();
        let (u, v) = if swapped { (up, round) } else { (round, up) };
        let (points, weights) = (
            Net::new(rows, cols, points).unwrap(),
            Net::new(rows, cols, weights).unwrap(),
        );
        NurbsSurface::new(u, v, points, Some(weights)).unwrap()
    }

    /// A spline surface says where it is closed (the pin's
    /// `exported_spline_surfaces_say_where_they_are_closed`, #34070): a band and a cone round
    /// their axis alone, a ring round it and a lens from the axis out and back both ways, an open
    /// patch nowhere; one whose knots are not clamped does not say.
    #[test]
    fn a_spline_surface_is_written_closed_where_its_ends_meet() {
        use Logical::{False as Open, True as Closed, Unknown};

        let flags = |n: NurbsSurface<3>| {
            let written = surface(&Surface::Nurbs(Arc::new(n))).unwrap();
            let (ex, id) = through(|w| p42::surface(w, &written).unwrap());
            let read = Reader::new(&ex, MM).surface(id).unwrap();
            let g::Surface::BSpline(b) = &*read else {
                panic!("{read:?}")
            };
            [b.u_closed, b.v_closed]
        };
        let band = [[3.0, 0.0, 1.0], [3.0, 5.0, 1.0]];
        assert_eq!(flags(turned(&band, false)), [Closed, Open]);
        assert_eq!(flags(turned(&band, true)), [Open, Closed]);
        let cone = [[0.0, 5.0, 1.0], [3.0, 0.0, 1.0]];
        assert_eq!(flags(turned(&cone, false)), [Closed, Open]);
        let lens = [[0.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 1.0]];
        assert_eq!(flags(turned(&lens, false)), [Closed, Closed]);
        let ring = [
            [4.0, 0.0, 1.0],
            [6.0, 0.0, 1.0],
            [6.0, 3.0, 1.0],
            [4.0, 0.0, 1.0],
        ];
        assert_eq!(flags(turned(&ring, false)), [Closed, Closed]);
        let ruled = |u: KnotVector, rim: &[[f64; 2]]| {
            let points = rim
                .iter()
                .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
                .collect();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, Net::new(rim.len(), 2, points).unwrap(), None).unwrap()
        };
        let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        assert_eq!(flags(ruled(line, &[[0.0, 0.0], [1.0, 0.0]])), [Open, Open]);
        let uniform = KnotVector::new(3, (0..=10).map(f64::from).collect()).unwrap();
        let square = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
        let wrapped: Vec<[f64; 2]> = square.iter().chain(&square[..3]).copied().collect();
        assert_eq!(flags(ruled(uniform, &wrapped)), [Unknown, Unknown]);
    }

    /// The knots of one Bézier piece of `n` control points.
    fn one_piece(n: usize) -> KnotVector {
        KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap()
    }

    /// The flag of the rational curve on `knots` with these poles `(x, y, weight)`.
    fn curve_flag(knots: &KnotVector, poles: &[[f64; 3]]) -> Logical {
        let points = poles.iter().map(|&[x, y, _]| [x, y, 0.0]).collect();
        let weights = poles.iter().map(|&[.., w]| w).collect();
        let c = NurbsCurve::new(knots.clone(), points, Some(weights)).unwrap();
        let g::Curve::BSpline(b) = curve(&Curve::Nurbs(Arc::new(c))).unwrap() else {
            panic!("not a spline")
        };
        b.closed
    }

    /// The flags of the wall `height` mm high on that curve, the curve along u and along v: the
    /// curve's own first.
    fn wall_flags(knots: &KnotVector, poles: &[[f64; 3]], height: f64) -> [[Logical; 2]; 2] {
        let (n, m) = (poles.len(), 2);
        [false, true].map(|swapped| {
            let (rows, cols) = if swapped { (m, n) } else { (n, m) };
            let (points, weights) = (0..rows * cols)
                .map(|k| (k / cols, k % cols))
                .map(|(i, j)| if swapped { (j, i) } else { (i, j) })
                .map(|(i, j)| {
                    let [x, y, w] = poles[i];
                    ([x, y, if j == 0 { 0.0 } else { height }], w)
                })
                .unzip();
            let points = Net::new(rows, cols, points).unwrap();
            let weights = Net::new(rows, cols, weights).unwrap();
            let (along, up) = (knots.clone(), one_piece(m));
            let (u, v) = if swapped { (up, along) } else { (along, up) };
            let s = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
            let g::Surface::BSpline(b) = surface(&Surface::Nurbs(Arc::new(s))).unwrap() else {
                panic!("not a spline")
            };
            if swapped {
                [b.v_closed, b.u_closed]
            } else {
                [b.u_closed, b.v_closed]
            }
        })
    }

    /// A control point far off with next to no weight makes the net large and the spline not: a
    /// curve of a few millimetres with a pole at 1e12 mm of weight 1e-12 is open for ends 0.25 mm
    /// apart and closed for ends that meet, and so is a wall on it in either direction, which is
    /// open across for a height of 0.25 mm.
    #[test]
    fn a_far_pole_of_little_weight_does_not_close_a_spline() {
        use Logical::{False as Open, True as Closed};

        let far = |end: [f64; 2]| {
            let light = 1e-12;
            [
                [0.0, 0.0, 1.0],
                [1e12, 0.0, light],
                [0.0, 1e12, light],
                [end[0], end[1], 1.0],
            ]
        };
        for (end, want) in [
            ([1.0, 1.0], Open),
            ([0.25, 0.0], Open),
            ([0.0, 0.25], Open),
            ([0.0, 0.0], Closed),
        ] {
            assert_eq!(curve_flag(&one_piece(4), &far(end)), want, "{end:?}");
            let wall = wall_flags(&one_piece(4), &far(end), 0.25);
            assert_eq!(wall, [[want, Open]; 2], "{end:?}");
        }
    }

    /// Each direction is measured by its own lines and by no more than the zone: a strip 1e6 mm
    /// long is not closed across for being 1e-7 mm wide, and a curve that goes 1e9 mm out and
    /// back to 1e-4 mm from its start is not closed.
    #[test]
    fn a_long_spline_is_not_closed_by_its_length() {
        use Logical::{False as Open, True as Closed};

        let strip = [[0.0, 0.0, 1.0], [1e6, 0.0, 1.0]];
        assert_eq!(wall_flags(&one_piece(2), &strip, 1e-7), [[Open; 2]; 2]);
        let loops = |gap: f64| {
            [
                [0.0, 0.0, 1.0],
                [1e9, 0.0, 1.0],
                [0.0, 1e9, 1.0],
                [gap, 0.0, 1.0],
            ]
        };
        assert_eq!(curve_flag(&one_piece(4), &loops(1e-4)), Open);
        assert_eq!(wall_flags(&one_piece(4), &loops(1e-4), 1.0), [[Open; 2]; 2]);
        assert_eq!(curve_flag(&one_piece(4), &loops(0.0)), Closed);
        assert_eq!(
            wall_flags(&one_piece(4), &loops(0.0), 1.0),
            [[Closed, Open]; 2]
        );
    }

    /// A line that goes far out and back between the points looked at may be longer than they
    /// say, so its ends are not called apart by them: a polyline with a spike of 1e9 mm between
    /// two knots 0.02 of its range apart, its ends 5e-6 mm from each other, does not say whether
    /// it is closed. Without a spike, or with ends farther apart than the zone, it is open.
    #[test]
    fn a_spike_between_the_points_looked_at_leaves_a_spline_unknown() {
        use Logical::{False as Open, True as Closed, Unknown};

        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.4, 0.41, 0.42, 1.0, 1.0]).unwrap();
        for (spike, gap, want) in [
            (1e9, 5e-6, Unknown),
            (1e9, 2e-5, Open),
            (1e9, 0.0, Closed),
            (1.0, 5e-6, Open),
            (0.0, 5e-6, Open),
        ] {
            let poles = [0.0, 0.0, spike, 0.0, gap].map(|x| [x, 0.0, 1.0]);
            let what = format!("a spike of {spike} mm, ends {gap} mm apart");
            assert_eq!(curve_flag(&knots, &poles), want, "{what}");
            assert_eq!(wall_flags(&knots, &poles, 1.0), [[want, Open]; 2], "{what}");
        }
    }

    /// No line of a surface goes farther from its start than [`most`] says, nor less far than
    /// [`least`]: nets of 3 by 4 points with weights that are products of one along and one
    /// across, with weights near such products, and with weights a thousand times apart.
    #[test]
    fn a_line_goes_as_far_as_its_two_bounds_say() {
        // Numbers from 0 to 1, the same ones on every run.
        let mut state = 7_u64;
        let mut some = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 40) as f64 / f64::from(1_u32 << 24)
        };
        for round in 0..60 {
            let (rows, cols) = (3, 4);
            let along: Vec<f64> = (0..rows).map(|_| 0.1 + some()).collect();
            let across: Vec<f64> = (0..cols).map(|_| 0.1 + some()).collect();
            let weights = (0..rows * cols).map(|k| match round % 3 {
                0 => along[k / cols] * across[k % cols],
                1 => along[k / cols] * across[k % cols] * (0.9 + 0.2 * some()),
                _ => 0.001 + some() * some() * some(),
            });
            let weights = Net::new(rows, cols, weights.collect()).unwrap();
            // Long across and short along, so that a share that moves shows.
            let points = (0..rows * cols).map(|k| [some(), 50.0 * (k % cols) as f64, some()]);
            let points = Net::new(rows, cols, points.collect()).unwrap();
            let s = NurbsSurface::new(one_piece(rows), one_piece(cols), points, Some(weights));
            let s = s.unwrap();
            let at = |u: f64, v: f64| s.point([u, v], [Approach::Above; 2]).unwrap();
            for axis in [ParamAxis::U, ParamAxis::V] {
                let line = |c: f64, t: f64| match axis {
                    ParamAxis::U => at(t, c),
                    ParamAxis::V => at(c, t),
                };
                let steps = || (0..=40).map(|k| f64::from(k) / 40.0);
                let gone = |c: f64| {
                    let start = Point3::from(line(c, 0.0));
                    let gone = steps().map(|t| start.distance(Point3::from(line(c, t))));
                    gone.fold(0.0, f64::max)
                };
                let bound = most(&s, axis);
                for c in steps() {
                    let seen = gone(c);
                    assert!(
                        seen <= bound,
                        "{round}, {axis:?} at {c}: {seen} past {bound}"
                    );
                    let low = least((0.0, 1.0), 200.0, |t| Some(line(c, t)));
                    assert!(
                        low <= seen * 1.01,
                        "{round}, {axis:?} at {c}: {low} past {seen}"
                    );
                }
            }
        }
    }

    /// Where a spline lies says nothing of its ends: a strip round a square and its rim, the end
    /// `gap` mm short of the start, are open for a gap of 1e-6 mm at the origin and three
    /// kilometres off. They are closed for none, or for one that is a rounding of their own size,
    /// and do not say where it is a rounding of so large a coordinate.
    #[test]
    fn a_spline_far_from_the_origin_is_closed_only_where_its_ends_meet() {
        use Logical::{False as Open, True as Closed, Unknown};

        let turn = vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
        let turn = KnotVector::new(1, turn).unwrap();
        let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // One unit in the last place of 3e6.
        let rounding = 3e6_f64.next_up() - 3e6;
        for (off, gap, want) in [
            (0.0, 0.0, Closed),
            (0.0, 1e-15, Closed),
            (0.0, 1e-6, Open),
            (0.0, rounding, Open),
            (3e6, 0.0, Closed),
            (3e6, 1e-6, Open),
            (3e6, rounding, Unknown),
            (-3e6, 1e-6, Open),
        ] {
            let what = format!("{gap} mm at {off} mm");
            let ring = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [gap, 0.0]];
            let ring = ring.map(|[x, y]| [off + x, off + y]);
            assert_eq!(ring[4][0] - ring[0][0] > 0.0, gap > 0.0, "{what}");
            let rim: Vec<[f64; 3]> = ring.iter().map(|&[x, y]| [x, y, off]).collect();
            let rim = NurbsCurve::new(turn.clone(), rim, None).unwrap();
            let g::Curve::BSpline(rim) = curve(&Curve::Nurbs(Arc::new(rim))).unwrap() else {
                panic!("not a spline")
            };
            assert_eq!(rim.closed, want, "{what}");
            let strip = ring
                .iter()
                .flat_map(|&[x, y]| [0.0, 5.0].map(|z| [x, y, off + z]));
            let strip = Net::new(5, 2, strip.collect()).unwrap();
            let strip = NurbsSurface::new(turn.clone(), up.clone(), strip, None).unwrap();
            let g::Surface::BSpline(strip) = surface(&Surface::Nurbs(Arc::new(strip))).unwrap()
            else {
                panic!("not a spline")
            };
            assert_eq!([strip.u_closed, strip.v_closed], [want, Open], "{what}");
        }
    }

    /// An ellipse whose semi-axis along the frame's y is the longer is written with the longer
    /// first (the major axis as the reference direction), on the same curve in the same
    /// direction: written parameter `s` is the curve's `t = s + pi / 2`.
    #[test]
    fn a_tall_ellipse_is_written_major_axis_first_on_the_same_curve() {
        use scx_curve::Ellipse;
        use scx_num::fmath;
        use scx_num::frame::Sense;
        use scx_num::units::Length;

        for sense in [Sense::Forward, Sense::Reversed] {
            let frame = Frame::new(
                Point3::new(1.0, 2.0, 3.0),
                Vec3::new(0.0, 1.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let e = Ellipse::new(frame, Length::from_mm(1.0), Length::from_mm(3.0), sense).unwrap();
            let g::Curve::Ellipse {
                position,
                semi_axis_1,
                semi_axis_2,
            } = curve(&Curve::Ellipse(e)).unwrap()
            else {
                panic!("not an ellipse")
            };
            assert_eq!((semi_axis_1, semi_axis_2), (3.0, 1.0));
            let (o, z, x) = (
                position.origin,
                position.axis.unwrap(),
                position.ref_direction.unwrap(),
            );
            let y = [
                z[1] * x[2] - z[2] * x[1],
                z[2] * x[0] - z[0] * x[2],
                z[0] * x[1] - z[1] * x[0],
            ];
            for s in [0.0, 0.7, 2.0, 4.1] {
                let (c, sn) = (fmath::cos(s), fmath::sin(s));
                let written: Vec<f64> = (0..3)
                    .map(|i| o[i] + semi_axis_1 * c * x[i] + semi_axis_2 * sn * y[i])
                    .collect();
                let q = Curve::Ellipse(e).point(s + core::f64::consts::FRAC_PI_2);
                let own = [q.x, q.y, q.z];
                for i in 0..3 {
                    assert!(
                        (written[i] - own[i]).abs() < 1e-12,
                        "{sense:?} {s}: {written:?} {own:?}"
                    );
                }
            }
        }
    }

    /// A NURBS surface likewise, its net in rows along u.
    #[test]
    fn a_nurbs_surface_is_written_as_the_b_spline_it_is() {
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let pts: Vec<[f64; 3]> = (0..6)
            .map(|k| [f64::from(k / 3), f64::from(k % 3), f64::from(k)])
            .collect();
        let n = NurbsSurface::new(ku, kv, Net::new(2, 3, pts.clone()).unwrap(), None).unwrap();
        let written = surface(&Surface::Nurbs(Arc::new(n))).unwrap();
        let (ex, id) = through(|w| p42::surface(w, &written).unwrap());
        let read = Reader::new(&ex, MM).surface(id).unwrap();
        let g::Surface::BSpline(b) = &*read else {
            panic!("{read:?}")
        };
        assert_eq!((b.u_degree, b.v_degree), (1, 1));
        assert_eq!(b.points.len(), 2);
        assert_eq!(b.points[1][2], pts[5]);
        assert_eq!(b.v_knots, vec![0.0, 1.0, 2.0]);
        assert_eq!(b.v_multiplicities, vec![2, 1, 2]);
    }
}
