// Written for solidcorex. Apache-2.0.
//! A NURBS curve against a NURBS surface through [`intersect_curve`] (research 80 BO23g):
//! the curve's Bézier pieces against the surface's Bézier patches, judged against closed
//! forms and invariants:
//! - NURBS lines (one span and several) through the exact rational sphere meet it twice, each
//!   at `|p - c| = r` and at the `t` the quadratic gives, the same bits under any budget that
//!   lets the search finish, and the same places as the analytic line's;
//! - the exact rational circle crossing the rational sphere gives its two closed-form points;
//! - a NURBS line tangent to the rational cylinder gives one tangent at the touching point;
//! - a NURBS line along a ruling of a bilinear patch is one overlap, clipped by the patch;
//! - a cubic spline across a biquadratic plane crosses it at each root of its height, across
//!   the knots of both;
//! - a parabola touching a wall's bottom edge line in the plane of that edge touches it once;
//!   a cubic crossing the edge line there at an inflection is not read as a touch (PF2048);
//! - a cubic flat on an analytic plane over one span is one overlap there, knot to knot;
//! - a cubic that dips past the plane after its flat span and crosses back keeps the crossing;
//! - a segment held at degree 1 or 2 along a straight side of a twisted wall of either degree,
//!   or along a part of it, is one overlap, never cut to pieces;
//! - two chords of a cone's narrow end meet it at their ends and nowhere else, and the search
//!   for a line ending on that end comes to an end (PF10217);
//! - the budget and the stop end the search with their errors.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cone, Contact, CurveSurfaceHit, Cylinder, Plane, Sphere, Surface, SurfaceError,
    intersect_curve, intersect_curve_ranged,
};

const TOL: f64 = 1e-6;

fn zone() -> Resolution {
    Resolution::new(Length::from_mm(TOL)).unwrap()
}

fn bounds(s: &Surface, v_far: f64) -> Extent2d {
    let side = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        _ => (-v_far, v_far),
    };
    let d = s.domain();
    let (u, v) = (side(d.u), side(d.v));
    Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
}

/// The exact rational sphere of radius `r` about `c`, over its whole domain.
fn sphere(c: Point3, r: f64) -> (Surface, Extent2d) {
    let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let s: Surface = Sphere::new(f, Length::from_mm(r), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&s, 0.0);
    (Surface::from(s.to_nurbs(&se).unwrap()), se)
}

fn nurbs(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Curve {
    let k = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, w).unwrap()))
}

/// The segment from `a` to `b` as a NURBS curve of degree 1 over `spans` equal spans on
/// `[0, 1]`: affine in its parameter, `a + t (b - a)`.
fn nurbs_segment(a: [f64; 3], b: [f64; 3], spans: usize) -> Curve {
    let at = |t: f64| [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]));
    let mut knots = vec![0.0];
    knots.extend((0..=spans).map(|i| i as f64 / spans as f64));
    knots.push(1.0);
    let points = (0..=spans).map(|i| at(i as f64 / spans as f64)).collect();
    nurbs(1, knots, points, None)
}

fn domain(c: &Curve) -> Extent1d {
    let Curve::Nurbs(n) = c else { panic!() };
    n.domain()
}

fn hits(c: &Curve, s: &Surface, se: &Extent2d) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_curve(
        c,
        &domain(c),
        s,
        se,
        zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn points(h: &[CurveSurfaceHit]) -> Vec<(f64, Point3, Contact)> {
    h.iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => (*t, *point, *contact),
            CurveSurfaceHit::Overlap { t } => panic!("an overlap {t:?} in {h:?}"),
        })
        .collect()
}

/// The two `t` at which `a + t (b - a)` meets the sphere, from the quadratic.
fn roots(a: [f64; 3], b: [f64; 3], c: Point3, r: f64) -> [f64; 2] {
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let q = [a[0] - c.x, a[1] - c.y, a[2] - c.z];
    let qa = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let qb = 2.0 * (q[0] * d[0] + q[1] * d[1] + q[2] * d[2]);
    let qc = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - r * r;
    let s = (qb * qb - 4.0 * qa * qc).sqrt();
    [(-qb - s) / (2.0 * qa), (-qb + s) / (2.0 * qa)]
}

#[test]
fn nurbs_lines_through_the_sphere_meet_it_at_the_radius() {
    let (c, r) = (Point3::new(0.3, -0.2, 0.1), 2.0);
    let (s, se) = sphere(c, r);
    for (i, (a, b)) in [
        ([-3.0, 0.1, 0.2], [3.0, 0.4, 0.5]),
        ([0.3, -4.0, -0.6], [0.5, 3.5, 1.1]),
        // through the seam and the equator's knot line
        ([-3.0, -0.2, 0.1], [3.0, -0.2, 0.1]),
        ([0.2, 0.1, -3.5], [0.6, -0.4, 2.9]),
    ]
    .into_iter()
    .enumerate()
    {
        let want = roots(a, b, c, r);
        for spans in [1, 3, 7] {
            let cv = nurbs_segment(a, b, spans);
            let got = points(&hits(&cv, &s, &se).unwrap());
            assert_eq!(got.len(), 2, "{i} {spans}: {got:?}");
            let len = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]).length();
            for ((t, p, contact), w) in got.iter().zip(want) {
                assert_eq!(*contact, Contact::Crossing, "{i} {spans}");
                assert!((t - w).abs() * len <= 4.0 * TOL, "{i} {spans}: {t} vs {w}");
                assert!((p.distance(c) - r).abs() <= 4.0 * TOL, "{i} {spans}: {p:?}");
            }
            // The analytic line over the same points finds the same places.
            let l: Curve = Line::new(
                Point3::new(a[0], a[1], a[2]),
                Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]),
            )
            .unwrap()
            .into();
            let lh = intersect_curve(
                &l,
                &Extent1d::new(0.0, 1.0).unwrap(),
                &s,
                &se,
                zone(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let lp = points(&lh);
            assert_eq!(lp.len(), 2);
            for ((_, p, _), (_, q, _)) in got.iter().zip(&lp) {
                assert!(p.distance(*q) <= 4.0 * TOL, "{i} {spans}: {p:?} vs {q:?}");
            }
        }
    }
    // The same bits under any budget that lets it finish; one unit short is exhausted.
    let cv = nurbs_segment([-3.0, 0.1, 0.2], [3.0, 0.4, 0.5], 3);
    let ce = domain(&cv);
    let mut free = Budget::unlimited();
    let want = intersect_curve(&cv, &ce, &s, &se, zone(), &mut free, &Stop::new()).unwrap();
    let used = free.used();
    for limit in [used, used + 1, 10 * used] {
        let mut b = Budget::new(limit);
        let got = intersect_curve(&cv, &ce, &s, &se, zone(), &mut b, &Stop::new()).unwrap();
        assert_eq!(got, want);
    }
    let e = intersect_curve(
        &cv,
        &ce,
        &s,
        &se,
        zone(),
        &mut Budget::new(used - 1),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e =
        intersect_curve(&cv, &ce, &s, &se, zone(), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, SurfaceError::Stopped);
}

/// The exact NURBS circle of radius `r` about `o` in the plane spanned by `a` and `b` (unit,
/// orthogonal): quarter spans.
fn nurbs_circle(o: [f64; 3], a: [f64; 3], b: [f64; 3], r: f64) -> Curve {
    let at = |x: f64, y: f64| [0, 1, 2].map(|k| o[k] + r * (x * a[k] + y * b[k]));
    let points = vec![
        at(1.0, 0.0),
        at(1.0, 1.0),
        at(0.0, 1.0),
        at(-1.0, 1.0),
        at(-1.0, 0.0),
        at(-1.0, -1.0),
        at(0.0, -1.0),
        at(1.0, -1.0),
        at(1.0, 0.0),
    ];
    let h = FRAC_1_SQRT_2;
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    nurbs(
        2,
        knots,
        points,
        Some(vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0]),
    )
}

#[test]
fn a_nurbs_circle_crosses_the_sphere_twice() {
    let (s, se) = sphere(Point3::new(0.0, 0.0, 0.0), 1.0);
    // In the plane y = 0.2, radius 1 about (1, 0.2, 0): it crosses x^2 + z^2 = 0.96 where
    // (x - 1)^2 + z^2 = 1, at x = 0.48, z = +-sqrt(0.96 - 0.48^2).
    let c = nurbs_circle([1.0, 0.2, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], 1.0);
    let got = points(&hits(&c, &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    let z = (0.96f64 - 0.48 * 0.48).sqrt();
    for ((_, p, contact), wz) in got.iter().zip([z, -z]) {
        assert_eq!(*contact, Contact::Crossing);
        let want = Point3::new(0.48, 0.2, wz);
        assert!(p.distance(want) <= 4.0 * TOL, "{p:?} vs {want:?}");
    }
}

#[test]
fn a_nurbs_line_tangent_to_the_cylinder_touches_it_once() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cyl, 5.0);
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    // x = 1 along y (touching at the seam), x = -1 (across a knot line), a skew tangent.
    for (a, b, at) in [
        ([1.0, -2.0, 0.3], [1.0, 2.0, 0.3], [1.0, 0.0, 0.3]),
        ([-1.0, 2.5, -1.2], [-1.0, -1.5, -1.2], [-1.0, 0.0, -1.2]),
        ([-2.7, 1.0, -0.6], [1.3, 1.0, 1.0], [0.0, 1.0, 0.48]),
    ] {
        for spans in [1, 4] {
            let got = points(&hits(&nurbs_segment(a, b, spans), &s, &se).unwrap());
            assert_eq!(got.len(), 1, "{a:?} {spans}: {got:?}");
            let (_, p, contact) = got[0];
            assert_eq!(contact, Contact::Tangent, "{a:?} {spans}");
            let want = Point3::new(at[0], at[1], at[2]);
            // A tangent's place along the line is good to sqrt(tol r).
            assert!(
                (p - want).length() <= 4.0 * TOL.sqrt(),
                "{a:?} {spans}: {p:?}"
            );
        }
    }
}

/// `z = u v` over the unit square: the hyperbolic paraboloid, straight along each parameter.
fn saddle() -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
    ];
    NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
}

#[test]
fn a_nurbs_line_along_a_ruling_of_a_bilinear_patch_overlaps_it() {
    let s = Surface::from(saddle());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The ruling u = 0.4: (0.4, v, 0.4 v), from v = -0.5 to 1.5 over three spans, v = 2t - 0.5:
    // on the patch for t in [0.25, 0.75].
    let c = nurbs_segment([0.4, -0.5, -0.2], [0.4, 1.5, 0.6], 3);
    let got = hits(&c, &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    let len = 2.0 * (1.0f64 + 0.16).sqrt();
    assert!((t.min() - 0.25).abs() * len <= 4.0 * TOL, "{t:?}");
    assert!((t.max() - 0.75).abs() * len <= 4.0 * TOL, "{t:?}");
    // Inside the patch over the whole curve: the whole extent.
    let c = nurbs_segment([0.4, 0.0, 0.0], [0.4, 1.0, 0.4], 2);
    let got = hits(&c, &s, &se).unwrap();
    assert_eq!(
        got,
        vec![CurveSurfaceHit::Overlap {
            t: Extent1d::new(0.0, 1.0).unwrap()
        }]
    );
}

/// The plane `z = 0` over `[0, 3] x [0, 3]` as a biquadratic surface of three by three
/// patches.
fn flat() -> NurbsSurface<3> {
    flat_with(false)
}

fn flat_with(rational: bool) -> NurbsSurface<3> {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
    // The control points of the identity at these knots (Greville abscissae).
    let g = [0.0, 0.5, 1.5, 2.5, 3.0];
    let mut points = Vec::new();
    for &x in &g {
        for &y in &g {
            points.push([x, y, 0.0]);
        }
    }
    let weights = rational.then(|| Net::new(5, 5, vec![1.0; 25]).unwrap());
    NurbsSurface::new(k(), k(), Net::new(5, 5, points).unwrap(), weights).unwrap()
}

#[test]
fn a_cubic_spline_crosses_a_plane_patch_where_its_height_changes_sign() {
    let s = Surface::from(flat());
    let se = Extent2d::from_bounds(0.0, 0.0, 3.0, 3.0).unwrap();
    // A cubic spline of four spans running across the patches, its height waving about 0.
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let zs = [0.6, -0.5, 0.7, -0.4, 0.5, -0.6, 0.3];
    let cps: Vec<[f64; 3]> = zs
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let f = i as f64 / 6.0;
            [0.2 + 2.6 * f, 0.3 + 2.4 * f * f, z]
        })
        .collect();
    let c = nurbs(3, knots, cps, None);
    let got = points(&hits(&c, &s, &se).unwrap());
    // The truth: the sign changes of the curve's height, found apart by bisection.
    let z = |t: f64| c.point(t).z;
    let mut want = Vec::new();
    let n = 4000;
    for i in 0..n {
        let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        if (z(a) > 0.0) != (z(b) > 0.0) {
            let (mut lo, mut hi) = (a, b);
            for _ in 0..80 {
                let m = 0.5 * (lo + hi);
                if (z(m) > 0.0) == (z(a) > 0.0) {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            want.push(0.5 * (lo + hi));
        }
    }
    assert!(want.len() >= 4, "{want:?}");
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for ((t, p, contact), w) in got.iter().zip(&want) {
        assert_eq!(*contact, Contact::Crossing);
        assert!(p.z.abs() <= TOL, "{p:?}");
        assert!(
            (c.point(*t) - c.point(*w)).length() <= 4.0 * TOL,
            "{t} vs {w}"
        );
    }
}

/// `flat()` with every weight 1: the same plane as a rational surface.
fn flat_rational() -> NurbsSurface<3> {
    flat_with(true)
}

/// A circle lying in the plane patch `flat()` over part of its length (80 `BO23m`): the pin's
/// coincidence check reads it as lying on the surface, [`intersect_curve`] leaves that
/// undecided, and [`intersect_curve_ranged`] gives the stretch inside the patch, the pin's
/// `coincident_drop`, flagged sampled. The circle of radius 1 about (3, 1.5, 0) is inside
/// `x <= 3` for the angles `[pi/2, 3 pi/2]`. The
/// patch's weights change nothing. More of the stretches: `nurbs_stretches.rs`.
#[test]
fn a_circle_lying_in_a_rational_plane_patch_is_answered_by_the_stretch_inside_it() {
    let se = Extent2d::from_bounds(0.0, 0.0, 3.0, 3.0).unwrap();
    let f = Frame::new(
        Point3::new(3.0, 1.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Curve::Circle(scx_curve::Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let ce = Extent1d::new(0.0, 2.0 * PI).unwrap();
    let run = |s: &Surface| {
        intersect_curve_ranged(
            &c,
            &ce,
            s,
            &se,
            zone(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let rational = Surface::from(flat_rational());
    assert!(
        matches!(
            intersect_curve(
                &c,
                &ce,
                &rational,
                &se,
                zone(),
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(SurfaceError::Undecided { .. })
        ),
        "undecided where the pin's check reads it coincident"
    );
    let (got, sampled) = run(&rational).unwrap();
    assert!(sampled);
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    // the stretch ends where the circle leaves the patch, within the tolerance beyond it
    let half = core::f64::consts::FRAC_PI_2;
    assert!((t.min() - half).abs() <= 2.0 * TOL, "{t:?}");
    assert!((t.max() - 3.0 * half).abs() <= 2.0 * TOL, "{t:?}");
    let (polynomial, sampled) = run(&Surface::from(flat())).unwrap();
    assert!(sampled);
    assert!(
        matches!(polynomial.as_slice(), [CurveSurfaceHit::Overlap { .. }]),
        "{polynomial:?}"
    );
    // a curve crossing the plane, not lying in it, is the search's answer, not sampled
    let up = nurbs_segment([1.0, 1.0, -1.0], [1.0, 1.0, 1.0], 1);
    let (got, sampled) = intersect_curve_ranged(
        &up,
        &domain(&up),
        &rational,
        &se,
        zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(!sampled);
    assert!(
        matches!(got.as_slice(), [CurveSurfaceHit::Point { .. }]),
        "{got:?}"
    );
}

/// One patch of a helical channel's flank (booleans case 13462): rational quadratic along the
/// helix, straight across it, so its end `u = 0` is the segment returned beside it.
fn flank() -> (Surface, Extent2d, [[f64; 3]; 2]) {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let end = [
        [16.08205195777746, -2.5654660462046173, 124.0],
        [16.222606424802095, -3.0128127705345857, 124.0],
    ];
    let points = vec![
        end[0],
        end[1],
        [15.53674531591502, -5.983811714948441, 123.0],
        [15.582213301341731, -6.4610342135165295, 123.0],
        [13.648216468041683, -8.884829680323556, 122.0],
        [13.594667057998489, -9.350669900413402, 122.0],
    ];
    let w = 0.9781476007338057;
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), Some(weights)).unwrap();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::from(n), se, end)
}

/// A straight edge held as a one-span NURBS curve lying on the patch's straight end (N1d) is
/// one overlap decided with no search, either way round and over a part of it; off the end by
/// many tolerances it is none.
#[test]
fn a_nurbs_segment_on_a_patchs_straight_end_overlaps_it_with_no_search() {
    let (s, se, [a, b]) = flank();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let part = Extent1d::new(0.25, 0.75).unwrap();
    for (c, ce) in [
        (nurbs_segment(a, b, 1), whole),
        (nurbs_segment(b, a, 1), whole),
        (nurbs_segment(a, b, 1), part),
    ] {
        let mut budget = Budget::new(0);
        let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
        assert_eq!(got.unwrap(), vec![CurveSurfaceHit::Overlap { t: ce }]);
        assert_eq!(budget.used(), 0);
    }
    // Lifted off the end, past the patch (the helix falls from it).
    let up = |p: [f64; 3]| [p[0], p[1], p[2] + 100.0 * TOL];
    let off = nurbs_segment(up(a), up(b), 1);
    let got = hits(&off, &s, &se).unwrap();
    assert!(
        !got.iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. })),
        "{got:?}"
    );
}

/// A segment beside the crown `x = 1` of the exact rational unit cylinder, as a NURBS curve and
/// as a line. The gap decides: tangent (0, or half a tolerance either way) is one touch at the
/// crown, missing by two tolerances is nothing, and crossing by `h` is the chord's two ends,
/// `y = -+ sqrt(2 h - h^2)`.
#[test]
fn a_segment_grazing_a_curved_patch_touches_misses_or_crosses_it() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cyl, 5.0);
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    // About the angle 0.7, inside a patch: radial `gap`, along the tangent by `y`.
    let (sn, cs) = fmath::sin_cos(0.7);
    let at = |gap: f64, y: f64| {
        let r = 1.0 + gap;
        [r * cs - y * sn, r * sn + y * cs, 0.3]
    };
    for gap in [0.0, 0.5 * TOL, -0.5 * TOL, 2.0 * TOL, -20.0 * TOL, -1e-3] {
        let (a, b) = (at(gap, -0.9), at(gap, 1.1));
        let as_line = Curve::from(
            Line::new(
                Point3::new(a[0], a[1], a[2]),
                Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]),
            )
            .unwrap(),
        );
        let ce = Extent1d::new(0.0, 2.0).unwrap();
        for (c, ce) in [
            (nurbs_segment(a, b, 1), Extent1d::new(0.0, 1.0).unwrap()),
            (as_line, ce),
        ] {
            let mut budget = Budget::unlimited();
            let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
            let got = points(&got.unwrap());
            let along = |p: Point3| p.y * cs - p.x * sn;
            if gap > TOL {
                assert!(got.is_empty(), "{gap}: {got:?}");
            } else if gap >= -TOL {
                assert_eq!(got.len(), 1, "{gap}: {got:?}");
                assert_eq!(got[0].2, Contact::Tangent, "{gap}");
                // a touch's place along the line is good to sqrt(tol r)
                assert!(along(got[0].1).abs() <= 4.0 * TOL.sqrt(), "{gap}: {got:?}");
            } else {
                assert_eq!(got.len(), 2, "{gap}: {got:?}");
                let y = (-2.0 * gap - gap * gap).sqrt();
                for ((_, p, contact), want) in got.iter().zip([-y, y]) {
                    assert_eq!(*contact, Contact::Crossing, "{gap}");
                    assert!((along(*p) - want).abs() < 1e-9, "{gap}: {p:?}, {want}");
                }
            }
        }
    }
}

/// The pin's B-spline dome (`the_foot_rule_types_b_spline_tangencies`), `z = (1 - x^2)(1 - y^2)`
/// over the square of side 2: a segment over the crown at gap 0 and half a tolerance is one
/// touch at `(0, 0, 1)`. Along the dome's side `y = -1`, straight but of degree 2, the pin's
/// pass decides nothing; the truth is one overlap over the side, `t` from 1/4 to 3/4.
#[test]
fn a_segment_touches_the_crown_of_a_dome_and_overlaps_its_straight_side() {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut net = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let z = if i == 1 && j == 1 { 4.0 } else { 0.0 };
            net.push([f64::from(i) - 1.0, f64::from(j) - 1.0, z]);
        }
    }
    let dome = NurbsSurface::new(k(), k(), Net::new(3, 3, net).unwrap(), None).unwrap();
    let s = Surface::from(dome);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for gap in [0.0, 0.5 * TOL] {
        let c = nurbs_segment([-2.0, 0.0, 1.0 + gap], [2.0, 0.0, 1.0 + gap], 1);
        let got = points(&hits(&c, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{gap}: {got:?}");
        assert_eq!(got[0].2, Contact::Tangent, "{gap}");
        let off = got[0].1.distance(Point3::new(0.0, 0.0, 1.0));
        assert!(off <= 4.0 * TOL.sqrt(), "{gap}: {got:?}");
    }
    let c = nurbs_segment([-2.0, -1.0, 0.0], [2.0, -1.0, 0.0], 1);
    let got = hits(&c, &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    assert!((t.min() - 0.25).abs() <= 4.0 * TOL, "{t:?}");
    assert!((t.max() - 0.75).abs() <= 4.0 * TOL, "{t:?}");
}

/// A biquadratic bowl over `10 x 4` with an inner knot at `v = 0.25`.
fn bowl_with_knot() -> NurbsSurface<3> {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0]).unwrap();
    // the Greville abscissae: u 0, 0.5, 1; v 0, 0.125, 0.625, 1
    let mut points = Vec::new();
    for u in [0.0, 0.5, 1.0] {
        for v in [0.0, 0.125, 0.625, 1.0] {
            let (x, y) = (10.0 * u, 4.0 * v);
            points.push([
                x,
                y,
                0.05 * (x - 5.0) * (x - 5.0) + 0.1 * (y - 2.0) * (y - 2.0),
            ]);
        }
    }
    NurbsSurface::new(ku, kv, Net::new(3, 4, points).unwrap(), None).unwrap()
}

/// Curves leaving the bowl's corner at `(u, v) = (1, 0.25)`, on the inner knot, five ways
/// (outward, up, along the knot, across both sides, back over the patch), with the
/// extent passing the knot by rounding (`v` to `0.25 + 1.2e-15`, as booleans/1140's face's uv
/// box does): the piece of the upper patch inside the extent, 1.2e-15 wide, belongs to the
/// lower patch, so the search never sees it. On it no box could be halved, and the search
/// was `Undecided` at the corner. The answer is the crossing at the curve's end, the same as
/// for the extent ending on the knot itself: the stretch within `tol` about it, which reaches
/// the curve's end and the extent's edge, is no overlap.
#[test]
fn a_patch_piece_thinner_than_the_knots_rounding_belongs_to_its_neighbour() {
    let n = bowl_with_knot();
    let p = n
        .point([1.0, 0.25], [scx_nurbs::Approach::Below; 2])
        .unwrap();
    let s = Surface::from(n);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let end = 219.0808366647669;
    let ways = [
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 0.5],
        [1.0, 1.0, 0.0],
        [-1.0, 0.3, 0.0],
    ];
    for (way, over) in ways.into_iter().flat_map(|w| [(w, 0.0), (w, 1.2e-15)]) {
        let away = [0, 1, 2].map(|k| p[k] + 3.0 * way[k]);
        let mid = [0, 1, 2].map(|k| 0.5 * (p[k] + away[k]) + if k == 1 { 0.2 } else { 0.0 });
        let c = nurbs(
            2,
            vec![0.0, 0.0, 0.0, end, end, end],
            vec![away, mid, p],
            None,
        );
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25 + over).unwrap();
        let (got, sampled) = intersect_curve_ranged(
            &c,
            &domain(&c),
            &s,
            &se,
            res,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(!sampled);
        let [
            CurveSurfaceHit::Point {
                t,
                uv,
                contact: Contact::Crossing,
                ..
            },
        ] = got[..]
        else {
            panic!("{way:?}, past the knot by {over:e}: {got:?}");
        };
        assert!((t - end).abs() < 1e-9 * end, "t {t}");
        assert!(
            (uv.x - 1.0).abs() < 1e-12 && (uv.y - 0.25).abs() < 1e-12,
            "uv {uv:?}"
        );
    }
}

/// The wall `y = 0` over `x in [-2, 2]`, `z in [0, 3]`: a bilinear patch, its bottom edge the
/// `x` axis.
fn upright_wall() -> (Surface, Extent2d) {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [-2.0, 0.0, 0.0],
        [-2.0, 0.0, 3.0],
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 3.0],
    ];
    let s = NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap();
    (
        Surface::from(s),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// A curve in the plane `z = h` of the wall's bottom edge, `(x, k x^2, h)` (`touch`) or
/// `(x, k x^3, h)` over `x in [-1, 1]` as one Bézier piece: the parabola touches the edge
/// line at the origin from one side; the cubic crosses it there at an inflection, its
/// distance `k x^3` to the wall changing sign with a turning point at the crossing (row
/// PF2048: a rail crossing a wall's top edge line at a small angle).
fn curve_on_bottom_edge(touch: bool, k: f64, h: f64) -> Curve {
    if touch {
        let points = vec![[-1.0, k, h], [0.0, -k, h], [1.0, k, h]];
        nurbs(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], points, None)
    } else {
        let third = 1.0 / 3.0;
        let points = vec![[-1.0, -k, h], [-third, k, h], [third, -k, h], [1.0, k, h]];
        nurbs(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            points,
            None,
        )
    }
}

/// A run whose feet lie on the wall's bottom edge line is a touch there only where the curve
/// stays on one side of the wall past both of its ends (row PF2048): the parabola `k x^2`
/// touches the edge line once at the origin, one Tangent; the cubic `k x^3` crosses it there
/// and, its feet on the side line below the side (`h` far within the side's coincidence), is
/// no touch: the run about the crossing holds the origin and is not read as a Tangent.
#[test]
fn a_curve_on_a_walls_edge_line_touches_it_only_where_it_stays_on_one_side() {
    let (s, se) = upright_wall();
    for k in [1e-3, 0.1] {
        for h in [0.0, 1e-17, -1e-17, 1e-12, -1e-12] {
            let got = points(&hits(&curve_on_bottom_edge(true, k, h), &s, &se).unwrap());
            assert_eq!(got.len(), 1, "touch {k} {h}: {got:?}");
            let (_, p, contact) = got[0];
            assert_eq!(contact, Contact::Tangent, "touch {k} {h}");
            // A tangent's place along the curve is good to sqrt(tol / k).
            assert!(p.x.abs() <= 4.0 * (TOL / k).sqrt(), "touch {k} {h}: {p:?}");
            // At and above the side the feet lie inside the extent, where a run with a turning
            // point within `tol` reads as one Tangent whatever `delta`'s signs (the interior
            // reading, not the edge rule); below it the feet lie on the side line.
            if h >= 0.0 {
                continue;
            }
            let got = hits(&curve_on_bottom_edge(false, k, h), &s, &se).unwrap();
            let at_origin = |h: &CurveSurfaceHit| match h {
                CurveSurfaceHit::Point { point, contact, .. } => {
                    *contact != Contact::Tangent && point.x.abs() <= 4.0 * TOL
                }
                // the parameter is (x + 1) / 2
                CurveSurfaceHit::Overlap { t } => t.min() <= 0.5 && 0.5 <= t.max(),
            };
            assert!(
                got.len() == 1 && at_origin(&got[0]),
                "crossing {k} {h}: {got:?}"
            );
        }
    }
}

/// PF7427. One factor of all weights is no part of a curve. A cubic that starts and ends on a plane, 4/3
/// above it between, `z = 9 t^2 (1 - t)`, meets it at its two ends and never lies in it (it was said to
/// from 1e-160 and 1e160 on). It crosses a cylinder of 1 about the line `x = z = 0` twice, where
/// `z = 1` (one was lost from 1e-110 and 1e110 on), and leaves a sphere of 2 about its start once. A
/// factor so small that the points have lost figures by it is refused.
#[test]
fn a_factor_of_all_weights_changes_no_hit() {
    let poles = [
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 2.0, 3.0],
        [0.0, 3.0, 0.0],
    ];
    let o = Point3::new(0.0, 0.0, 0.0);
    let (up, along) = (
        Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
        Frame::new(o, Vec3::Y, Vec3::X).unwrap(),
    );
    let one = Length::from_mm(1.0);
    let square = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
    let flat = Surface::Plane(Plane::new(up));
    let round: Surface = Cylinder::new(along, one, Sense::Forward).unwrap().into();
    let ball: Surface = Sphere::new(up, Length::from_mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    let (about, all) = (bounds(&round, 10.0), bounds(&ball, 0.0));
    // The two roots of `9 t^2 (1 - t) = 1` in `0..1`.
    let root = |mut a: f64, mut b: f64| {
        let f = |t: f64| 9.0 * t * t * (1.0 - t) - 1.0;
        let rises = f(a) < 0.0;
        for _ in 0..60 {
            let mid = 0.5 * (a + b);
            if (f(mid) < 0.0) == rises {
                a = mid;
            } else {
                b = mid;
            }
        }
        a
    };
    let twice = vec![root(0.0, 2.0 / 3.0), root(2.0 / 3.0, 1.0)];
    for (s, se, wanted) in [
        (flat, square, Some(vec![0.0, 1.0])),
        (round, about, Some(twice)),
        (ball, all, None),
    ] {
        let at = |w: f64| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            hits(&nurbs(3, knots, poles.to_vec(), Some(vec![w; 4])), &s, &se)
        };
        let ts = |w: f64| -> Vec<f64> { points(&at(w).unwrap()).iter().map(|p| p.0).collect() };
        let plain = ts(1.0);
        assert_eq!(
            plain.len(),
            wanted.as_ref().map_or(1, Vec::len),
            "{plain:?}"
        );
        let wanted = wanted.unwrap_or(plain);
        for w in [
            1.0, 1e-250, 1e-160, 1e-150, 1e-110, 1e-100, 1e100, 1e110, 1e150, 1e160, 1e250,
        ] {
            let found = ts(w);
            assert!(
                found.len() == wanted.len()
                    && found.iter().zip(&wanted).all(|(a, b)| (a - b).abs() < 1e-9),
                "{w:e}: {found:?}, {wanted:?}"
            );
        }
        let refused = at(1e-300);
        assert!(
            matches!(refused, Err(SurfaceError::Undecided { .. })),
            "{refused:?}"
        );
    }
}

/// PF7427 with PF7175. A curve down a cone towards its apex, on the cone at both ends and 1.05 of the
/// tolerance off it at its middle, meets it at its two ends. Its equation has one turn between, a third
/// of the way down, where the curve is 0.93 of the tolerance off: by that alone it would stay near. That
/// it leaves is read of the curve's own coordinates, at any factor of its weights.
#[test]
fn a_factor_of_all_weights_hides_no_way_off_a_cone() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let cone: Surface = Cone::new(f, Length::from_mm(0.0), 0.25 * PI, Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cone, 20.0);
    // `s` along the generator from the apex, `n` off it.
    let pole = |s: f64, n: f64| [FRAC_1_SQRT_2 * (s + n), 0.0, FRAC_1_SQRT_2 * (s - n)];
    let poles = vec![pole(10.01, 0.0), pole(5.01, 2.1 * TOL), pole(0.01, 0.0)];
    for w in [1.0, 1e-250, 1e-155, 1e-80, 1e80, 1e155, 1e250] {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let c = nurbs(2, knots, poles.clone(), Some(vec![w; 3]));
        let found: Vec<f64> = points(&hits(&c, &cone, &se).unwrap())
            .iter()
            .map(|p| p.0)
            .collect();
        assert!(
            found.len() == 2 && found[0].abs() < 1e-6 && (found[1] - 1.0).abs() < 1e-6,
            "{w:e}: {found:?}"
        );
    }
}

/// Review 1232G. A chain of segments with weights from `2^-400` to `2^800`, the first two of one weight:
/// the first is straight and crosses the plane `z = 0` at its middle, the cylinder of 1.1 about the line
/// `x = z = 0` and the sphere of 1.1 about the origin where a plain one does, whatever the far tail
/// weighs, the other way round too, and read along with the next segment, which the plane does not meet.
#[test]
fn a_far_heavy_tail_changes_no_hit_of_a_light_segment() {
    let weights: Vec<f64> = [-400, -400, -250, -100, 50, 200, 350, 500, 650, 800]
        .iter()
        .map(|k| fmath::powi(2.0, *k))
        .collect();
    let mut poles: Vec<[f64; 3]> = (0..10).map(|i| [i as f64, 0.0, 3.0]).collect();
    (poles[0], poles[1]) = ([0.0, 0.0, -1.0], [1.0, 0.0, 1.0]);
    let mut knots: Vec<f64> = (0..10).map(f64::from).collect();
    knots.insert(0, 0.0);
    knots.push(9.0);
    let back = |v: &[f64]| -> Vec<f64> { v.iter().rev().copied().collect() };
    let heavy = nurbs(1, knots.clone(), poles.clone(), Some(weights.clone()));
    let plain = nurbs(1, knots.clone(), poles.clone(), None);
    let turned: Vec<[f64; 3]> = poles.iter().rev().copied().collect();
    let heavy_back = nurbs(1, knots.clone(), turned.clone(), Some(back(&weights)));
    let plain_back = nurbs(1, knots, turned, None);
    let o = Point3::new(0.0, 0.0, 0.0);
    let (up, along) = (
        Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
        Frame::new(o, Vec3::Y, Vec3::X).unwrap(),
    );
    let of = |c: &Curve, over: (f64, f64), s: &Surface, se: &Extent2d| -> Vec<f64> {
        let over = Extent1d::new(over.0, over.1).unwrap();
        let (res, mut budget) = (Resolution::DEFAULT, Budget::unlimited());
        let found = intersect_curve(c, &over, s, se, res, &mut budget, &Stop::new());
        points(&found.unwrap()).iter().map(|p| p.0).collect()
    };
    let square = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
    let flat = Surface::Plane(Plane::new(up));
    for (c, over) in [
        (&heavy, (0.0, 1.0)),
        (&heavy, (0.0, 2.0)),
        (&heavy_back, (8.0, 9.0)),
        (&heavy_back, (7.0, 9.0)),
    ] {
        let ts = of(c, over, &flat, &square);
        let wanted = if over.0 == 0.0 { 0.5 } else { 8.5 };
        assert!(
            ts.len() == 1 && (ts[0] - wanted).abs() < 1e-9,
            "{over:?}: {ts:?}"
        );
    }
    let r = Length::from_mm(1.1);
    let round: Surface = Cylinder::new(along, r, Sense::Forward).unwrap().into();
    let ball: Surface = Sphere::new(up, r, Sense::Forward).unwrap().into();
    for (s, se) in [(&round, bounds(&round, 10.0)), (&ball, bounds(&ball, 0.0))] {
        for (c, p, over) in [
            (&heavy, &plain, (0.0, 1.0)),
            (&heavy_back, &plain_back, (8.0, 9.0)),
        ] {
            let (ts, wanted) = (of(c, over, s, &se), of(p, over, s, &se));
            assert_eq!(wanted.len(), 1, "{wanted:?}");
            assert!(
                ts.len() == 1 && (ts[0] - wanted[0]).abs() < 1e-9,
                "{over:?}: {ts:?}, {wanted:?}"
            );
        }
    }
}

/// Review 1232G. A segment across a plane at the ends of what is read: weights of `2^1023`, the largest
/// exponent, cross at the middle; weights `2^10` apart cross where they balance; `2^240`
/// apart is refused, though both are within `2^200` of 1, and so is a coordinate that the scaling would
/// lose.
#[test]
fn weights_at_the_ends_of_the_range_are_read_or_refused() {
    let up = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let flat = Surface::Plane(Plane::new(up));
    let square = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
    let at = |x: f64, v: i32, w: i32| {
        let poles = vec![[x, 0.0, -1.0], [1.0, 0.0, 1.0]];
        let weights = vec![fmath::powi(2.0, v), fmath::powi(2.0, w)];
        hits(
            &nurbs(1, vec![0.0, 0.0, 1.0, 1.0], poles, Some(weights)),
            &flat,
            &square,
        )
    };
    for w in [1023, 1022, 800, 65, 64, 0, -64, -65, -800] {
        let found = points(&at(0.0, w, w).unwrap());
        assert!(
            found.len() == 1 && (found[0].0 - 0.5).abs() < 1e-12,
            "{w}: {found:?}"
        );
    }
    // `(1 - t) v = t w`.
    for (v, w) in [(-400, -390), (0, -10), (700, 710), (1013, 1023)] {
        let found = points(&at(0.0, v, w).unwrap());
        let wanted = 1.0 / (1.0 + fmath::powi(2.0, w - v));
        assert!(
            found.len() == 1 && (found[0].0 - wanted).abs() < 1e-12,
            "{v}, {w}: {found:?}, {wanted}"
        );
    }
    for (x, v, w) in [
        (0.0, 60, -180),
        (0.0, -180, 60),
        (0.0, 800, 560),
        (1e-290, 750, 900),
    ] {
        let refused = at(x, v, w);
        assert!(
            matches!(refused, Err(SurfaceError::Undecided { .. })),
            "{x}, {v}, {w}: {refused:?}"
        );
    }
}

/// A cubic flat on the plane `z = 0` over one span, `[-0.05, 0.05]`, and leaving it with equal
/// curvature on both sides (heights 1, 0, 0, 0, 0 and `end`), its zero heights off the plane by
/// the rounding a turned copy leaves, to either side: one overlap, from knot to knot, whether
/// the curve goes through the plane there or turns back (PF7486). The rounding makes roots of
/// the height inside the flat span and up to 1e-3 past its ends; none is a crossing.
#[test]
fn a_cubic_flat_on_a_plane_over_one_span_overlaps_it_from_knot_to_knot() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let se = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
    let knots = vec![
        -10.0, -10.0, -10.0, -10.0, -0.05, 0.05, 10.0, 10.0, 10.0, 10.0,
    ];
    for end in [1.0, -1.0] {
        for noise in [
            [0.0; 4],
            [2e-15, -2e-15, 2e-15, -2e-15],
            [-2e-15, -2e-15, 2e-15, 2e-15],
            [2e-15, 2e-15, -2e-15, -2e-15],
        ] {
            let mut heights = vec![1.0];
            heights.extend(noise);
            heights.push(end);
            let points = heights
                .iter()
                .zip(knots[1..].windows(3))
                .map(|(&z, k)| [(k[0] + k[1] + k[2]) / 3.0, 1.0, z])
                .collect();
            let c = nurbs(3, knots.clone(), points, None);
            let got = hits(&c, &plane, &se).unwrap();
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("end {end}, {noise:?}: {got:?}");
            };
            assert_eq!((t.min(), t.max()), (-0.05, 0.05), "end {end}, {noise:?}");
        }
    }
}

/// A span in the plane `z = 0` and a cubic past its knot with the heights `[0, 0, -d, 3 d]`,
/// `3 d s^2 (2 s - 1)`: it dips to `-d / 9` at `s = 1/3` and crosses the plane halfway along
/// its span, `width` long. The plane's origin 1e9 along it puts a millionth of a millionth of
/// the coordinates at 1e-3, over the whole dip; it says nothing of the heights, which a slide
/// along the plane leaves as they are. The flat span is an overlap up to its knot, and the
/// crossing is there, drawn either way along, over a short span too (PF7486).
#[test]
fn a_cubic_that_dips_past_its_flat_span_keeps_its_crossing() {
    let at = |x: f64| Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let se = Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap();
    let mut faults = Vec::new();
    for x in [0.0, 1e9] {
        let plane = Surface::Plane(Plane::new(at(x)));
        for width in [1.0, 1.0 / 64.0] {
            for sign in [1.0, -1.0] {
                for back in [false, true] {
                    let end = 1.0 + width;
                    let mut ts = vec![0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
                    ts.extend([1.0 + width / 3.0, 1.0 + width * 2.0 / 3.0, end]);
                    let d = sign * 0.0008;
                    let mut points: Vec<[f64; 3]> = ts
                        .iter()
                        .zip([0.0, 0.0, 0.0, 0.0, 0.0, -d, 3.0 * d])
                        .map(|(&t, z)| [x + t, 1.0, z])
                        .collect();
                    let mut knot = 1.0;
                    if back {
                        points.reverse();
                        knot = width;
                    }
                    let knots = vec![0.0, 0.0, 0.0, 0.0, knot, knot, knot, end, end, end, end];
                    let c = nurbs(3, knots, points, None);
                    let case = format!("origin {x:e}, width {width}, sign {sign}, back {back}");
                    let got = hits(&c, &plane, &se).unwrap();
                    let from_start = |t: f64| if back { end - t } else { t };
                    let mut overlap = None;
                    let mut crossings = Vec::new();
                    for h in &got {
                        match h {
                            CurveSurfaceHit::Overlap { t } => {
                                overlap = Some((from_start(t.min()), from_start(t.max())));
                            }
                            CurveSurfaceHit::Point { t, contact, .. } => {
                                crossings.push((from_start(*t), *contact));
                            }
                        }
                    }
                    let want = if back { (1.0, 0.0) } else { (0.0, 1.0) };
                    let lies = overlap.is_some_and(|(a, b): (f64, f64)| {
                        (a - want.0).abs() <= 1e-12 && (b - want.1).abs() <= 1e-12
                    });
                    let half = 1.0 + 0.5 * width;
                    let crosses = matches!(crossings.as_slice(), [(t, Contact::Crossing)]
                        if (t - half).abs() <= 1e-6);
                    if !(lies && crosses) {
                        faults.push(format!("{case}: {got:?}"));
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "\n{}", faults.join("\n"));
}

/// A wall's straight side as a neighbour's side holds it: the same degree or not, whole or in
/// part (each once cut to pieces along the wall and left undecided).
#[test]
fn a_segment_of_either_degree_along_a_walls_straight_side_overlaps_it() {
    // From (0, 0, 0) (8, 0, 0) up to (0, 4, 8) (4, 4, 0), straight along `u` at `v = 0` and 1.
    let wall = |p: usize| {
        let ends = [
            [[0.0, 0.0, 0.0], [8.0, 0.0, 0.0]],
            [[0.0, 4.0, 8.0], [4.0, 4.0, 0.0]],
        ];
        let at = |[a, b]: [[f64; 3]; 2], i: usize| {
            let s = i as f64 / p as f64;
            [0, 1, 2].map(|k| a[k] + s * (b[k] - a[k]))
        };
        let points = (0..=p).flat_map(|i| ends.map(|e| at(e, i))).collect();
        let clamped = |p: usize| {
            let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, knots).unwrap()
        };
        let net = Net::new(p + 1, 2, points).unwrap();
        Surface::from(NurbsSurface::new(clamped(p), clamped(1), net, None).unwrap())
    };
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let raised = |a: f64, b: f64| {
        let points = [a, 0.5 * (a + b), b].map(|x| [x, 0.0, 0.0]).to_vec();
        nurbs(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], points, None)
    };
    for (what, c) in [
        ("degree 2", raised(0.0, 8.0)),
        ("degree 2, a part", raised(2.0, 6.0)),
        ("degree 2, back", raised(8.0, 0.0)),
        ("degree 1", nurbs_segment([0.0; 3], [8.0, 0.0, 0.0], 1)),
        ("degree 2 on unequal knots", {
            let points = [0.0, 0.15, 0.55, 0.9, 1.0].map(|x| [8.0 * x, 0.0, 0.0]);
            let knots = vec![0.0, 0.0, 0.0, 0.3, 0.8, 1.0, 1.0, 1.0];
            nurbs(2, knots, points.to_vec(), None)
        }),
        ("degree 2 of one weight", {
            let points = [0.0, 4.0, 8.0].map(|x| [x, 0.0, 0.0]).to_vec();
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
            nurbs(2, knots, points, Some(vec![2.0; 3]))
        }),
    ] {
        for p in [1, 2] {
            // the search leaves a curve undecided past this many pieces
            let mut left = Budget::new(1 << 15);
            let over = domain(&c);
            let got = intersect_curve(&c, &over, &wall(p), &se, zone(), &mut left, &Stop::new());
            let got = got.unwrap_or_else(|e| panic!("{what} on a wall of degree {p}: {e:?}"));
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("{what} on a wall of degree {p}: {got:?}");
            };
            assert!(
                t.min() <= 1e-12 && t.max() >= 1.0 - 1e-12,
                "{what}, {p}: {t:?}"
            );
        }
    }
}

/// The same side in 65,536 spans of unequal length: the proof reads them all, for a unit every 64 of
/// what it reads, and ends with the caller's error where that is more than it may do.
#[test]
fn a_side_of_many_spans_is_proved_within_the_callers_budget() {
    const SPANS: usize = 1 << 16;
    let at = |i: usize| {
        let s = i as f64 / SPANS as f64;
        s * s
    };
    let clamped = |p: usize| {
        let mut knots = vec![0.0; p];
        knots.extend((0..=SPANS).map(at));
        knots.extend(vec![1.0; p]);
        knots
    };
    let points = (0..=SPANS)
        .flat_map(|i| {
            let s = at(i);
            [[8.0 * s, 0.0, 0.0], [4.0 * s, 4.0, 8.0 * (1.0 - s)]]
        })
        .collect();
    let u = KnotVector::new(1, clamped(1)).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(SPANS + 1, 2, points).unwrap();
    let wall = Surface::from(NurbsSurface::new(u, v, net, None).unwrap());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for p in [2, 3] {
        let knots = clamped(p);
        let points = (0..SPANS + p)
            .map(|i| {
                let mean = knots[i + 1..=i + p].iter().sum::<f64>() / p as f64;
                [8.0 * mean, 0.0, 0.0]
            })
            .collect();
        let c = nurbs(p, knots, points, None);
        let ask = |limit: u64| {
            let mut budget = Budget::new(limit);
            let over = domain(&c);
            let got = intersect_curve(&c, &over, &wall, &se, zone(), &mut budget, &Stop::new());
            (got, budget.used())
        };
        let whole = |got: &Result<Vec<CurveSurfaceHit>, SurfaceError>| {
            matches!(got.as_deref(), Ok([CurveSurfaceHit::Overlap { t }])
                if t.min() <= 1e-12 && t.max() >= 1.0 - 1e-12)
        };
        let (got, units) = ask(10_000_000);
        assert!(whole(&got), "{p}: {got:?}");
        // the trim's points, this side's spans with two points each, the far side's with one
        let least = 4 * SPANS as u64 / 64;
        assert!((least..2 * least).contains(&units), "{p}: {units}");
        assert!(whole(&ask(units).0), "{p}");
        for limit in [0, 1, units / 2, units - 1] {
            let (got, _) = ask(limit);
            assert!(
                matches!(got, Err(SurfaceError::Exhausted(_))),
                "{p}, {limit}: {got:?}"
            );
        }
    }
}

/// A quarter of a cone about z as its exact rational net, from radius `narrow` at `z = 5` to 5 at
/// `z = 0`, over the unit square.
fn cone_quarter(narrow: f64) -> Surface {
    let row = |r: f64, z: f64| [[-r, 0.0, z], [-r, -r, z], [0.0, -r, z]];
    let w = [1.0, FRAC_1_SQRT_2, 1.0];
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 3, [row(narrow, 5.0), row(5.0, 0.0)].concat()).unwrap();
    let weights = Net::new(2, 3, [w, w].concat()).unwrap();
    Surface::from(NurbsSurface::new(u, v, net, Some(weights)).unwrap())
}

/// A line meets a cone's quadric in at most two places, so the line through two points of the
/// quarter meets it there and nowhere else. Near its narrow end, at radii from 0.015 to 1.5 and
/// tolerances up to a thousandth of the radius, both are found, each a crossing in its place.
#[test]
fn no_crossing_near_a_cones_narrow_end_is_lost() {
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for narrow in [0.015, 0.15, 1.5] {
        let cone = cone_quarter(narrow);
        // the points at the share `x` of the narrow radius down from it, at `deg` about the axis
        let at = |x: f64, deg: f64| {
            let r = narrow * (1.0 + x);
            let (sin, cos) = fmath::sin_cos(deg.to_radians());
            [-r * cos, -r * sin, 5.0 * (5.0 - r) / (5.0 - narrow)]
        };
        for (a, b) in [
            (at(0.1, 10.0), at(0.1, 80.0)),
            (at(0.02, 30.0), at(1.0, 60.0)),
            (at(0.5, 85.0), at(0.05, 20.0)),
        ] {
            // a quarter of the chord past each end
            let on = |t: f64| [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]));
            let c = nurbs_segment(on(-0.25), on(1.25), 1);
            for part in [1e-3, 1e-4] {
                let tol = Resolution::new(Length::from_mm(part * narrow)).unwrap();
                let mut budget = Budget::new(1_000_000);
                let got =
                    intersect_curve(&c, &domain(&c), &cone, &se, tol, &mut budget, &Stop::new());
                let what = format!("{narrow} {a:?} {b:?} {part}");
                let got = points(&got.unwrap_or_else(|e| panic!("{what}: {e:?}")));
                assert_eq!(got.len(), 2, "{what}: {got:?}");
                for ((_, p, contact), want) in got.iter().zip([a, b]) {
                    let want = Point3::new(want[0], want[1], want[2]);
                    assert!(p.distance(want) <= 1e-9, "{what}: {p:?} {want:?}");
                    assert_eq!(*contact, Contact::Crossing, "{what}");
                }
            }
        }
    }
}

/// The corner of a weld whose wall leans by 0.0025 mm, as the wrap builds it (PF10217): ruled from
/// an arc of radius 0.0106, from the wall's axis to the leg's end, to a quarter of radius 5 on the
/// floor. The bead's leg runs from the axis at the floor to the arc's far end. At 0.01, near the
/// arc's own radius, the wide end's turning asked for boxes far below the tolerance and 300,000
/// units, and a million, ran out. It is undecided by name, within 200,000 (the
/// weld itself stays refused; row PF10217 is open for it).
#[test]
fn a_leg_ending_on_a_wraps_narrow_end_ends_its_search() {
    let far = [-0.014999932500455655, 0.0, 4.999977500151874];
    let rows = [
        [0.0, 0.0, 5.0],
        [
            -0.007499966250227827,
            -0.0074999662502278274,
            4.9999887500759375,
        ],
        far,
        [0.0, -5.0, 0.0],
        [-5.0, -5.0, 0.0],
        [-5.0, 0.0, 0.0],
    ];
    let w = [1.0, FRAC_1_SQRT_2, 1.0];
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 3, rows.to_vec()).unwrap();
    let weights = Net::new(2, 3, [w, w].concat()).unwrap();
    let wrap = Surface::from(NurbsSurface::new(u, v, net, Some(weights)).unwrap());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // the leg as the bead has it: a cubic of two spans
    let leg = [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0].map(|t| far.map(|x| t * x));
    let knots = vec![0.0, 0.0, 0.0, 0.0, 2.5, 5.0, 5.0, 5.0, 5.0];
    let c = nurbs(3, knots, leg.to_vec(), None);
    let tol = Resolution::new(Length::from_mm(0.01)).unwrap();
    let mut budget = Budget::new(300_000);
    let got = intersect_curve(&c, &domain(&c), &wrap, &se, tol, &mut budget, &Stop::new());
    assert!(
        matches!(got, Err(SurfaceError::Undecided { .. })),
        "{got:?}"
    );
    assert!(budget.used() < 200_000, "{}", budget.used());
}

/// The corner of a weld whose beads differ by about 0.01 mm, as the wrap builds it: ruled from the
/// corner's line, where it falls from height 5 to `5 - d`, to a quarter turn on the floor. The top
/// edge of each bead leaves one end of that short side square to it, along the other's axis, and
/// the net lies wholly on the far side of the plane through that end: they meet there and nowhere
/// else. Beside the corner the foot of the edge stays the corner for every box along the short
/// side, and the search ended undecided in them.
#[test]
fn an_edge_leaving_a_wraps_short_side_meets_it_at_their_corner() {
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for d in [0.01, 0.010_001, 0.0101, 0.011, 0.013, 0.015, 0.1, 1.0] {
        let (h, m, l) = (5.0, 5.0 - 0.5 * d, 5.0 - d);
        let top = [[0.0, 0.0, h], [0.0, 0.0, m], [0.0, 0.0, l]];
        let toe = [[0.0, -h, 0.0], [-m, -m, 0.0], [-l, 0.0, 0.0]];
        for turned in [false, true] {
            for upside in [false, true] {
                let row = |mut r: [[f64; 3]; 3]| {
                    if turned {
                        r.reverse();
                    }
                    r
                };
                let mut rows = [row(top), row(toe)];
                if upside {
                    rows.reverse();
                }
                let w = [1.0, FRAC_1_SQRT_2, 1.0];
                let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let net = Net::new(2, 3, rows.concat()).unwrap();
                let weights = Net::new(2, 3, [w, w].concat()).unwrap();
                let wrap = Surface::from(NurbsSurface::new(u, v, net, Some(weights)).unwrap());
                for (from, along) in [(top[0], Vec3::X), (top[2], Vec3::Y)] {
                    let from = Point3::new(from[0], from[1], from[2]);
                    for back in [false, true] {
                        let (a, step) = if back {
                            (from + along * 18.0, along * -18.0)
                        } else {
                            (from, along * 18.0)
                        };
                        let c = Curve::Line(Line::new(a, step).unwrap());
                        let over = Extent1d::new(0.0, 1.0).unwrap();
                        let what = format!("{d} {turned} {upside} {along:?} {back}");
                        let mut budget = Budget::new(300_000);
                        let got = intersect_curve(
                            &c,
                            &over,
                            &wrap,
                            &se,
                            Resolution::DEFAULT,
                            &mut budget,
                            &Stop::new(),
                        );
                        let got = points(&got.unwrap_or_else(|e| panic!("{what}: {e:?}")));
                        let [(_, p, _)] = &got[..] else {
                            panic!("{what}: {got:?}")
                        };
                        assert!(p.distance(from) <= 1e-9, "{what}: {p:?}");
                    }
                }
            }
        }
    }
}
