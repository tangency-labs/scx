// Written for solidcorex. Apache-2.0.
//! Truth tests for [`geodesic_offset`] (research 86 IN3; the pin's `curve::geodesic_offset`
//! tests, against closed forms): a line on a plane offsets to the parallel lines either side,
//! a circle round a cylinder to the circles above and below, the equator of a sphere to the
//! latitudes `d / r` from it (its geodesics are meridians); an offset past the curve's radius
//! folds and is refused, while a helix offset to the far side of a cylinder does not fold
//! though its direction in space runs against the source's (PF1641); a geodesic leaving the
//! seam reads the pieces across it; one winding too often round a cylinder, an offset leaving
//! the surface and bad inputs are refused; every result is Sampled, owing `GeodesicOffset`.
//! [`geodesic_from`] on a cylinder is the helix and stops at the box's top (slivers and a side
//! before a break included), and settles up to where a net's parameter runs out; [`geodesic_end`] is a ruling's end with the circle's tangent
//! carried, and on SolidCraft's slanted half cylinder the closed-form end of the unrolled cut.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::assign_op_pattern
)]

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{
    Cone, Cylinder, GeodesicOffset, GeodesicOffsetError, PastSide, Plane, Ray, Side, Sphere,
    Surface, extend_to_hold, geodesic_end, geodesic_from, geodesic_leaves, geodesic_offset,
    geodesic_offset_between,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn at_height(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn offset(
    s: &Surface,
    dom: &Extent2d,
    c: &Curve,
    over: Extent1d,
    d: f64,
    side: Side,
    tol: f64,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    geodesic_offset(
        s,
        dom,
        c,
        over,
        mm(d),
        side,
        PastSide::Settled,
        mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// 201 points of the offset over `over`.
fn along(o: &GeodesicOffset, over: Extent1d) -> Vec<Point3> {
    (0..=200)
        .map(|i| o.curve.point(over.evaluate(f64::from(i) / 200.0)))
        .collect()
}

fn sampled(o: &GeodesicOffset) {
    assert_eq!(
        o.basis,
        Basis::Sampled {
            owed: Owed::GeodesicOffset
        }
    );
}

fn sheet() -> (Surface, Extent2d) {
    (
        Surface::Plane(Plane::new(world())),
        Extent2d::from_bounds(0.0, 0.0, 20.0, 10.0).unwrap(),
    )
}

#[test]
fn a_line_on_a_plane_offsets_to_the_parallel_line() {
    let (s, dom) = sheet();
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let mut ys = Vec::new();
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &line, over, 3.0, side, 1e-6).unwrap();
        sampled(&o);
        assert!(o.worst.mm() <= 1e-6, "{o:?}");
        let pts = along(&o, over);
        for p in &pts {
            assert!(
                ((p.y - 5.0).abs() - 3.0).abs() <= 1e-6 && p.z.abs() <= 1e-9,
                "{p:?}"
            );
        }
        assert!((pts[0].x - 2.0).abs() <= 1e-6 && (pts[200].x - 18.0).abs() <= 1e-6);
        ys.push(pts[100].y);
    }
    // The two sides lie either side of the line, and Left is n x t: +y for +x on the xy plane.
    assert!(
        (ys[0] - 8.0).abs() <= 1e-6 && (ys[1] - 2.0).abs() <= 1e-6,
        "{ys:?}"
    );
}

#[test]
fn a_circle_round_a_cylinder_offsets_to_the_circles_above_and_below() {
    let cyl = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let round = Curve::Circle(Circle::new(at_height(5.0), mm(5.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let mut zs = Vec::new();
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &round, over, 2.0, side, 1e-5).unwrap();
        sampled(&o);
        for p in along(&o, over) {
            assert!((p.x.hypot(p.y) - 5.0).abs() <= 1e-5, "{p:?}");
            assert!(((p.z - 5.0).abs() - 2.0).abs() <= 1e-5, "{p:?}");
        }
        zs.push(o.curve.point(1.0).z);
    }
    zs.sort_by(f64::total_cmp);
    assert!(
        (zs[0] - 3.0).abs() <= 1e-5 && (zs[1] - 7.0).abs() <= 1e-5,
        "{zs:?}"
    );
}

/// On a sphere of radius 10 the equator offset 3 along the surface is the latitude 0.3 rad
/// north or south: the geodesics are meridians, so the offset bends with the sphere.
#[test]
fn the_equator_of_a_sphere_offsets_to_the_latitudes_d_over_r_from_it() {
    let s = Surface::Sphere(Sphere::new(world(), mm(10.0), Sense::Forward).unwrap());
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let equator = Curve::Circle(Circle::new(world(), mm(10.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let (z, r) = (10.0 * 0.3_f64.sin(), 10.0 * 0.3_f64.cos());
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &equator, over, 3.0, side, 1e-5).unwrap();
        sampled(&o);
        for p in along(&o, over) {
            assert!((p.z.abs() - z).abs() <= 1e-5, "{p:?}: z {z}");
            assert!((p.x.hypot(p.y) - r).abs() <= 1e-5, "{p:?}: r {r}");
        }
    }
}

#[test]
fn an_offset_off_the_surface_and_bad_inputs_are_refused() {
    let (s, dom) = sheet();
    // 1 from the sheet's edge at y = 10: the left side leaves it at 3.
    let near_edge =
        Curve::Line(Line::new(Point3::new(2.0, 9.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    assert_eq!(
        offset(&s, &dom, &near_edge, over, 3.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::LeavesSurface
    );
    assert!(offset(&s, &dom, &near_edge, over, 3.0, Side::Right, 1e-6).is_ok());
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    for (d, tol, want) in [
        (0.0, 1e-6, GeodesicOffsetError::Distance),
        (-1.0, 1e-6, GeodesicOffsetError::Distance),
        (f64::NAN, 1e-6, GeodesicOffsetError::Distance),
        (1.0, 0.0, GeodesicOffsetError::Tolerance),
        (1.0, f64::INFINITY, GeodesicOffsetError::Tolerance),
    ] {
        assert_eq!(
            offset(&s, &dom, &line, over, d, Side::Left, tol).unwrap_err(),
            want
        );
    }
    let point = Extent1d::new(0.5, 0.5).unwrap();
    assert_eq!(
        offset(&s, &dom, &line, point, 1.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::Interval
    );
    // A curve off the sheet has no foot inside it.
    let off =
        Curve::Line(Line::new(Point3::new(30.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    assert_eq!(
        offset(&s, &dom, &off, over, 1.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::NoFoot
    );
}

/// The cubic interpolating `n` points `p(i / (n - 1))` at uniform parameters on [0, 1] (the
/// pin test's `through`).
fn through(n: usize, p: impl Fn(f64) -> Point3) -> Curve {
    let params: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let points: Vec<[f64; 3]> = params.iter().map(|&t| p(t).to_array()).collect();
    let fit = interpolate(&points, &params, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    Curve::Nurbs(std::sync::Arc::new(fit))
}

/// Pin `an_offset_past_the_curves_radius_folds_and_is_refused`: a circle of radius 4 about
/// (10, 5) offset inward by 3 is the circle of radius 1; by 6 the geodesics cross the centre
/// and the ends run back (the circle of radius 2, the other way), so the offset is refused.
#[test]
fn an_offset_past_the_curves_radius_folds_and_is_refused() {
    let (s, dom) = sheet();
    let tau = std::f64::consts::TAU;
    let circle = through(65, |t| {
        Point3::new(
            10.0 + 4.0 * (tau * t).cos(),
            5.0 + 4.0 * (tau * t).sin(),
            0.0,
        )
    });
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let inward = [Side::Left, Side::Right]
        .into_iter()
        .find(|side| {
            offset(&s, &dom, &circle, over, 3.0, *side, 1e-5).is_ok_and(|o| {
                along(&o, over)
                    .iter()
                    .all(|p| ((p.x - 10.0).hypot(p.y - 5.0) - 1.0).abs() < 1e-4)
            })
        })
        .expect("one side runs inward");
    assert_eq!(
        offset(&s, &dom, &circle, over, 6.0, inward, 1e-5).unwrap_err(),
        GeodesicOffsetError::Folds
    );
}

/// Pin `a_helix_round_a_cylinder_offsets_to_the_far_side_without_folding`: on a cylinder of
/// radius 1 the helix `(cos θ, sin θ, θ/2 - 1)`, θ in [π + 0.2, 3π/2 + 0.2], offset `π√5`
/// along the wall: unrolled, the helix runs along (1, 1/2) in (θ, z) and the offset moves it
/// by (-π, 2π) square to that, so the offset is the helix `(-cos θ, -sin θ, θ/2 - 1 + 2π)` on
/// the far side. It does not fold, though its direction in space there runs against the
/// source's: the fold test reads the tangent carried along the geodesics.
#[test]
fn a_helix_round_a_cylinder_offsets_to_the_far_side_without_folding() {
    let cyl = Cylinder::new(world(), mm(1.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let (pi, quarter, tau) = (
        std::f64::consts::PI,
        std::f64::consts::FRAC_PI_2,
        std::f64::consts::TAU,
    );
    let lo = pi + 0.2;
    let helix = through(65, |t| {
        let th = lo + quarter * t;
        Point3::new(th.cos(), th.sin(), th / 2.0 - 1.0)
    });
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let d = pi * 5f64.sqrt();
    // The side going down leaves the wall below z = 0; the side going up is the closed form.
    let both: Vec<_> = [Side::Left, Side::Right]
        .into_iter()
        .map(|side| offset(&s, &dom, &helix, over, d, side, 1e-5))
        .collect();
    let up: Vec<&GeodesicOffset> = both.iter().filter_map(|r| r.as_ref().ok()).collect();
    assert_eq!(up.len(), 1, "{both:?}");
    assert!(
        both.iter()
            .any(|r| r.as_ref().err() == Some(&GeodesicOffsetError::LeavesSurface)),
        "{both:?}"
    );
    for p in along(up[0], over) {
        assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-5, "{p:?}");
        // the offset point's own angle θ' = θ - π, so z = (θ' + π)/2 - 1 + 2π
        let th = p.y.atan2(p.x);
        assert!((0.2 - 1e-5..=quarter + 0.2 + 1e-5).contains(&th), "{p:?}");
        assert!((p.z - ((th + pi) / 2.0 - 1.0 + tau)).abs() <= 1e-5, "{p:?}");
    }
}

/// Pin `a_geodesic_from_the_seam_reads_the_spans_across_it`: the helix
/// `(cos θ, sin θ, θ/2 - 2)`, θ in [2π - 0.5, 2π], offset `0.2√5` toward smaller θ is the same
/// helix moved by (-0.2, 0.4) in (θ, z); toward larger θ it crosses the seam, moved by
/// (0.2, -0.4). Its last station lies on the seam and one side's geodesic runs back across it.
#[test]
fn a_geodesic_from_the_seam_reads_the_pieces_across_it() {
    let cyl = Cylinder::new(world(), mm(1.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let tau = std::f64::consts::TAU;
    let helix = through(65, |t| {
        let th = tau - 0.5 + 0.5 * t;
        Point3::new(th.cos(), th.sin(), th / 2.0 - 2.0)
    });
    let over = Extent1d::new(0.0, 1.0).unwrap();
    // back: θ' = θ - 0.2 in [2π - 0.7, 2π - 0.2], z = θ'/2 - 1.5; on: θ' = θ + 0.2 in
    // [2π - 0.3, 2π + 0.2] (across the seam), z = θ'/2 - 2.5
    let fits = |o: &GeodesicOffset, lo: f64, rise: f64| {
        along(o, over).iter().all(|p| {
            // the angle taken within half a turn of the range's middle
            let mid = lo + 0.25;
            let th = mid + (p.y.atan2(p.x) - mid + 0.5 * tau).rem_euclid(tau) - 0.5 * tau;
            (p.x.hypot(p.y) - 1.0).abs() <= 1e-5
                && (lo - 1e-5..=lo + 0.5 + 1e-5).contains(&th)
                && (p.z - (th / 2.0 + rise)).abs() <= 1e-5
        })
    };
    let offsets: Vec<GeodesicOffset> = [Side::Left, Side::Right]
        .into_iter()
        .map(|side| offset(&s, &dom, &helix, over, 0.2 * 5f64.sqrt(), side, 1e-5).unwrap())
        .collect();
    let back = offsets.iter().filter(|o| fits(o, tau - 0.7, -1.5)).count();
    let on = offsets.iter().filter(|o| fits(o, tau - 0.3, -2.5)).count();
    assert_eq!((back, on), (1, 1));
    for o in &offsets {
        assert!(o.worst.mm() <= 1e-5, "{o:?}");
    }
}

/// A flat strip `x` 0..8, `y` -10..0 run on by a quarter cylinder of radius 10 tangent to it
/// along y = 0, one net: across the join, a knot line, the second derivatives jump, and the
/// speed across it goes from 10 to `10 sqrt 2`.
fn strip_and_quarter() -> Surface {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let row = [
        ([-10.0, 0.0], 1.0),
        ([-5.0, 0.0], 1.0),
        ([0.0, 0.0], 1.0),
        ([10.0, 0.0], h),
        ([10.0, 10.0], 1.0),
    ];
    let points = [0.0, 8.0]
        .iter()
        .flat_map(|&x| row.iter().map(move |&([y, z], _)| [x, y, z]))
        .collect();
    let weights = row.iter().chain(&row).map(|&(_, w)| w).collect();
    let net = scx_nurbs_surface::NurbsSurface::new(
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        scx_nurbs_surface::Net::new(2, 5, points).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 5, weights).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(std::sync::Arc::new(net))
}

/// `[y, z]` at the signed length `d` from the join of [`strip_and_quarter`], up its cylinder.
fn from_the_join(d: f64) -> [f64; 2] {
    if d > 0.0 {
        [10.0 * (d / 10.0).sin(), 10.0 * (1.0 - (d / 10.0).cos())]
    } else {
        [d, 0.0]
    }
}

/// Lines beside the join of [`strip_and_quarter`], offset 5 to either side: the ruling, or the
/// line of the strip, 5 from the line along the section, whether it starts on the join, a
/// rounding to either side of it (as a fitted edge's feet do) or runs across it. Started behind
/// the join, the first Runge-Kutta stage of the shot up the cylinder read the strip's zero
/// second derivatives, and no step count settled it; its direction read on the other piece, or
/// carried across the join in the parameters, made it `sqrt 2` too long or too short (row
/// `PF6493`).
#[test]
fn an_offset_from_or_across_a_joint_is_the_distance() {
    let s = strip_and_quarter();
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for from in [0.0, -1e-11, 1e-11, -3.0, 2.0] {
        let at = |x: f64| {
            let [y, z] = from_the_join(from);
            Point3::new(x, y, z)
        };
        let line: Curve = Line::through(at(0.0), at(8.0)).unwrap().into();
        let mut far = Vec::new();
        for side in [Side::Left, Side::Right] {
            let o = offset(&s, &dom, &line, over, 5.0, side, 1e-7).unwrap();
            sampled(&o);
            assert!(o.worst.mm() <= 1e-7, "{from}: {o:?}");
            let up = o.curve.point(0.5).y > at(0.0).y;
            let want = from_the_join(if up { from + 5.0 } else { from - 5.0 });
            for p in along(&o, over) {
                let off = (p.y - want[0]).hypot(p.z - want[1]);
                assert!(off <= 1e-7, "{from} {side:?}: {p:?} off {off:e}");
            }
            far.push(up);
        }
        assert!(far[0] != far[1], "{from}");
    }
}

/// A geodesic of length 5 from a point on the join of [`strip_and_quarter`], or a rounding to
/// either side of it, square to the join: up the cylinder and back over the strip (row
/// `PF6493`).
#[test]
fn a_geodesic_from_a_joint_is_as_long_as_asked() {
    let s = strip_and_quarter();
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
    for y in [0.0, -1e-11, 1e-11] {
        for d in [5.0, -5.0_f64] {
            let g = geodesic_from(
                &s,
                &dom,
                Point3::new(4.0, y, 0.0),
                Vec3::new(0.0, d, 0.0),
                Length::from_mm(5.0),
                Length::from_mm(1e-7),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let p = g.curve.point(5.0);
            let want = from_the_join(d);
            let off = (p.y - want[0]).hypot(p.z - want[1]).hypot(p.x - 4.0);
            assert!(off <= 2e-7, "{y:e} {d}: {p:?} off {off:e}");
        }
    }
}

/// Pin `an_offset_winding_too_often_round_a_cylinder_is_refused`: a line up a cylinder of
/// radius 5 offset 2 along it turns 0.4 rad round; offset 1e20 its stages run round far more
/// often than the breaks are listed for, and it is refused rather than never returning.
#[test]
fn an_offset_winding_too_often_round_a_cylinder_is_refused() {
    let cyl = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let up = through(5, |t| Point3::new(0.0, 5.0, 2.0 + 6.0 * t));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let o = offset(&s, &dom, &up, over, 2.0, Side::Left, 1e-5).unwrap();
    for p in along(&o, over) {
        let turn = (p.y.atan2(p.x) - std::f64::consts::FRAC_PI_2).abs();
        assert!(
            (p.x.hypot(p.y) - 5.0).abs() <= 1e-5 && (turn - 0.4).abs() <= 1e-5,
            "{p:?}"
        );
    }
    assert_eq!(
        offset(&s, &dom, &up, over, 1e20, Side::Left, 1e-5).unwrap_err(),
        GeodesicOffsetError::Winds
    );
}

/// The wall of the cylinder of radius 5 about z, 10 high, and its parameter box (the pin's
/// `wall`).
fn wall() -> (Surface, Extent2d) {
    let cyl = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    (
        Surface::Cylinder(cyl),
        Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap(),
    )
}

fn from(
    s: &Surface,
    dom: &Extent2d,
    p: [f64; 3],
    d: [f64; 3],
    length: f64,
    tol: f64,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    geodesic_from(
        s,
        dom,
        Point3::new(p[0], p[1], p[2]),
        Vec3::new(d[0], d[1], d[2]),
        mm(length),
        mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn span(c: &Curve) -> (f64, f64) {
    let Curve::Nurbs(n) = c else {
        panic!("not a B-spline: {c:?}");
    };
    let k = n.knots();
    (k[0], k[k.len() - 1])
}

/// Pin `a_geodesic_from_a_point_is_the_helix_and_stops_at_the_box`: on the cylinder of radius
/// 5 the geodesic from (5, 0, 1) leaving at 30 degrees to the circle round it is the helix
/// `(5 cos(s cos a / 5), 5 sin(s cos a / 5), 1 + s sin a)` on its arc length `s` (unrolled, a
/// straight line), across the seam. Straight up it is the ruling, and it stops where it meets
/// the wall's top (z = 10): 9 long, not the 20 asked. Sampled, owing `GeodesicOffset`.
#[test]
fn a_geodesic_from_a_point_is_the_helix_and_stops_at_the_box() {
    let (s, dom) = wall();
    let a = std::f64::consts::FRAC_PI_6;
    let (ca, sa) = (a.cos(), a.sin());
    let g = from(&s, &dom, [5.0, 0.0, 1.0], [0.0, ca, sa], 8.0, 1e-7).unwrap();
    sampled(&g);
    assert!(g.worst.mm() <= 1e-7, "{:?}", g.worst);
    let (lo, hi) = span(&g.curve);
    assert!(lo.abs() <= 1e-12 && (hi - 8.0).abs() <= 1e-12, "{lo} {hi}");
    for i in 0..=64 {
        let at = 8.0 * f64::from(i) / 64.0;
        let p = g.curve.point(at);
        let th = at * ca / 5.0;
        let want = Point3::new(5.0 * th.cos(), 5.0 * th.sin(), 1.0 + at * sa);
        assert!(p.distance(want) <= 1e-6, "{at}: {p:?} vs {want:?}");
    }
    let up = from(&s, &dom, [5.0, 0.0, 1.0], [0.0, 0.0, 1.0], 20.0, 1e-7).unwrap();
    let (_, hi) = span(&up.curve);
    assert!((hi - 9.0).abs() <= 1e-6, "{hi}");
    let end = up.curve.point(hi);
    assert!(end.distance(Point3::new(5.0, 0.0, 10.0)) <= 1e-6, "{end:?}");
}

/// Pin `a_geodesic_end_is_the_ruling_end_and_carries_the_tangent`: the circle at z = 5 round
/// the cylinder of radius 5: the geodesic 2 across it at its point at angle `th` ends at
/// `(5 cos th, 5 sin th, 5 ± 2)` (a ruling), and the circle's tangent carried there is still
/// `(-sin th, cos th, 0)`, the offset circle's own direction.
#[test]
fn a_geodesic_end_is_the_ruling_end_and_carries_the_tangent() {
    let (s, dom) = wall();
    let round = Curve::Circle(Circle::new(at_height(5.0), mm(5.0), Sense::Forward).unwrap());
    let mut zs = Vec::new();
    for side in [Side::Left, Side::Right] {
        for f in [0.1, 0.25, 0.7] {
            let t = std::f64::consts::TAU * f;
            let on = round.point(t);
            let th = on.y.atan2(on.x);
            let (p, carried) = geodesic_end(
                &s,
                &dom,
                &round,
                t,
                Approach::Above,
                mm(2.0),
                side,
                PastSide::Settled,
                mm(1e-7),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!((p.x - on.x).hypot(p.y - on.y) <= 1e-7, "{p:?}");
            assert!(((p.z - 5.0).abs() - 2.0).abs() <= 1e-7, "{p:?}");
            let want = Vec3::new(-th.sin(), th.cos(), 0.0);
            assert!((carried - want).length() <= 1e-7, "{carried:?} vs {want:?}");
            zs.push(p.z);
        }
    }
    assert!(zs.iter().any(|z| *z > 6.0) && zs.iter().any(|z| *z < 4.0));
}

/// A stretch that ends at a corner of its curve is offset square to itself there, not to the leg
/// after the corner: each leg of a bent line on a plane has its own parallel line.
#[test]
fn a_leg_that_ends_at_a_corner_offsets_to_its_own_parallel() {
    let (s, dom) = sheet();
    let at = [
        Point3::new(3.0, 5.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
        Point3::new(17.0, 4.3, 0.0),
    ];
    let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let bent = NurbsCurve::new(knots, at.map(Point3::to_array).to_vec(), None).unwrap();
    let bent = Curve::Nurbs(bent.into());
    for (over, [a, b]) in [((0.0, 0.5), [at[0], at[1]]), ((0.5, 1.0), [at[1], at[2]])] {
        let over = Extent1d::new(over.0, over.1).unwrap();
        let left = Vec3::new(a.y - b.y, b.x - a.x, 0.0) * (1.0 / a.distance(b));
        for (side, by) in [(Side::Left, 2.0), (Side::Right, -2.0)] {
            let o = offset(&s, &dom, &bent, over, 2.0, side, 1e-7).unwrap();
            for i in 0..=200 {
                let f = f64::from(i) / 200.0;
                let want = a + (b - a) * f + left * by;
                let got = o.curve.point(over.evaluate(f));
                assert!(
                    got.distance(want) <= 1e-7,
                    "{side:?} {f}: {got:?}, {want:?}"
                );
            }
        }
    }
}

/// The same between two bent legs on a curved face: an eighth of a sphere's equator, then an eighth
/// of the meridian up from its end. The points 1 along the sphere from a great circle lie
/// `r sin(1 / r)` from its plane. The end of the first leg and the start of the second, one
/// parameter, are told apart by the side asked in [`geodesic_end`] and [`geodesic_leaves`] too.
#[test]
fn bent_legs_that_meet_at_a_corner_on_a_sphere_offset_each_by_its_own_direction() {
    let r = 5.0;
    let s = Surface::Sphere(Sphere::new(world(), mm(r), Sense::Forward).unwrap());
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let turn = std::f64::consts::FRAC_PI_4;
    let k = r / (0.5 * turn).cos();
    // the first leg from azimuth 45 to 90 degrees, the second up from there to 45 degrees
    let low = |a: f64, r: f64| [r * a.cos(), r * a.sin(), 0.0];
    let up = |a: f64, r: f64| [0.0, r * a.cos(), r * a.sin()];
    let points = vec![
        low(turn, r),
        low(1.5 * turn, k),
        [0.0, r, 0.0],
        up(0.5 * turn, k),
        up(turn, r),
    ];
    let w = r / k;
    let knots =
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let bent = NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap();
    let bent = Curve::Nurbs(bent.into());
    let far = r * (1.0 / r).sin();
    let off = |p: Point3, leg: usize| [p.z, p.x][leg];
    for side in [Side::Left, Side::Right] {
        let by = if side == Side::Left { far } else { -far };
        for (leg, over, approach) in [
            (0, (0.0, 0.5), Approach::Below),
            (1, (0.5, 1.0), Approach::Above),
        ] {
            let over = Extent1d::new(over.0, over.1).unwrap();
            let o = offset(&s, &dom, &bent, over, 1.0, side, 1e-6).unwrap();
            for p in along(&o, over) {
                assert!((off(p, leg) - by).abs() <= 2e-6, "{side:?} {leg}: {p:?}");
            }
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let (p, _) = geodesic_end(
                &s,
                &dom,
                &bent,
                0.5,
                approach,
                mm(1.0),
                side,
                PastSide::Settled,
                mm(1e-7),
                &mut budget,
                &stop,
            )
            .unwrap();
            assert!((off(p, leg) - by).abs() <= 1e-7, "{side:?} {leg}: {p:?}");
            let (_, w) = geodesic_leaves(
                &s,
                &dom,
                &bent,
                0.5,
                approach,
                side,
                mm(1e-7),
                &mut budget,
                &stop,
            )
            .unwrap();
            assert!((off(Point3::ORIGIN + w, leg) - by.signum()).abs() <= 1e-9);
        }
    }
}

/// The degree 1 curve through `points`, each at its own parameter in `at`.
fn bent_line(points: &[Point3], at: &[f64]) -> Curve {
    let mut knots = vec![at[0]];
    knots.extend(at);
    knots.push(at[at.len() - 1]);
    let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
    let points = points.iter().map(|p| p.to_array()).collect();
    Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
}

/// How far `o` lies from the geodesics 2 to `side` of `c` at the quarters of its spans.
fn between(c: &Curve, over: Extent1d, o: &GeodesicOffset, side: Side) -> f64 {
    let (s, dom) = sheet();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    geodesic_offset_between(
        &s,
        &dom,
        c,
        over,
        o,
        mm(2.0),
        side,
        mm(1e-7),
        &mut budget,
        &stop,
    )
    .unwrap()
    .mm()
}

/// Over an interval of a few roundings a quarter station rounds to the interval's end. At a corner
/// there it is still measured against the leg that ends, not the next one.
#[test]
fn a_quarter_station_that_rounds_to_a_corner_is_measured_on_the_leg_that_ends_there() {
    let (s, dom) = sheet();
    let points = [
        Point3::new(3.0, 5.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
        Point3::new(17.0, 4.3, 0.0),
    ];
    let mut off = Vec::new();
    for j in [16.0, 17.0, 24.0, 31.0, 32.0] {
        let b = 1.0 + j * f64::EPSILON;
        let bent = bent_line(&points, &[1.0, b, 2.0]);
        let over = Extent1d::new(1.0, b).unwrap();
        for (side, y) in [(Side::Left, 7.0), (Side::Right, 3.0)] {
            let o = offset(&s, &dom, &bent, over, 2.0, side, 1e-7).unwrap();
            let end = o.curve.point(b);
            assert!(
                end.distance(Point3::new(10.0, y, 0.0)) <= 1e-7,
                "{j} {side:?}: {end:?}"
            );
            let gap = between(&bent, over, &o, side);
            if gap.is_nan() || gap > 1e-7 {
                off.push((j, side, gap));
            }
        }
    }
    assert!(off.is_empty(), "{off:?}");
}

/// The same leg between two corners: a station that rounds to its start is read on it too, not on
/// the leg before.
#[test]
fn a_short_leg_between_two_corners_is_measured_on_itself_at_both_ends() {
    let (s, dom) = sheet();
    let points = [
        Point3::new(3.0, 4.3, 0.0),
        Point3::new(6.0, 5.0, 0.0),
        Point3::new(13.0, 5.0, 0.0),
        Point3::new(17.0, 4.3, 0.0),
    ];
    let mut off = Vec::new();
    for j in [16.0, 17.0, 24.0, 31.0, 32.0] {
        let b = 1.0 + j * f64::EPSILON;
        let bent = bent_line(&points, &[0.0, 1.0, b, 2.0]);
        let over = Extent1d::new(1.0, b).unwrap();
        for side in [Side::Left, Side::Right] {
            let o = offset(&s, &dom, &bent, over, 2.0, side, 1e-7).unwrap();
            let gap = between(&bent, over, &o, side);
            if gap.is_nan() || gap > 1e-7 {
                off.push((j, side, gap));
            }
        }
    }
    assert!(off.is_empty(), "{off:?}");
}

/// A quarter station on a corner inside the interval is read on the leg after the corner: here one
/// span whose first quarter is the corner, against the parallel of the second leg.
#[test]
fn a_quarter_station_on_a_corner_inside_the_interval_is_measured_on_the_leg_after() {
    let points = [
        Point3::new(3.0, 5.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
        Point3::new(17.0, 4.3, 0.0),
    ];
    let bent = bent_line(&points, &[0.0, 0.25, 1.0]);
    let speed = (points[2] - points[1]) * (1.0 / 0.75);
    let left = Vec3::new(-speed.y, speed.x, 0.0) * (1.0 / speed.length());
    let o = GeodesicOffset {
        curve: Curve::Line(Line::new(points[1] - speed * 0.25 + left * 2.0, speed).unwrap()),
        worst: mm(0.0),
        stations: 2,
        params: vec![0.0, 1.0],
        basis: Basis::Sampled {
            owed: Owed::GeodesicOffset,
        },
    };
    let gap = between(&bent, Extent1d::new(0.0, 1.0).unwrap(), &o, Side::Left);
    assert!(gap <= 1e-7, "{gap}");
}

/// SolidCraft's slanted half cylinder (`extend_a_trimmed_edge_of_a_half_cylinder`, PF5254):
/// the cylinder of radius 10 cut by the plane through (0, 0, 15) with normal (0, 0.5, 1), the
/// ellipse `(10 cos t, 10 sin t, 15 − 5 sin t)`. Unrolled (`s = 10 t`) it is
/// `z = 15 − 5 sin(s / 10)`, its slope −1/2 at `t = 0`, so the geodesic 5 up across it there
/// is the straight line along `(1/2, 1)/√(5/4)`: it ends at `s = √5`, `z = 15 + 2√5`, and the
/// ellipse's tangent carried there is the unrolled `(1, −1/2)/√(5/4)` (the offset's own
/// direction: on a developable surface a geodesic carries a direction unturned).
#[test]
fn a_slanted_cut_s_end_moves_up_its_cylinder_square_to_it() {
    let cyl = Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 40.0).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 15.0),
        Vec3::new(0.0, 0.5, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = Curve::Ellipse(
        Ellipse::new(frame, mm(10.0), mm(10.0 * 1.25f64.sqrt()), Sense::Forward).unwrap(),
    );
    assert!(
        cut.point(0.5 * std::f64::consts::FRAC_PI_2)
            .distance(Point3::new(
                10.0 * (std::f64::consts::FRAC_PI_4).cos(),
                10.0 * (std::f64::consts::FRAC_PI_4).sin(),
                15.0 - 5.0 * (std::f64::consts::FRAC_PI_4).sin()
            ))
            <= 1e-12
    );
    let th = 5f64.sqrt() / 10.0;
    let want = Point3::new(10.0 * th.cos(), 10.0 * th.sin(), 15.0 + 2.0 * 5f64.sqrt());
    let k = 1.25f64.sqrt();
    let dir = (Vec3::new(-th.sin(), th.cos(), 0.0) - Vec3::new(0.0, 0.0, 0.5)) * (1.0 / k);
    let mut found = 0;
    for side in [Side::Left, Side::Right] {
        let (p, carried) = geodesic_end(
            &s,
            &dom,
            &cut,
            0.0,
            Approach::Above,
            mm(5.0),
            side,
            PastSide::Settled,
            mm(1e-7),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        if p.z > 15.0 {
            found += 1;
            assert!(p.distance(want) <= 1e-6, "{p:?} vs {want:?}");
            assert!((carried - dir).length() <= 1e-6, "{carried:?} vs {dir:?}");
        }
    }
    assert_eq!(found, 1);
}

/// Pin `a_geodesic_shorter_than_its_settling_runs_its_length`: a geodesic shorter than the
/// settling of its ends (a thousandth up the ruling from the wall's middle, at a tolerance of
/// 0.02) runs all its length inside the box: that piece of the ruling, not refused as leaving
/// the box at its start.
#[test]
fn a_geodesic_shorter_than_its_settling_runs_its_length() {
    let (s, dom) = wall();
    let g = from(&s, &dom, [5.0, 0.0, 5.0], [0.0, 0.0, 1.0], 0.001, 0.02).unwrap();
    let (_, hi) = span(&g.curve);
    assert!((hi - 0.001).abs() <= 1e-12, "{hi}");
    let end = g.curve.point(hi);
    assert!(
        end.distance(Point3::new(5.0, 0.0, 5.001)) <= 1e-9,
        "{end:?}"
    );
}

/// Pin `a_geodesic_a_sliver_from_the_box_stops_at_its_side`: from a millionth below the
/// wall's top, straight up, asked 100 000 long at a tolerance of 1e-7: its first steps cross
/// the top nearer than the breaks' margin; it still stops there, a millionth long.
#[test]
fn a_geodesic_a_sliver_from_the_box_stops_at_its_side() {
    let (s, dom) = wall();
    let g = from(
        &s,
        &dom,
        [5.0, 0.0, 10.0 - 1e-6],
        [0.0, 0.0, 1.0],
        100_000.0,
        1e-7,
    )
    .unwrap();
    let (_, hi) = span(&g.curve);
    assert!((hi - 1e-6).abs() <= 1e-8, "{hi}");
    let end = g.curve.point(hi);
    assert!(end.distance(Point3::new(5.0, 0.0, 10.0)) <= 1e-8, "{end:?}");
}

/// Pin `a_side_within_the_margin_comes_before_a_knot_beyond_it`: the same sliver below the
/// top, a thousandth of a radian short of the wall's quarter break (at 90 degrees) and leaving
/// at 45 degrees round and up: the step is cut at the top, the nearer, and the geodesic stops
/// there, √2 millionths long (unrolled, a straight line at 45 degrees).
#[test]
fn a_side_within_the_margin_comes_before_a_break_beyond_it() {
    let (s, dom) = wall();
    let phi = std::f64::consts::FRAC_PI_2 - 1e-3;
    let (c, sn) = (phi.cos(), phi.sin());
    let g = from(
        &s,
        &dom,
        [5.0 * c, 5.0 * sn, 10.0 - 1e-6],
        [-sn, c, 1.0],
        100_000.0,
        1e-7,
    )
    .unwrap();
    let (_, hi) = span(&g.curve);
    let run = 2f64.sqrt() * 1e-6;
    assert!((hi - run).abs() <= 1e-8, "{hi}");
    let end = g.curve.point(hi);
    let th = phi + 1e-6 / 5.0;
    let want = Point3::new(5.0 * th.cos(), 5.0 * th.sin(), 10.0);
    assert!(end.distance(want) <= 1e-8, "{end:?} vs {want:?}");
}

/// Row `PF6493`: a plane strip as a net of degree one whose parameter runs out at `x = 1`: along
/// `x` it is `t / (t + 1)`, `t` from 0 to 1e5. Its geodesics are straight lines, up to that limit
/// and however fast the parameter runs there: `d` along `x` ends at `x = d`, and across at 45
/// degrees `d` on in both. Equal steps do not settle at 0.999 of the limit (4096 of them).
#[test]
fn a_geodesic_settles_up_to_where_the_parameter_runs_out() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let far = 1e5 / (1e5 + 1.0);
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 4.0, 0.0],
        [far, 0.0, 0.0],
        [far, 4.0, 0.0],
    ];
    let w = 1e5 + 1.0;
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        Some(scx_nurbs_surface::Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap()),
    )
    .unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let side =
        Curve::Line(Line::new(Point3::new(0.0, 4.0, 0.0), Vec3::new(0.0, -4.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for d in [0.4, 0.9, 0.99, 0.999, 0.9999] {
        let o = offset(&s, &dom, &side, over, d, Side::Left, 1e-6)
            .unwrap_or_else(|err| panic!("{d}: {err:?}"));
        for p in along(&o, over) {
            assert!((p.x - d).abs() <= 1e-6 && p.z.abs() <= 1e-9, "{d}: {p:?}");
        }
        let g = from(
            &s,
            &dom,
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            2f64.sqrt() * d,
            1e-6,
        )
        .unwrap_or_else(|err| panic!("{d} across: {err:?}"));
        let end = g.curve.point(span(&g.curve).1);
        assert!(
            end.distance(Point3::new(d, 1.0 + d, 0.0)) <= 1e-6,
            "{d} across: {end:?}"
        );
    }
}

/// A start off the surface's box, a direction square to the surface and a set stop are
/// refused (the pin's `InvalidInput` and cancellation).
#[test]
fn a_geodesic_from_a_point_refuses_bad_inputs() {
    let (s, dom) = wall();
    assert!(matches!(
        from(&s, &dom, [5.0, 0.0, 1.0], [1.0, 0.0, 0.0], 8.0, 1e-7),
        Err(GeodesicOffsetError::NoTangent)
    ));
    assert!(matches!(
        from(&s, &dom, [5.0, 0.0, 1.0], [0.0, 0.0, 1.0], -1.0, 1e-7),
        Err(GeodesicOffsetError::Distance)
    ));
    assert!(matches!(
        from(&s, &dom, [5.0, 0.0, 0.0], [0.0, 0.0, -1.0], 8.0, 1e-7),
        Err(GeodesicOffsetError::LeavesSurface)
    ));
    let stop = Stop::new();
    stop.set();
    assert!(
        geodesic_from(
            &s,
            &dom,
            Point3::new(5.0, 0.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            mm(8.0),
            mm(1e-7),
            &mut Budget::unlimited(),
            &stop,
        )
        .is_err()
    );
}

/// The leaning patch `(10 u + 6 v, 8 v, 0)` over the unit square, a net of degree one: its side
/// `u = 1` stands at the slope 8 in 6, so a line leaving it square runs along `(0.8, -0.6)` and
/// from the foot of the side leaves the patch below it, through `v = 0`, not only past `u = 1`.
#[test]
fn a_net_is_continued_past_a_side_beside_the_edge_where_a_geodesic_leaves_by_it() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [6.0, 8.0, 0.0],
        [10.0, 0.0, 0.0],
        [16.0, 8.0, 0.0],
    ];
    let s: Surface = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None)
        .unwrap()
        .into();
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let hold = |rays: &[Ray]| {
        let mut budget = Budget::new(1_000_000);
        extend_to_hold(&s, bx, bx, rays, mm(1e-6), &mut budget, &Stop::new()).unwrap()
    };
    let ray = |x: f64, y: f64, ax: f64, ay: f64, length: f64| Ray {
        from: Point3::new(x, y, 0.0),
        along: Vec3::new(ax, ay, 0.0),
        length: mm(length),
    };
    // From the foot of the side to (13.2, -2.4): u = 1.5, v = -0.3.
    let to = hold(&[ray(10.0, 0.0, 0.8, -0.6, 4.0)]).to;
    assert!(to.x_max() >= 1.5 && to.x_max() < 1.6, "{to:?}");
    assert!(to.y_min() <= -0.3 && to.y_min() > -0.4, "{to:?}");
    assert_eq!((to.x_min(), to.y_max()), (0.0, 1.0));
    // Straight down from the middle of the foot, 2 long: by the side alone, u running on inside
    // from 0.5 to 0.65, v to -0.25.
    let held = hold(&[ray(5.0, 0.0, 0.0, -1.0, 2.0)]);
    let to = held.to;
    assert!(to.y_min() <= -0.25 && to.y_min() > -0.35, "{to:?}");
    assert_eq!((to.x_min(), to.x_max(), to.y_max()), (0.0, 1.0, 1.0));
    // The patch goes on as itself, and one that stays inside moves nothing.
    let p = held
        .surface
        .point(scx_num::vector2d::Point2::new(0.65, -0.25));
    assert!(p.distance(Point3::new(5.0, -2.0, 0.0)) < 1e-12);
    assert_eq!(hold(&[ray(8.0, 4.0, 1.0, 0.0, 1.0)]).to, bx);
}

/// Issue #1252, t9: the rims of a turned cylinder and a turned cone offset along the wall, in 40 places. The
/// feet of a rim lie a rounding to either side of the box's own side, and were `NoFoot` where that is
/// outside. Up the wall a rim goes to the circle the distance along a ruling from it; off the wall it
/// leaves the surface, and a circle a real way past the rim still has no foot.
#[test]
fn a_faces_own_rim_is_offset_wherever_the_face_lies() {
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    for i in 0..40 {
        let k = f64::from(i);
        let o = Point3::new(0.37 * k - 3.0, 1.7 - 0.21 * k, 0.113 * k * k);
        let z = Vec3::new((0.3 * k).sin(), (0.7 * k).cos(), 0.9);
        let z = z.normalized().unwrap().as_vec();
        let at = |h: f64| Frame::new(o + z * h, z, Vec3::new(1.0, 0.2, 0.1)).unwrap();
        let (r, high) = (5.0 + 0.13 * k, 7.0);
        for lean in [0.0, (2.0 - r) / high] {
            let s = if lean == 0.0 {
                Surface::Cylinder(Cylinder::new(at(0.0), mm(r), Sense::Forward).unwrap())
            } else {
                Surface::Cone(Cone::new(at(0.0), mm(r), lean.atan(), Sense::Forward).unwrap())
            };
            let period = s.domain().u.period().unwrap();
            let dom = Extent2d::from_bounds(0.0, 0.0, period, high).unwrap();
            let circle = |h: f64| {
                let c = Circle::new(at(h), mm(r + lean * h), Sense::Forward);
                Curve::Circle(c.unwrap())
            };
            for (rim, up) in [(0.0, 1.0), (high, -1.0)] {
                // 0.5 along a ruling.
                let to = rim + up * 0.5 / lean.hypot(1.0);
                let name = format!("{i}, lean {lean}, rim {rim}");
                let both = [Side::Left, Side::Right]
                    .map(|side| offset(&s, &dom, &circle(rim), over, 0.5, side, 1e-5));
                let made: Vec<_> = both.iter().filter_map(|m| m.as_ref().ok()).collect();
                let off: Vec<_> = both.iter().filter_map(|m| m.as_ref().err()).collect();
                assert_eq!(off, [&GeodesicOffsetError::LeavesSurface], "{name}");
                for p in along(made[0], over) {
                    let h = (p - o).dot(z);
                    let from_axis = ((p - o) - z * h).length();
                    assert!((h - to).abs() <= 1e-5, "{name}: {h} not {to}");
                    assert!((from_axis - r - lean * to).abs() <= 1e-5, "{name}");
                }
                let past = circle(rim - up * 1e-3);
                let past = offset(&s, &dom, &past, over, 0.5, Side::Left, 1e-5);
                assert_eq!(past.unwrap_err(), GeodesicOffsetError::NoFoot, "{name}");
            }
        }
    }
}

/// A flat sheet 1000 wide as a net over the unit square, where a parameter of 1e-4 is 0.1 long, and
/// a line 1 in from each of its four sides. Offset 0.95 towards the side it ends 0.05 short of it;
/// 1.05 ends 0.05 past it, off the sheet, and is refused. The side itself is met to a tenth of the
/// tolerance, as a foot is. Asked as [`PastSide::Read`], the ends run on past it to 0.1.
#[test]
fn an_offset_that_ends_just_past_a_side_is_refused() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = 1000.0;
    let pts = vec![[0.0; 3], [0.0, w, 0.0], [w, 0.0, 0.0], [w, w, 0.0]];
    let net = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    // each with the sheet to its left and the side to its right
    for (from, along_side) in [
        ([100.0, 1.0], [800.0, 0.0]),
        ([w - 1.0, 100.0], [0.0, 800.0]),
        ([900.0, w - 1.0], [-800.0, 0.0]),
        ([1.0, 900.0], [0.0, -800.0]),
    ] {
        let p = Point3::new(from[0], from[1], 0.0);
        let d = Vec3::new(along_side[0], along_side[1], 0.0);
        let line = Curve::Line(Line::new(p, d).unwrap());
        let out = Vec3::new(d.y, -d.x, 0.0) * (1.0 / 800.0);
        for by in [0.95, 1.0, 1.0 + 5e-8] {
            let o = offset(&s, &dom, &line, over, by, Side::Right, 1e-6)
                .unwrap_or_else(|err| panic!("{from:?} {by}: {err:?}"));
            for q in along(&o, over) {
                assert!(
                    ((q - p).dot(out) - by).abs() <= 1e-6,
                    "{from:?} {by}: {q:?}"
                );
            }
        }
        for by in [1.0 + 2e-7, 1.00001, 1.05, 1.0999, 1.15] {
            assert_eq!(
                offset(&s, &dom, &line, over, by, Side::Right, 1e-6).unwrap_err(),
                GeodesicOffsetError::LeavesSurface,
                "{from:?} {by}"
            );
        }
        assert!(offset(&s, &dom, &line, over, 1.05, Side::Left, 1e-6).is_ok());
        let end = |by: f64, past: PastSide| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            geodesic_end(
                &s,
                &dom,
                &line,
                0.5,
                Approach::Above,
                mm(by),
                Side::Right,
                past,
                mm(1e-6),
                &mut budget,
                &stop,
            )
        };
        let off = Err(GeodesicOffsetError::LeavesSurface);
        assert_eq!(end(1.05, PastSide::Settled), off, "{from:?}");
        let (q, _) = end(1.05, PastSide::Read).unwrap();
        assert!(((q - p).dot(out) - 1.05).abs() <= 1e-6, "{from:?}: {q:?}");
        assert_eq!(end(1.15, PastSide::Read), off, "{from:?}");
    }
}

/// A line across a 20 by 10 sheet from side to side, in 40 places up to 1e5 from the origin: the
/// geodesics of its two ends run along the sheet's sides and end a rounding to either side of them,
/// one of the line's coordinates and not of the box's. Both offsets are the parallel lines.
#[test]
fn a_line_from_side_to_side_is_offset_wherever_the_sheet_lies() {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for i in 0..40 {
        let k = f64::from(i);
        let o = Point3::new(2500.7 * k, 1e5 - 2300.3 * k, 61.13 * k * k);
        let z = Vec3::new((0.3 * k).sin(), (0.7 * k).cos(), 0.9);
        let f = Frame::new(o, z, Vec3::new(1.0, 0.2, 0.1 * k)).unwrap();
        let s = Surface::Plane(Plane::new(f));
        let (u, v) = (1.7 * k - 30.0, 21.0 - 1.3 * k);
        let dom = Extent2d::from_bounds(u, v, u + 20.0, v + 10.0).unwrap();
        let at = |x: f64, y: f64| s.point(scx_num::vector2d::Point2::new(u + x, v + y));
        let (a, b) = (at(0.0, 5.0), at(20.0, 5.0));
        let line = Curve::Line(Line::new(a, b - a).unwrap());
        for side in [Side::Left, Side::Right] {
            let made = offset(&s, &dom, &line, over, 2.0, side, 1e-6)
                .unwrap_or_else(|err| panic!("{i} {side:?}: {err:?}"));
            for (j, p) in along(&made, over).into_iter().enumerate() {
                let q = line.point(j as f64 / 200.0);
                assert!((p.distance(q) - 2.0).abs() <= 1e-6, "{i} {side:?}: {p:?}");
            }
        }
    }
}

/// The seam of a whole turn is no side: a ruling 0.5 before it offset across it, and one 0.5 after
/// it back across it, to 5e-5 past the seam and farther.
#[test]
fn an_offset_that_ends_just_past_the_seam_is_on_the_surface() {
    let (s, dom) = wall();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for before in [0.1_f64, -0.1] {
        let (x, y) = (5.0 * before.cos(), -5.0 * before.sin());
        let up = Curve::Line(Line::new(Point3::new(x, y, 2.0), Vec3::new(0.0, 0.0, 6.0)).unwrap());
        let side = if before > 0.0 {
            Side::Right
        } else {
            Side::Left
        };
        for past in [-5e-5, 0.0, 5e-5, 1e-3] {
            let o = offset(&s, &dom, &up, over, 0.5 + past, side, 1e-6)
                .unwrap_or_else(|err| panic!("{before} {past}: {err:?}"));
            let th = past / 5.0 * before.signum();
            for p in along(&o, over) {
                let to = Point3::new(5.0 * th.cos(), 5.0 * th.sin(), p.z);
                assert!(p.distance(to) <= 1e-6, "{before} {past}: {p:?}");
            }
        }
    }
}

/// A net over the unit square whose points are `x(u)` across and 0 to 1 along, in the plane `z = 0`:
/// `xs` the poles of `x`, mirrored in `x = 0` with its parameter turned round where `mirrored`, its
/// two parameters changed over where `swapped`.
fn strip(xs: &[f64], mirrored: bool, swapped: bool) -> Surface {
    let n = xs.len();
    jointed(
        n - 1,
        &[vec![0.0; n], vec![1.0; n]].concat(),
        xs,
        mirrored,
        swapped,
    )
}

/// [`strip`] of more than one piece across: `xs` the poles of `x` at `degree` over `knots`.
fn jointed(degree: usize, knots: &[f64], xs: &[f64], mirrored: bool, swapped: bool) -> Surface {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let (xs, knots): (Vec<f64>, Vec<f64>) = if mirrored {
        (
            xs.iter().rev().map(|x| -x).collect(),
            knots.iter().rev().map(|k| 1.0 - k).collect(),
        )
    } else {
        (xs.to_vec(), knots.to_vec())
    };
    let (n, ys) = (xs.len(), [0.0, 1.0]);
    let across = KnotVector::new(degree, knots).unwrap();
    let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = if swapped {
        let pts = ys
            .iter()
            .flat_map(|&y| xs.iter().map(move |&x| [x, y, 0.0]));
        NurbsSurface::new(along, across, Net::new(2, n, pts.collect()).unwrap(), None)
    } else {
        let pts = xs
            .iter()
            .flat_map(|&x| ys.iter().map(move |&y| [x, y, 0.0]));
        NurbsSurface::new(across, along, Net::new(n, 2, pts.collect()).unwrap(), None)
    };
    Surface::Nurbs(net.unwrap().into())
}

/// The sheet `(2000 u^2, v, 0)` asked from `u = 1e-4` on, where it is 2e-5 from the line its speed
/// across falls to nothing at. An offset of a line 1e-5 inside that side, ending 2e-5 past it on the
/// net, is refused although the speed where it ends says 1e-7; one ending 8e-7 past it, within a
/// tenth of the tolerance, is built. The same on the sheet's mirror image and with the parameters
/// changed over, and towards the far side of the strip below `u = 1e-4`, where the speed grows.
#[test]
fn an_end_past_a_side_is_measured_over_the_whole_way_back_to_it() {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let off = GeodesicOffsetError::LeavesSurface;
    for (mirrored, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
        let s = strip(&[0.0, 0.0, 2000.0], mirrored, swapped);
        let name = format!("mirrored {mirrored}, swapped {swapped}");
        let asked = |lo: f64, hi: f64| {
            let (lo, hi) = if mirrored {
                (1.0 - hi, 1.0 - lo)
            } else {
                (lo, hi)
            };
            if swapped {
                Extent2d::from_bounds(0.0, lo, 1.0, hi).unwrap()
            } else {
                Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap()
            }
        };
        let line = |x: f64| {
            let x = if mirrored { -x } else { x };
            let p = Point3::new(x, 0.1, 0.0);
            Curve::Line(Line::new(p, Vec3::new(0.0, 0.8, 0.0)).unwrap())
        };
        let (down, up) = if mirrored == swapped {
            (Side::Left, Side::Right)
        } else {
            (Side::Right, Side::Left)
        };
        let lies_at = |o: &GeodesicOffset, x: f64, what: &str| {
            for p in along(o, over) {
                assert!((p.x.abs() - x).abs() <= 1e-6, "{name}, {what}: {p:?}");
            }
        };

        let (dom, from) = (asked(1e-4, 1.0), line(3e-5));
        for by in [2.999e-5, 2.995e-5, 1.25e-5] {
            let made = offset(&s, &dom, &from, over, by, down, 1e-5);
            assert_eq!(made.unwrap_err(), off, "{name}, {by}");
        }
        for by in [5e-6, 1e-5, 1.08e-5] {
            let made = offset(&s, &dom, &from, over, by, down, 1e-5)
                .unwrap_or_else(|err| panic!("{name}, {by}: {err:?}"));
            lies_at(&made, 3e-5 - by, &format!("{by}"));
        }
        let end = |by: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            geodesic_end(
                &s,
                &dom,
                &from,
                0.5,
                Approach::Above,
                mm(by),
                down,
                PastSide::Settled,
                mm(1e-5),
                &mut budget,
                &stop,
            )
        };
        assert_eq!(end(2.999e-5), Err(off.clone()), "{name}");
        assert!(end(1.08e-5).is_ok(), "{name}");

        let (dom, from) = (asked(0.0, 1e-4), line(1e-5));
        let made = offset(&s, &dom, &from, over, 1.08e-5, up, 1e-5)
            .unwrap_or_else(|err| panic!("{name}, up: {err:?}"));
        lies_at(&made, 2.08e-5, "up");
        let made = offset(&s, &dom, &from, over, 1.25e-5, up, 1e-5);
        assert_eq!(made.unwrap_err(), off, "{name}, up");
    }
}

/// A flat sheet whose lines across lean at 6 to 1 to its sides: an end 8e-7 past a side, square to it,
/// is 4.9e-6 from the side along such a line. It is built at a tolerance of 1e-5, and one 1.2e-6 past
/// is not.
#[test]
fn an_end_past_a_slanted_sheets_side_is_measured_square_to_it() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0; 3],
        [0.0, 10.0, 0.0],
        [10.0, 60.0, 0.0],
        [10.0, 70.0, 0.0],
    ];
    let net = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let from = Point3::new(1e-4, 2.0, 0.0);
    let line = Curve::Line(Line::new(from, Vec3::new(0.0, 6.0, 0.0)).unwrap());
    let to = |past: f64| offset(&s, &dom, &line, over, 1e-4 + past, Side::Left, 1e-5);
    for past in [1e-12, 1e-7, 8e-7] {
        assert!(to(past).is_ok(), "{past}: {:?}", to(past).err());
    }
    for past in [1.2e-6, 5e-6] {
        assert_eq!(
            to(past).unwrap_err(),
            GeodesicOffsetError::LeavesSurface,
            "{past}"
        );
    }
}

/// A sheet whose first 1e-4 of the parameter is a loop 0.03 round that comes back to where it
/// began, asked from the loop's end on. An offset that runs round the loop ends 5e-7 from the side in
/// space and a whole round from it on the sheet: it is refused.
#[test]
fn an_end_near_a_side_in_space_and_far_from_it_on_the_sheet_is_refused() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let t = 1e-4;
    let across = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, t, t, t, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let round = [[0.0, 0.0], [-0.01, 0.01], [-0.01, -0.01], [0.0, 0.0]];
    let on = [[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]];
    let pts = (round.iter().chain(&on))
        .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
        .collect();
    let net = NurbsSurface::new(across, up, Net::new(7, 2, pts).unwrap(), None).unwrap();
    let s = Surface::Nurbs(net.into());
    let at = |u: f64| s.point(scx_num::vector2d::Point2::new(u, 0.5));
    let steps = 20_000;
    let length: f64 = (0..steps)
        .map(|i| [i, i + 1].map(|i| at(t * f64::from(i) / f64::from(steps))))
        .map(|[a, b]| a.distance(b))
        .sum();
    assert!(length > 0.02, "{length}");
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let inside = 1e-3;
    let from = Point3::new(inside, inside, 0.1);
    let line = Curve::Line(Line::new(from, Vec3::new(0.0, 0.0, 0.8)).unwrap());
    let to = |dom: &Extent2d, past: f64| {
        let by = inside * 2.0_f64.sqrt() + past;
        offset(&s, dom, &line, over, by, Side::Left, 1e-5)
    };
    // on the whole net it is built, and its end is beside the side
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let round = to(&whole, length - 5e-7).unwrap();
    for p in along(&round, over) {
        assert!(p.x.hypot(p.y) <= 2e-6, "{p:?}");
    }
    let asked = Extent2d::from_bounds(t, 0.0, 1.0, 1.0).unwrap();
    for past in [length - 5e-7, 0.5 * length, 2e-6] {
        assert_eq!(
            to(&asked, past).unwrap_err(),
            GeodesicOffsetError::LeavesSurface,
            "{past}"
        );
    }
    assert!(to(&asked, 5e-7).is_ok());
}

/// A generator moved along a direction, whose partials over a box are not read: an end a rounding
/// past its top is built and one farther out is refused, as on a net.
#[test]
fn an_offset_ends_at_the_top_of_an_extruded_curve() {
    use scx_nurbs::KnotVector;
    let arch = |z: f64| {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let p = vec![[0.0, 0.0, z], [10.0, 5.0, z], [20.0, 0.0, z]];
        Curve::Nurbs(NurbsCurve::new(k, p, None).unwrap().into())
    };
    let up = Extent1d::new(0.0, 10.0).unwrap();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let wall = scx_surface::Extrusion::new(&arch(0.0), unit, Vec3::Z, up).unwrap();
    let s = Surface::from(scx_surface::Procedural::new(wall).unwrap());
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
    let from = arch(9.0);
    let over = Extent1d::new(0.1, 0.9).unwrap();
    for by in [0.5, 1.0, 1.0 + 1e-12, 1.0 + 8e-8] {
        let made = offset(&s, &dom, &from, over, by, Side::Left, 1e-6)
            .unwrap_or_else(|err| panic!("{by}: {err:?}"));
        for p in along(&made, over) {
            assert!((p.z - 9.0 - by).abs() <= 1e-6, "{by}: {p:?}");
        }
    }
    for by in [1.0 + 1.2e-7, 1.0001] {
        let made = offset(&s, &dom, &from, over, by, Side::Left, 1e-6);
        assert_eq!(
            made.unwrap_err(),
            GeodesicOffsetError::LeavesSurface,
            "{by}"
        );
    }
}

/// Where the geodesics square to the line along y through `(x, 0.1, z)` leave `s`, asked at the
/// line's middle: the foot after it was put on a joint.
fn leaves_at(s: &Surface, dom: &Extent2d, [x, y, z]: [f64; 3], tol: f64) -> Point3 {
    let line = Line::new(Point3::new(x, y - 0.4, z), Vec3::new(0.0, 0.8, 0.0)).unwrap();
    geodesic_leaves(
        s,
        dom,
        &Curve::Line(line),
        0.5,
        Approach::Above,
        Side::Right,
        mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .0
}

/// Lines at `x` on a flat [`jointed`] sheet, asked at the tolerance 1e-5: the feet are at `foot`, and
/// each offset ends its distance from there to a tenth of the tolerance. The same on the mirror
/// image and with the parameters changed over.
fn starts(degree: usize, knots: &[f64], xs: &[f64], lines: &[(f64, f64, &[f64])]) {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    for (mirrored, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
        let s = jointed(degree, knots, xs, mirrored, swapped);
        let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sign = if mirrored { -1.0 } else { 1.0 };
        for &(x, foot, offsets) in lines {
            let name = format!("mirrored {mirrored}, swapped {swapped}, {x}");
            let at = leaves_at(&s, &dom, [sign * x, 0.5, 0.0], 1e-5).x;
            assert!((at - sign * foot).abs() <= 1e-10, "{name}: foot at {at:e}");
            let from = Point3::new(sign * x, 0.1, 0.0);
            let line = Curve::Line(Line::new(from, Vec3::new(0.0, 0.8, 0.0)).unwrap());
            for &by in offsets {
                let side = if (by > 0.0) ^ mirrored ^ swapped {
                    Side::Right
                } else {
                    Side::Left
                };
                let made = offset(&s, &dom, &line, over, by.abs(), side, 1e-5)
                    .unwrap_or_else(|err| panic!("{name}, {by}: {err:?}"));
                for p in along(&made, over) {
                    let off = p.x - sign * (foot + by);
                    assert!(off.abs() <= 1e-6, "{name}, {by}: {p:?} off {off:e}");
                }
            }
        }
    }
}

/// Issue #4962: `x = 0.00005 (u - 0.49) + 20 (u - 0.49)^3` up to a joint at `u = 0.5`, 2.05e-5 from
/// where its speed is least. By the speed at a foot there the joint is 5e-7 away, and the foot was put
/// on it: every offset came out 2.05e-5 off at a tolerance of 1e-5. A foot 9e-7 below the
/// joint or 4e-7 above is still put on it.
#[test]
fn a_start_is_put_on_a_joint_only_where_the_way_there_is_short() {
    let x = |u: f64| 0.00005 * (u - 0.49) + 20.0 * (u - 0.49_f64).powi(3);
    let dx = |u: f64| 0.00005 + 60.0 * (u - 0.49_f64).powi(2);
    let joint = x(0.5);
    let xs = [
        x(0.0),
        x(0.0) + dx(0.0) / 6.0,
        joint - dx(0.5) / 6.0,
        joint,
        joint + dx(0.5) / 6.0,
        5.0,
        10.0,
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let by: &[f64] = &[1.0, 0.001, -0.001];
    let lines: [(f64, f64, &[f64]); 10] = [
        (0.0, 0.0, by),
        (-1e-6, -1e-6, by),
        (1e-9, 1e-9, by),
        (1e-8, 1e-8, by),
        (1e-6, 1e-6, by),
        (joint - 1.2e-6, joint - 1.2e-6, by),
        (joint - 9e-7, joint, by),
        (joint, joint, by),
        (joint + 4e-7, joint, by),
        (joint + 1.2e-6, joint + 1.2e-6, by),
    ];
    starts(3, &knots, &xs, &lines);
}

/// `x = 2000 u^2` up to a joint at `u = 1e-4`, `x = 2e-5`: a foot at `x = 1e-8` has the sheet's own
/// end, where the speed is nothing, 1e-8 away. Put there, no geodesic left it
/// ([`GeodesicOffsetError::Singular`]); it stays where it is.
#[test]
fn a_start_is_not_put_where_the_surface_is_singular() {
    let (t, joint) = (1e-4, 2e-5);
    let xs = [0.0, 0.0, joint, joint + 0.2 * (1.0 - t), 10.0];
    let knots = [0.0, 0.0, 0.0, t, t, 1.0, 1.0, 1.0];
    let lines: [(f64, f64, &[f64]); 3] = [
        (1e-8, 1e-8, &[1.0, 0.001]),
        (joint - 5e-7, joint, &[1.0, 0.001, -1e-5]),
        (joint + 5e-7, joint, &[1.0, 0.001, -1e-5]),
    ];
    starts(2, &knots, &xs, &lines);
}

/// A piece between joints at 0.5 and 0.51, `x = 1e-5 t + 1.8 t^3` from the first: at `t = 0.0055`
/// the second is nearer by the parameter and 1.5e-6 away, the first 3.5e-7. The foot is put on the
/// first.
#[test]
fn a_start_is_put_on_the_joint_behind_where_the_nearer_one_is_too_far() {
    let x = |t: f64| 1e-5 * t + 1.8 * t.powi(3);
    let (w, slope) = (0.01, 1e-5 + 5.4 * 0.01_f64.powi(2));
    let xs = [
        -10.0,
        -5.0,
        -1e-5 / 6.0,
        0.0,
        1e-5 * w / 3.0,
        x(w) - slope * w / 3.0,
        x(w),
        x(w) + slope * 0.49 / 3.0,
        5.0,
        10.0,
    ];
    let knots = [
        0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 0.51, 0.51, 0.51, 1.0, 1.0, 1.0, 1.0,
    ];
    let lines: [(f64, f64, &[f64]); 1] = [(x(0.0055), 0.0, &[-1.0])];
    starts(3, &knots, &xs, &lines);
}

/// A flat sheet with joints both ways that cross at `(5, 5)`: a foot near both is put on both only
/// where the whole move is no longer than 1e-6, and else on the nearer one.
#[test]
fn a_start_near_two_joints_moves_no_farther_than_near_one() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let ends = [0.0, 5.0, 10.0];
    let pts = ends.iter().flat_map(|&x| ends.map(|y| [x, y, 0.0]));
    let net = NurbsSurface::new(k(), k(), Net::new(3, 3, pts.collect()).unwrap(), None).unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
        for (dx, dy, to) in [
            (6e-7, 7e-7, [0.0, 0.0]),
            (8e-7, 7e-7, [8e-7, 0.0]),
            (7e-7, 8e-7, [0.0, 8e-7]),
            (1e-12, 9.9e-7, [0.0, 0.0]),
            (1.1e-6, 1e-12, [1.1e-6, 0.0]),
        ] {
            let p = leaves_at(&s, &dom, [5.0 + sx * dx, 5.0 + sy * dy, 0.0], 1e-5);
            let off = (p.x - 5.0 - sx * to[0]).hypot(p.y - 5.0 - sy * to[1]);
            assert!(off <= 1e-13, "{dx} {dy}: {p:?}");
        }
    }
}

/// A cylinder's quarters meet at its seam and at three rulings more: a foot within 1e-6 of any of
/// them, to either side, is put on it, the seam in four places, and one 1.2e-6 away is not.
#[test]
fn a_start_beside_a_cylinders_seam_is_put_on_it_as_on_its_other_joints() {
    let r = 5.0;
    for turned in 0..4 {
        let (sin, cos) = (0.3 + f64::from(turned) * std::f64::consts::FRAC_PI_2).sin_cos();
        let (ahead, left) = (Vec3::new(cos, 0.0, sin), Vec3::new(-sin, 0.0, cos));
        let axis = Vec3::new(0.0, 1.0, 0.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), axis, ahead).unwrap();
        let s = Surface::Cylinder(Cylinder::new(frame, mm(r), Sense::Forward).unwrap());
        let round = s.domain().u.period().unwrap();
        let dom = Extent2d::from_bounds(0.0, -10.0, round, 10.0).unwrap();
        for quarter in 0..4 {
            let to = [ahead, left, -ahead, -left][quarter];
            let beside = [left, -ahead, -left, ahead][quarter];
            for (by, moved) in [
                (0.0, false),
                (1e-12, true),
                (-1e-12, true),
                (9e-7, true),
                (-9e-7, true),
                (1.2e-6, false),
                (-1.2e-6, false),
            ] {
                let at = (to + beside * (by / r)).normalized().unwrap();
                let p = Vec3::from(at) * r;
                let foot = leaves_at(&s, &dom, [p.x, 0.5, p.z], 1e-5);
                let want = if moved { to * r } else { p };
                let off = (foot.x - want.x).hypot(foot.z - want.z);
                assert!(off <= 1e-11, "{turned} {quarter} {by}: off {off:e}");
            }
        }
    }
}

/// The offset of [`strip_and_quarter`], whose partials are not read and whose joint is its base's:
/// a foot near it is put on it, and one 1.5e-6 away is not.
#[test]
fn a_start_beside_an_offset_surfaces_joint_is_put_on_it() {
    let base = strip_and_quarter();
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let moved = scx_surface::Offset::new(base, mm(1.0), dom, 1e-7, &mut budget, &stop).unwrap();
    let s = Surface::from(scx_surface::Procedural::new(moved).unwrap());
    let z = s.point(scx_num::vector2d::Point2::new(0.5, 1.0)).z;
    for (y, to) in [
        (1e-11, 0.0),
        (-1e-11, 0.0),
        (3e-7, 0.0),
        (-3e-7, 0.0),
        (-1.5e-6, -1.5e-6),
    ] {
        let line = Line::new(Point3::new(1.0, y, z), Vec3::new(6.0, 0.0, 0.0)).unwrap();
        let (foot, _) = geodesic_leaves(
            &s,
            &dom,
            &Curve::Line(line),
            0.5,
            Approach::Above,
            Side::Left,
            mm(1e-5),
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!((foot.y - to).abs() <= 1e-9, "{y}: {foot:?}");
    }
}

/// The sheet `x = 0.00005 (u - c) + 20 (u - c)^3` up to a joint, whose speed is least at `u = c`, where
/// `x = 0` and the parameter lines do not bend, and on from there with the same tangent to `far`; the
/// parameters changed over if `swapped`.
fn slowest_at(c: f64, joint: f64, far: [f64; 2], swapped: bool) -> Surface {
    let x = |u: f64| 0.00005 * (u - c) + 20.0 * (u - c).powi(3);
    let dx = |u: f64| 0.00005 + 60.0 * (u - c).powi(2);
    let (a, b) = (joint / 3.0, (1.0 - joint) / 3.0);
    let xs = [
        x(0.0),
        x(0.0) + dx(0.0) * a,
        x(joint) - dx(joint) * a,
        x(joint),
        x(joint) + dx(joint) * b,
        far[0],
        far[1],
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, joint, joint, joint, 1.0, 1.0, 1.0, 1.0];
    jointed(3, &knots, &xs, false, swapped)
}

/// A joint just past the slowest place, which the step there reaches though it is half as long again as the
/// one whose bend was read: two step counts agreed on an end 2.3e-5 off at a tolerance of 1e-5.
#[test]
fn a_step_cut_at_a_joint_is_no_longer_than_the_bend_allows() {
    const SLOWEST: f64 = 0.49;
    let x = |u: f64| 0.001 * (u - SLOWEST) + 20.0 * (u - SLOWEST).powi(3);
    let dx = |u: f64| 0.001 + 60.0 * (u - SLOWEST).powi(2);
    let joint = SLOWEST + 0.001_630_24;
    let (a, b) = (joint / 3.0, (1.0 - joint) / 3.0);
    let xs = [
        x(0.0),
        x(0.0) + dx(0.0) * a,
        x(joint) - dx(joint) * a,
        x(joint),
        x(joint) + dx(joint) * b,
        5.0,
        10.0,
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, joint, joint, joint, 1.0, 1.0, 1.0, 1.0];
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for swapped in [false, true] {
        let s = jointed(3, &knots, &xs, false, swapped);
        let (from, length) = (x(SLOWEST - 0.000_394_773), 0.037_433_6);
        let at = |x: f64| Point3::new(x, 0.5, 0.0);
        let g = geodesic_from(
            &s,
            &dom,
            at(from),
            Vec3::new(1.0, 0.0, 0.0),
            mm(length),
            mm(1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let (_, ran) = span(&g.curve);
        let off = g.curve.point(ran).distance(at(from + length));
        assert!(off <= 1e-6, "swapped {swapped}: off {off:e}");
    }
}

/// Issue #5061: geodesics on [`slowest_at`]: each from `x = 0` or to either side of it is as long as
/// asked, over the slow place and away from it, a joint near or not. The step from there read no bend
/// and took all the sheet: `LeavesSurface`, or ends that jumped about as the count doubled.
#[test]
fn a_geodesic_settles_from_and_across_where_the_speed_is_least() {
    for (c, joint) in [(0.49, 0.5), (0.49, 0.6), (0.3, 0.7)] {
        let s = slowest_at(c, joint, [7.0, 12.0], false);
        let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        for from in [0.0, 1e-10, 1e-8, 1e-6, -1e-10, -1e-8, -1e-6, -1e-4] {
            for by in [0.4, 0.01, 0.001, -0.001, -0.01, -0.4_f64] {
                let g = geodesic_from(
                    &s,
                    &dom,
                    Point3::new(from, 0.5, 0.0),
                    Vec3::new(by, 0.0, 0.0),
                    mm(by.abs()),
                    mm(1e-5),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|err| panic!("{c} {joint} {from:e} {by}: {err:?}"));
                let (_, ran) = span(&g.curve);
                let off = g.curve.point(ran).x - from - by;
                assert_eq!(ran, by.abs(), "{c} {joint} {from:e} {by}");
                assert!(off.abs() <= 1e-5, "{c} {joint} {from:e} {by}: off {off:e}");
            }
        }
    }
}

/// Lines beside the slowest place of [`slowest_at`], found among random ones, whose offsets ended 1.4e-5
/// to 1.3e-4 off at a tolerance of 1e-5: one step too long beside that place, and two step counts
/// that agreed on an end that was wrong. Each is right to a tenth of the tolerance.
#[test]
fn an_offset_across_where_the_speed_is_least_does_not_settle_on_a_wrong_end() {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for (joint, from, by) in [
        (0.5, 8.5e-8, -0.021),
        (0.5, -1.6e-6, 0.0012),
        (0.52, 1.5e-8, -0.0034),
        (0.52, 4.1e-7, -0.0024),
        (0.52, 6.2e-7, -0.0098),
        (0.6, -1.5e-8, 0.0028),
        (0.6, 5.3e-8, -0.013_f64),
    ] {
        let s = slowest_at(0.49, joint, [5.0, 10.0], false);
        let at = Point3::new(from, 0.1, 0.0);
        let line = Curve::Line(Line::new(at, Vec3::new(0.0, 0.8, 0.0)).unwrap());
        let side = if by > 0.0 { Side::Right } else { Side::Left };
        let made = offset(&s, &dom, &line, over, by.abs(), side, 1e-5)
            .unwrap_or_else(|err| panic!("{joint} {from:e} {by}: {err:?}"));
        for p in along(&made, over) {
            let off = p.x - from - by;
            assert!(off.abs() <= 1e-6, "{joint} {from:e} {by}: off {off:e}");
        }
    }
}

/// On [`slowest_at`] (`c = 0.49`), the end of the geodesic that leaves the line through `(x, 0.5, 0)` along
/// `way` there, `by` to its left (right below 0) at a tolerance of 1e-5: how far it is from where it
/// should be, and the units it took.
fn slowest_end(joint: f64, swapped: bool, x: f64, way: Vec3, by: f64) -> (f64, u64) {
    let s = slowest_at(0.49, joint, [5.0, 10.0], swapped);
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let from = Point3::new(x, 0.5, 0.0);
    let line = Curve::Line(Line::new(from - way * 0.1, way * 0.2).unwrap());
    let side = if (by > 0.0) == swapped {
        Side::Right
    } else {
        Side::Left
    };
    let mut budget = Budget::unlimited();
    let (p, _) = geodesic_end(
        &s,
        &dom,
        &line,
        0.5,
        Approach::Above,
        mm(by.abs()),
        side,
        PastSide::Settled,
        mm(1e-5),
        &mut budget,
        &Stop::new(),
    )
    .unwrap_or_else(|err| panic!("{joint} {swapped}, {x:e} {way:?} {by}: {err:?}"));
    let to = from + Vec3::new(-way.y, way.x, 0.0) * by;
    (p.distance(to), budget.used())
}

/// Ends whose ways cross the slowest place of [`slowest_at`] at a slant, most of them found among random
/// ones: only a part of the speed is across it. By the bend at a step's start the first five ended 0.3
/// to 1.9 off, and the next three were refused. By the stages' bend at the whole speed alone the last
/// three ended 1.7e-3 and 5.2e-2 off.
#[test]
fn a_geodesic_across_where_the_speed_is_least_at_a_slant_ends_where_it_should() {
    for (joint, x, degrees, by) in [
        (
            0.5,
            0.0,
            58.495_172_499_845_93_f64,
            0.018_316_630_603_350_578,
        ),
        (0.5, 0.0, 58.0, 0.018),
        (0.5, 0.0, 139.18, 0.0223),
        (0.5, 0.0, 45.8, 0.0108),
        (0.52, 1.47e-8, 179.26, 0.0237),
        (0.6, 7.62e-7, 10.96, 0.102),
        (0.5, -2.26e-7, 85.61, -0.002),
        (0.6, 0.0, 126.64, -0.134),
        (0.5, -1e-6, 10.0, -0.3),
        (0.5, 0.0, 10.0, -0.01),
        (0.5, 0.0, 170.0, -0.01),
    ] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        for swapped in [false, true] {
            let (off, _) = slowest_end(joint, swapped, x, Vec3::new(cos, sin, 0.0), by);
            assert!(
                off <= 1e-6,
                "{joint} {swapped}, {x:e} {degrees} {by}: off {off:e}"
            );
        }
    }
}

/// Geodesics exactly along one parameter's line of [`slowest_at`] and a hair off, where the other
/// parameter's speed is 0 or nearly: each ends where it should, a hair off for the same work, and for
/// no more than one at 60 degrees from the same place.
#[test]
fn a_geodesic_along_a_parameter_line_or_a_hair_off_takes_no_shorter_steps() {
    let way = |x: f64, y: f64| Vec3::new(x, y, 0.0) * (1.0 / x.hypot(y));
    for swapped in [false, true] {
        for (x, by) in [0.0, 1e-6, -1e-6, 0.3]
            .iter()
            .flat_map(|&x| [(x, 0.01), (x, 0.3)])
        {
            // the line is square to the way
            let end = |x0: f64, y: f64| slowest_end(0.5, swapped, x, way(y, -x0), by);
            let (_, slanted) = end(1.0, 2.0);
            for along_u in [false, true] {
                let off_by = |hair: f64| {
                    if along_u {
                        end(1.0, hair)
                    } else {
                        end(hair, 1.0)
                    }
                };
                let (_, exact) = off_by(0.0);
                let name = format!("{swapped} {x:e} {by} {along_u}");
                assert!(exact <= slanted + slanted / 10, "{name}: {exact} {slanted}");
                for hair in [0.0, 1e-12, -1e-12, 1e-9, -1e-9, 1e-6, -1e-6] {
                    let (off, units) = off_by(hair);
                    assert!(off <= 1e-6, "{name} {hair:e}: off {off:e}");
                    assert!(
                        units <= exact + exact / 20,
                        "{name} {hair:e}: {units} {exact}"
                    );
                }
            }
        }
    }
}

/// The same on an ordinary curved sheet, 12 by 12 and 2 high at its middle, from the middle, where the
/// way keeps to the parameter line, and from a place where it leaves it: each as at a tolerance a
/// hundred times finer.
#[test]
fn a_geodesic_along_a_parameter_line_of_a_curved_sheet_takes_no_shorter_steps() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let k = || scx_nurbs::KnotVector::new(3, knots.clone()).unwrap();
    let rows = [(0.0, 0.0), (3.0, 0.5), (6.0, 2.0), (9.0, 0.5), (12.0, 0.0)];
    let pts = (rows.iter())
        .flat_map(|&(x, a)| rows.iter().map(move |&(y, b)| [x, y, a * b]))
        .collect();
    let net = NurbsSurface::new(k(), k(), Net::new(5, 5, pts).unwrap(), None).unwrap();
    let dom = net.domain();
    let s = Surface::Nurbs(net.into());
    for (u, v) in [(0.5, 0.5), (0.3, 0.35)] {
        let jet = s.jet::<1>(scx_num::vector2d::Point2::new(u, v), [Approach::Above; 2]);
        let [su, sv] = [(1, 0), (0, 1)].map(|(i, j)| {
            let d = jet.get(i, j).unwrap();
            Vec3::new(d.x, d.y, d.z) * (1.0 / d.length())
        });
        let from = s.point(scx_num::vector2d::Point2::new(u, v));
        let go = |way: Vec3, tol: f64| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let g = geodesic_from(&s, &dom, from, way, mm(4.0), mm(tol), &mut budget, &stop)
                .unwrap_or_else(|err| panic!("{u} {v} {way:?}: {err:?}"));
            assert_eq!(span(&g.curve).1, 4.0);
            (g.curve.point(4.0), budget.used())
        };
        let (_, slanted) = go(su + sv * 0.6, 1e-5);
        for (one, other) in [(su, sv), (sv, su)] {
            let (_, exact) = go(one, 1e-5);
            assert!(exact <= slanted + slanted / 2, "{u} {v}: {exact} {slanted}");
            for hair in [0.0, 1e-12, -1e-9, 1e-6] {
                let way = one + other * hair;
                let (p, units) = go(way, 1e-5);
                let off = p.distance(go(way, 1e-7).0);
                assert!(off <= 1e-6, "{u} {v} {hair:e}: off {off:e}");
                assert!(
                    units <= exact + exact / 20,
                    "{u} {v} {hair:e}: {units} {exact}"
                );
            }
        }
    }
}
