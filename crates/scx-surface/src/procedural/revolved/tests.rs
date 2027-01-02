// Written for solidcorex. Apache-2.0.
//! The revolved offset against closed forms: a sphere's meridian grown and shrunk (`r + d`,
//! square at the poles), an oblate spheroid's meridian against the exact normal offset of
//! the ellipse, a NURBS ball's net read as a revolution and offset to the ball of `r + d`;
//! and the typed refusals (a fold past the radius of curvature, a cone's apex, a generator
//! off its half-plane, a net that is not a revolution).

use core::f64::consts::FRAC_1_SQRT_2 as H;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos as cos_of, hypot, sin_cos, tan};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::Surface;
use crate::procedural::{Definition, Procedural, Revolution};

/// Loose, so the debug build's fits stay short.
const AIM: f64 = 1e-4;

/// The half meridian of an ellipse of semi-axes `a` (radial, along x) and `c` (along z),
/// south pole to north pole: two rational quarters.
fn half_ellipse(a: f64, c: f64) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, -c],
            [a, 0.0, -c],
            [a, 0.0, 0.0],
            [a, 0.0, c],
            [0.0, 0.0, c],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap()
}

fn revolution(g: &NurbsCurve<3>) -> Surface {
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(g.clone())),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(
        Procedural::new(Definition::Revolution(r)).unwrap(),
    ))
}

fn offset(s: &Surface, d: f64) -> Result<Option<RevolvedOffset>, RevolvedError> {
    let mut budget = Budget::new(50_000_000);
    offset_revolved(s, d, AIM, Proofs::Prove, &mut budget, &Stop::new())
}

fn samples() -> impl Iterator<Item = f64> {
    (0..=64).map(|k| f64::from(k) / 64.0)
}

/// The point at `v` of the meridian, and its exact offset by `d` along the ellipse's outward
/// normal.
fn ellipse_offset(g: &NurbsCurve<3>, a: f64, c: f64, v: f64, d: f64) -> Point3 {
    let p = Point3::from_array(g.point_over(v, Approach::Above));
    let grad = Vec3::new(p.x / (a * a), 0.0, p.z / (c * c));
    p + grad * (d / grad.length())
}

#[test]
fn sphere_grows_and_shrinks_to_concentric_spheres() {
    let g = half_ellipse(2.0, 2.0);
    let s = revolution(&g);
    for d in [1.0, -0.5, 1.5] {
        let off = offset(&s, d).unwrap().unwrap();
        assert!(off.bound <= AIM, "{}", off.bound);
        let tol = off.bound + 1e-12;
        for v in samples() {
            for u in [0.0, 0.3, 0.71] {
                let p = off.surface.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (2.0 + d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
            }
        }
        // The poles are on the axis exactly, the meridian square to it there.
        for v in [0.0, 1.0] {
            let p = off.meridian.point_over(v, Approach::Above);
            assert_eq!((p[0], p[1]), (0.0, 0.0), "pole at {v}");
            assert!((p[2].abs() - (2.0 + d)).abs() <= tol);
        }
        assert!(matches!(off.surface, Surface::Procedural(_)));
    }
}

#[test]
fn oblate_spheroid_meridian_is_the_exact_offset() {
    let (a, c) = (6.0, 3.0);
    let g = half_ellipse(a, c);
    let s = revolution(&g);
    // The least radius of curvature is c^2/a = 1.5: grown by 1 and shrunk by 1 both hold.
    for d in [1.0, -1.0] {
        let off = offset(&s, d).unwrap().unwrap();
        let tol = off.bound + 1e-12;
        for v in samples() {
            let want = ellipse_offset(&g, a, c, v, d);
            let got = Point3::from_array(off.meridian.point_over(v, Approach::Above));
            assert!(
                (got - want).length() <= tol,
                "d {d} at {v}: {got:?} vs {want:?}"
            );
            // The surface at the seam is the meridian; elsewhere, its turn about the axis.
            let p = off.surface.point(Point2::new(0.37, v));
            let radial = (p.x * p.x + p.y * p.y).sqrt();
            assert!((radial - want.x).abs() <= tol && (p.z - want.z).abs() <= tol);
        }
    }
}

#[test]
fn fold_past_the_radius_of_curvature_is_refused() {
    let g = half_ellipse(6.0, 3.0);
    let s = revolution(&g);
    // Shrunk by 2 > 1.5 the meridian folds at the rim.
    let e = offset(&s, -2.0).unwrap_err();
    assert!(matches!(e, RevolvedError::Fold { .. }), "{e:?}");
    assert_eq!(e.kind(), ErrorKind::Refused);
    // A sphere shrunk past its centre folds everywhere: a collapse, its radius 2 at most.
    let e = offset(&revolution(&half_ellipse(2.0, 2.0)), -3.0).unwrap_err();
    let RevolvedError::Collapses { radius } = e else {
        panic!("{e:?}");
    };
    assert!((2.0 - 1e-9..3.0).contains(&radius), "{radius}");
    assert_eq!(e.kind(), ErrorKind::Refused);
}

/// The pin's WR-567 (`SurfOfRevolution` `OffsetCollapses`) against the closed form: a
/// sphere's meridian has radius of curvature `r` everywhere, so its offset by `d` collapses
/// everywhere exactly when `|d| + tol >= r` inward; an oblate spheroid's meridian (semi-axes
/// 6 and 3) has radii of curvature from `c^2 / a = 1.5` at the rim to `a^2 / c = 12` at the
/// poles, so it collapses everywhere only past 12, and a fold short of that is no collapse.
#[test]
fn an_offset_past_every_centre_of_curvature_collapses_everywhere() {
    let stop = Stop::new();
    let whole = |s: &Surface, d: f64, tol: f64| {
        let mut budget = Budget::new(1_000_000);
        collapses_everywhere(s, d, tol, &mut budget, &stop).unwrap()
    };
    let ball = revolution(&half_ellipse(2.0, 2.0));
    for d in [-2.5, -3.0, -40.0] {
        let r = whole(&ball, d, 1e-7).unwrap();
        assert!((2.0 - 1e-9..-d).contains(&r), "d {d}: {r}");
    }
    // At the radius itself the widening by the tolerance decides it: 1e-1 is proved, while
    // 1e-7 is within the enclosures' width and stays undecided, so no collapse is claimed.
    assert!(whole(&ball, -2.0, 1e-1).is_some());
    assert_eq!(whole(&ball, -2.0, 1e-7), None);
    for d in [-2.0 + 1e-6, -1.0, 0.0, 1.0, 3.0] {
        assert_eq!(whole(&ball, d, 1e-7), None, "d {d}");
    }
    let oblate = revolution(&half_ellipse(6.0, 3.0));
    for d in [-2.0, -11.0, 2.0] {
        assert_eq!(whole(&oblate, d, 1e-7), None, "d {d}");
    }
    let r = whole(&oblate, -12.5, 1e-7).unwrap();
    assert!((12.0 - 1e-9..12.5).contains(&r), "{r}");
    // A surface that is no revolution has no such collapse.
    let plane = Surface::Plane(crate::Plane::new(Frame::WORLD));
    assert_eq!(whole(&plane, -1.0, 1e-7), None);
}

/// A cone of half angle `α`, `tan α = 1/2`: apex `(0, 0, 2)` down to the rim `(1, 0, 0)`.
fn cone_generator() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 2.0], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap()
}

/// Outward (its natural normal points up and out here, so `d < 0`) the apex's offset leaves
/// the axis: a ball's cap, refused by name.
#[test]
fn cone_apex_whose_offset_leaves_the_axis_is_refused() {
    let e = offset(&revolution(&cone_generator()), -0.5).unwrap_err();
    assert_eq!(e, RevolvedError::Apex { at: 0.0 });
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

/// The same offset taken with its rim (row PF7215): the whole generator's, its end where the
/// tip's normal goes, `d cos` off the axis and `d sin` along it, for a rim wider than the least
/// asked and no other.
#[test]
fn a_cones_offset_is_taken_with_its_rim() {
    let (cos, sin) = (2.0 / 5.0_f64.sqrt(), 1.0 / 5.0_f64.sqrt());
    let taken = |least: f64| {
        let s = revolution(&cone_generator());
        let mut budget = Budget::unlimited();
        offset_revolved_rimmed(
            &s,
            -0.5,
            (AIM, least),
            Proofs::Prove,
            &mut budget,
            &Stop::new(),
        )
    };
    let made = taken(1e-6).unwrap().unwrap();
    let ends = made.meridian.domain();
    assert_eq!((ends.min(), ends.max()), (0.0, 1.0));
    let tip = Point3::from_array(made.meridian.point_over(0.0, Approach::Above));
    let (off, along) = (hypot(tip.x, tip.y), tip.z - 2.0);
    assert!((off - 0.5 * cos).abs() <= made.bound + 1e-12, "{off}");
    assert!((along - 0.5 * sin).abs() <= made.bound + 1e-12, "{along}");
    assert_eq!(taken(0.5).unwrap_err(), RevolvedError::Apex { at: 0.0 });
}

/// Inward the apex's offset meridian crosses the axis: cut there (the pin's WR-343 trim), the
/// pole is the offset cone's apex `d / sin α` below the old one along the axis, at the
/// generator's parameter `s = 2 d sin α` (closed form: the offset line is
/// `(s, 0, 2 - 2 s) + d (-2, 0, -1) / sqrt 5`), and every kept point is the exact offset.
#[test]
fn cone_apex_whose_offset_crosses_the_axis_is_cut_there() {
    let d = 0.5;
    let root5 = 5.0_f64.sqrt();
    let made = offset(&revolution(&cone_generator()), d).unwrap().unwrap();
    let cut = 2.0 * d / root5;
    let (lo, hi) = (made.meridian.domain().min(), made.meridian.domain().max());
    assert!((lo - cut).abs() < 1e-12, "{lo} vs {cut}");
    assert_eq!(hi, 1.0);
    let pole = Point3::from_array(made.meridian.point_over(lo, Approach::Above));
    let apex = Point3::new(0.0, 0.0, 2.0 - d * root5);
    assert!((pole - apex).length() < 1e-12, "{pole:?} vs {apex:?}");
    for k in 0..=32 {
        let s = cut + (1.0 - cut) * f64::from(k) / 32.0;
        let got = Point3::from_array(made.meridian.point_over(s, Approach::Above));
        let want = Point3::new(s - 2.0 * d / root5, 0.0, 2.0 - 2.0 * s - d / root5);
        assert!(
            (got - want).length() <= made.bound + 1e-12,
            "{s}: {got:?} vs {want:?}"
        );
    }
}

/// An apex offset so far inward that no point of the offset meridian is left on the
/// generator's side has no crossing to cut at: refused as crossing the axis.
#[test]
fn an_apex_offset_too_far_to_cross_once_is_refused() {
    // Inward by more than the rim's distance from the axis along the normal: no point of the
    // offset meridian is off the axis on the generator's side.
    let e = offset(&revolution(&cone_generator()), 3.0).unwrap_err();
    assert_eq!(e, RevolvedError::CrossesAxis { at: 0.0 });
}

/// The pin's `issue_28696_offset_from_axis_to_axis_cut_at_second_crossing` (#28697): the
/// quadratic Bezier `(0, 0, 0), (4, 0, 0), (0, 0, 8)` about `+z` leaves the axis square to it
/// (a smooth pole, a nose) and comes back to it at a sharp tip whose half angle `a` has
/// `sin a = 1/sqrt 5`. `c(t) = (8t(1 - t), 0, 8t^2)`, `c' = (8 - 16t, 0, 16t)`; offset by 1
/// towards the axis it starts on the axis at `(0, 0, 1)` and crosses it again where
/// `|c'| (1 - t) = 2` (`t` in `(1/2, 1)`), at `z = 8t^2 + (8 - 16t)/|c'| = 5.62746...`: cut
/// there, the stretch from the nose kept, every kept point the exact offset. Offset away from
/// the axis the tip's offset leaves it, a ball's cap that scx's revolution offset refuses by
/// name (the pin runs on to the tip moved along `(2, 0, 1)/sqrt 5`; the shell caps it).
#[test]
fn an_offset_from_the_axis_back_to_it_is_cut_at_its_second_crossing() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 0.0, 8.0]],
        None,
    )
    .unwrap();
    let s = revolution(&g);
    let speed = |t: f64| hypot(8.0 - 16.0 * t, 16.0 * t);
    let (mut lo, mut hi) = (0.5_f64, 1.0_f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if speed(mid) * (1.0 - mid) > 2.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = 0.5 * (lo + hi);
    let crossing = 8.0 * t * t + (8.0 - 16.0 * t) / speed(t);
    assert!((crossing - 5.627_46).abs() < 1e-5, "{crossing}");
    // The natural normal `t x c'` points away from the axis here: inward is `d < 0`.
    let made = offset(&s, -1.0).unwrap().unwrap();
    let m = &made.meridian;
    let (a, b) = (m.domain().min(), m.domain().max());
    assert_eq!(a, 0.0);
    assert!((b - t).abs() < 1e-9, "{b} vs {t}");
    let ends = [a, b].map(|v| Point3::from_array(m.point_over(v, Approach::Above)));
    assert!(
        ends[0].distance(Point3::new(0.0, 0.0, 1.0)) <= 1e-6,
        "{ends:?}"
    );
    assert!(
        ends[1].distance(Point3::new(0.0, 0.0, crossing)) <= 1e-6,
        "{ends:?}"
    );
    for k in 0..=32 {
        let v = b * f64::from(k) / 32.0;
        let c = Vec3::new(8.0 * v * (1.0 - v), 0.0, 8.0 * v * v);
        let n = Vec3::new(-16.0 * v, 0.0, 8.0 - 16.0 * v) * (1.0 / speed(v));
        let want = Point3::ORIGIN + c + n;
        let got = Point3::from_array(m.point_over(v, Approach::Above));
        assert!(
            got.distance(want) <= made.bound + 1e-12,
            "{v}: {got:?} vs {want:?}"
        );
    }
    let e = offset(&s, 1.0).unwrap_err();
    assert_eq!(e, RevolvedError::Apex { at: 1.0 });
}

/// A generator from an apex to an apex, the quadratic Bezier `(0, 0, 0), (4, 0, 4), (0, 0, 8)`
/// about `+z` (`c(t) = (8t(1 - t), 0, 8t)`, both ends at 45 degrees to the axis): offset by 1
/// towards the axis it crosses it short of each apex, where `8t(1 - t) |c'| = 8`, at `t0` and
/// `1 - t0`; it is cut at both (the pin's `create_offset_surface` past #28697 cuts at both
/// crossings and keeps the stretch between, on the generatrix's side), each end on the axis.
#[test]
fn an_offset_from_apex_to_apex_is_cut_short_of_both() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [4.0, 0.0, 4.0], [0.0, 0.0, 8.0]],
        None,
    )
    .unwrap();
    let speed = |t: f64| hypot(8.0 - 16.0 * t, 8.0);
    let (mut lo, mut hi) = (0.0_f64, 0.5_f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if 8.0 * mid * (1.0 - mid) * speed(mid) < 8.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t0 = 0.5 * (lo + hi);
    let made = offset(&revolution(&g), -1.0).unwrap().unwrap();
    let m = &made.meridian;
    let (a, b) = (m.domain().min(), m.domain().max());
    assert!(
        (a - t0).abs() < 1e-9 && (b - (1.0 - t0)).abs() < 1e-9,
        "{a} {b} vs {t0}"
    );
    for v in [a, b] {
        let p = Point3::from_array(m.point_over(v, Approach::Above));
        assert!(hypot(p.x, p.y) <= 1e-9, "{v}: {p:?}");
    }
}

/// SolidCraft's barrel (sc-calls `shell-3da9c6cda540`, row PF4466): the meridian arc of radius
/// 24 about `(-10, 13.4)` from `z = 0` to `z = 26.8`, one rational quadratic (`cos a` the middle
/// weight, `sin a = 13.4 / 24`). Moved in by 12 it is the arc of radius 12 about the same
/// centre, whose ends lie past the axis (`-10 + 12 cos a < 0`): cut where it crosses the axis,
/// `z = 13.4 -+ sqrt(44)`, both ends poles (the pin's `generatrix_side_between_crossings`),
/// every kept point the exact offset. Moved in by 11 its ends stay off the axis: nothing cut.
#[test]
fn a_barrel_moved_in_past_the_axis_is_cut_at_both_crossings() {
    let (c, z0) = (-10.0, 13.4);
    let sin = 13.4 / 24.0;
    let cos = (1.0 - sin * sin).sqrt();
    let end = c + 24.0 * cos;
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [end, 0.0, 0.0],
            [c + 24.0 / cos, 0.0, z0],
            [end, 0.0, 2.0 * z0],
        ],
        Some(vec![1.0, cos, 1.0]),
    )
    .unwrap();
    let s = revolution(&g);
    let made = offset(&s, -12.0).unwrap().unwrap();
    let m = &made.meridian;
    let (a, b) = (m.domain().min(), m.domain().max());
    assert!(a > 0.0 && b < 1.0, "{a} {b}");
    let half = 44.0_f64.sqrt();
    for (v, z) in [(a, z0 - half), (b, z0 + half)] {
        let p = Point3::from_array(m.point_over(v, Approach::Above));
        assert!(hypot(p.x, p.y) <= 1e-9, "{v}: {p:?}");
        assert!((p.z - z).abs() <= 1e-6, "{v}: {p:?} vs {z}");
    }
    for k in 0..=32 {
        let v = a + (b - a) * f64::from(k) / 32.0;
        let p = Point3::from_array(m.point_over(v, Approach::Above));
        let r = hypot(p.x - c, p.z - z0);
        assert!((r - 12.0).abs() <= made.bound + 1e-9, "{v}: {p:?}");
        assert!(p.x >= -1e-9, "{v}: {p:?}");
    }
    let kept = offset(&s, -11.0).unwrap().unwrap();
    assert_eq!(kept.meridian.domain(), Extent1d::new(0.0, 1.0).unwrap());
}

#[test]
fn generator_off_its_half_plane_is_refused() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [2.0, 1.0, 1.0], [1.0, 0.0, 2.0]],
        None,
    )
    .unwrap();
    let e = offset(&revolution(&g), 0.1).unwrap_err();
    assert_eq!(e, RevolvedError::OffPlane);
}

/// The ball of radius `r` as a 9 x 5 rational biquadratic net (Piegl and Tiller §8.5): rows
/// the circle about z, columns the half meridian.
fn nurbs_ball(r: f64, skew: f64) -> NurbsSurface<3> {
    let circle = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, H),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, H),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, H),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, H),
        (1.0, 0.0, 1.0),
    ];
    let meridian = [
        (0.0, -r, 1.0),
        (r, -r, H),
        (r, 0.0, 1.0),
        (r, r, H),
        (0.0, r, 1.0),
    ];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for &(cx, cy, cw) in &circle {
        for &(mx, mz, mw) in &meridian {
            pts.push([cx * mx, cy * mx + skew * mz * cx, mz]);
            ws.push(cw * mw);
        }
    }
    NurbsSurface::new(
        KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 5, pts).unwrap(),
        Some(Net::new(9, 5, ws).unwrap()),
    )
    .unwrap()
}

#[test]
fn nurbs_ball_offsets_to_the_ball_of_r_plus_d() {
    let ball = Surface::Nurbs(Arc::new(nurbs_ball(5.0, 0.0)));
    for d in [2.0, -1.0] {
        let off = offset(&ball, d).unwrap().unwrap();
        assert!(matches!(off.surface, Surface::Nurbs(_)));
        let tol = off.bound + 1e-12;
        for v in samples() {
            for u in [0.0, 0.1, 0.4, 0.66, 0.9] {
                let p = off.surface.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (5.0 + d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
            }
        }
    }
}

/// A net closed about its axis offsets to a net closed about it, its period proved again
/// (PF1404: the seam of a spline wall's offset, a counterbore in the ladder part's shell,
/// had no rule on a net that did not repeat); a net with no period gives one with none.
#[test]
fn a_closed_ball_offsets_to_a_closed_ball() {
    use scx_nurbs_surface::ParamAxis;
    let open = nurbs_ball(5.0, 0.0);
    let closed = open.clone().with_period(ParamAxis::U).unwrap();
    for d in [2.0, -1.0] {
        let Surface::Nurbs(n) = offset(&Surface::Nurbs(Arc::new(closed.clone())), d)
            .unwrap()
            .unwrap()
            .surface
        else {
            panic!("a net")
        };
        assert_eq!(n.period(ParamAxis::U), Some(1.0), "d {d}");
        assert_eq!(n.period(ParamAxis::V), None, "d {d}");
        let Surface::Nurbs(n) = offset(&Surface::Nurbs(Arc::new(open.clone())), d)
            .unwrap()
            .unwrap()
            .surface
        else {
            panic!("a net")
        };
        assert_eq!(n.period(ParamAxis::U), None, "d {d}");
    }
}

#[test]
fn a_net_that_is_not_a_revolution_is_not_read_as_one() {
    // The columns sheared off the axis: not a revolution's net.
    let sheared = Surface::Nurbs(Arc::new(nurbs_ball(5.0, 0.01)));
    assert!(offset(&sheared, 1.0).unwrap().is_none());
}

/// [`Surface::offset`] of a procedural revolution is the revolution of its offset meridian,
/// by kind (io5 slice 2): the same surface [`offset_revolved`] makes, on the same uv, for any
/// `over`; its refusal is [`OffsetError::Revolved`](crate::OffsetError::Revolved) carrying
/// the revolution's own cause.
#[test]
fn surface_offset_of_a_revolution_is_its_offset_meridian_revolution() {
    use crate::OffsetError;
    use scx_num::extent2d::Extent2d;
    use scx_num::units::Length;
    let g = half_ellipse(6.0, 3.0);
    let s = revolution(&g);
    assert!(s.offsets_as_revolution());
    let over = Extent2d::from_bounds(0.0, 0.2, 1.0, 0.3).unwrap();
    let mut budget = Budget::new(50_000_000);
    let (made, map) = s
        .offset(Length::from_mm(1.0), over, AIM, &mut budget, &Stop::new())
        .unwrap();
    assert_eq!(map, crate::UvMap::IDENTITY);
    let Surface::Procedural(p) = &made else {
        panic!("{made:?}");
    };
    assert!(matches!(p.definition(), Definition::Revolution(_)));
    let direct = offset(&s, 1.0).unwrap().unwrap().surface;
    for v in samples() {
        for u in [0.0, 1.0, 4.0] {
            let uv = Point2::new(u, v);
            assert!(
                (made.point(uv) - direct.point(uv)).length() == 0.0,
                "{u} {v}"
            );
        }
    }
    // Past the rim's radius of curvature 1.5: the fold, typed.
    let e = s
        .offset(Length::from_mm(-2.0), over, AIM, &mut budget, &Stop::new())
        .unwrap_err();
    assert!(
        matches!(e, OffsetError::Revolved(RevolvedError::Fold { .. })),
        "{e:?}"
    );
    assert_eq!(e.kind(), ErrorKind::Refused);
    assert_eq!(e.name(), "offset_revolved");
}

/// The swapped ball (its turn along `v`, the pin's `swap_uv`) is read as a revolution too:
/// its natural normal points in, so `d` shrinks it, and every point keeps its direction from
/// the centre (the same `uv`).
#[test]
fn a_net_turning_along_v_offsets_as_a_revolution() {
    let source = nurbs_ball(5.0, 0.0).swapped();
    let ball = Surface::Nurbs(Arc::new(source.clone()));
    for d in [2.0, -1.0] {
        let off = offset(&ball, d).unwrap().unwrap();
        assert!(matches!(off.surface, Surface::Nurbs(_)));
        let tol = off.bound + 1e-12;
        for u in samples() {
            for v in [0.0, 0.1, 0.4, 0.66, 0.9] {
                let p = off.surface.point(Point2::new(u, v));
                let q = ball.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (5.0 - d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
                let along = q.to_vec() * ((5.0 - d) / 5.0);
                assert!((p.to_vec() - along).length() <= tol, "d {d} at ({u}, {v})");
            }
        }
    }
}

/// Rig 4567's face 3 (a revolved fit-point spline's first span: the turn along `v`, the
/// generator's first three control points on one line of slope `tan b = 0.28969... / 5.0046...`
/// from the apex on the axis): offset 2 towards the inside its meridian crosses the axis and is
/// cut there, the pole at `2 / cos b` above the old apex (the case's truth: the cavity leaves
/// the axis at y = 2.00335); offset the other way the apex's offset leaves the axis and is
/// refused by name.
#[test]
fn the_vase_floor_offset_inside_is_cut_where_it_crosses_the_axis() {
    let homogeneous: [[[f64; 4]; 9]; 4] = [
        [
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
        ],
        [
            [5.004605174786146, 0.2896979538416303, 0.0, 1.0],
            [
                3.5387902562525713,
                0.20484738765728422,
                3.5387902562525713,
                H,
            ],
            [
                3.064436854149067e-16,
                0.2896979538416303,
                5.004605174786146,
                1.0,
            ],
            [
                -3.5387902562525713,
                0.20484738765728422,
                3.5387902562525713,
                H,
            ],
            [
                -5.004605174786146,
                0.2896979538416303,
                6.128873708298134e-16,
                1.0,
            ],
            [
                -3.5387902562525717,
                0.20484738765728422,
                -3.5387902562525704,
                H,
            ],
            [
                -9.1933105624472e-16,
                0.2896979538416303,
                -5.004605174786146,
                1.0,
            ],
            [
                3.5387902562525704,
                0.20484738765728422,
                -3.5387902562525717,
                H,
            ],
            [5.004605174786146, 0.2896979538416303, 0.0, 1.0],
        ],
        [
            [10.009210349572294, 0.5793959076832609, 0.0, 1.0],
            [7.077580512505143, 0.40969477531456866, 7.077580512505143, H],
            [
                6.128873708298135e-16,
                0.5793959076832609,
                10.009210349572294,
                1.0,
            ],
            [
                -7.0775805125051425,
                0.40969477531456866,
                7.077580512505145,
                H,
            ],
            [
                -10.009210349572294,
                0.5793959076832609,
                1.225774741659627e-15,
                1.0,
            ],
            [
                -7.077580512505145,
                0.40969477531456866,
                -7.0775805125051425,
                H,
            ],
            [
                -1.8386621124894405e-15,
                0.5793959076832609,
                -10.009210349572294,
                1.0,
            ],
            [
                7.0775805125051425,
                0.40969477531456866,
                -7.077580512505145,
                H,
            ],
            [10.009210349572294, 0.5793959076832609, 0.0, 1.0],
        ],
        [
            [14.0, 3.0, 0.0, 1.0],
            [9.899494936611665, 2.121320343559643, 9.899494936611665, H],
            [8.572527594031472e-16, 3.0, 14.0, 1.0],
            [-9.899494936611665, 2.121320343559643, 9.899494936611665, H],
            [-14.0, 3.0, 1.7145055188062944e-15, 1.0],
            [-9.899494936611667, 2.121320343559643, -9.899494936611665, H],
            [-2.5717582782094417e-15, 3.0, -14.0, 1.0],
            [9.899494936611664, 2.121320343559643, -9.899494936611669, H],
            [14.0, 3.0, 0.0, 1.0],
        ],
    ];
    let pts: Vec<[f64; 3]> = homogeneous
        .iter()
        .flatten()
        .map(|&[x, y, z, w]| [x / w, y / w, z / w])
        .collect();
    let ws: Vec<f64> = homogeneous.iter().flatten().map(|p| p[3]).collect();
    let net = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        Net::new(4, 9, pts).unwrap(),
        Some(Net::new(4, 9, ws).unwrap()),
    )
    .unwrap();
    let floor = Surface::Nurbs(Arc::new(net));
    let tan_b = 0.289_697_953_841_630_3 / 5.004_605_174_786_146;
    let lift = 2.0 * (1.0 + tan_b * tan_b).sqrt();
    let (inside, outside) = (offset(&floor, 2.0), offset(&floor, -2.0));
    let (made, refused) = match (inside, outside) {
        (Ok(Some(m)), Err(e)) | (Err(e), Ok(Some(m))) => (m, e),
        other => panic!("one side cut, the other refused: {other:?}"),
    };
    assert_eq!(refused, RevolvedError::Apex { at: 0.0 });
    let lo = made.meridian.domain().min();
    assert!(lo > 0.0 && lo < 0.05, "cut at {lo}");
    let pole = made.surface.point(Point2::new(lo, 0.3));
    assert!(
        (pole - Point3::new(0.0, lift, 0.0)).length() <= made.bound + 1e-9,
        "{pole:?} vs y = {lift}"
    );
    // The pole is one point round the turn.
    for v in [0.0, 0.25, 0.6, 0.9] {
        let p = made.surface.point(Point2::new(lo, v));
        assert!((p - pole).length() <= 2.0 * made.bound + 1e-9, "{v}: {p:?}");
    }
}

/// [`net_revolution`] reads the ball's net (turning along `u`) and its swap (along `v`) as
/// the revolution about the z axis through the origin, its meridian the net's first column
/// (row PF2241); a sheared net is no revolution.
#[test]
fn a_ball_net_is_read_as_a_revolution_either_way_round() {
    use scx_nurbs_surface::ParamAxis;
    let ball = nurbs_ball(5.0, 0.0);
    for (net, turn) in [(ball.clone(), ParamAxis::U), (ball.swapped(), ParamAxis::V)] {
        let r = net_revolution(&net).unwrap();
        assert_eq!(r.turn, turn);
        assert!(r.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12);
        assert!(r.centre.to_vec().cross(r.axis).length() <= 1e-12);
        assert!(r.gap > 0.0 && r.gap <= 1e-8);
        for v in samples() {
            let p = Point3::from_array(r.meridian.point(v, Approach::Above).unwrap());
            assert!((p.to_vec().length() - 5.0).abs() <= 1e-12, "{v}");
        }
    }
    assert!(net_revolution(&nurbs_ball(5.0, 0.01)).is_none());
}

fn offset_under(
    s: &Surface,
    d: f64,
    proofs: Proofs,
) -> Result<Option<RevolvedOffset>, RevolvedError> {
    let mut budget = Budget::new(50_000_000);
    offset_revolved(s, d, AIM, proofs, &mut budget, &Stop::new())
}

/// Row PF2826 (fast mode): under `Proofs::Defer` the oblate spheroid's offset meridian is
/// fitted by the sampled estimate, marked `Deferred` owing `FitWithin` (its knots may differ
/// from the certified fit's: twice what is seen can stand above a tight certificate); it
/// still stands within the asked bound of the exact offset (the estimate is not a bound, so
/// the check is against the closed form). Under Prove nothing is
/// deferred and the offset is the one `offset` makes.
#[test]
fn a_deferred_meridian_fit_is_marked_and_stays_on_the_exact_offset() {
    let (a, c) = (6.0, 3.0);
    let g = half_ellipse(a, c);
    let s = revolution(&g);
    for d in [1.0, -1.0] {
        let proved = offset_under(&s, d, Proofs::Prove).unwrap().unwrap();
        assert_eq!(proved.deferred, None);
        assert_eq!(Some(&proved), offset(&s, d).unwrap().as_ref());
        let fast = offset_under(&s, d, Proofs::Defer).unwrap().unwrap();
        assert_eq!(
            fast.deferred,
            Some(Basis::Deferred {
                owed: Owed::FitWithin
            })
        );
        assert!(fast.bound <= AIM / 10.0, "d {d}: estimate {}", fast.bound);
        for v in samples() {
            let want = ellipse_offset(&g, a, c, v, d);
            let got = Point3::from_array(fast.meridian.point_over(v, Approach::Above));
            assert!(
                (got - want).length() <= AIM,
                "d {d} at {v}: {got:?} vs {want:?}"
            );
        }
        // The poles stay on the axis, square to it: the ends are held as under Prove.
        for v in [0.0, 1.0] {
            let p = fast.meridian.point_over(v, Approach::Above);
            assert_eq!((p[0], p[1]), (0.0, 0.0), "pole at {v}");
        }
    }
}

/// Row PF2826: the regularity checks before the fit are decisions, proved in both modes, so a
/// fold and a collapse refuse alike under `Proofs::Defer`.
#[test]
fn deferring_the_meridian_fit_moves_no_refusal() {
    let s = revolution(&half_ellipse(6.0, 3.0));
    for proofs in [Proofs::Prove, Proofs::Defer] {
        let e = offset_under(&s, -2.0, proofs).unwrap_err();
        assert!(matches!(e, RevolvedError::Fold { .. }), "{proofs:?}: {e:?}");
        let e = offset_under(&revolution(&half_ellipse(2.0, 2.0)), -3.0, proofs).unwrap_err();
        assert!(
            matches!(e, RevolvedError::Collapses { .. }),
            "{proofs:?}: {e:?}"
        );
    }
}

/// Row PF4546: a circle's arcs turned about the axis offset to the torus itself
/// (`RevolvedOffset::torus`), its sense the offset's side: a ring torus's outer half moved
/// out and in is the ring torus of tube `2 + d` about the same circle of radius 10, every
/// point of the offset on it; a barrel's arc, whose circle's centre lies across the axis
/// (the tube reaching it, a spindle), keeps the revolution only.
#[test]
fn a_circle_generator_offsets_to_its_torus() {
    let ring = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [10.0, 0.0, -2.0],
            [12.0, 0.0, -2.0],
            [12.0, 0.0, 0.0],
            [12.0, 0.0, 2.0],
            [10.0, 0.0, 2.0],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap();
    let s = revolution(&ring);
    for d in [0.5, -1.5] {
        let off = offset(&s, d).unwrap().unwrap();
        let t = off.torus.expect("a ring torus");
        assert_eq!((t.major().mm(), t.sense()), (10.0, Sense::Forward), "d {d}");
        assert!((t.minor().mm() - (2.0 + d)).abs() <= 1e-12, "d {d}");
        for u in samples() {
            for v in samples() {
                let p = off.surface.point(Point2::new(u, v));
                let rho = (p.x * p.x + p.y * p.y).sqrt();
                let gap = (hypot(rho - 10.0, p.z) - (2.0 + d)).abs();
                assert!(gap <= off.bound + 1e-9, "d {d} at ({u}, {v}): {gap:e}");
            }
        }
    }
    let (c, z0) = (-10.0, 13.4);
    let sin = 13.4 / 24.0;
    let cos = (1.0 - sin * sin).sqrt();
    let end = c + 24.0 * cos;
    let barrel = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [end, 0.0, 0.0],
            [c + 24.0 / cos, 0.0, z0],
            [end, 0.0, 2.0 * z0],
        ],
        Some(vec![1.0, cos, 1.0]),
    )
    .unwrap();
    let off = offset(&revolution(&barrel), 3.0).unwrap().unwrap();
    assert_eq!(off.meridian.degree(), 2, "the concentric arc");
    assert_eq!(off.torus, None, "a spindle keeps the revolution");
}

/// Row PF4546: a generator that is arcs of one circle offsets to the concentric arcs, the net
/// scaled about the centre with its weights and knots kept (the pin's torus to torus): a
/// barrel's arc (centre across the axis, one segment) moved in and out, and a ring torus's
/// outer half (two quarters) moved out. Each point at `v` is the generator's at `v` moved
/// along its radius by `d`, within the reading's bound.
#[test]
fn a_circle_generator_offsets_to_the_concentric_arc() {
    let (c, z0) = (-10.0, 13.4);
    let sin = 13.4 / 24.0;
    let cos = (1.0 - sin * sin).sqrt();
    let end = c + 24.0 * cos;
    let barrel = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [end, 0.0, 0.0],
            [c + 24.0 / cos, 0.0, z0],
            [end, 0.0, 2.0 * z0],
        ],
        Some(vec![1.0, cos, 1.0]),
    )
    .unwrap();
    let ring = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [10.0, 0.0, -2.0],
            [12.0, 0.0, -2.0],
            [12.0, 0.0, 0.0],
            [12.0, 0.0, 2.0],
            [10.0, 0.0, 2.0],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap();
    // (generator, centre, radius, offsets): the barrel's normal points out of its circle.
    let cases = [
        (
            &barrel,
            Point3::new(c, 0.0, z0),
            24.0,
            vec![-5.5, -11.0, 3.0],
        ),
        (&ring, Point3::new(10.0, 0.0, 0.0), 2.0, vec![0.5, 1.5]),
    ];
    for (g, centre, r, ds) in cases {
        let s = revolution(g);
        for d in ds {
            let off = offset(&s, d).unwrap().unwrap();
            let m = &off.meridian;
            assert_eq!(m.degree(), 2, "d {d}: fitted, not the concentric arc");
            assert_eq!(m.knot_vector(), g.knot_vector());
            assert_eq!(m.weights(), g.weights());
            // the reading's gap: rounding of the net's size, far inside any fit's aim
            assert!(off.bound <= 1e-9 * 40.0, "d {d}: {}", off.bound);
            for v in samples() {
                let p = Point3::from_array(g.point_over(v, Approach::Above));
                let want = centre + (p - centre) * ((r + d) / r);
                let got = Point3::from_array(m.point_over(v, Approach::Above));
                assert!(
                    (got - want).length() <= off.bound + 1e-12,
                    "d {d} at {v}: {got:?} vs {want:?}"
                );
            }
        }
    }
}

/// Ported from the pin (`a_net_with_one_row_turned_differently_is_no_revolution`, #27334
/// review; the pin's `Nurbs::revolution`, `one_turn` and `circle_to_rounding`): a net is one
/// turn of its profile only if every row is turned the same way. A cubic profile from the
/// axis out and back, `(rho, z)` = (0, 0), (10, 10), (10, 20), (0, 30), turned round the
/// quarter-arc circle: read as the revolution. One profile row run at another speed round the
/// same circle (its weights times `1.3^k`, the same points), or started 0.1 rad further round,
/// still passes row by row as a circle about the axis, but blends with its neighbours at other
/// angles, so the net is no revolution between its rows.
///
/// The pin's three cases off by about 1e-10 (a weight 1e-10 heavier, a control 1e-11 of the
/// net's size aside, every row round a ring 1e-10 out of round), which the pin refuses to the
/// rounding, are not asserted: scx reads a net within [`RECOGNISED`] of its size and records
/// that gap ([`NetRevolution::gap`]).
#[test]
fn a_net_with_one_row_turned_differently_is_no_revolution() {
    let ring: Vec<(f64, f64, f64)> = (0..9)
        .map(|k| {
            let (stretch, w) = if k % 2 == 1 {
                (core::f64::consts::SQRT_2, H)
            } else {
                (1.0, 1.0)
            };
            let a = core::f64::consts::FRAC_PI_4 * f64::from(k);
            (
                stretch * scx_num::fmath::cos(a),
                stretch * scx_num::fmath::sin(a),
                w,
            )
        })
        .collect();
    let profile = [[0.0, 0.0], [10.0, 10.0], [10.0, 20.0], [0.0, 30.0]];
    // the net, `u` round the ring, `v` along the profile; `change(m, k, [x, y, z, w])` alters
    // the homogeneous control of profile row `m`, ring point `k`
    let net = |change: &dyn Fn(usize, usize, [f64; 4]) -> [f64; 4]| -> NurbsSurface<3> {
        let (mut pts, mut ws) = (Vec::new(), Vec::new());
        for (k, &(cx, cy, w)) in ring.iter().enumerate() {
            for (m, &[rho, z]) in profile.iter().enumerate() {
                let [x, y, zz, ww] = change(m, k, [cx * rho * w, cy * rho * w, z * w, w]);
                pts.push([x / ww, y / ww, zz / ww]);
                ws.push(ww);
            }
        }
        NurbsSurface::new(
            KnotVector::new(
                2,
                vec![
                    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
                ],
            )
            .unwrap(),
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 4, pts).unwrap(),
            Some(Net::new(9, 4, ws).unwrap()),
        )
        .unwrap()
    };
    let r = net_revolution(&net(&|_, _, q| q)).expect("the exact net is a revolution");
    assert!(r.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12);
    // row 1 run at another speed round the same circle
    let faster = net(&|m, k, q| {
        let c = if m == 1 {
            (0..k).fold(1.0, |c, _| c * 1.3)
        } else {
            1.0
        };
        q.map(|x| x * c)
    });
    assert!(net_revolution(&faster).is_none());
    // row 2 started a little further round
    let (c, s) = (scx_num::fmath::cos(0.1), scx_num::fmath::sin(0.1));
    let turned = net(&|m, _, [x, y, z, w]| {
        if m == 2 {
            [x * c - y * s, x * s + y * c, z, w]
        } else {
            [x, y, z, w]
        }
    });
    assert!(net_revolution(&turned).is_none());
}

/// The walk outwards ends at adjacent floats, whose middle rounds back to one of them: a
/// stretch refused whose ends alone are clear stops it where it stands, either way, with a
/// budget that never ends it (t2 on row PF5863).
#[test]
fn the_walk_outwards_ends_between_adjacent_floats() {
    let up = 1.0_f64.next_up();
    let ends = |clear: fn(f64, f64) -> bool, from: f64, to: f64| {
        reach(clear, from, to, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    for (from, to) in [(1.0, up), (up, 1.0), (0.0, 5e-324), (5e-324, 0.0)] {
        assert_eq!(ends(|a, b| a == b, from, to).to_bits(), from.to_bits());
        assert_eq!(ends(|_, _| true, from, to).to_bits(), to.to_bits());
    }
    // refused past 0.3: up to it by the last step tried, and never past it
    let got = ends(|_, b| b <= 0.3, 0.0, 1.0);
    assert!(got <= 0.3 && got > 0.3 - 1.0 / 1024.0, "{got}");
    assert_eq!(ends(|_, _| false, 2.0, -1.0), 2.0);
}

/// The walk outwards passes its budget's end and its stop on.
#[test]
fn the_walk_outwards_passes_its_budget_and_its_stop_on() {
    let r = reach(|_, _| true, 0.0, 1.0, &mut Budget::new(0), &Stop::new());
    assert!(matches!(r, Err(Halted::Exhausted)), "{r:?}");
    let stop = Stop::new();
    stop.set();
    let r = reach(|_, _| true, 0.0, 1.0, &mut Budget::unlimited(), &stop);
    assert!(matches!(r, Err(Halted::Stopped)), "{r:?}");
}

/// The parabola `r = 12 + 4t - 4t^2, z = 4t` over `t` in `[0, 0.1]`, turned about z.
fn parabola_net() -> NurbsSurface<3> {
    let t = 0.1;
    let row = [
        (12.0, 0.0),
        (12.0 + 2.0 * t, 2.0 * t),
        (12.0 + 4.0 * t - 4.0 * t * t, 4.0 * t),
    ];
    let around = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let points = around
        .iter()
        .flat_map(|&(x, y)| row.map(|(r, z)| [r * x, r * y, z]))
        .collect();
    let weights = (0..9)
        .flat_map(|k| [if k % 2 == 1 { H } else { 1.0 }; 3])
        .collect();
    let quarters = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsSurface::new(
        KnotVector::new(2, quarters).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, t, t, t]).unwrap(),
        Net::new(9, 3, points).unwrap(),
        Some(Net::new(9, 3, weights).unwrap()),
    )
    .unwrap()
}

/// Row PF5863: moved in by 2.5 the parabola's offset folds where `(1 + u^2)^(3/2) = 1.25`,
/// `u = 1 - 2t`: at `t = 0.29964`. Its meridian is continued up to that, and moved out all the
/// way; and the same net with its parameters exchanged, whose normal points the other way, is
/// continued the same. No margin along the meridian is left for the fitted offset.
#[test]
fn a_meridian_is_continued_up_to_its_offsets_fold_whichever_way_the_net_runs() {
    let n = parabola_net();
    let m = 2.0;
    let run = |n: NurbsSurface<3>, d: f64| {
        let n = Arc::new(n);
        let (base, rest, _) = continued_along_meridian(
            &n,
            n.domain(),
            (SideMargins::all(m), [false; 4]),
            d,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let Surface::Nurbs(b) = base else {
            unreachable!()
        };
        (b.domain(), rest)
    };
    let fold = 0.5 * (1.0 - (scx_num::fmath::powf(1.25, 2.0 / 3.0) - 1.0).sqrt());
    let (inward, rest) = run(n.clone(), -2.5);
    assert!(
        inward.y_max() < fold && inward.y_max() > fold - 0.02,
        "{} for {fold}",
        inward.y_max()
    );
    assert!(inward.y_min() < 0.0, "{inward:?}");
    assert_eq!(
        rest,
        SideMargins {
            u_min: m,
            u_max: m,
            ..SideMargins::default()
        }
    );
    let (outward, _) = run(n.clone(), 2.5);
    assert!(outward.y_max() > fold, "{outward:?}");
    let (swapped, rest) = run(n.swapped(), 2.5);
    assert_eq!(swapped.x_interval(), inward.y_interval());
    assert_eq!(
        rest,
        SideMargins {
            v_min: m,
            v_max: m,
            ..SideMargins::default()
        }
    );
}

/// A whole turn about the line through `(x, y)` along z of the meridian with the controls `(r, z,
/// weight)`, one within 1e-7 of the axis a pole: one point in every row. And the least `v` of what its
/// meridian is continued to by 0.5 below, for an offset by 0.5.
fn continued_below((x, y): (f64, f64), meridian: &[(f64, f64, f64)], knots: Vec<f64>) -> f64 {
    let turn = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, (c, s)) in turn.into_iter().enumerate() {
        for &(r, z, v) in meridian {
            // a pole is one point in every row
            let (c, s) = if r.abs() < 1e-7 { (1.0, 0.0) } else { (c, s) };
            points.push([x + r * c, y + r * s, z]);
            weights.push(if i % 2 == 1 { v * FRAC_1_SQRT_2 } else { v });
        }
    }
    let quarters = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let n = NurbsSurface::new(
        KnotVector::new(2, quarters).unwrap(),
        KnotVector::new(2, knots).unwrap(),
        Net::new(9, meridian.len(), points).unwrap(),
        Some(Net::new(9, meridian.len(), weights).unwrap()),
    )
    .unwrap();
    let margins = SideMargins {
        v_min: 0.5,
        ..SideMargins::default()
    };
    let (base, ..) = continued_along_meridian(
        &Arc::new(n.clone()),
        n.domain(),
        (margins, [false; 4]),
        0.5,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    let Surface::Nurbs(b) = base else {
        unreachable!()
    };
    b.domain().y_min()
}

/// Row PF10695: a ball's cap, whose pole stands off the axis by a rounding on one side or the
/// other. Its meridian is continued past the rim either way; with the last control 1e-11 or a
/// hundredth past the axis it is not. Nor is it where a rounding far from the origin is more than
/// the offset takes for a pole: at 2^22 mm the one is 1.5e-8 and the other 7e-9.
#[test]
fn a_poles_rounding_does_not_stop_the_continuation() {
    let grown = |far: f64, pole: f64| {
        let meridian = [(5.0, 0.0, 1.0), (5.0, 5.0, FRAC_1_SQRT_2), (pole, 5.0, 1.0)];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        continued_below((far, 0.0), &meridian, knots) < 0.0
    };
    assert!(grown(0.0, 0.0) && grown(0.0, 4.0e-15) && grown(0.0, -4.0e-15));
    assert!(!grown(0.0, -1.0e-11) && !grown(0.0, -0.01));
    // 5e-10 and 9.3e-9 past it there
    let far = f64::from(1 << 22);
    let least = far - far.next_down();
    assert!(grown(far, 0.0) && grown(far, -least) && !grown(far, -20.0 * least));
}

/// Row PF10695: the last control 1e-10 past the axis, which the offset would take for a pole, at
/// `y = 1.01e8`, where the next number is 1.5e-8 on. With a weight whose product and quotient do not give
/// `y` back the end of the curve is evaluated that far off the axis, and the offset takes it for no
/// pole: not continued. With the weight 1 the end is the control, and the meridian is continued.
#[test]
fn a_pole_the_weights_put_off_the_axis_is_not_continued() {
    let grown = |weight: f64| {
        let meridian = [
            (5.0, -0.5, 1.0),
            (5.0, -0.25, 1.0),
            (5.0, 0.0, 1.0),
            (5.0, 4.9, FRAC_1_SQRT_2),
            (-1.0e-10, 5.0, weight),
        ];
        let knots = vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        continued_below((0.0, 1.01e8), &meridian, knots) < -1.0
    };
    assert!(grown(1.0));
    assert!(!grown(1.359_999_999_999_999_9));
}

/// Row PF10695: the walk over a continued meridian's controls is paid and can be stopped, whether
/// the continuation is taken or not.
#[test]
fn the_walk_over_a_continued_meridian_is_paid_and_stopped() {
    let count = 1_000_u32;
    let top = f64::from(count - 1);
    // a wall of radius 5, its control numbered `at` moved to the radius `to`
    let wall = |moved: Option<(u32, f64)>| {
        let points: Vec<[f64; 3]> = (0..count)
            .map(|j| {
                let r = moved.filter(|m| m.0 == j).map_or(5.0, |m| m.1);
                [r, 0.0, f64::from(j)]
            })
            .collect();
        let knots = [vec![0.0], (0..count).map(f64::from).collect(), vec![top]].concat();
        let ring = |r: f64| Vec3::new(r, 0.0, 0.0);
        NurbsRevolution {
            centre: Point3::new(0.0, 0.0, 0.0),
            z: Vec3::Z,
            x: Vec3::X,
            rows: vec![ring(5.0)],
            ratios: vec![1.0],
            radius: 5.0,
            profile: NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap(),
            slack: 0.0,
        }
    };
    let source = wall(None);
    let end = Some((count - 1, -1.0e-14));
    for (made, taken, blocks) in [
        (wall(None), true, 16),
        // and the end's point read
        (wall(end), true, 32),
        (wall(Some((count - 1, -1.0))), false, 16),
        (wall(Some((900, -1.0e-14))), false, 15),
    ] {
        let mut budget = Budget::unlimited();
        let got = on_its_side(&made, &source, &mut budget, &Stop::new());
        assert_eq!((got, budget.used()), (Ok(taken), blocks));
        let short = on_its_side(&made, &source, &mut Budget::new(blocks - 1), &Stop::new());
        assert_eq!(short, Err(Halted::Exhausted));
        let stop = Stop::new();
        stop.set();
        let stopped = on_its_side(&made, &source, &mut Budget::unlimited(), &stop);
        assert_eq!(stopped, Err(Halted::Stopped));
    }
}

/// Row PF5101: a torus's image over a turn that starts beside a quarter has a span as short as
/// the gap at one of its ends. It is a revolution all the same, about the torus's axis, and its
/// offset is the torus of the moved tube, whichever end the short span is at and whichever way
/// the net turns; and a short span that is off the circle, or is no arc of it, is none.
#[test]
fn a_turn_with_a_short_span_at_its_end_is_read_as_a_revolution() {
    use scx_num::extent2d::Extent2d;
    let frame = Frame::new(Point3::new(3.0, -2.0, 17.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let torus = |r: f64| Torus::new(frame, mm(8.0), mm(r), Sense::Forward).unwrap();
    let (of, moved) = (torus(3.0), torus(3.5));
    let image = |by: f64| {
        let over = Extent2d::from_bounds(0.25 + by, 0.3, 1.25 + by, 0.45).unwrap();
        let net = of.to_nurbs(&over).unwrap();
        assert_eq!(net.points().nrows(), 11, "{by}: five spans");
        net
    };
    for by in [1e-9, 1e-7, 1e-6, 1e-5, 1e-3, 0.1] {
        for by in [by, -by] {
            let net = image(by);
            for (swapped, n, d) in [(false, net.clone(), 0.5), (true, net.swapped(), -0.5)] {
                let what = format!("{by} {swapped}");
                let read = net_revolution(&n).unwrap_or_else(|| panic!("{what}: no revolution"));
                assert!(read.axis.cross(Vec3::Z).length() < 1e-12, "{what}");
                let foot = read.centre - frame.origin();
                assert!(foot.cross(Vec3::Z).length() < 1e-12, "{what}: {foot:?}");
                let o = offset(&Surface::Nurbs(Arc::new(n)), d).unwrap().unwrap();
                for i in 0..=20 {
                    for v in [0.3, 0.37, 0.45] {
                        let u = 0.25 + by + f64::from(i) / 20.0;
                        let uv = if swapped {
                            Point2::new(v, u)
                        } else {
                            Point2::new(u, v)
                        };
                        let gap = o.surface.point(uv) - moved.point(Point2::new(u, v));
                        assert!(gap.length() < 1e-12, "{what}: {gap:?} at {uv:?}");
                    }
                }
            }
        }
    }
    // the short span's points or weights changed: `row` its end off the ring, or its middle
    let changed = |by: f64, row: usize, out: f64, weight: f64| {
        let net = image(by);
        let (rows, cols) = (net.points().nrows(), net.points().ncols());
        let (mut pts, mut ws) = (Vec::new(), Vec::new());
        for i in 0..rows {
            for j in 0..cols {
                let mut p = *net.points().get(i, j).unwrap();
                let mut w = *net.weights().unwrap().get(i, j).unwrap();
                if i == row {
                    p[1] += out;
                    w *= weight;
                }
                pts.push(p);
                ws.push(w);
            }
        }
        NurbsSurface::new(
            net.knot_vector(ParamAxis::U).clone(),
            net.knot_vector(ParamAxis::V).clone(),
            Net::new(rows, cols, pts).unwrap(),
            Some(Net::new(rows, cols, ws).unwrap()),
        )
        .unwrap()
    };
    assert!(net_revolution(&changed(-1e-6, 1, 0.0, 1.0)).is_some());
    assert!(net_revolution(&changed(1e-6, 9, 0.0, 1.0)).is_some());
    for (by, middle, end) in [(-1e-6, 1, 0), (1e-6, 9, 10)] {
        for (row, out, weight) in [
            (middle, 1e-7, 1.0),
            (end, 1e-7, 1.0),
            (middle, 0.0, 1.0 + 1e-8),
        ] {
            let read = net_revolution(&changed(by, row, out, weight));
            assert!(read.is_none(), "{by} {row} {out} {weight}");
        }
    }
}

/// A quarter of the unit circle and an arc of `turn` radians after it, whose middle point is
/// `out` off its place: the points and weights.
fn quarter_and_a_short_arc(turn: f64, out: f64) -> ([[f64; 2]; 5], [f64; 5]) {
    let (half, (sin, cos)) = (0.5 * turn, sin_cos(turn));
    (
        [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-tan(half), 1.0 + out],
            [-sin, cos],
        ],
        [1.0, H, 1.0, cos_of(half), 1.0],
    )
}

fn two_arcs() -> KnotVector {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap()
}

/// The largest distance of `o` from `s` moved by `d` along its own unit normal, at one `uv`,
/// over 40 points a span of the turn-like parameter.
fn off_the_normal(s: &Surface, o: &Surface, d: f64, uv: impl Fn(f64) -> Point2) -> f64 {
    (0..80)
        .map(|k| {
            let at = uv((f64::from(k) + 0.5) / 40.0);
            let n = s.normal(at, [Approach::Above; 2]).unwrap();
            let want = s.point(at) + Vec3::from(n) * d;
            (o.point(at) - want).length()
        })
        .fold(0.0, f64::max)
}

/// The bound of an offset holds the offset along the net's own normals: a point 5e-11 off its
/// place on a span 1e-6 long turns the normal there by 5e-5, and an offset by 0.5 moves 2.5e-5
/// off the revolution's. The net is still read as a revolution; within 5e-6 its offset is not
/// the revolution's, and within a wider bound it is, with what it is off in its bound.
#[test]
fn a_short_span_s_turned_normals_are_in_the_offset_s_bound() {
    let net = |out: f64| {
        let (at, w) = quarter_and_a_short_arc(1e-6, out);
        let pts = at
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let ws = w.iter().flat_map(|&w| [w, w]).collect();
        NurbsSurface::new(
            two_arcs(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, pts).unwrap(),
            Some(Net::new(5, 2, ws).unwrap()),
        )
        .unwrap()
    };
    let asked = |s: &Surface, d: f64, within: f64| {
        let mut budget = Budget::new(50_000_000);
        offset_revolved(s, d, within, Proofs::Prove, &mut budget, &Stop::new()).unwrap()
    };
    for swapped in [false, true] {
        for d in [0.5, -0.5] {
            let uv = |t: f64| {
                if swapped {
                    Point2::new(0.5, t)
                } else {
                    Point2::new(t, 0.5)
                }
            };
            let of = |out: f64| {
                let n = net(out);
                Surface::Nurbs(Arc::new(if swapped { n.swapped() } else { n }))
            };
            let what = format!("{swapped} {d}");
            let (true_arc, bent) = (of(0.0), of(5e-11));

            let o = asked(&true_arc, d, 5e-6).expect("exact arcs offset as a revolution");
            let off = off_the_normal(&true_arc, &o.surface, d, uv);
            assert!(
                off <= o.bound && o.bound < 1e-8,
                "{what}: {off} {}",
                o.bound
            );

            let Surface::Nurbs(n) = &bent else {
                unreachable!()
            };
            assert!(net_revolution(n).is_some(), "{what}");
            assert!(asked(&bent, d, 5e-6).is_none(), "{what}");
            let o = asked(&bent, d, 1e-2).expect("within a wide bound");
            let off = off_the_normal(&bent, &o.surface, d, uv);
            assert!(off > 2e-5, "{what}: {off}");
            assert!(
                off <= o.bound && o.bound < 2e-4,
                "{what}: {off} {}",
                o.bound
            );
        }
    }
}

/// A short arc, 1e-4 long, in a meridian (a tube of radius 1, 3 off the axis): the concentric
/// arc is its offset where the arc's own normals keep it within the bound, with what they are
/// off in the bound. Past that it is no answer: a middle point 3e-10 off its place turns the
/// tangent where the arcs meet, so the offset of 0.5 parts there by 3e-6 and the fit says it
/// cannot hold a tenth of 5e-6. The knots follow the arcs' lengths, so the two spans meet at
/// one speed.
#[test]
fn a_meridian_s_short_arc_is_offset_along_its_own_normals() {
    // the middle point's displacement, the bound asked, and the least the offset is off by
    for (out, within, least) in [
        (0.0, 5e-6, Some(0.0)),
        (3e-11, 5e-6, Some(1e-7)),
        (3e-10, 5e-6, None),
        (3e-10, 1e-2, Some(1e-6)),
    ] {
        let (at, w) = quarter_and_a_short_arc(1e-4, out);
        let end = 1.0 + 1e-4 * H;
        let g = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, end, end, end]).unwrap(),
            at.iter().map(|&[x, y]| [3.0 + x, 0.0, y]).collect(),
            Some(w.to_vec()),
        )
        .unwrap();
        let r = Revolution::new(
            &Curve::Nurbs(Arc::new(g)),
            Extent1d::new(0.0, end).unwrap(),
            Point3::new(0.0, 0.0, 0.0),
            Vec3::Z,
        )
        .unwrap();
        let s = Surface::Procedural(Arc::new(
            Procedural::new(Definition::Revolution(r)).unwrap(),
        ));
        for d in [0.5, -0.5] {
            let what = format!("{out} {within} {d}");
            let mut budget = Budget::new(50_000_000);
            let made = offset_revolved(&s, d, within, Proofs::Prove, &mut budget, &Stop::new());
            let Some(least) = least else {
                assert!(
                    matches!(made, Err(RevolvedError::NotWithin { .. })),
                    "{what}: {made:?}"
                );
                continue;
            };
            let o = made.unwrap().unwrap();
            assert!(o.torus.is_some(), "{what}: a circle");
            let uv = |t: f64| {
                let v = if t > 1.0 {
                    1.0 + (t - 1.0) * (end - 1.0)
                } else {
                    t
                };
                Point2::new(0.7, v)
            };
            let off = off_the_normal(&s, &o.surface, d, uv);
            assert!(least <= off && off <= o.bound, "{what}: {off} {}", o.bound);
            assert!(o.bound <= within, "{what}: {}", o.bound);
        }
    }
}

/// A pole is one point. A quarter disc's net, its inner column at the axis with the middle
/// point `h` off along it: with `h` zero it offsets as a revolution, up to the pole; with `h`
/// one rounding the net's own normal at `v` leans by `h / v`, so at `v = 1e-11` an offset by
/// 0.5 stands 1.1e-5 off the revolution's, and no bound asked makes it one.
#[test]
fn a_pole_s_points_a_rounding_apart_are_no_pole() {
    let net = |h: f64| {
        let pts = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, h],
            [1.0, 1.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            Some(Net::new(3, 2, vec![1.0, 1.0, H, H, 1.0, 1.0]).unwrap()),
        )
        .unwrap()
    };
    for swapped in [false, true] {
        let of = |h: f64| {
            let n = net(h);
            Surface::Nurbs(Arc::new(if swapped { n.swapped() } else { n }))
        };
        let (pole, ring) = (of(0.0), of(f64::EPSILON));
        for d in [0.5, -0.5] {
            let what = format!("{swapped} {d}");
            let asked = |s: &Surface, within: f64| {
                let mut budget = Budget::new(50_000_000);
                offset_revolved(s, d, within, Proofs::Prove, &mut budget, &Stop::new()).unwrap()
            };
            let o = asked(&pole, 5e-6).expect("an exact pole offsets as a revolution");
            assert!(o.bound <= 5e-6, "{what}: {}", o.bound);
            let off = |s: &Surface, u: f64, v: f64| {
                let at = if swapped {
                    Point2::new(v, u)
                } else {
                    Point2::new(u, v)
                };
                let n = s.normal(at, [Approach::Above; 2]).unwrap();
                (o.surface.point(at) - (s.point(at) + Vec3::from(n) * d)).length()
            };
            for u in [0.0, 0.25, 0.5, 0.9] {
                for v in [1e-11, 1e-6, 0.3, 1.0] {
                    let gap = off(&pole, u, v);
                    assert!(gap <= o.bound, "{what}: {gap} at {u} {v}");
                }
            }
            // the same offset, against the net whose pole is a rounding wide
            assert!(off(&ring, 0.0, 1e-11) > 1e-5, "{what}");
            let Surface::Nurbs(n) = &ring else {
                unreachable!()
            };
            assert!(net_revolution(n).is_some(), "{what}");
            for within in [5e-6, 1e-2] {
                assert!(asked(&ring, within).is_none(), "{what} {within}");
            }
        }
    }
}

/// A ball inset past its radius collapses everywhere where its poles are points; with one of
/// them a rounding wide the revolution does not decide it.
#[test]
fn a_ball_with_a_rounding_wide_pole_is_not_said_to_collapse() {
    let ball = nurbs_ball(5.0, 0.0);
    let (rows, cols) = (ball.points().nrows(), ball.points().ncols());
    let with = |h: f64| {
        let mut pts = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let mut p = *ball.points().get(i, j).unwrap();
                if j == 0 {
                    // the pole, one point in every row but the second
                    p = *ball.points().get(0, 0).unwrap();
                    p[0] = 0.0;
                    p[1] = 0.0;
                    p[2] += if i == 1 { h } else { 0.0 };
                }
                pts.push(p);
            }
        }
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                ball.knot_vector(ParamAxis::U).clone(),
                ball.knot_vector(ParamAxis::V).clone(),
                Net::new(rows, cols, pts).unwrap(),
                ball.weights().cloned(),
            )
            .unwrap(),
        ))
    };
    let ask = |s: &Surface| {
        [6.0, -6.0].map(|d| {
            collapses_everywhere(s, d, 1e-6, &mut Budget::new(1_000_000), &Stop::new())
                .unwrap()
                .is_some()
        })
    };
    let exact = ask(&with(0.0));
    assert!(
        exact[0] != exact[1],
        "one way is past the radius: {exact:?}"
    );
    assert_eq!(ask(&with(4.0 * f64::EPSILON)), [false, false]);
}

/// A flat quarter disc across the axis at height `h`, its pole on the axis (PF5101): one point
/// in every row, whose products with the middle weight round where `h` is 3. As the surface of
/// its points and weights it offsets to the disc `d` along its normal, at any station up to the
/// pole, whichever way the net was built and turned; the general offset gives the same points.
/// The normal evaluated from the rounded products leans beside the pole, and is not read here.
#[test]
fn a_pole_moved_along_the_axis_is_one_point_still() {
    for h in [0.0, 1.0, 3.0, -3.0] {
        let pts = vec![
            [0.0, 0.0, h],
            [1.0, 0.0, h],
            [0.0, 0.0, h],
            [1.0, 1.0, h],
            [0.0, 0.0, h],
            [0.0, 1.0, h],
        ];
        let ws = vec![1.0, 1.0, H, H, 1.0, 1.0];
        let weighted: Vec<[f64; 3]> = pts.iter().zip(&ws).map(|(p, w)| p.map(|x| x * w)).collect();
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = |p| Net::new(3, 2, p).unwrap();
        let ws = Net::new(3, 2, ws).unwrap();
        for (from, n) in [
            NurbsSurface::new(u.clone(), v.clone(), net(pts), Some(ws.clone())).unwrap(),
            NurbsSurface::from_homogeneous(u, v, net(weighted), ws).unwrap(),
        ]
        .into_iter()
        .enumerate()
        {
            for swapped in [false, true] {
                let s = Surface::Nurbs(Arc::new(if swapped { n.swapped() } else { n.clone() }));
                // `S_u x S_v` is against the axis, and along it with the axes exchanged
                let up = if swapped { 1.0 } else { -1.0 };
                for d in [0.5, -0.5] {
                    let what = format!("{h} {from} {swapped} {d}");
                    let mut budget = Budget::new(50_000_000);
                    let o = offset_revolved(&s, d, 5e-6, Proofs::Prove, &mut budget, &Stop::new())
                        .unwrap()
                        .expect("a pole of one point offsets as a revolution");
                    assert!(o.bound <= 1e-12, "{what}: {}", o.bound);
                    let general = crate::Offset::new(
                        s.clone(),
                        Length::from_mm(d),
                        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
                        5e-6,
                        &mut budget,
                        &Stop::new(),
                    )
                    .and_then(|o| Procedural::new(Definition::Offset(o)))
                    .unwrap();
                    let general = Surface::Procedural(Arc::new(general));
                    for a in [0.0, 0.25, 0.9] {
                        for v in [0.0, 1e-11, 1e-6, 0.3, 1.0] {
                            let at = if swapped {
                                Point2::new(v, a)
                            } else {
                                Point2::new(a, v)
                            };
                            let want = s.point(at) + Vec3::Z * (d * up);
                            for (which, got) in [("own", &o.surface), ("general", &general)] {
                                let gap = (got.point(at) - want).length();
                                assert!(gap <= o.bound, "{what} {which}: {gap} at {a} {v}");
                            }
                        }
                    }
                }
            }
        }
    }
}

/// A curved pole (PF5101): the ball of radius 5, both its poles on the axis, moved along it.
/// Offset as a revolution, and by the general offset, it is the ball of the other radius about
/// the same centre at the same `uv`: at the poles, close beside them, and on both sides of the
/// inner end of the poles' bands (`v = 0.5`). Moved by 2 its upper pole is at 7, and a net given
/// as products `fl(7 w)` holds two points there once divided, a rounding apart: that is no pole.
#[test]
fn a_moved_ball_s_poles_are_one_point_across_their_bands() {
    let ball = nurbs_ball(5.0, 0.0);
    let ws = ball.weights().unwrap().clone();
    let (rows, cols) = (ball.points().nrows(), ball.points().ncols());
    let (ku, kv) = (
        ball.knot_vector(ParamAxis::U),
        ball.knot_vector(ParamAxis::V),
    );
    let moved = |h: f64, products: bool| {
        let mut pts = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let [x, y, z] = *ball.points().get(i, j).unwrap();
                let w = if products {
                    *ws.get(i, j).unwrap()
                } else {
                    1.0
                };
                pts.push([x, y, z + h].map(|c| c * w));
            }
        }
        let net = Net::new(rows, cols, pts).unwrap();
        if products {
            NurbsSurface::from_homogeneous(ku.clone(), kv.clone(), net, ws.clone()).unwrap()
        } else {
            NurbsSurface::new(ku.clone(), kv.clone(), net, Some(ws.clone())).unwrap()
        }
    };
    let asked = |s: &Surface, d: f64| {
        let mut budget = Budget::new(50_000_000);
        offset_revolved(s, d, 5e-6, Proofs::Prove, &mut budget, &Stop::new()).unwrap()
    };
    let beside = 0.5_f64.next_down();
    let above = 0.5_f64.next_up();
    let stations = [
        0.0,
        1e-11,
        1e-6,
        0.3,
        beside,
        0.5,
        above,
        0.7,
        1.0 - 1e-6,
        1.0 - 1e-11,
        1.0,
    ];
    for h in [0.0, 1.0, 3.0, -3.0] {
        for (products, swapped) in [(false, false), (false, true), (true, false), (true, true)] {
            let n = moved(h, products);
            let s = Surface::Nurbs(Arc::new(if swapped { n.swapped() } else { n }));
            // the normal points out of the ball, and into it with the axes exchanged
            let out = if swapped { -1.0 } else { 1.0 };
            for d in [2.0, -1.0] {
                let what = format!("{h} {products} {swapped} {d}");
                let o = asked(&s, d).expect("a ball offsets as a revolution");
                // the meridian is fitted: the fit's tenth of what is asked, and roundings
                assert!(o.bound <= 1e-6, "{what}: {}", o.bound);
                let general = crate::Offset::new(
                    s.clone(),
                    Length::from_mm(d),
                    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
                    5e-6,
                    &mut Budget::new(50_000_000),
                    &Stop::new(),
                )
                .and_then(|o| Procedural::new(Definition::Offset(o)))
                .unwrap();
                let general = Surface::Procedural(Arc::new(general));
                let centre = Point3::new(0.0, 0.0, h);
                for a in [0.0, 0.1, 0.25, 0.66] {
                    for v in stations {
                        let at = if swapped {
                            Point2::new(v, a)
                        } else {
                            Point2::new(a, v)
                        };
                        let want = centre + (s.point(at) - centre) * ((5.0 + d * out) / 5.0);
                        for (which, got, within) in [
                            ("own", &o.surface, o.bound + 1e-13),
                            ("general", &general, 1e-12),
                        ] {
                            let gap = (got.point(at) - want).length();
                            // the net's bound and the evaluation; the definition's evaluation alone
                            assert!(gap <= within, "{what} {which}: {gap} at {a} {v}");
                        }
                    }
                }
            }
        }
    }
    let split = moved(2.0, true);
    let top = |i: usize| split.points().get(i, cols - 1).unwrap()[2];
    assert!(
        top(0) != top(1),
        "the division gives the two rows' poles apart"
    );
    assert!(asked(&Surface::Nurbs(Arc::new(split)), 2.0).is_none());
    assert!(asked(&Surface::Nurbs(Arc::new(moved(2.0, false))), 2.0).is_some());
}

/// A meridian whose parametric speed jumps at a knot (row PF6875): a quarter circle and an arc
/// of `turn` radians after it, each on half of the parameter, 3 off the axis. One circle, so
/// its offset, as a revolution or as its net, is the torus of tube radius `1 + d`, at the same
/// `uv` within the offset's own bound, whichever side of the knot.
#[test]
fn a_meridian_whose_speed_jumps_at_a_knot_offsets_to_its_torus() {
    for turn in [1e-1, 1e-3, 1e-5] {
        let (half, (sin, cos)) = (0.5 * turn, sin_cos(turn));
        let at = [
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [-tan(half), 1.0],
            [-sin, cos],
        ];
        let g = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            at.iter().map(|&[x, y]| [3.0 + x, 0.0, y]).collect(),
            Some(vec![1.0, H, 1.0, cos_of(half), 1.0]),
        )
        .unwrap();
        let of = revolution(&g);
        let Surface::Procedural(p) = &of else {
            unreachable!()
        };
        let net = Surface::Nurbs(Arc::clone(p.shared_net()));
        for (s, d) in [(&of, 0.5), (&of, -0.5), (&net, 0.5), (&net, -0.5)] {
            let mut budget = Budget::new(50_000_000);
            let o = offset_revolved(s, d, 5e-6, Proofs::Prove, &mut budget, &Stop::new())
                .unwrap_or_else(|e| panic!("{turn} {d}: {e:?}"))
                .unwrap();
            assert!(o.bound <= 5e-6, "{turn} {d}: {}", o.bound);
            // The generator starts upwards at its outermost point and turns about +z, so the
            // normal leaves the tube: how far the point stands from the source's moved `d` from
            // the tube's centre.
            let gap = |v: f64| {
                let at = Point2::new(0.7, v);
                let p = s.point(at);
                let ring = 3.0 / hypot(p.x, p.y);
                let centre = Point3::new(p.x * ring, p.y * ring, 0.0);
                (o.surface.point(at) - (centre + (p - centre) * (1.0 + d))).length()
            };
            for v in (0..=40).map(|k| f64::from(k) / 40.0).chain([
                0.5_f64.next_down(),
                0.5_f64.next_up(),
                0.5 - 1e-6,
                0.5 + 1e-6,
            ]) {
                let gap = gap(v);
                assert!(
                    gap <= o.bound + 1e-13,
                    "{turn} {d} {v}: {gap} over {}",
                    o.bound
                );
            }
        }
    }
}

/// A span one float wide, whose rounded middle is its own end (t2's curve, row PF6875): the
/// parabola `(3 + 2s - s^2, -1 + s^2)`, `s` in `[0, 1]`, folds moved by 1 (at `s = 1/2` its
/// factor is `1 - sqrt 2`), and the straight run up after it does not. The span is judged by
/// itself, whichever way round the generator runs: not proved, and never by its neighbour.
#[test]
fn a_span_one_float_wide_is_not_judged_by_its_neighbour() {
    let (low, b, high) = (0.5_f64.next_down(), 0.5, 0.5_f64.next_up());
    let up = [
        [3.0, 0.0, -1.0],
        [4.0, 0.0, -1.0],
        [4.0, 0.0, 0.0],
        [4.0, 0.0, 0.5],
        [4.0, 0.0, 1.0],
    ];
    let mut down = up;
    down.reverse();
    for (knots, points, d, short) in [
        ([low, low, low, b, b, 1.0, 1.0, 1.0], up, -1.0, (low, b)),
        (
            [0.0, 0.0, 0.0, b, b, high, high, high],
            down,
            1.0,
            (b, high),
        ),
    ] {
        let (from, to) = (knots[0], knots[7]);
        let g = NurbsCurve::new(
            KnotVector::new(2, knots.to_vec()).unwrap(),
            points.to_vec(),
            None,
        )
        .unwrap();
        let r = Revolution::new(
            &Curve::Nurbs(Arc::new(g)),
            Extent1d::new(from, to).unwrap(),
            Point3::ORIGIN,
            Vec3::Z,
        )
        .unwrap();
        let m = Meridian::new(&r, d, None).unwrap();
        assert!(!m.clear(short.0, short.1), "{short:?}");
        // across the knot between them: neither span's
        assert!(!m.clear(from, to), "{from} to {to}");
        let e = m
            .regular(5e-6, &mut Budget::new(1_000_000), &Stop::new())
            .unwrap_err();
        assert!(matches!(e, RevolvedError::Undecided { .. }), "{e:?}");
        // the budget isn't spent, and a larger one doesn't help
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        // the straight run is regular, its end at the knot included
        let (start, end) = if d < 0.0 { (b, to) } else { (from, b) };
        let at = |k: u32| start + (end - start) * f64::from(k) / 64.0;
        for k in 0..64 {
            assert!(m.clear(at(k), at(k + 1)), "{} to {}", at(k), at(k + 1));
        }
    }
}

/// The profile `(z, radius)` of knots `vk`, turned about z through `arcs` arcs of a quarter each.
fn turned(profile: &[(f64, f64)], vk: Vec<f64>, arcs: usize) -> Surface {
    let step = core::f64::consts::FRAC_PI_4;
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for i in 0..=2 * arcs {
        #[allow(clippy::cast_precision_loss)] // at most 8
        let (s, c) = sin_cos(step * i as f64);
        let (out, w) = if i % 2 == 0 { (1.0, 1.0) } else { (1.0 / H, H) };
        for &(z, r) in profile {
            pts.push([r * c * out, r * s * out, z]);
            ws.push(w);
        }
    }
    let mut uk = vec![0.0; 3];
    for i in 1..arcs {
        #[allow(clippy::cast_precision_loss)] // at most 4
        uk.extend([i as f64; 2]);
    }
    #[allow(clippy::cast_precision_loss)] // at most 4
    uk.extend([arcs as f64; 3]);
    let (rows, n) = (2 * arcs + 1, profile.len());
    let net = NurbsSurface::new(
        KnotVector::new(2, uk).unwrap(),
        KnotVector::new(vk.len() - n - 1, vk).unwrap(),
        Net::new(rows, n, pts).unwrap(),
        Some(Net::new(rows, n, ws).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(net))
}

/// A profile `C2` or smoother at a knot is `G2` there, and so is its offset, whose curvature is
/// `k / (1 - d k)`: the turned net's tangent and curvature agree across the profile's knots,
/// and from a quartic on, `G3`, the curvature's slope too. The pin's
/// `a_turned_net_is_curvature_continuous_where_its_cubic_profile_is` and
/// `a_turned_net_keeps_third_order_continuity_where_its_profile_has_it`.
#[test]
fn an_offset_is_as_smooth_at_a_profile_s_knots_as_the_profile() {
    let profile = [
        (-10.0, 2.0),
        (-7.0, 4.0),
        (-3.0, 6.0),
        (2.0, 6.5),
        (6.0, 5.0),
        (10.0, 2.0),
    ];
    for (p, inner) in [(3, vec![0.35, 0.6]), (4, vec![0.45])] {
        let mut vk = vec![0.0; p + 1];
        vk.extend(&inner);
        vk.extend(vec![1.0; p + 1]);
        let s = turned(&profile, vk, 2);
        for d in [0.5, -0.5] {
            let o = offset(&s, d).unwrap().expect("a revolution");
            assert!(o.bound <= AIM, "{p} {d}: {}", o.bound);
            for &v in &inner {
                // The unit tangent, the curvature and its slope in arc length, in the meridian.
                let jet = |side| {
                    let j = o
                        .surface
                        .jet::<3>(Point2::new(0.3, v), [Approach::Above, side]);
                    let at = o.surface.point(Point2::new(0.3, v));
                    let r = hypot(at.x, at.y);
                    let out = Vec3::new(at.x / r, at.y / r, 0.0);
                    let part = |k| {
                        let w = j.get(0, k).unwrap();
                        (w.z, w.dot(out))
                    };
                    let [(a1, b1), (a2, b2), (a3, b3)] = [part(1), part(2), part(3)];
                    let q = a1 * a1 + b1 * b1;
                    let speed = q.sqrt();
                    let k = (a1 * b2 - b1 * a2) / (q * speed);
                    let turn = (a1 * b3 - b1 * a3) / (q * speed);
                    let slope = (turn - 3.0 * k * (a1 * a2 + b1 * b2) / speed) / speed;
                    ([a1 / speed, b1 / speed], k, slope)
                };
                let (b, a) = (jet(Approach::Below), jet(Approach::Above));
                let what = format!("degree {p}, {d}, knot {v}: {b:?} {a:?}");
                assert!(hypot(b.0[0] - a.0[0], b.0[1] - a.0[1]) <= 1e-12, "{what}");
                assert!((b.1 - a.1).abs() <= 1e-9 * b.1.abs(), "{what}");
                if p > 3 {
                    assert!((b.2 - a.2).abs() <= 1e-8 * b.2.abs(), "{what}");
                }
            }
        }
    }
}

/// An elliptic wall, `10` by `10.01`, is no revolution however far from the origin it stands or
/// however long it is (the pin's `an_extruded_ellipse_is_left_to_the_general_net` and
/// `a_far_ellipse_is_not_taken_for_a_circle`).
#[test]
fn a_far_or_long_ellipse_is_not_taken_for_a_circle() {
    for z in [[0.0, 1.0], [1e8, 1e8 + 1.0], [0.0, 1e8]] {
        let pts = [(10.0, 0.0), (10.0, 10.01), (0.0, 10.01)]
            .iter()
            .flat_map(|&(x, y)| z.map(|z| [x, y, z]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            Some(Net::new(3, 2, vec![1.0, 1.0, H, H, 1.0, 1.0]).unwrap()),
        )
        .unwrap();
        let o = offset(&Surface::Nurbs(Arc::new(net)), 0.1).unwrap();
        assert!(o.is_none(), "{z:?}");
    }
}

/// A profile of more spans than [`MAX_PIECES`] is offset: the checks' pool of halvings holds one
/// for each of its spans and [`MAX_PIECES`] more.
#[test]
fn a_profile_of_more_spans_than_the_checks_may_add_is_offset() {
    let n = 6000_u32;
    assert!(n as usize > MAX_PIECES);
    let k = |i: u32| f64::from(i) / f64::from(n);
    let mut vk = vec![0.0; 2];
    vk.extend((1..n).map(k));
    vk.extend([1.0; 2]);
    let profile: Vec<_> = (0..=n).map(|i| (20.0 * k(i), 10.0)).collect();
    let o = offset(&turned(&profile, vk, 4), 0.5)
        .unwrap()
        .expect("a revolution");
    assert!(o.bound <= AIM, "{}", o.bound);
    for v in [0.0, 1e-5, 0.37, 1.0] {
        let p = o.surface.point(Point2::new(0.3, v));
        assert!((hypot(p.x, p.y) - 10.5).abs() <= o.bound + 1e-12, "{p:?}");
        assert!((p.z - 20.0 * v).abs() <= o.bound + 1e-12, "{p:?}");
    }
}

/// A net of two spans of a cylinder of radius `1/128` about z, each almost half a turn, the last point
/// `e` farther out; read off its own ends, the second span's middle point and weight fit them to the
/// last bit whatever `e` is (t2 on row `PF11101`).
fn almost_opposite(e: f64) -> NurbsSurface<3> {
    let r = 1.0 / 128.0;
    let x = r / 131_072.0;
    let y = (r * r - x * x).sqrt();
    let u = -4.0 * x;
    let v = -((r + e) * (r + e) - u * u).sqrt();
    let (a, b) = (0.5 * (u + x), 0.5 * (v + y));
    let m = a * a + b * b;
    let rows = [
        (x, -y, 1.0),
        (1024.0, 0.0, x / r),
        (x, y, 1.0),
        (a * r * r / m, b * r * r / m, m.sqrt() / r),
        (u, v, 1.0),
    ];
    let points = rows
        .iter()
        .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let weights = rows.iter().flat_map(|&(_, _, w)| [w, w]).collect();
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        Some(Net::new(5, 2, weights).unwrap()),
    )
    .unwrap()
}

/// The most the net's points are nearer to or farther from the axis of `r` than the meridian's
/// start, over both spans of a net of [`almost_opposite`].
fn out_of_round(n: &NurbsSurface<3>, r: &NetRevolution) -> f64 {
    let radius = |p: [f64; 3]| {
        let q = Point3::from_array(p) - r.centre;
        (q - r.axis * q.dot(r.axis)).length()
    };
    let at = |t: f64| {
        let uv = match r.turn {
            ParamAxis::U => [t, 0.5],
            ParamAxis::V => [0.5, t],
        };
        radius(n.point(uv, [Approach::Above; 2]).unwrap())
    };
    let first = at(0.0);
    (1..64)
        .map(|k| (at(f64::from(k) / 32.0) - first).abs())
        .fold(0.0, f64::max)
}

/// The gap of [`net_revolution_proved`] holds the net where the reading's own does not, and is of
/// roundings for the same net without the fault, turning along either parameter.
#[test]
fn a_proved_gap_holds_a_net_whose_spans_end_almost_opposite() {
    for e in [9e-10, 5e-10, -5e-10] {
        let net = almost_opposite(e);
        for n in [net.swapped(), net] {
            let read = net_revolution(&n).unwrap();
            let far = out_of_round(&n, &read);
            assert!(far > 5e-6, "{e:e}: {far:e}");
            assert!(
                net_revolution_proved(&n).is_none_or(|p| p.gap >= far),
                "{e:e}: {far:e}"
            );
        }
    }
    let net = almost_opposite(0.0);
    for n in [net.swapped(), net] {
        let gap = net_revolution_proved(&n).unwrap().gap;
        assert!(gap < 1e-9, "{gap:e}");
    }
}

/// A point or a weight of a quarter turn's net moved within what the reading allows: the proved gap
/// holds the net's own distance, and is of the size of the move.
#[test]
fn a_proved_gap_follows_what_was_moved() {
    let quarter = |row: usize, by: f64, weight: f64| {
        let points = (0..3)
            .flat_map(|i| [0.0, 1.0].map(|z| (i, z)))
            .map(|(i, z)| {
                let [x, y] = [[5.0, 0.0], [5.0, 5.0], [0.0, 5.0]][i];
                let s = if i == row { 1.0 + by / 5.0 } else { 1.0 };
                [x * s, y * s, z]
            })
            .collect();
        let weights = (0..3)
            .flat_map(|i| {
                let w = if i == 1 { H } else { 1.0 };
                [if i == row { w * (1.0 + weight) } else { w }; 2]
            })
            .collect();
        NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            Some(Net::new(3, 2, weights).unwrap()),
        )
        .unwrap()
    };
    let exact = net_revolution_proved(&quarter(1, 0.0, 0.0)).unwrap().gap;
    assert!(exact < 1e-13, "{exact:e}");
    for (row, by, weight) in [(1, 1e-10, 0.0), (1, -1e-10, 0.0), (1, 0.0, 5e-11)] {
        let n = quarter(row, by, weight);
        let p = net_revolution_proved(&n).unwrap();
        let far = out_of_round(&n, &p);
        assert!(
            far > 1e-11 && far <= p.gap && p.gap < 2e-9,
            "{far:e} {:e}",
            p.gap
        );
    }
}
