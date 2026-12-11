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
    let plane = Surface::Plane(crate::Plane::new(scx_num::frame::Frame::WORLD));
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
    let speed = |t: f64| scx_num::fmath::hypot(8.0 - 16.0 * t, 16.0 * t);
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
    let speed = |t: f64| scx_num::fmath::hypot(8.0 - 16.0 * t, 8.0);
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
        assert!(scx_num::fmath::hypot(p.x, p.y) <= 1e-9, "{v}: {p:?}");
    }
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
                owed: scx_num::cert::Owed::FitWithin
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
