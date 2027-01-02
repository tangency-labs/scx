// Written for solidcorex. Apache-2.0.
//! The offset kind against closed forms: a plane, a sphere (`r + d`), a cylinder and a torus
//! (minor radius `r + d`) with the net within its bound at sampled points; the pin's plane
//! and nesting truths; a biquadratic base's partials to third order against its closed form;
//! reversal and affine maps; the fold check's refusals past the least radius of curvature
//! and its undecided case; and the typed refusals.

use std::sync::Arc;

use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::Method;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Collapse, CollapseCause, Net, NurbsSurface, ParamAxis};

use super::*;
use crate::approximate::{Bound, CellBound};
use crate::procedural::{Definition, NetProof, Procedural};
use crate::{Cylinder, Plane, Sphere, Torus};

const ABOVE: [Approach; 2] = [Approach::Above; 2];
/// Loose, so the debug build's fits stay short.
const AIM: f64 = 1e-3;

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame off every axis, so no formula meets a zero by luck.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, -1.0, 0.0),
    )
    .unwrap()
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn try_offset(base: &Surface, d: f64, over: Extent2d, aim: f64) -> Result<Offset, ProceduralError> {
    let mut budget = Budget::new(50_000_000);
    Offset::new(
        base.clone(),
        Length::from_mm(d),
        over,
        aim,
        &mut budget,
        &Stop::new(),
    )
}

fn offset(base: &Surface, d: f64, over: Extent2d) -> Procedural {
    let o = try_offset(base, d, over, AIM).unwrap();
    assert!(o.bound() <= AIM, "{}", o.bound());
    assert_eq!(o.proof(), OffsetProof::Certified);
    assert_eq!(o.distance().mm(), d);
    let p = Procedural::new(o).unwrap();
    assert!(matches!(p.proof(), NetProof::Certified { bound } if bound <= AIM));
    p
}

fn grid(over: Extent2d, n: u32) -> Vec<Point2> {
    let (lo, hi) = (over.min(), over.max());
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let (a, b) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            out.push(Point2::new(
                lo.x + (hi.x - lo.x) * a,
                lo.y + (hi.y - lo.y) * b,
            ));
        }
    }
    out
}

/// The offset's point is `want(uv)`; the net is within its bound of it; a box's enclosure
/// holds the points of the box.
#[track_caller]
fn check(p: &Procedural, over: Extent2d, want: impl Fn(Point2) -> Point3) {
    for uv in grid(over, 9) {
        let w = want(uv);
        let got = p.point(uv);
        assert!(
            got.distance(w) <= 1e-12 * (1.0 + w.to_vec().length()),
            "{uv:?}: {got:?} {w:?}"
        );
        let n = p.net().point([uv.x, uv.y], ABOVE).unwrap();
        let n = Point3::new(n[0], n[1], n[2]);
        assert!(
            n.distance(got) <= p.bound() + 1e-12,
            "{uv:?}: {}",
            n.distance(got)
        );
    }
    let (lo, hi) = (over.min(), over.max());
    let e = p.eval(Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y), lo);
    for uv in grid(over, 7) {
        let q = p.point(uv);
        for (i, x) in [(e.x, q.x), (e.y, q.y), (e.z, q.z)] {
            assert!(i.lo <= x && x <= i.hi, "{uv:?}: {i:?} {x}");
        }
    }
}

/// The jet's partials against central differences of the points.
#[track_caller]
fn check_jet(p: &Procedural, uv: Point2) {
    if let Definition::Offset(o) = &p.def {
        series::assert_sized_like_default(&(o.def(), ABOVE), uv);
    }
    let h = 1e-4;
    let s = |du: f64, dv: f64| p.point(Point2::new(uv.x + du, uv.y + dv)).to_vec();
    let j = p.jet::<2>(uv, ABOVE);
    let get = |i, k| j.get(i, k).unwrap();
    let near = |a: Vec3, b: Vec3, tol: f64| (a - b).length() <= tol * (1.0 + b.length());
    assert!(near(get(0, 0), s(0.0, 0.0), 1e-14));
    // A smaller step for the first partials: a turn-parameterised torus's third partials
    // are large enough that `h^2 S''' / 6` at `1e-4` reaches the tolerance.
    let h1 = 1e-5;
    assert!(near(
        get(1, 0),
        (s(h1, 0.0) - s(-h1, 0.0)) / (2.0 * h1),
        1e-7
    ));
    assert!(near(
        get(0, 1),
        (s(0.0, h1) - s(0.0, -h1)) / (2.0 * h1),
        1e-7
    ));
    let suu = (s(h, 0.0) - s(0.0, 0.0) * 2.0 + s(-h, 0.0)) / (h * h);
    assert!(near(get(2, 0), suu, 1e-4), "{:?} {suu:?}", get(2, 0));
    let svv = (s(0.0, h) - s(0.0, 0.0) * 2.0 + s(0.0, -h)) / (h * h);
    assert!(near(get(0, 2), svv, 1e-4), "{:?} {svv:?}", get(0, 2));
    let suv = (s(h, h) - s(h, -h) - s(-h, h) + s(-h, -h)) / (4.0 * h * h);
    assert!(near(get(1, 1), suv, 1e-4), "{:?} {suv:?}", get(1, 1));
}

/// The pin's `plane_offset_point_and_derivatives` (`offset_surface.rs:3658`), judged by the
/// closed form `B + d Z`: exact, the partials the plane's.
#[test]
fn plane_offset_point_and_derivatives() {
    let plane = Surface::Plane(Plane::new(world()));
    let p = offset(&plane, 2.0, boxed(0.0, 0.0, 1.0, 1.0));
    let uv = Point2::new(0.25, 0.5);
    assert_eq!(p.point(uv), Point3::new(0.25, 0.5, 2.0));
    let j = p.jet::<2>(uv, ABOVE);
    assert_eq!(j.get(0, 0), Some(Vec3::new(0.25, 0.5, 2.0)));
    assert_eq!(j.get(1, 0), Some(Vec3::new(1.0, 0.0, 0.0)));
    assert_eq!(j.get(0, 1), Some(Vec3::new(0.0, 1.0, 0.0)));
    assert_eq!(j.get(1, 1), Some(Vec3::splat(0.0)));
}

/// The pin's `nested_offsets_add_and_twice_nested_fails` (`offset_surface.rs:3694`): an offset
/// of an offset adds. The pin refuses the third level; here three levels are read (truth over
/// pin: the closed form is `z = 4`) and the fourth is refused, typed.
/// AR-6: an offset's procedural surface holds the definition's fitted net itself, not a copy,
/// and every read of the face as a NURBS surface (`read_as`, the net over a box) shares it;
/// the shared net's points are the definition's net's (the plane moved 2 along its normal).
#[test]
fn an_offsets_net_is_shared_not_copied() {
    let plane = Surface::Plane(Plane::new(world()));
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let p = offset(&plane, 2.0, over);
    let Definition::Offset(o) = p.definition() else {
        unreachable!()
    };
    assert!(Arc::ptr_eq(p.shared_net(), o.shared_net()));
    let (net, bound) = p.net_over(&over).unwrap();
    assert!(Arc::ptr_eq(net, o.shared_net()));
    assert!(bound <= AIM);
    let own = Arc::clone(o.shared_net());
    let face = Surface::Procedural(Arc::new(p));
    let (read, gap) = crate::read_as(
        &face,
        &over,
        AIM,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let Surface::Nurbs(n) = read.as_ref() else {
        panic!("not read as its net")
    };
    assert!(Arc::ptr_eq(n, &own));
    assert!(gap <= AIM);
    let at = Point2::new(0.25, 0.75);
    assert!(read.point(at).distance(Point3::new(0.25, 0.75, 2.0)) <= AIM);
}

#[test]
fn nested_offsets_add_to_three_levels() {
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let plane = Surface::Plane(Plane::new(world()));
    let inner = Surface::Procedural(Arc::new(offset(&plane, 1.0, over)));
    let outer = Surface::Procedural(Arc::new(offset(&inner, 2.0, over)));
    let uv = Point2::new(0.5, 0.5);
    assert_eq!(outer.point(uv), Point3::new(0.5, 0.5, 3.0));
    let twice = offset(&outer, 1.0, over);
    assert_eq!(twice.point(uv), Point3::new(0.5, 0.5, 4.0));
    check(&twice, over, |uv| Point3::new(uv.x, uv.y, 4.0));
    check_jet(&twice, Point2::new(0.3, 0.6));
    let e = try_offset(&Surface::Procedural(Arc::new(twice)), 1.0, over, AIM).unwrap_err();
    assert_eq!(e, ProceduralError::Nested { depth: 4 });
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

/// A nested sphere offset is the sphere of the summed radius.
#[test]
fn nested_sphere_offsets_add() {
    let over = boxed(0.1, 0.4, 0.15, 0.5);
    let c = tilted().origin();
    let s = Surface::Sphere(Sphere::new(tilted(), Length::from_mm(2.0), Sense::Forward).unwrap());
    let inner = Surface::Procedural(Arc::new(offset(&s, 0.5, over)));
    let p = offset(&inner, 0.25, over);
    check(&p, over, |uv| c + (s.point(uv) - c) * (2.75 / 2.0));
}

/// A sphere's offset is the concentric sphere of radius `r + d` (outward normal), `r - d`
/// for a sphere facing in, along the same rays.
#[test]
fn sphere_offsets_are_concentric_spheres() {
    let over = boxed(0.1, 0.35, 0.2, 0.55);
    let c = tilted().origin();
    for (sense, sign) in [(Sense::Forward, 1.0), (Sense::Reversed, -1.0)] {
        let s = Surface::Sphere(Sphere::new(tilted(), Length::from_mm(2.0), sense).unwrap());
        for d in [0.5, -0.5, 3.0 * sign] {
            let r = 2.0 + sign * d;
            let p = offset(&s, d, over);
            check(&p, over, |uv| c + (s.point(uv) - c) * (r / 2.0));
        }
    }
}

/// A cylinder's offset is the coaxial cylinder of radius `r + d`, each point moved along its
/// radius.
#[test]
fn cylinder_offsets_are_coaxial_cylinders() {
    let f = tilted();
    let (o, z) = (f.origin(), f.z().as_vec());
    let s = Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap());
    let over = boxed(0.1, -1.0, 0.9, 2.0);
    for d in [0.25, -0.5] {
        let p = offset(&s, d, over);
        check(&p, over, |uv| {
            let b = s.point(uv);
            let axial = o + z * (b - o).dot(z);
            axial + (b - axial) * (1.0 + d)
        });
        check_jet(&p, Point2::new(0.3, 0.4));
    }
}

/// A torus's offset is the torus of minor radius `r + d` about the same tube circle.
#[test]
fn torus_offsets_keep_the_tube_circle() {
    let f = tilted();
    let (o, z) = (f.origin(), f.z().as_vec());
    let s = Surface::Torus(
        Torus::new(
            f,
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let over = boxed(0.1, 0.3, 0.2, 0.6);
    for d in [0.5, -0.5] {
        let p = offset(&s, d, over);
        check(&p, over, |uv| {
            let b = s.point(uv);
            let w = b - o;
            let radial = w - z * w.dot(z);
            let centre = o + radial * (3.0 / radial.length());
            centre + (b - centre) * (1.0 + d)
        });
        check_jet(&p, Point2::new(0.15, 0.45));
    }
}

/// The biquadratic base of the pin's `offset_surface.rs:3980`:
/// `B = (u + u^2 v, v + u v^2, u v)` on `[0, 1]^2`.
fn biquadratic() -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u32 {
        for j in 0..3_u32 {
            let (a, b) = (f64::from(i) / 2.0, f64::from(j) / 2.0);
            let x = a + if i == 2 { b } else { 0.0 };
            let y = b + if j == 2 { a } else { 0.0 };
            pts.push([x, y, a * b]);
        }
    }
    let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// `B + d N` of [`biquadratic`] and its partials to third order: the closed form written
/// out (`B_u x B_v` by hand, `N` its unit) and differentiated by truncated series, so it
/// shares none of the kind's code.
fn closed_form(u: f64, v: f64, d: f64) -> SurfaceJet<Vec3, 3> {
    let su = Ser::<f64>::variable(u, 1.0, 0, 3);
    let sv = Ser::<f64>::variable(v, 1.0, 1, 3);
    let one = Ser::lift(1.0);
    let b = [su + su * su * sv, sv + su * sv * sv, su * sv];
    // B_u = (1 + 2uv, v^2, v), B_v = (u^2, 1 + 2uv, u).
    let bu = [one + Ser::lift(2.0) * su * sv, sv * sv, sv];
    let bv = [su * su, one + Ser::lift(2.0) * su * sv, su];
    let m = [
        bu[1] * bv[2] - bu[2] * bv[1],
        bu[2] * bv[0] - bu[0] * bv[2],
        bu[0] * bv[1] - bu[1] * bv[0],
    ];
    let len = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
    let dd = Ser::lift(d);
    let p = [
        b[0] + dd * m[0] / len,
        b[1] + dd * m[1] / len,
        b[2] + dd * m[2] / len,
    ];
    SurfaceJet::from_fn(|i, j| {
        Vec3::new(p[0].partial(i, j), p[1].partial(i, j), p[2].partial(i, j))
    })
}

/// The pin's `offset_third_derivatives_match_closed_form_by_default`
/// (`offset_surface.rs:4116`): every partial to third order at two points and two distances,
/// against the closed form, `1e-10`.
#[test]
fn biquadratic_offset_partials_match_closed_form() {
    let base = biquadratic();
    // About both points, a quarter of the base's square: the debug build's fits stay short.
    let over = boxed(0.125, 0.125, 0.625, 0.625);
    for d in [0.125, -0.125] {
        let p = offset(&base, d, over);
        for uv in [Point2::new(0.25, 0.5), Point2::new(0.5, 0.25)] {
            let got = p.jet::<3>(uv, ABOVE);
            let want = closed_form(uv.x, uv.y, d);
            for i in 0..=3 {
                for j in 0..=3 - i {
                    let (g, w) = (got.get(i, j).unwrap(), want.get(i, j).unwrap());
                    assert!(
                        (g - w).length() <= 1e-10,
                        "{d} {uv:?} ({i}, {j}): {g:?} {w:?}"
                    );
                }
            }
        }
        check(&p, over, |uv| {
            let w = closed_form(uv.x, uv.y, d).get(0, 0).unwrap();
            Point3::new(w.x, w.y, w.z)
        });
    }
}

/// Reversing keeps every point and turns the surface's normal; an affine map maps every
/// point, the net within its grown bound.
#[test]
fn reversed_and_transformed_map_every_point() {
    let s = Surface::Torus(
        Torus::new(
            tilted(),
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let over = boxed(0.1, 0.3, 0.2, 0.6);
    let p = offset(&s, 0.5, over);
    let uv0 = Point2::new(0.15, 0.4);
    let n0 = p.normal(uv0, ABOVE).unwrap().as_vec();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let (r, m) = p.reversed(axis);
        let Definition::Offset(o) = r.definition() else {
            panic!("not an offset");
        };
        assert!(
            o.over()
                .contains_point(m.apply(Point2::new(0.15, 0.5)), 0.0)
        );
        for uv in grid(over, 5) {
            let w = m.apply(uv);
            assert!(r.point(w).distance(p.point(uv)) <= 1e-12);
            let n = r.net().point([w.x, w.y], ABOVE).unwrap();
            assert!(Point3::new(n[0], n[1], n[2]).distance(r.point(w)) <= r.bound() + 1e-12);
        }
        let n1 = r.normal(m.apply(uv0), ABOVE).unwrap().as_vec();
        assert!((n1 + n0).length() <= 1e-12);
        check_jet(&r, m.apply(Point2::new(0.18, 0.45)));
        let (back, _) = r.reversed(axis);
        assert_eq!(back.point(uv0), p.point(uv0));
    }
    let a = Affine::from_axes(
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.5, 1.0, 0.0),
        Vec3::new(0.0, 0.25, 3.0),
        Point3::new(1.0, -2.0, 0.5),
    );
    let (t, m) = p.transformed(&a).unwrap();
    assert_eq!(m, crate::UvMap::IDENTITY);
    assert!(t.bound() > p.bound() && t.bound() < 10.0 * p.bound());
    for uv in grid(over, 5) {
        let want = a.apply(p.point(uv));
        assert!(t.point(uv).distance(want) <= 1e-11 * (1.0 + want.to_vec().length()));
        let n = t.net().point([uv.x, uv.y], ABOVE).unwrap();
        assert!(Point3::new(n[0], n[1], n[2]).distance(t.point(uv)) <= t.bound() + 1e-11);
    }
    check_jet(&t, Point2::new(0.18, 0.45));
}

/// An offset past the least radius of curvature is refused by the fold check, with the
/// radius: a sphere moved inward past its centre (everted: both factors negative, the area
/// element's product positive), a torus's tube moved inward past its axis circle (one factor
/// negative), and the cusp `d = -r` itself.
#[test]
fn offsets_past_the_least_radius_are_refused() {
    let s = Surface::Sphere(Sphere::new(tilted(), Length::from_mm(1.0), Sense::Forward).unwrap());
    let t = Surface::Torus(
        Torus::new(
            tilted(),
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let over = boxed(0.1, 0.35, 0.2, 0.55);
    for (base, d) in [(&s, -1.5), (&s, -1.0), (&t, -1.5), (&t, -1.0)] {
        let e = try_offset(base, d, over, AIM).unwrap_err();
        let ProceduralError::SelfIntersecting { at, radius, .. } = e else {
            panic!("{d}: {e:?}");
        };
        assert_eq!(e.kind(), ErrorKind::Refused);
        assert!(over.contains_point(at, 0.0));
        assert!((radius - 1.0).abs() <= 1e-6, "{d}: {radius}");
    }
    // Facing in, the sphere refuses an outward move past its radius instead.
    let inward =
        Surface::Sphere(Sphere::new(tilted(), Length::from_mm(1.0), Sense::Reversed).unwrap());
    assert!(matches!(
        try_offset(&inward, 1.5, over, AIM),
        Err(ProceduralError::SelfIntersecting { .. })
    ));
    assert!(try_offset(&inward, -1.5, over, AIM).is_ok());
}

/// Within a hair of the cusp the fold check cannot prove the box clear in its pieces: the
/// offset is made, `Unproven` at the piece left undecided, its net still certified.
#[test]
fn a_near_cusp_is_unproven() {
    let s = Surface::Sphere(Sphere::new(world(), Length::from_mm(1.0), Sense::Forward).unwrap());
    let over = boxed(0.05, 0.3, 0.2, 0.7);
    // At a cap of 1,024 pieces, not `MAX_FOLD_PIECES`: the same bisection, stopped sooner.
    let mut budget = Budget::new(50_000_000);
    let near = Length::from_mm(-(1.0 - 1e-6));
    let o = Offset::capped(
        s.clone(),
        near,
        ([over, over], &WholeBox),
        (AIM, Coarser::none(AIM), Proofs::Prove),
        1 << 10,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let OffsetProof::Unproven { ended, fold } = o.proof() else {
        panic!("{:?}", o.proof());
    };
    assert_eq!(ended, Ended::Within);
    assert!(matches!(fold, Fold::Undecided { at } if over.contains_point(at, 0.0)));
    assert!(!o.proof().is_certified());
    assert!(o.bound() <= AIM);
}

/// The refusals are typed: a distance not finite, the fit's aim, the budget, and a pole at a
/// corner of the box.
#[test]
fn refusals_are_typed() {
    let s = Surface::Sphere(Sphere::new(world(), Length::from_mm(1.0), Sense::Forward).unwrap());
    let over = boxed(0.05, 0.2, 0.2, 0.8);
    assert_eq!(
        try_offset(&s, f64::NAN, over, AIM).unwrap_err(),
        ProceduralError::NotFinite
    );
    assert_eq!(
        try_offset(&s, 0.5, over, -1.0).unwrap_err(),
        ProceduralError::Fit(ApproximateError::Aim { within: -1.0 })
    );
    let mut few = Budget::new(10);
    let e = Offset::new(
        s.clone(),
        Length::from_mm(0.5),
        over,
        AIM,
        &mut few,
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    // The south pole at v = 0, a corner of the box: no normal there, found before the fold
    // check splits the pieces beside it.
    let mut budget = Budget::new(50_000_000);
    let e = Offset::new(
        s.clone(),
        Length::from_mm(0.5),
        boxed(0.05, 0.0, 0.2, 0.5),
        AIM,
        &mut budget,
        &Stop::new(),
    )
    .unwrap_err();
    let ProceduralError::NoNormal { at } = e else {
        panic!("{e:?}");
    };
    assert_eq!(at.y, 0.0);
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "procedural_no_normal")
    );
    assert!(budget.used() < 100, "{}", budget.used());
    let p = offset(&s, 0.5, over);
    assert!(matches!(
        p.to_nurbs(&over),
        Err(SurfaceError::Procedural(ProceduralError::Inexact { .. }))
    ));
}

/// The fit's enclosures of the definition over a box (the base read once in an order-4 box
/// jet, its first partials taken from it) meet the old reading's at points of the box (the
/// base in an order-3 dual of a box jet), each partial to order 3; the order-2 enclosures at
/// a point meet it too. Every enclosure holds the truth, so they meet; the point readings
/// are a few roundings wide, so meeting is nearly holding. Over flips and a map, where the
/// slopes' signs turn (the torus's both directions, the sphere's longitude).
#[test]
fn box_jets_meet_the_dual_reading() {
    let sphere =
        Surface::Sphere(Sphere::new(tilted(), Length::from_mm(2.0), Sense::Forward).unwrap());
    let torus = Surface::Torus(
        Torus::new(
            tilted(),
            Length::from_mm(3.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let map = Affine::from_axes(
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.5, 1.0, 0.0),
        Vec3::new(0.0, 0.25, 3.0),
        Point3::new(1.0, -2.0, 0.5),
    );
    let meets = |a: Ivl, b: Ivl| a.lo <= b.hi && b.lo <= a.hi;
    // A box of the size the fit reads (its cells are a few hundredths, its boxes less):
    // over a wider one the order-3 quotients widen past use, soundly.
    let (u, v) = (Ivl::new(0.1, 0.102), Ivl::new(0.4, 0.403));
    let all = [[false, false], [true, false], [false, true], [true, true]];
    // The sphere's latitude is a range, `[0, 1]`: negated, the box would leave it.
    for (base, flips) in [(&sphere, &all[..2]), (&torus, &all[..])] {
        for place in [&Affine::IDENTITY, &map] {
            for &flip in flips {
                // The flipped definition is read at the negated box.
                let sign = |f: bool, t: Ivl| if f { -t } else { t };
                let (u, v) = (sign(flip[0], u), sign(flip[1], v));
                let def = Def {
                    base,
                    distance: 0.5,
                    place,
                    flip,
                    poles: &[],
                };
                let over = BoxJet::partials::<3, 3>(&def.jet::<4, 5, 4>(u, v));
                for (a, b) in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.5), (1.0, 1.0)] {
                    let (pu, pv) = (u.lo + (u.hi - u.lo) * a, v.lo + (v.hi - v.lo) * b);
                    let p = def.eval::<BoxJet<4>, Below>(
                        BoxJet::variable(Ivl::from(pu), 0),
                        BoxJet::variable(Ivl::from(pv), 1),
                        ABOVE,
                    );
                    let dual = BoxJet::partials::<3, 3>(&[p.x, p.y, p.z]);
                    let at =
                        BoxJet::partials::<3, 2>(&def.jet::<4, 4, 3>(Ivl::from(pu), Ivl::from(pv)));
                    for i in 0..=3 {
                        for j in 0..=3 - i {
                            let (w, o) = (dual.get(i, j).unwrap(), over.get(i, j).unwrap());
                            for k in 0..3 {
                                assert!(o[k].hi - o[k].lo < 1e5, "{i} {j}: {:?}", o[k]);
                                assert!(
                                    meets(w[k], o[k]),
                                    "{flip:?} {i} {j}: {:?} {:?}",
                                    w[k],
                                    o[k]
                                );
                                if let Some(t) = at.get(i, j) {
                                    assert!(
                                        meets(w[k], t[k]),
                                        "{flip:?} {i} {j}: {:?} {:?}",
                                        w[k],
                                        t[k]
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// A net's offset read by its centred form (research 80, the PK2 fix): [`biquadratic`] raised to degrees 3 and
/// 7 (the same points, the degrees of a G2 round's net), over a box at its `v = 0` side the
/// size the fit reads. The offset's partials over the box hold the closed form's at points
/// of it, to third order, and stay narrow; flipped, they meet the dual reading at points.
/// Read by de Boor's recurrence on intervals over such a box, a G2 round's net gave first
/// partials wider than the surface (research 80, the PK2 fix).
#[test]
fn a_nets_offset_is_read_by_its_centred_form() {
    let Surface::Nurbs(n) = biquadratic() else {
        panic!()
    };
    let raised = n.elevate(ParamAxis::U, 1).unwrap();
    let raised = raised.elevate(ParamAxis::V, 5).unwrap();
    let base = Surface::Nurbs(Arc::new(raised));
    let d = 0.125;
    let (u, v) = (Ivl::new(0.04, 0.043), Ivl::new(0.0, 0.01));
    let def = Def {
        base: &base,
        distance: d,
        place: &Affine::IDENTITY,
        flip: [false, false],
        poles: &[],
    };
    let over = BoxJet::partials::<3, 3>(&def.jet::<4, 5, 4>(u, v));
    let holds = |i: Ivl, x: f64| i.lo - 1e-12 <= x && x <= i.hi + 1e-12;
    for (a, b) in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.5), (1.0, 1.0)] {
        let (pu, pv) = (u.lo + (u.hi - u.lo) * a, v.lo + (v.hi - v.lo) * b);
        let want = closed_form(pu, pv, d);
        for i in 0..=3 {
            for j in 0..=3 - i {
                let (w, o) = (want.get(i, j).unwrap(), over.get(i, j).unwrap());
                for (k, x) in [w.x, w.y, w.z].into_iter().enumerate() {
                    assert!(holds(o[k], x), "({i}, {j}) {k}: {x} not in {:?}", o[k]);
                    if i + j == 1 {
                        assert!(o[k].hi - o[k].lo < 0.1, "({i}, {j}) {k}: {:?}", o[k]);
                    }
                }
            }
        }
    }
    // The fourth partials hold the third's mean slopes across the box.
    let deep = BoxJet::partials::<3, 4>(&def.jet::<5, 6, 5>(u, v));
    let third = |pu, pv, i, j| closed_form(pu, pv, d).get(i, j).unwrap();
    for i in 0..=3 {
        let j = 3 - i;
        let from = third(u.lo, v.lo, i, j);
        let by_u = (third(u.hi, v.lo, i, j) - from) * (1.0 / (u.hi - u.lo));
        let by_v = (third(u.lo, v.hi, i, j) - from) * (1.0 / (v.hi - v.lo));
        for (slope, at) in [(by_u, (i + 1, j)), (by_v, (i, j + 1))] {
            let o = deep.get(at.0, at.1).unwrap();
            for (k, x) in [slope.x, slope.y, slope.z].into_iter().enumerate() {
                let wide = Ivl::new(o[k].lo - 1e-8, o[k].hi + 1e-8);
                assert!(holds(wide, x), "{at:?} {k}: {x} not in {:?}", o[k]);
                assert!(o[k].hi - o[k].lo < 10.0, "{at:?} {k}: {:?}", o[k]);
            }
        }
    }
    let meets = |a: Ivl, b: Ivl| a.lo <= b.hi && b.lo <= a.hi;
    for flip in [[true, false], [false, true], [true, true]] {
        let sign = |f: bool, t: Ivl| if f { -t } else { t };
        let (u, v) = (sign(flip[0], u), sign(flip[1], v));
        let def = Def {
            base: &base,
            distance: d,
            place: &Affine::IDENTITY,
            flip,
            poles: &[],
        };
        let over = BoxJet::partials::<3, 3>(&def.jet::<4, 5, 4>(u, v));
        for (a, b) in [(0.0, 0.0), (0.3, 0.8), (1.0, 1.0)] {
            let (pu, pv) = (u.lo + (u.hi - u.lo) * a, v.lo + (v.hi - v.lo) * b);
            let p = def.eval::<BoxJet<4>, Below>(
                BoxJet::variable(Ivl::from(pu), 0),
                BoxJet::variable(Ivl::from(pv), 1),
                ABOVE,
            );
            let dual = BoxJet::partials::<3, 3>(&[p.x, p.y, p.z]);
            for i in 0..=3 {
                for j in 0..=3 - i {
                    let (w, o) = (dual.get(i, j).unwrap(), over.get(i, j).unwrap());
                    for k in 0..3 {
                        assert!(
                            meets(w[k], o[k]),
                            "{flip:?} ({i}, {j}) {k}: {:?} {:?}",
                            w[k],
                            o[k]
                        );
                    }
                }
            }
        }
    }
}

/// The offset's deep enclosures read `1 / |m~|` by its own series ([`BoxJet::recip_sqrt`]),
/// one composition where the root and its reciprocal took two (PF2467, offset-fit-cert-6).
/// On [`biquadratic`] raised to degrees 3 and 7, over a box the size the fit reads, every
/// deep partial is no wider than the quotient's, and holds the closed form's at points of
/// the box.
#[test]
fn a_nets_offset_normal_takes_one_reciprocal_root() {
    let Surface::Nurbs(n) = biquadratic() else {
        panic!()
    };
    let raised = n.elevate(ParamAxis::U, 1).unwrap();
    let raised = raised.elevate(ParamAxis::V, 5).unwrap();
    let base = Surface::Nurbs(Arc::new(raised));
    let d = 0.125;
    let (u, v) = (Ivl::new(0.04, 0.043), Ivl::new(0.0, 0.01));
    let def = Def {
        base: &base,
        distance: d,
        place: &Affine::IDENTITY,
        flip: [false, false],
        poles: &[],
    };
    let series = BoxJet::partials::<3, 4>(&def.jet::<5, 6, 5>(u, v));
    // The quotient form: the root, then its reciprocal.
    let quotient = {
        let j = net_partials::<5>(&base, u, v, [false, false]).unwrap();
        let b = [0, 1, 2].map(|c| BoxJet::<6>::from_partials(|i, k| j.get(i, k).unwrap()[c]));
        let m = cross(b.map(|x| x.partial::<5>(0)), b.map(|x| x.partial::<5>(1)));
        let len = (m[0].sqr() + m[1].sqr() + m[2].sqr()).sqrt();
        let r = BoxJet::lift(1.0) / len;
        let p =
            [0, 1, 2].map(|c| b[c].to_order::<5>() + BoxJet::lift(d) * (m[c] * r).clip(-1.0, 1.0));
        BoxJet::partials::<3, 4>(&p)
    };
    let holds = |i: Ivl, x: f64| i.lo - 1e-12 <= x && x <= i.hi + 1e-12;
    for i in 0..=4 {
        for j in 0..=4 - i {
            let (s, q) = (series.get(i, j).unwrap(), quotient.get(i, j).unwrap());
            for k in 0..3 {
                let (ws, wq) = (s[k].hi - s[k].lo, q[k].hi - q[k].lo);
                assert!(ws <= wq, "({i}, {j}) {k}: {:?} wider than {:?}", s[k], q[k]);
            }
            if i + j > 3 {
                continue;
            }
            for (a, b) in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.5), (1.0, 1.0)] {
                let (pu, pv) = (u.lo + (u.hi - u.lo) * a, v.lo + (v.hi - v.lo) * b);
                let w = closed_form(pu, pv, d).get(i, j).unwrap();
                for (k, x) in [w.x, w.y, w.z].into_iter().enumerate() {
                    assert!(holds(s[k], x), "({i}, {j}) {k}: {x} not in {:?}", s[k]);
                }
            }
        }
    }
}

/// A closed uniform cubic B-spline through `sides` points of a circle, extruded, in its Bézier
/// pieces: every inner knot is triple, the curve is twice differentiable in fact and its
/// offset once.
fn ring_of_pieces(sides: u32) -> NurbsSurface<3> {
    let on = |j: u32| {
        let a = f64::from(j % sides) * core::f64::consts::TAU / f64::from(sides);
        Vec3::new(
            10.0 * scx_num::fmath::cos(a),
            6.0 * scx_num::fmath::sin(a),
            0.0,
        )
    };
    let mut ring = Vec::new();
    for j in 0..sides {
        let (before, here, after) = (on(j + sides - 1), on(j), on(j + 1));
        ring.push((before + here * 4.0 + after) * (1.0 / 6.0));
        ring.push((here * 2.0 + after) * (1.0 / 3.0));
        ring.push((here + after * 2.0) * (1.0 / 3.0));
    }
    ring.extend(ring.first().copied());
    let mut knots = vec![0.0; 4];
    for i in 1..sides {
        knots.extend([f64::from(i); 3]);
    }
    knots.extend([f64::from(sides); 4]);
    let points = ring
        .iter()
        .flat_map(|p| [[p.x, p.y, 0.0], [p.x, p.y, 5.0]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(ring.len(), 2, points).unwrap(),
        None,
    )
    .unwrap()
}

/// The net of [`ring_of_pieces`]' offset has double knots at the joints it is cut at
/// ([`SurfaceFn::joints`]), so it needs no knots halved towards one, and is within the aim of
/// the definition.
#[test]
fn a_net_is_cut_at_the_joints_of_its_base() {
    let sides = 8_u32;
    let base = ring_of_pieces(sides);
    let over = boxed(0.0, 0.0, f64::from(sides), 1.0);
    let o = try_offset(&Surface::Nurbs(Arc::new(base)), 1.0, over, 1e-5).unwrap();
    assert!(o.proof().is_certified(), "{:?}", o.proof());
    let u = o.net().knots(ParamAxis::U);
    for joint in 1..sides {
        let times = u.iter().filter(|&&k| k == f64::from(joint)).count();
        assert_eq!(times, 2, "the joint {joint}");
    }
    // Halved towards a joint, its spans would be of every size down to the aim's.
    let least = u
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|&h| h > 0.0)
        .fold(f64::INFINITY, f64::min);
    assert!(least >= 1.0 / 16.0, "a span of {least}");
}

/// An extruded cubic profile that bends and then runs straight on, tangent at the joint
/// `u = 1` (a knot of multiplicity 3, its legs in line and of one length), so only once
/// differentiable there: its curvature steps to 0, as at the joint of a ruled continuation.
fn bend_then_straight() -> Surface {
    let profile = [
        [-1.0, 1.5],
        [-0.8, 0.5],
        [0.0, 0.0],
        [1.0, 0.0],
        [2.0, 0.0],
        [3.0, 0.0],
        [4.0, 0.0],
    ];
    let points = profile
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]])
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(profile.len(), 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// Across a joint where the base is only once differentiable, its offset's first partial
/// steps (the normal's derivative takes the base's second partials): the joint is a kink, and
/// the net takes the knot three times, as the pin's `offset_knots` takes it where the normal
/// is only continuous (PF1511). A net once differentiable there closed on the step only by
/// halving its spans towards the joint, down to the aim's size, with partials past any
/// bound of the shape's.
#[test]
fn a_joint_where_the_base_is_once_differentiable_is_a_kink_of_the_net() {
    let base = bend_then_straight();
    let over = boxed(0.0, 0.0, 2.0, 1.0);
    let (joints_u, kinks_u) = joints(&base, ParamAxis::U, over.x_interval()).unwrap();
    assert_eq!(joints_u, vec![1.0]);
    assert_eq!(kinks_u, vec![1.0]);
    let o = try_offset(&base, 0.2, over, 1e-5).unwrap();
    assert!(o.proof().is_certified(), "{:?}", o.proof());
    assert!(o.bound() <= 1e-5);
    let u = o.net().knots(ParamAxis::U);
    assert_eq!(u.iter().filter(|&&k| k == 1.0).count(), 3);
    let least = u
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|&h| h > 0.0)
        .fold(f64::INFINITY, f64::min);
    assert!(least >= 1.0 / 64.0, "a span of {least}");
}

/// The wall of an ellipse of half axes `a` and `b` as its four rational quarters, 36 high, each
/// `quarter` long in its parameter.
fn elliptic_wall(a: f64, b: f64, quarter: f64) -> Surface {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let section = [
        [a, 0.0, 1.0],
        [a, b, h],
        [0.0, b, 1.0],
        [-a, b, h],
        [-a, 0.0, 1.0],
        [-a, -b, h],
        [0.0, -b, 1.0],
        [a, -b, h],
        [a, 0.0, 1.0],
    ];
    let points = section
        .iter()
        .flat_map(|&[x, y, _]| [[x, y, 0.0], [x, y, 36.0]])
        .collect();
    let weights = section.iter().flat_map(|&[_, _, w]| [w, w]).collect();
    let quarters = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let quarters = quarters.map(|k| k * quarter).to_vec();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, quarters).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, points).unwrap(),
            Some(Net::new(9, 2, weights).unwrap()),
        )
        .unwrap(),
    ))
}

/// The arcs of an ellipse meet at its axes with one curvature, their speeds alone turning, so
/// the wall's offset keeps its first partial there (row PF12341): its net, which takes those knots
/// three times, turns by rounding across them and across the seam. Fitted alone it turned by 3e-5
/// rad there, and a ball rolling along it stopped at the ridge. The mean of three equal knots may
/// be a rounding off them: such a knot is one like the others (row PF12559).
#[test]
fn the_offset_of_an_ellipse_does_not_turn_at_its_axes() {
    let off_its_mean = |k: f64| (k + k + k) / 3.0 != k;
    let mut seen = 0;
    for quarter in [0.5, 0.1, 0.7, core::f64::consts::FRAC_PI_2, 24.3] {
        let base = elliptic_wall(17.0, 14.0, quarter);
        let turn = 4.0 * quarter;
        let over = boxed(0.0, 0.0, turn, 1.0);
        let quarters = vec![quarter, 2.0 * quarter, 3.0 * quarter];
        seen += quarters.iter().filter(|&&k| off_its_mean(k)).count();
        let (joints_u, kinks_u) = joints(&base, ParamAxis::U, over.x_interval()).unwrap();
        assert_eq!(joints_u, quarters);
        assert_eq!(kinks_u, quarters);
        let o = try_offset(&base, -1.5, over, 1e-5).unwrap();
        assert!(o.proof().is_certified(), "{:?}", o.proof());
        assert!(o.bound() <= 1e-5);
        let along = |u: f64, v: f64, side: Approach| {
            let jet = o.net().jet::<1>([u, v], [side, Approach::Above]).unwrap();
            let [x, y, z] = jet.get(1, 0).unwrap();
            Vec3::new(x, y, z).normalized().unwrap()
        };
        for v in [0.0, 0.3, 1.0] {
            let meets = quarters.iter().map(|&k| (k, k)).chain([(turn, 0.0)]);
            for (below, above) in meets {
                let (p, q) = (
                    along(below, v, Approach::Below),
                    along(above, v, Approach::Above),
                );
                let turn = p.cross(*q).length();
                assert!(turn <= 1e-12, "{turn:e} at {below} of {quarter}, {v}");
            }
        }
    }
    assert!(seen > 0, "a knot whose mean is off it");
}

/// [`Offset::creased`] says before the fit where its net takes a knot three times: across a line
/// the box holds inside it, not one it stops short of (row PF7687).
#[test]
fn a_kink_inside_the_box_creases_the_offset() {
    let bent = bend_then_straight();
    assert!(Offset::creased(&bent, boxed(0.0, 0.0, 2.0, 1.0)));
    assert!(!Offset::creased(&bent, boxed(0.0, 0.0, 0.9, 1.0)));
}

/// A ruled continuation of a curved net past its side is only once differentiable at the old
/// side, so the offset of the continued net has a kink there (PF1511).
#[test]
fn a_ruled_continuation_is_a_kink_of_the_offset() {
    let profile = [[-1.0, 1.5], [-0.8, 0.5], [0.0, 0.0], [1.0, 0.0]];
    let points = profile
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]])
        .collect();
    let bend = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(profile.len(), 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let ruled = crate::extend::extend_by_distance(
        &bend,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        0.5,
        crate::extend::ContinueAs::Ruled,
    )
    .unwrap();
    let over = ruled.to;
    let (joints_u, kinks_u) =
        joints(&ruled.extended.surface, ParamAxis::U, over.x_interval()).unwrap();
    assert_eq!(joints_u, vec![1.0]);
    assert_eq!(kinks_u, vec![1.0]);
}

/// A box that passes a joint by its rounding, as a face's that ends there does, is not cut at
/// it: the offset was refused, its first knots being a few units apart.
#[test]
fn a_joint_at_an_end_of_the_box_is_not_cut_at() {
    let base = Surface::Nurbs(Arc::new(ring_of_pieces(8)));
    let past = [3.0_f64.next_down().next_down(), 5.0_f64.next_up().next_up()];
    for [from, to] in [[3.0, 5.0], past] {
        let over = boxed(from, 0.0, to, 1.0);
        assert_eq!(
            joints(&base, ParamAxis::U, over.x_interval()).unwrap().0,
            vec![4.0]
        );
        let o = try_offset(&base, 1.0, over, 1e-5).unwrap();
        assert!(o.proof().is_certified(), "{:?}", o.proof());
        assert!(o.bound() <= 1e-5);
    }
}

/// A box on another copy of a closed base is cut at that copy's joints and knots, read on the
/// net's own (PF826): the box a period below the net's own listed none, as the knots it held
/// were those inside the box as given. Across the cut, the place one copy meets the next is a
/// break for the fit's cells.
#[test]
fn a_box_on_another_copy_of_a_closed_base_is_cut_at_its_joints() {
    let base = Surface::Nurbs(Arc::new(
        ring_of_pieces(8).with_period(ParamAxis::U).unwrap(),
    ));
    for turn in [-8.0, 16.0] {
        let over = boxed(3.0 + turn, 0.0, 5.0 + turn, 1.0);
        assert_eq!(
            joints(&base, ParamAxis::U, over.x_interval()).unwrap().0,
            vec![4.0 + turn]
        );
        assert_eq!(
            breaks(&base, ParamAxis::U, over.x_interval()).unwrap(),
            vec![4.0 + turn]
        );
        let o = try_offset(&base, 1.0, over, 1e-5).unwrap();
        assert!(o.proof().is_certified(), "{:?}", o.proof());
        assert!(o.bound() <= 1e-5);
    }
    let across = boxed(6.5, 0.0, 9.5, 1.0);
    assert_eq!(
        joints(&base, ParamAxis::U, across.x_interval()).unwrap().0,
        vec![7.0, 9.0]
    );
    assert_eq!(
        breaks(&base, ParamAxis::U, across.x_interval()).unwrap(),
        vec![7.0, 8.0, 9.0]
    );
}

/// A base continued past an end has a knot there of its degree's multiplicity, with the same
/// polynomial on both sides: no joint, so the net has no knot on the old edge, where the
/// sections with the face's neighbours run. The step of the arc's own inner knot is a joint.
#[test]
fn a_continued_end_of_the_base_is_no_joint() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    // A half cylinder in two quarter arcs, 0 <= v <= 2.
    let arc = [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], w),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], w),
        ([-1.0, 0.0], 1.0),
    ];
    let points = arc
        .iter()
        .flat_map(|&([x, y], _)| [[x, y, 0.0], [x, y, 2.0]])
        .collect();
    let weights = arc.iter().flat_map(|&(_, w)| [w, w]).collect();
    let base = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        Some(Net::new(5, 2, weights).unwrap()),
    )
    .unwrap();
    let over = Extent2d::from_bounds(-0.5, -0.5, 2.5, 2.5).unwrap();
    let wide = crate::extend::extend(&Surface::Nurbs(std::sync::Arc::new(base)), over)
        .unwrap()
        .surface;
    let Surface::Nurbs(n) = &wide else {
        panic!("a net is continued as a net");
    };
    assert_eq!(n.knot_vector(ParamAxis::V).multiplicity(2.0), 1);
    assert_eq!(n.knot_vector(ParamAxis::U).multiplicity(2.0), 2);
    assert_eq!(
        joints(&wide, ParamAxis::U, over.x_interval()).unwrap().0,
        vec![1.0]
    );
    assert_eq!(
        joints(&wide, ParamAxis::V, over.y_interval()).unwrap().0,
        Vec::<f64>::new()
    );
}

/// A closed extruded ring of four cubic arcs, each joint and the cut smooth (its two legs in
/// line and of one length).
fn ring() -> Surface {
    let k = 0.55;
    let corner = [
        ([2.0, 0.0], [0.0, 1.0]),
        ([0.0, 2.0], [-1.0, 0.0]),
        ([-2.0, 0.0], [0.0, -1.0]),
        ([0.0, -2.0], [1.0, 0.0]),
    ];
    let mut row: Vec<[f64; 2]> = vec![corner[0].0];
    for i in 0..4 {
        let ((p, t), (q, s)) = (corner[i], corner[(i + 1) % 4]);
        let leg = 2.0 * k;
        row.push([p[0] + leg * t[0], p[1] + leg * t[1]]);
        row.push([q[0] - leg * s[0], q[1] - leg * s[1]]);
        row.push(q);
    }
    let mut knots = vec![0.0; 4];
    for j in 1..4 {
        knots.extend([f64::from(j); 3]);
    }
    knots.extend([4.0; 4]);
    let points = row
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(13, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

fn from_net(base: &Surface, d: f64, net: &NurbsSurface<3>, stated: f64) -> Offset {
    let mut budget = Budget::new(50_000_000);
    let d = Length::from_mm(d);
    Offset::from_net(
        base.clone(),
        d,
        net.clone(),
        stated,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
}

/// A fitted net given back with its definition is the same offset, its bound the one stated,
/// and closes where its base closes smoothly: the points and the normals on the two sides of
/// the cut are one.
#[test]
fn an_offset_of_a_ring_from_its_net_closes_smoothly() {
    let over = boxed(0.0, 0.0, 4.0, 1.0);
    let fitted = try_offset(&ring(), -0.25, over, AIM).unwrap();
    assert!(fitted.domain().u.period().is_none());
    let o = from_net(&ring(), -0.25, fitted.net(), AIM);
    assert_eq!(o.proof(), OffsetProof::Certified);
    assert_eq!((o.bound(), o.net()), (AIM, fitted.net()));
    let d = o.domain();
    assert_eq!((d.u.period(), d.v.period()), (Some(4.0), None));
    let (p, q) = (
        Procedural::new(o).unwrap(),
        Procedural::new(fitted).unwrap(),
    );
    for uv in grid(boxed(0.0, 0.0, 3.9, 1.0), 13) {
        assert_eq!(p.point(uv), q.point(uv));
        let on = Point2::new(uv.x + 4.0, uv.y);
        assert!(p.point(on).distance(p.point(uv)) <= 1e-13);
    }
    for v in [0.0, 0.4, 1.0] {
        let side = |s| p.normal(Point2::new(4.0, v), [s, Approach::Above]).unwrap();
        let turn = side(Approach::Above).as_vec() - side(Approach::Below).as_vec();
        assert!(turn.length() <= 1e-14, "{turn:?}");
    }
}

/// A net stated nearer than it can be proved, with no point shown past the statement, keeps the
/// proof's own bound and says so; one surely farther is refused; a bound below zero is.
#[test]
fn a_net_is_held_to_what_is_stated_of_it() {
    let s = Surface::Plane(Plane::new(world()));
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let net = offset(&s, 0.5, over).net().clone();
    let exact = from_net(&s, 0.5, &net, 0.0);
    // the certificate's rounding alone: the net of a plane's offset is it
    assert!(exact.bound() > 0.0 && exact.bound() < 1e-13);
    assert!(!exact.proof().is_certified());
    let mut budget = Budget::new(1_000_000);
    let mut refused = |d: f64, stated| {
        let d = Length::from_mm(d);
        let stop = Stop::new();
        Offset::from_net(s.clone(), d, net.clone(), stated, &mut budget, &stop).unwrap_err()
    };
    let e = refused(0.51, 1e-3);
    assert!(matches!(e, ProceduralError::NotAsStated { stated: 1e-3, bound } if bound >= 0.01));
    assert_eq!(e.kind(), ErrorKind::Refused);
    assert_eq!(refused(0.5, -1.0), ProceduralError::NotFinite);
}

/// The box of the normal's direction holds the direction of the jet's own normal, at points of
/// boxes over a spline ring, a cylinder and a torus, reversed either way and both, and placed by
/// a map that is no similarity and one that mirrors.
#[test]
fn the_normals_direction_is_the_bases() {
    let fr = || tilted();
    let mm = Length::from_mm;
    let cylinder = Surface::Cylinder(Cylinder::new(fr(), mm(2.0), Sense::Forward).unwrap());
    let torus = Surface::Torus(Torus::new(fr(), mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let shear = Affine::from_axes(
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(0.5, 1.0, 0.0),
        Vec3::new(0.0, 0.25, -3.0),
        Point3::new(1.0, -2.0, 0.5),
    );
    for (base, d, over) in [
        (ring(), -0.25, boxed(0.0, 0.0, 4.0, 1.0)),
        (cylinder, 0.5, boxed(0.1, 0.0, 0.9, 1.0)),
        (torus, 0.5, boxed(0.1, 0.3, 0.2, 0.6)),
    ] {
        let p = offset(&base, d, over);
        let (ru, _) = p.reversed(ParamAxis::U);
        let (rv, _) = p.reversed(ParamAxis::V);
        let (both, _) = ru.reversed(ParamAxis::V);
        let (placed, _) = rv.transformed(&shear).unwrap();
        for q in [p, ru, rv, both, placed] {
            let Definition::Offset(o) = q.definition() else {
                panic!("not an offset");
            };
            let (lo, hi) = (o.over().min(), o.over().max());
            let w = (hi - lo) * 0.125;
            for c in grid(
                Extent2d::from_bounds(lo.x, lo.y, hi.x - w.x, hi.y - w.y).unwrap(),
                4,
            ) {
                let cell = Extent2d::from_bounds(c.x, c.y, c.x + w.x, c.y + w.y).unwrap();
                let n = o.normal_direction_over(cell).unwrap();
                for uv in grid(cell, 2) {
                    // the jet's unit normal times the middle's length lies in the cone of the box
                    let m = o
                        .normal_direction_over(boxed(uv.x, uv.y, uv.x, uv.y))
                        .unwrap();
                    let mid = Vec3::new(m.x.mid(), m.y.mid(), m.z.mid());
                    let got = q.normal(uv, ABOVE).unwrap().as_vec();
                    assert!(
                        (mid.normalized().unwrap().as_vec() - got).length() < 1e-9,
                        "{uv:?}"
                    );
                    let in_box = |x: f64, i: Ivl| i.lo - 1e-12 <= x && x <= i.hi + 1e-12;
                    assert!(in_box(mid.x, n.x) && in_box(mid.y, n.y) && in_box(mid.z, n.z));
                }
            }
        }
    }
}

/// No direction is given past the box the fold check covers, by however little, nor where that
/// check left a fold undecided.
#[test]
fn the_normals_direction_is_only_where_no_fold_is_proved() {
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let mut o = try_offset(&biquadratic(), 0.125, over, AIM).unwrap();
    assert!(o.normal_direction_over(over).is_some());
    for past in [
        boxed(0.0, 0.0, 1.0_f64.next_up(), 1.0),
        boxed(0.0, 0.0_f64.next_down(), 1.0, 1.0),
    ] {
        assert!(o.normal_direction_over(past).is_none());
    }
    let unproven = |fold| OffsetProof::Unproven {
        ended: Ended::Floor,
        fold,
    };
    o.proof = unproven(Fold::Clear);
    assert!(o.normal_direction_over(over).is_some());
    let at = Point2::new(0.5, 0.5);
    o.proof = unproven(Fold::Undecided { at });
    assert!(o.normal_direction_over(over).is_none());
}

/// `(x, v, x^2)`, `x = 2 u - 1/2`: a parabola's cylinder over the unit square, its least radius
/// of curvature 1/2 at `u = 1/4`, and its offsets by 1 one way folding about there.
fn valley() -> Surface {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = [(-0.5, 0.25), (0.5, -0.75), (1.5, 2.25)]
        .into_iter()
        .flat_map(|(x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(3, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The direction `o` gives over a small box about each of a grid of points of `over`, against
/// the normal of its own partials: how many boxes got one and how many none. No answer may hold
/// only directions against the normal, and none is given where the normal runs against the
/// base's (the offset is past its fold).
fn directions(o: &Offset, over: Extent2d) -> (usize, usize) {
    let (mut some, mut none) = (0, 0);
    let (lo, w) = (over.min(), (over.max() - over.min()) * (1.0 / 1024.0));
    for c in grid(over, 16) {
        let (x, y) = (c.x.min(lo.x + 1023.0 * w.x), c.y.min(lo.y + 1023.0 * w.y));
        let cell = boxed(x, y, x + w.x, y + w.y);
        let Some(n) = o.normal_direction_over(cell) else {
            none += 1;
            continue;
        };
        some += 1;
        let j = o.jet::<1>(cell.mid(), ABOVE);
        let m = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap());
        let along = n.x * Ivl::from(m.x) + n.y * Ivl::from(m.y) + n.z * Ivl::from(m.z);
        assert!(along.lo > 0.0, "{cell:?}: {n:?} against {m:?}");
    }
    (some, none)
}

/// Row PF7328: an offset cleared over a part of its net's box ([`Offset::regular_on`]) folds
/// past it, and its normal runs against the base's there. No direction is given on that side, nor
/// over a box reaching it from the cleared part; past the cleared part, short of the fold, it is
/// read piece by piece. Reversed and mirrored alike, and for an offset of such an offset.
#[test]
fn no_direction_is_given_where_an_offset_folds_past_its_face() {
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    let face = boxed(0.75, 0.0, 1.0, 1.0);
    let made = |base: &Surface, d: f64| {
        Offset::regular_on(
            base.clone(),
            Length::from_mm(d),
            whole,
            (face, &WholeBox),
            (0.25, Proofs::Sample),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let o = made(&valley(), 1.0);
    assert_eq!((o.proof().fold(), o.regular()), (Fold::Clear, face));
    // at u = 1/4 the parabola's bottom: S_u = -2 X, S_v = Y, the normal -Z, the base's +2 Z
    let bottom = Point2::new(0.25, 0.5);
    let j = o.jet::<1>(bottom, ABOVE);
    let m = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap());
    assert!((m - Vec3::new(0.0, 0.0, -2.0)).length() < 1e-9, "{m:?}");
    assert!(
        o.normal_direction_over(boxed(0.25, 0.5, 0.25, 0.5))
            .is_none()
    );
    assert!(
        o.normal_direction_over(boxed(0.24, 0.1, 0.26, 0.9))
            .is_none()
    );
    assert!(o.normal_direction_over(whole).is_none());
    // the radius is (1 + 4 x^2)^(3/2) / 2, 1 at x = 0.3832: the fold is at u = 0.4416
    assert!(o.normal_direction_over(boxed(0.4, 0.0, 0.8, 1.0)).is_none());
    assert!(
        o.normal_direction_over(boxed(0.5, 0.0, 0.51, 1.0))
            .is_some()
    );
    assert!(o.normal_direction_over(face).is_some());
    let mirror = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
        Point3::new(0.0, 0.0, 0.0),
    );
    let placed = o.transformed(&mirror).unwrap();
    let nested = made(
        &Surface::Procedural(Arc::new(Procedural::new(o.clone()).unwrap())),
        0.125,
    );
    for q in [
        o.reversed(ParamAxis::U),
        o.reversed(ParamAxis::V),
        placed.reversed(ParamAxis::U),
        placed,
        nested,
        o,
    ] {
        let (some, none) = directions(&q, q.over());
        assert!(some > 0 && none > 0, "{some} {none}");
        assert_eq!(directions(&q, q.regular()).1, 0);
    }
}

/// `(x, v, z)`, `x = u - 1/2`: the parabola `z = x^2` before the knot `u = 1/2` and the plane
/// `z = 0` after it. One tangent plane at the knot, two curvatures.
fn half_valley() -> Surface {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = [(-0.5, 0.25), (-0.25, 0.0), (0.25, 0.0), (0.5, 0.0)]
        .into_iter()
        .flat_map(|(x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Row PF7328: a piece one unit wide has no double inside it, so its middle rounds to an end.
/// Where that end is a knot the curvature steps at, the middle's own value is the next
/// piece's: moved by 1, the parabola's side of the knot folds and the plane's does not. The
/// piece is judged by its own side.
#[test]
fn a_piece_is_not_cleared_by_the_far_side_of_a_knot() {
    let base = half_valley();
    let (a, z) = (0.5_f64.next_down(), 0.5_f64.next_up());
    assert_eq!(a + (0.5 - a) / 2.0, 0.5);
    let clear = |u0, u1, v0, v1| piece_shape(&base, &[], 1.0, [u0, u1, v0, v1]).1;
    assert!(!clear(a, 0.5, 0.5, 0.5));
    assert!(!clear(a, 0.5, 0.0, 1.0));
    assert!(clear(0.5, z, 0.5, 0.5));
    assert!(clear(0.5, z, 0.0, 1.0));
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    let made = |base: &Surface, d: f64| {
        Offset::regular_on(
            base.clone(),
            Length::from_mm(d),
            whole,
            (boxed(0.75, 0.0, 1.0, 1.0), &WholeBox),
            (0.25, Proofs::Sample),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let o = made(&base, 1.0);
    let nested = made(
        &Surface::Procedural(Arc::new(Procedural::new(o.clone()).unwrap())),
        0.125,
    );
    // the nested one is read over narrow boxes: an offset base's own formula has no finite
    // enclosure over the sheet's whole width
    let near = 1.0 / 1024.0;
    for (q, wide) in [(o, 0.5), (nested, near)] {
        for v1 in [0.5, 0.5 + wide] {
            for (u0, u1) in [
                (a, 0.5),
                (a, z),
                (0.5 - near, 0.5),
                (a, 0.5 + near),
                (0.5, 0.5),
            ] {
                let n = q.normal_direction_over(boxed(u0, 0.5, u1, v1));
                assert!(n.is_none(), "{u0} {u1} {v1}: {n:?}");
            }
            // the plane's side, from the knot on
            for (u0, u1) in [(0.5, z), (0.5, 0.5 + near), (z, z)] {
                let n = q.normal_direction_over(boxed(u0, 0.5, u1, v1));
                assert!(n.is_some(), "{} {u0} {u1} {v1}", q.distance);
            }
        }
    }
}

/// Row PF7328: the fold check over a box that ends on a knot looked at one side of it. A box of
/// no width on that border holds both sides' normals, so it is asked the other side too, whichever
/// side was checked. One with width on the checked side keeps its direction, and so does one of no
/// width where the net's own box ends.
#[test]
fn a_checked_box_s_border_on_a_knot_does_not_speak_for_the_far_side() {
    // the plane before the knot, the parabola `z = x^2` after it
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = [(-0.5, 0.0), (-0.25, 0.0), (0.25, 0.0), (0.5, 0.25)]
        .into_iter()
        .flat_map(|(x, z)| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap();
    let flat_first = Surface::Nurbs(Arc::new(n));
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    for (base, flat, end) in [
        (flat_first, (0.0, 0.5), 0.0),
        (half_valley(), (0.5, 1.0), 1.0),
    ] {
        let o = Offset::regular_on(
            base,
            Length::from_mm(1.0),
            whole,
            (boxed(flat.0, 0.0, flat.1, 1.0), &WholeBox),
            (0.25, Proofs::Sample),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(o.proof().fold(), Fold::Clear);
        for q in [o.reversed(ParamAxis::U), o] {
            let at = |u: f64| if q.flip()[0] { -u } else { u };
            let dir = |a: f64, b: f64, v0, v1| {
                let (a, b) = (at(a).min(at(b)), at(a).max(at(b)));
                q.normal_direction_over(boxed(a, v0, b, v1))
            };
            for (v0, v1) in [(0.5, 0.5), (0.25, 0.75), (0.0, 1.0)] {
                assert!(dir(0.5, 0.5, v0, v1).is_none(), "{flat:?} {v0} {v1}");
                assert!(dir(flat.0, flat.1, v0, v1).is_some(), "{flat:?} {v0} {v1}");
                let near = 0.5 + (end - 0.5) / 1024.0;
                assert!(dir(0.5, near, v0, v1).is_some(), "{flat:?} {v0} {v1}");
                assert!(dir(near, near, v0, v1).is_some(), "{flat:?} {v0} {v1}");
                assert!(dir(end, end, v0, v1).is_some(), "{flat:?} {v0} {v1}");
            }
        }
    }
}

/// Row PF7328: an offset cleared over a face's region alone gives no direction where it folds
/// off the face, though that lies in the box the check was asked over ([`Offset::on_region`]).
#[test]
fn no_direction_is_given_where_an_offset_folds_off_its_region() {
    let whole = boxed(0.0, 0.0, 10.0, 10.0);
    let o = Offset::regular_on(
        dipped_patch(),
        Length::from_mm(-3.0),
        whole,
        (whole, &Triangle),
        (AIM, Proofs::Prove),
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(o.on_region() && o.regular() == whole);
    assert!(o.normal_direction_over(whole).is_none());
    let (some, none) = directions(&o, whole);
    assert!(some > 0 && none > 0, "{some} {none}");
    // on the face, clear of its slanted side, every box has one
    assert_eq!(directions(&o, boxed(0.0, 0.0, 4.5, 4.5)).1, 0);
}

/// The net of `o`, fitted closed across its seam, with its second row moved by 1e-5 (within
/// [`AIM`]): a net whose two ends meet at an angle at the cut, as one recorded before the fit
/// closed its seams.
fn kinked(o: &Offset) -> NurbsSurface<3> {
    let n = o.net();
    let cols = n.points().ncols();
    let mut points: Vec<[f64; 3]> = n.points().points().to_vec();
    for p in points.iter_mut().skip(cols).take(cols) {
        p[0] += 1e-5;
    }
    n.with_points(Net::new(n.points().nrows(), cols, points).unwrap())
        .unwrap()
}

/// A closed chamfer's support on the offset of an extruded ring whose net meets itself at an
/// angle at the cut: the Hermite net of the exact section, proved within the offset's own
/// bound, closes exactly by the period (its end rows the same to the bit) and smoothly (one
/// tangent on both sides of the cut), and is the offset at the same parameters.
#[test]
fn a_closed_chamfers_support_closes_by_the_period() {
    let over = boxed(0.0, 0.0, 4.0, 1.0);
    let fitted = kinked(&try_offset(&ring(), -0.25, over, AIM).unwrap());
    let o = from_net(&ring(), -0.25, &fitted, AIM);
    // the net's ends meet at an angle: the pin's reason to swap
    let net = Surface::Nurbs(Arc::new(fitted.clone()));
    let side = [Approach::Above; 2];
    let ends = |v: f64| {
        let a = net.normal(Point2::new(0.0, v), side).unwrap().as_vec();
        let b = net.normal(Point2::new(4.0, v), side).unwrap().as_vec();
        (a - b).length()
    };
    assert!(ends(0.5) > 1e-9, "{}", ends(0.5));
    let mut budget = Budget::new(50_000_000);
    let (s, bound) = o
        .closed_chamfer_support(1e-6, &mut budget, &Stop::new())
        .unwrap()
        .expect("a support");
    assert!(bound <= o.bound(), "{bound}");
    assert_eq!(s.domain(), over);
    assert!(scx_nurbs_surface::closure::ends_within(
        &s,
        ParamAxis::U,
        0.0
    ));
    let sup = Surface::Nurbs(Arc::new(s));
    let p = Procedural::new(o).unwrap();
    for v in [0.0, 0.3, 1.0] {
        let (a, b) = (Point2::new(0.0, v), Point2::new(4.0, v));
        assert_eq!(sup.point(a), sup.point(b));
        let du = |uv, s| sup.jet::<1>(uv, [s, Approach::Above]).get(1, 0).unwrap();
        let turn = du(a, Approach::Above) - du(b, Approach::Below);
        assert!(
            turn.length() <= 1e-12 * du(a, Approach::Above).length(),
            "{turn:?}"
        );
    }
    for uv in grid(over, 16) {
        let gap = sup.point(uv).distance(p.point(uv));
        assert!(gap <= bound + 1e-12, "{uv:?}: {gap}");
    }
}

/// The pin keeps the offset as the support where its section has a real corner at the cut,
/// and where the base is no extrusion.
#[test]
fn a_closed_chamfers_support_is_only_where_the_pin_makes_one() {
    let over = boxed(0.0, 0.0, 4.0, 1.0);
    let support = |base: &Surface, tolerance: f64| {
        let fitted = kinked(&try_offset(base, -0.25, over, AIM).unwrap());
        let o = from_net(base, -0.25, &fitted, AIM);
        let mut budget = Budget::new(50_000_000);
        o.closed_chamfer_support(tolerance, &mut budget, &Stop::new())
            .unwrap()
    };
    assert!(support(&ring(), 1e-6).is_some());
    // the pin's test of the ends is the lesser of the tolerance and a station's rounding: a
    // loose tolerance does not keep the kink
    assert!(support(&ring(), 1.0).is_some());
    // the first leg turned off the last: a corner at the cut
    let Surface::Nurbs(n) = ring() else {
        unreachable!()
    };
    let mut points: Vec<[f64; 3]> = n.points().rows().flatten().copied().collect();
    for j in [2, 3] {
        points[j][0] += 0.3;
    }
    let cornered = n.with_points(Net::new(13, 2, points).unwrap()).unwrap();
    assert_eq!(
        cornered.clone().opened([true, true]).period(ParamAxis::U),
        None
    );
    assert!(support(&Surface::Nurbs(Arc::new(cornered)), 1e-6).is_none());
    // a cylinder is no NURBS extrusion's
    let cylinder =
        Surface::Cylinder(Cylinder::new(world(), Length::from_mm(2.0), Sense::Forward).unwrap());
    let o = try_offset(&cylinder, 0.5, boxed(0.0, 0.0, 1.0, 1.0), AIM).unwrap();
    let mut budget = Budget::new(1_000);
    assert!(
        o.closed_chamfer_support(1e-6, &mut budget, &Stop::new())
            .unwrap()
            .is_none()
    );
}

/// A rational net from Cartesian points and weights, rows along `u`.
fn rational(du: usize, dv: usize, rows: &[&[([f64; 3], f64)]]) -> Surface {
    let k = |d: usize| {
        let mut t = vec![0.0; d + 1];
        t.extend(vec![1.0; d + 1]);
        KnotVector::new(d, t).unwrap()
    };
    let (r, c) = (rows.len(), rows[0].len());
    let pts = rows
        .iter()
        .flat_map(|row| row.iter().map(|&(p, _)| p))
        .collect();
    let ws = rows
        .iter()
        .flat_map(|row| row.iter().map(|&(_, w)| w))
        .collect();
    let n = NurbsSurface::new(
        k(du),
        k(dv),
        Net::new(r, c, pts).unwrap(),
        Some(Net::new(r, c, ws).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The pin's smooth order-1 polar cap (`sheets.rs`,
/// `smooth_order1_pole_patch_is_certified_and_offset`): a rational biquadratic whose `v = 0`
/// side is one point, its leaving directions in one plane, the tight corner of an r = 2,
/// R = 5 box. Its offsets within the least radius of curvature (about 1.3406) are certified
/// both ways, also turned and moved far from the origin; past it inward it folds, at a
/// witness whose radius of curvature is under the move.
#[test]
fn a_smooth_pole_offsets_both_ways_and_folds_past_its_radius() {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let rows: [&[([f64; 3], f64)]; 3] = [
        &[
            ([5.0, 5.0, 0.0], 1.0),
            ([0.0, 2.0, 0.0], c),
            ([0.0, 2.0, 5.0], 1.0),
        ],
        &[
            ([5.0, 5.0, 0.0], c),
            ([0.0, 0.0, 0.0], c * c),
            ([0.0, 0.0, 5.0], c),
        ],
        &[
            ([5.0, 5.0, 0.0], 1.0),
            ([2.0, 0.0, 0.0], c),
            ([2.0, 0.0, 5.0], 1.0),
        ],
    ];
    let s = rational(2, 2, &rows);
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    for d in [-1.3, -1.0, -0.5, 0.5, 1.0, 5.0] {
        let o = try_offset(&s, d, over, AIM).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        assert_eq!(o.proof(), OffsetProof::Certified, "{d}");
        assert!(o.bound() <= AIM, "{d}: {}", o.bound());
    }
    let e = try_offset(&s, -1.5, over, AIM).unwrap_err();
    let ProceduralError::SelfIntersecting { radius, .. } = e else {
        panic!("{e:?}");
    };
    // A witness of the fold: a radius of curvature between the least (about 1.3406) and the
    // move (the pin names its own largest certified distance, between 1.3 and 1.4).
    assert!(1.34 < radius && radius < 1.5, "{radius}");
    // Turned 0.9 rad about (1, 2, 3) and moved to (120, -85, 40).
    let a = Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 3.0), 0.9).unwrap();
    let a = Affine::translation(Vec3::new(120.0, -85.0, 40.0)) * a;
    let moved: Vec<Vec<([f64; 3], f64)>> = rows
        .iter()
        .map(|row| {
            row.iter()
                .map(|&(p, w)| {
                    let q = a.apply(Point3::new(p[0], p[1], p[2]));
                    ([q.x, q.y, q.z], w)
                })
                .collect()
        })
        .collect();
    let moved: Vec<&[([f64; 3], f64)]> = moved.iter().map(Vec::as_slice).collect();
    let s = rational(2, 2, &moved);
    for d in [-1.0, 1.0] {
        let o = try_offset(&s, d, over, AIM).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        assert_eq!(o.proof(), OffsetProof::Certified, "turned {d}");
    }
}

/// The limit of the normals is a pole's on its own side alone, not elsewhere in its last span nor on the
/// sides that end at it (row `PF9136`); an offset has its base's, whichever way it runs.
#[test]
fn a_poles_normal_is_read_on_its_own_side() {
    let rows: [&[([f64; 3], f64)]; 3] = [
        &[
            ([1.0, 0.0, -0.4], 1.0),
            ([0.5, 0.0, 0.0], 1.0),
            ([0.0; 3], 1.0),
        ],
        &[
            ([1.0, 1.0, -0.4], 1.0),
            ([0.5, 0.5, 0.0], 1.0),
            ([0.0; 3], 1.0),
        ],
        &[
            ([0.0, 1.0, -0.4], 1.0),
            ([0.0, 0.5, 0.0], 1.0),
            ([0.0; 3], 1.0),
        ],
    ];
    let s = rational(2, 2, &rows);
    let o = try_offset(&s, 0.1, boxed(0.0, 0.0, 1.0, 1.0), 1e-3).unwrap();
    let o = Surface::Procedural(Arc::new(Procedural::new(o).unwrap()));
    for (what, s) in [("net", &s), ("offset", &o)] {
        let at = |u, v| s.pole_normal(Point2::new(u, v)).unwrap();
        for u in [0.0, 0.3, 1.0] {
            let n = at(u, 1.0).unwrap_or_else(|| panic!("{what} {u}")).as_vec();
            assert!(n.x.abs().max(n.y.abs()) < 1e-12, "{what} {u}: {n:?}");
            assert!(at(u, 0.75).is_none(), "{what} {u}");
            assert!(at(u, 0.999).is_none(), "{what} {u}");
        }
        for side in Boundary::ALL {
            let pole = s.is_smooth_pole(side).unwrap();
            assert_eq!(pole, side == Boundary::VMax, "{what} {side:?}");
        }
    }
}

/// The pin's `sharp_cone_pole_is_not_falsely_certified`: a cone's apex, whose leaving
/// directions span a cone, not a plane, has no factored normal, so neither offset is made
/// (the pin: not certified outward, folding inward).
#[test]
fn a_sharp_pole_is_not_offset() {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let rows: [&[([f64; 3], f64)]; 3] = [
        &[([0.0, 0.0, 0.0], 1.0), ([2.0, 0.0, 2.0], 1.0)],
        &[([0.0, 0.0, 0.0], c), ([2.0, 2.0, 2.0], c)],
        &[([0.0, 0.0, 0.0], 1.0), ([0.0, 2.0, 2.0], 1.0)],
    ];
    let cone = rational(2, 1, &rows);
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    for d in [0.5, -0.5] {
        let e = try_offset(&cone, d, over, AIM).unwrap_err();
        assert!(matches!(e, ProceduralError::NoNormal { .. }), "{d}: {e:?}");
    }
}

/// `extrusion_axis` reads the rulings by `NurbsSurface::ruling_pairs`: a cubic section swept
/// along either parameter gives that section's axis; a net linear both ways, a rational one
/// and one whose rulings are not one vector give none.
#[test]
fn an_extrusion_s_section_axis_is_read_from_its_rulings() {
    let section = [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 2.0, 0.0),
        Vec3::new(3.0, 2.0, 0.0),
        Vec3::new(4.0, 0.0, 0.0),
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let sweep = Vec3::new(0.0, 0.0, 5.0);
    for sec in [ParamAxis::U, ParamAxis::V] {
        let n = extruded(&section, sweep, knots.clone(), (0.0, 1.0), sec).unwrap();
        assert_eq!(extrusion_axis(&n), Some(sec));
    }
    // linear both ways: a bilinear patch
    let flat = extruded(
        &section[..2],
        sweep,
        vec![0.0, 0.0, 1.0, 1.0],
        (0.0, 1.0),
        ParamAxis::U,
    );
    assert!(flat.is_err() || flat.is_ok_and(|n| extrusion_axis(&n).is_none()));
    // rulings that are not one vector
    let n = extruded(&section, sweep, knots.clone(), (0.0, 1.0), ParamAxis::U).unwrap();
    let mut pts: Vec<[f64; 3]> = n.points().points().to_vec();
    if let Some(p) = pts.last_mut() {
        p[2] += 1e-3;
    }
    let skewed = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        Net::new(n.points().nrows(), n.points().ncols(), pts).unwrap(),
        None,
    )
    .unwrap();
    assert_eq!(extrusion_axis(&skewed), None);
}

// ------------------------------------------------- PF1728: the base's partials in D1

/// A screw sweep: the line `(5, 0, 0)..(6, 0, 1)` turned 2.5 times about `z` at pitch 2, so
/// the turn crosses several of the screw's spans.
fn screw_sweep() -> Surface {
    use crate::{Screw, Sweep};
    use scx_curve::{Curve, Line};
    use scx_num::units::Resolution;
    let line =
        Curve::Line(Line::through(Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 1.0)).unwrap());
    let turn = Extent1d::new(0.0, 2.5 * core::f64::consts::TAU).unwrap();
    let screw = Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        2.0,
        turn,
        None,
        Resolution::DEFAULT,
    )
    .unwrap();
    let sweep = Sweep::new(&line, Extent1d::new(0.0, 1.0).unwrap(), screw).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

/// A revolution about `z` of a polynomial cubic generator of four spans.
fn spans_revolution() -> Surface {
    use crate::Revolution;
    use scx_curve::Curve;
    use scx_nurbs::NurbsCurve;
    let k = KnotVector::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
    )
    .unwrap();
    let pts = vec![
        [2.0, 0.0, 0.0],
        [2.6, 0.0, 0.4],
        [3.1, 0.0, 1.1],
        [2.4, 0.0, 1.9],
        [2.9, 0.0, 2.6],
        [2.2, 0.0, 3.4],
        [2.5, 0.0, 4.0],
    ];
    let g = Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()));
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn base_point(base: &Surface, u: f64, v: f64) -> Vec3 {
    base_eval::<f64, Below>(base, u, v, ABOVE).to_vec()
}

/// `(S_u, S_v)` by central differences of the base's points.
fn base_partials(base: &Surface, u: f64, v: f64) -> (Vec3, Vec3) {
    let h = 1e-6;
    let su = (base_point(base, u + h, v) - base_point(base, u - h, v)) / (2.0 * h);
    let sv = (base_point(base, u, v + h) - base_point(base, u, v - h)) / (2.0 * h);
    (su, sv)
}

/// The base read in `D1<f64>` carries its partials: a screw sweep's `S_u` (the turn read
/// through the screw's `atan` reparameterisation) and a multi-span revolution's, against
/// central differences. Before PF1728 the screw's `S_u` was zero.
#[test]
fn a_base_read_in_d1_keeps_its_partials() {
    for (base, over) in [
        (screw_sweep(), boxed(0.1, 0.05, 15.6, 0.95)),
        (spans_revolution(), boxed(0.1, 0.05, 6.1, 0.95)),
    ] {
        for uv in grid(over, 6) {
            let b = base_eval::<D1<f64>, Below>(&base, D1::u(uv.x), D1::v(uv.y), ABOVE);
            let (su, sv) = base_partials(&base, uv.x, uv.y);
            let du = Vec3::new(b.x.du, b.y.du, b.z.du);
            let dv = Vec3::new(b.x.dv, b.y.dv, b.z.dv);
            assert!(
                (du - su).length() <= 1e-6 * (1.0 + su.length()),
                "{uv:?}: {du:?} {su:?}"
            );
            assert!(
                (dv - sv).length() <= 1e-6 * (1.0 + sv.length()),
                "{uv:?}: {dv:?} {sv:?}"
            );
        }
    }
}

/// The base read in `D1<Ivl>` over a box crossing several spans of the screw and of the
/// generator encloses the partials at every sampled point of the box. Before PF1728 the
/// screw's `S_u` and the revolution's `S_v` over such boxes were zero (a hull of control
/// points, or the turn's ends lifted, carry no partials).
#[test]
fn a_base_read_in_d1_over_a_box_encloses_its_partials() {
    for (base, over) in [
        (screw_sweep(), boxed(0.5, 0.1, 9.0, 0.9)),
        (spans_revolution(), boxed(0.4, 0.1, 1.9, 0.9)),
    ] {
        let (lo, hi) = (over.min(), over.max());
        let b = base_eval::<D1<Ivl>, Below>(
            &base,
            D1::u(Ivl::new(lo.x, hi.x)),
            D1::v(Ivl::new(lo.y, hi.y)),
            ABOVE,
        );
        let du = [b.x.du, b.y.du, b.z.du];
        let dv = [b.x.dv, b.y.dv, b.z.dv];
        for uv in grid(over, 8) {
            let (su, sv) = base_partials(&base, uv.x, uv.y);
            for (i, x) in du
                .iter()
                .zip([su.x, su.y, su.z])
                .chain(dv.iter().zip([sv.x, sv.y, sv.z]))
            {
                // the central difference is within 1e-6 of the partial
                assert!(i.lo - 1e-6 <= x && x <= i.hi + 1e-6, "{uv:?}: {i:?} {x}");
            }
        }
    }
}

/// The offset's points are the closed form `B + d N`, `N` the unit `S_u x S_v` from central
/// differences, for a screw sweep and a multi-span revolution; a box's enclosure holds
/// the points of the box.
#[test]
fn offsets_of_a_screw_sweep_and_a_spans_revolution_are_b_plus_d_n() {
    for (base, over) in [
        (screw_sweep(), boxed(0.0, 0.0, 7.0, 1.0)),
        (spans_revolution(), boxed(0.0, 0.0, 3.0, 1.0)),
    ] {
        let d = 0.25;
        // The net's aim is loose: the points read here are the definition's, not the net's.
        let p = Procedural::new(try_offset(&base, d, over, 1e-2).unwrap()).unwrap();
        let inner = boxed(0.05, 0.05, over.max().x - 0.05, 0.95);
        for uv in grid(inner, 9) {
            let (su, sv) = base_partials(&base, uv.x, uv.y);
            let n = su.cross(sv).normalized().unwrap();
            let want = Point3::ORIGIN + (base_point(&base, uv.x, uv.y) + n * d);
            let got = p.point(uv);
            assert!(got.distance(want) <= 1e-7, "{uv:?}: {got:?} {want:?}");
        }
        let (lo, hi) = (inner.min(), inner.max());
        let e = p.eval(Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y), lo);
        for uv in grid(inner, 7) {
            let q = p.point(uv);
            for (i, x) in [(e.x, q.x), (e.y, q.y), (e.z, q.z)] {
                assert!(i.lo <= x && x <= i.hi, "{uv:?}: {i:?} {x}");
            }
        }
    }
}

/// A closed ring whose legs differ at each corner, so no symmetry closes its net, extruded.
fn uneven_ring() -> Surface {
    let ks = [0.3, 0.55, 0.7, 0.45];
    let corner = [
        ([2.0, 0.0], [0.0, 1.0]),
        ([0.0, 2.0], [-1.0, 0.0]),
        ([-2.0, 0.0], [0.0, -1.0]),
        ([0.0, -2.0], [1.0, 0.0]),
    ];
    let mut row: Vec<[f64; 2]> = vec![corner[0].0];
    for i in 0..4 {
        let ((p, t), (q, s)) = (corner[i], corner[(i + 1) % 4]);
        let (la, lb) = (2.0 * ks[i], 2.0 * ks[(i + 1) % 4]);
        row.push([p[0] + la * t[0], p[1] + la * t[1]]);
        row.push([q[0] - lb * s[0], q[1] - lb * s[1]]);
        row.push(q);
    }
    let mut knots = vec![0.0; 4];
    for j in 1..4 {
        knots.extend([f64::from(j); 3]);
    }
    knots.extend([4.0; 4]);
    let points = row
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(13, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The offset of a net that closes smoothly is fitted closed across its seam (the pin's
/// `seam_meets` and `close_seam`, `offset::construction::sheets`): its two end rows are one
/// curve and its partial across the cut is one on both sides, so the net takes the period and
/// its normal does not turn there, inside the aim and certified as before. Fitted open, the
/// ends met at an angle of up to 2.4e-2 (aim 1e-3) and 8.2e-5 (aim 1e-6). A base with a corner
/// at the cut is fitted as it was.
#[test]
fn the_offset_of_a_smoothly_closed_net_is_fitted_closed_across_its_seam() {
    let over = boxed(0.0, 0.0, 4.0, 1.0);
    let side = [Approach::Above; 2];
    for base in [ring(), uneven_ring()] {
        for (d, aim) in [(-0.25, 1e-3), (-0.25, 1e-6), (0.5, 1e-6), (0.5, 1e-8)] {
            let o = try_offset(&base, d, over, aim).unwrap();
            assert!(o.proof().is_certified(), "{d} {aim}: {:?}", o.proof());
            assert!(o.bound() <= aim, "{d} {aim}: {}", o.bound());
            let net = o.net().clone();
            assert!(net.clone().with_period(ParamAxis::U).is_ok(), "{d} {aim}");
            let net = Surface::Nurbs(Arc::new(net));
            for v in [0.0, 0.5, 1.0] {
                let (a, b) = (Point2::new(0.0, v), Point2::new(4.0, v));
                assert_eq!(net.point(a), net.point(b), "{d} {aim} {v}");
                let turn =
                    net.normal(a, side).unwrap().as_vec() - net.normal(b, side).unwrap().as_vec();
                assert!(turn.length() <= 1e-8, "{d} {aim} {v}: {turn:?}");
            }
        }
    }
    // the first leg turned off the last: a corner at the cut, no seam to close
    let Surface::Nurbs(n) = ring() else {
        unreachable!()
    };
    let mut points: Vec<[f64; 3]> = n.points().rows().flatten().copied().collect();
    for j in [2, 3] {
        points[j][0] += 0.3;
    }
    let cornered = Surface::Nurbs(Arc::new(
        n.with_points(Net::new(13, 2, points).unwrap()).unwrap(),
    ));
    let o = try_offset(&cornered, -0.25, over, 1e-6).unwrap();
    let net = Surface::Nurbs(Arc::new(o.net().clone()));
    let (a, b) = (Point2::new(0.0, 0.5), Point2::new(4.0, 0.5));
    assert!(net.point(a).distance(net.point(b)) > 1e-3);
}

/// The pin's `a_bend_that_tightens_between_the_samples_names_a_wall_less_than_the_distance`
/// (`sheets.rs`, #26282): a quadratic by linear spline whose `v = 1` profile has two control
/// points at one place (its bend tightens to a crease between the 9 x 9 samples of a span),
/// its `v = 0` profile rounded there by 300. Moved 5 into the bend it folds, and the radius
/// the refusal names is a wall thinner than the move; the fold is on the tight corner. Each
/// move it refuses for a fold names a wall thinner than itself.
#[test]
fn a_bend_that_tightens_between_the_samples_names_a_wall_less_than_the_distance() {
    let profile = |c: f64| {
        [
            (0.0, 0.0),
            (400.0, 0.0),
            (800.0 - c, 0.0),
            (800.0, c),
            (800.0, 400.0),
            (800.0, 800.0),
            (760.0, 840.0),
            (700.0, 840.0),
        ]
    };
    let points = profile(300.0)
        .iter()
        .zip(profile(0.0).iter())
        .flat_map(|(&(x0, y0), &(x1, y1))| [[x0, y0, 0.0], [x1, y1, 100.0]])
        .collect();
    let mut u = vec![0.0; 3];
    u.extend((1..6).map(|i| f64::from(i) / 6.0));
    u.extend([1.0; 3]);
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, u).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(8, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let e = try_offset(&s, -5.0, over, AIM).unwrap_err();
    let ProceduralError::SelfIntersecting { at, radius, owed } = e else {
        panic!("a -5 offset folds where the bend tightens: {e:?}");
    };
    assert!(radius < 5.0, "{radius}");
    assert_eq!(owed, Some(Owed::FoldWall));
    let p = s.point(at);
    assert!(
        p.x > 600.0
            && p.x <= 800.0 + 1e-6
            && p.y > -1e-6
            && p.y < 200.0
            && (0.0..=100.0).contains(&p.z),
        "{p:?}"
    );
    for d in [-5.0, 5.0, -0.5, 0.5] {
        if let Err(ProceduralError::SelfIntersecting { radius, .. }) = try_offset(&s, d, over, AIM)
        {
            assert!(radius < d.abs(), "{d}: {radius}");
        }
    }
}

/// The wall a fold names is the least radius of curvature over the box, not the radius where
/// the fold check first proves the fold: an elliptic cylinder (semi-axes 2 and 1, the
/// rational ellipse extruded 1 along z) moved 0.8 into its bend folds about the ends of its
/// major axis, where the radius of curvature `b^2 / a` is 0.5, its least; the refusal names
/// 0.5 (the pin's `largest_wall_among`, owed `FoldWall`).
#[test]
fn a_fold_names_the_least_radius_over_the_box() {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        (2.0, 0.0, 1.0),
        (2.0, 1.0, c),
        (0.0, 1.0, 1.0),
        (-2.0, 1.0, c),
        (-2.0, 0.0, 1.0),
        (-2.0, -1.0, c),
        (0.0, -1.0, 1.0),
        (2.0, -1.0, c),
        (2.0, 0.0, 1.0),
    ];
    let points = ring
        .iter()
        .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let weights = ring.iter().flat_map(|&(_, _, w)| [w, w]).collect();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(
                2,
                vec![
                    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
                ],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 2, points).unwrap(),
            Some(Net::new(9, 2, weights).unwrap()),
        )
        .unwrap(),
    ));
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let mut folds = 0;
    for d in [0.8, -0.8] {
        match try_offset(&s, d, over, AIM) {
            Err(ProceduralError::SelfIntersecting { radius, owed, .. }) => {
                folds += 1;
                assert!((radius - 0.5).abs() <= 1e-9, "{d}: {radius}");
                assert_eq!(owed, Some(Owed::FoldWall));
            }
            Ok(o) => assert_eq!(o.proof(), OffsetProof::Certified, "{d}"),
            Err(e) => panic!("{d}: {e:?}"),
        }
    }
    assert_eq!(folds, 1);
}

/// A fold's refusal names the point whose radius it names, not the point where the fold was
/// proved (the pin's #33871, SolidCraft's `a_fold_refusal_names_the_point_that_sets_the_wall`):
/// a sheet extruded 10 along z from two cubic Bezier spans, `(0,0) (4,0) (6,1) (6,6)` and
/// `(6,6) (6,9) (6,12) (5,12)`, thickened 2 into its bends. The second span's tightest bend,
/// radius 0.44796 at (5.1227, 11.9838) (its curvature `|B' x B''| / |B'|^3` sampled at
/// 100 000 steps; the first span bends no tighter than 1.9), is both the wall named and the
/// place named.
#[test]
fn a_fold_names_the_point_whose_radius_it_names() {
    let profile = [
        (0.0, 0.0),
        (4.0, 0.0),
        (6.0, 1.0),
        (6.0, 6.0),
        (6.0, 9.0),
        (6.0, 12.0),
        (5.0, 12.0),
    ];
    let points = profile
        .iter()
        .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 10.0]])
        .collect();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            )
            .unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(7, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ));
    let over = boxed(0.0, 0.0, 2.0, 1.0);
    let (least, tightest) = (0.44796, [5.1227, 11.9838]);
    let mut named = 0;
    for d in [-2.0, 2.0] {
        let Err(ProceduralError::SelfIntersecting { at, radius, owed }) =
            try_offset(&s, d, over, AIM)
        else {
            continue;
        };
        assert_eq!(owed, Some(Owed::FoldWall));
        if (radius - least).abs() < 0.01 {
            named += 1;
            let p = s.point(at);
            let off = (p.x - tightest[0]).abs().max((p.y - tightest[1]).abs());
            assert!(
                off < 0.05 && (-1e-9..=10.0 + 1e-9).contains(&p.z),
                "{d}: the least radius {least} is at {tightest:?}, the refusal names {p:?}"
            );
        }
    }
    assert_eq!(named, 1, "one side folds on the radius {least}");
}

/// A bicubic patch over `[0, 10]^2` (knots `0, 5, 10`, control points at the Greville
/// abscissae on z = 5, so `u = x`, `v = y`), its corner control point lowered by 2: flat on
/// the triangle `x + y <= 10`, bent only over `[5, 10]^2`, tightest on its lower side (radius
/// 2.95) at about (10, 7.3), off the triangle.
fn dipped_patch() -> Surface {
    let g = [0.0, 5.0 / 3.0, 5.0, 25.0 / 3.0, 10.0];
    let mut pts = Vec::new();
    for (i, &x) in g.iter().enumerate() {
        for (j, &y) in g.iter().enumerate() {
            let z = if i == 4 && j == 4 { 3.0 } else { 5.0 };
            pts.push([x, y, z]);
        }
    }
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 5.0, 10.0, 10.0, 10.0, 10.0]).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(k(), k(), Net::new(5, 5, pts).unwrap(), None).unwrap(),
    ))
}

/// The triangle `x + y <= 10` of [`dipped_patch`]'s box, placed exactly.
struct Triangle;

impl FaceRegion for Triangle {
    fn place(&self, piece: Extent2d) -> Place {
        let (lo, hi) = (piece.min(), piece.max());
        if lo.x + lo.y > 10.0 {
            Place::Outside
        } else if hi.x + hi.y < 10.0 {
            Place::Inside
        } else {
            Place::Unknown
        }
    }

    fn contains(&self, at: Point2) -> bool {
        at.x + at.y <= 10.0
    }
}

/// A region that places nothing and holds every point.
struct Unknown;
impl FaceRegion for Unknown {
    fn place(&self, _: Extent2d) -> Place {
        Place::Unknown
    }
    fn contains(&self, _: Point2) -> bool {
        true
    }
}

/// The pin's #20961 (`certify_regular_on` with `TrimmedFace`): moved 3 below, the patch folds
/// over its box (its least radius there 2.95) but not over the triangle, where it is flat; the
/// fold check over the triangle alone proves the offset regular, and says it proved only that
/// part ([`Offset::on_region`]). Over the whole box it is refused with the radius the box
/// attains; over a region that cannot place a piece, as strictly as over the whole box.
#[test]
fn a_fold_off_the_face_region_is_passed_over() {
    let s = dipped_patch();
    let whole = boxed(0.0, 0.0, 10.0, 10.0);
    let made = |region: &dyn FaceRegion| {
        Offset::regular_on(
            s.clone(),
            Length::from_mm(-3.0),
            whole,
            (whole, region),
            (AIM, Proofs::Prove),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
    };
    let e = made(&WholeBox).unwrap_err();
    let ProceduralError::SelfIntersecting { at, radius, .. } = e else {
        panic!("{e:?}");
    };
    assert!(at.x + at.y > 10.0, "{at:?}");
    assert!((radius - 2.95).abs() < 0.01, "{radius}");
    let o = made(&Triangle).unwrap();
    assert!(o.proof().is_certified(), "{:?}", o.proof());
    assert!(o.on_region());
    assert!(!made(&WholeBox).is_ok_and(|o| o.on_region()));
    assert!(matches!(
        made(&Unknown),
        Err(ProceduralError::SelfIntersecting { .. })
    ));
}

/// The paraboloid `z = x^2 + y^2` over `[-1, 1]^2` as one biquadratic patch (`x^2`'s
/// Bernstein coefficients on `[0, 1]` are `1, -1, 1`): convex, its least radius of curvature
/// 0.5 at the middle and every radius under 15.
fn paraboloid() -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = [1.0, -1.0, 1.0];
    let mut pts = Vec::new();
    for (i, x) in [-1.0, 0.0, 1.0].into_iter().enumerate() {
        for (j, y) in [-1.0, 0.0, 1.0].into_iter().enumerate() {
            pts.push([x, y, c[i] + c[j]]);
        }
    }
    let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A square hole a quarter of the box wide each way from its middle, that places nothing; the stop is
/// set by the first piece placed or the first point asked, as `sets` says.
struct Holed<'a> {
    stop: &'a Stop,
    sets: [bool; 2],
}

impl FaceRegion for Holed<'_> {
    fn place(&self, _: Extent2d) -> Place {
        if self.sets[0] {
            self.stop.set();
        }
        Place::Unknown
    }
    fn contains(&self, at: Point2) -> bool {
        if self.sets[1] {
            self.stop.set();
        }
        (at.x - 0.5).abs().max((at.y - 0.5).abs()) >= 0.25
    }
}

/// The least bend is read on the face alone. The paraboloid bends tightest at its middle, 0.5; with a
/// hole there its least radius is `sqrt(1 + 4 r^2) / 2` at `r = 0.5`, the middle of the hole's sides.
/// (It was 0.5, searched from the box's middle.) It is paid for before it is read and hears a stop set
/// while it is.
#[test]
fn the_least_bend_read_is_on_the_face() {
    let (s, whole) = (paraboloid(), boxed(0.0, 0.0, 1.0, 1.0));
    let read = |region: &dyn FaceRegion, d: f64, budget: &mut Budget, stop: &Stop| {
        Offset::least_bend_read(&s, Length::from_mm(d), (whole, region), budget, stop)
    };
    let stop = Stop::new();
    let holed = |sets| Holed { stop: &stop, sets };
    let mut paid = Budget::unlimited();
    let got = read(&WholeBox, 0.6, &mut paid, &stop).unwrap();
    // alike every way there: the root of rounding
    assert!((got - 0.5).abs() < 1e-7, "{got}");
    let got = read(&holed([false; 2]), 0.6, &mut Budget::unlimited(), &stop).unwrap();
    assert!((got - 0.5_f64.sqrt()).abs() < 1e-9, "{got}");
    // it bends away from the other side
    let away = read(&holed([false; 2]), -0.6, &mut Budget::unlimited(), &stop).unwrap();
    assert_eq!(away, f64::INFINITY);
    let limit = paid.used() - 1;
    assert_eq!(
        read(&WholeBox, 0.6, &mut Budget::new(limit), &stop),
        Err(ProceduralError::Fit(ApproximateError::Exhausted(
            Exhausted { limit }
        )))
    );
    for sets in [[true, false], [false, true]] {
        let stop = Stop::new();
        let region = Holed { stop: &stop, sets };
        assert_eq!(
            read(&region, 0.6, &mut Budget::unlimited(), &stop),
            Err(ProceduralError::Fit(ApproximateError::Stopped(Stopped))),
            "{sets:?}"
        );
    }
}

/// Row PF4321: a net base's fold check asks the pin's polynomial test first. The dipped
/// patch offset 1 down (its least radius 2.95) and the paraboloid offset 100 away from its
/// bend are proved clear by it, before a single piece is enclosed (no budget charged). Offset
/// 100 into its bend, both of the paraboloid's factors are negative everywhere: `Phi`, their
/// product, is positive on every patch, so the polynomial alone would clear it, but `Psi` is
/// negative at the middle, the test leaves it to the enclosures, and they refuse it. The
/// dipped patch 3 down folds near its corner and is still refused (as in
/// [`a_fold_off_the_face_region_is_passed_over`]).
#[test]
fn a_net_base_is_cleared_by_the_pins_polynomial_first() {
    let fold_of = |s: &Surface, d: f64, over: Extent2d| {
        let mut budget = Budget::new(50_000_000);
        let f = fold(
            s,
            &[],
            d,
            (over, &WholeBox),
            MAX_FOLD_PIECES,
            &mut budget,
            &Stop::new(),
        );
        (f, budget.used())
    };
    let dipped = boxed(0.0, 0.0, 10.0, 10.0);
    let (f, used) = fold_of(&dipped_patch(), -1.0, dipped);
    assert!(matches!(f, Ok(Fold::Clear)), "{f:?}");
    assert_eq!(used, 0);
    assert!(matches!(
        fold_of(&dipped_patch(), -3.0, dipped).0,
        Err(ProceduralError::SelfIntersecting { .. })
    ));
    let square = boxed(0.0, 0.0, 1.0, 1.0);
    let (a, ua) = fold_of(&paraboloid(), 100.0, square);
    let (b, ub) = fold_of(&paraboloid(), -100.0, square);
    let (clear, used, refused) = if matches!(a, Ok(Fold::Clear)) {
        (a, ua, b)
    } else {
        (b, ub, a)
    };
    assert!(matches!(clear, Ok(Fold::Clear)), "{clear:?}");
    assert_eq!(used, 0);
    assert!(
        matches!(refused, Err(ProceduralError::SelfIntersecting { .. })),
        "{refused:?}"
    );
}

/// A strongly twisted bilinear patch (a loft side between two segments turned about 70
/// degrees apart), offset over a box past its own: the halving follows the error's bends
/// (`approximate` module docs). Split by the bound's own terms alone, the net took 34 by 51
/// spans; by the bends, 17 by 50. The net is certified within the aim either way.
#[test]
fn a_twisted_patch_s_offset_is_halved_along_its_bends() {
    let base = rational(
        1,
        1,
        &[
            &[([0.0, 0.0, 0.0], 1.0), ([0.0, 3.0, 40.0], 1.0)],
            &[([6.0, 0.0, 0.0], 1.0), ([3.0, -6.0, 40.0], 1.0)],
        ],
    );
    let aim = 5e-6;
    let o = try_offset(&base, -2.0, boxed(-0.3, -0.1, 1.3, 1.1), aim).unwrap();
    assert_eq!(o.proof(), OffsetProof::Certified);
    assert!(o.bound() <= aim, "{}", o.bound());
    let spans = |axis| o.net().knot_vector(axis).span_count();
    let (nu, nv) = (spans(ParamAxis::U), spans(ParamAxis::V));
    assert!(nu * nv <= 1000, "{nu} by {nv} spans");
}

/// Two offsets whose cheaper enclosures are far wider than their errors: the halving follows
/// each cell's lead, the corners' `|g|` and the bends (`approximate` module docs), so the
/// cells long within the aim stop taking knots from the ones still past it. Halved by the
/// ranks, a loft side turned about 40 degrees took 27 by 27 spans and the biquadratic 23 by 23;
/// by the leads, 26 by 16 and 18 by 18. Each net is certified within its aim either way.
#[test]
fn halving_follows_the_error_where_the_enclosures_are_loose() {
    let side = rational(
        1,
        1,
        &[
            &[([0.0, 0.0, 0.0], 1.0), ([0.0, 2.0, 30.0], 1.0)],
            &[([6.0, 0.0, 0.0], 1.0), ([5.0, -3.0, 30.0], 1.0)],
        ],
    );
    for (base, d, over, aim, most) in [
        (side, 1.5, boxed(-0.2, -0.2, 1.2, 1.2), 1e-5, 500),
        (biquadratic(), 0.3, boxed(0.0, 0.0, 1.0, 1.0), 1e-6, 400),
    ] {
        let o = try_offset(&base, d, over, aim).unwrap();
        assert_eq!(o.proof(), OffsetProof::Certified);
        assert!(o.bound() <= aim, "{}", o.bound());
        let spans = |axis| o.net().knot_vector(axis).span_count();
        let (nu, nv) = (spans(ParamAxis::U), spans(ParamAxis::V));
        assert!(nu * nv <= most, "{nu} by {nv} spans");
    }
}

/// The pin's test parabola: a quadratic arc in `u` from `(-10, 0)` to `(10, 0)` through
/// `(0, 10)` (one span) or a cubic over two spans, ruled 20 along `z` in `v`.
fn parabola(two_spans: bool) -> Surface {
    let (row, uk): (Vec<[f64; 2]>, Vec<f64>) = if two_spans {
        (
            vec![[-10.0, 0.0], [-5.0, 5.0], [5.0, 5.0], [10.0, 0.0]],
            vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        )
    } else {
        (
            vec![[-10.0, 0.0], [0.0, 10.0], [10.0, 0.0]],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        )
    };
    let n = row.len();
    let points = row
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 20.0]])
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(2, uk).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(s))
}

/// The pin's rational quarter cylinder r10 about `z`, 20 high, its normal outward.
fn quarter_cylinder() -> Surface {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let row = [(10.0, 0.0, 1.0), (10.0, 10.0, c), (0.0, 10.0, 1.0)];
    let points = row
        .iter()
        .flat_map(|&(x, y, _)| [[x, y, 0.0], [x, y, 20.0]])
        .collect();
    let weights = row.iter().flat_map(|&(_, _, w)| [w, w]).collect();
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(s))
}

/// Row PF2827 (research 99 §9.1a option (b)), the pin's
/// `sampled_offsets_state_twice_what_they_measure_and_prove_close_to_it`: under
/// `Proofs::Defer` the net is fitted by the pin's sampled rule and states twice the largest
/// distance its samples measure, within the aim; the certificate proves it within the
/// ceiling the pin holds a net built with "Certify geometry" off to (`UNCERTIFIED_CEILING`,
/// 10 times the stated). The offset is `Deferred`, its procedural net `NetProof::Deferred`
/// owing `OffsetFit`, the fold check proved. (It may take more spans than the certified fit
/// where the certificate is tight: on these bases the stated twice the sampled is past the
/// certified bound, so the sampled search halves further.)
#[test]
fn a_deferred_offset_states_twice_what_it_measures_and_proves_close_to_it() {
    const CEILING: f64 = 10.0;
    let cases: Vec<(Surface, f64)> = [false, true]
        .into_iter()
        .flat_map(|two| [2.0, -2.0, 5.0, -11.0].map(|d| (parabola(two), d)))
        .chain([1.0, -3.0].map(|d| (quarter_cylinder(), d)))
        .collect();
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    for (s, d) in &cases {
        for aim in [1e-7, 1e-5, 1e-3] {
            let made = |proofs| {
                Offset::regular_on(
                    s.clone(),
                    Length::from_mm(*d),
                    whole,
                    (whole, &WholeBox),
                    (aim, proofs),
                    &mut Budget::new(500_000_000),
                    &Stop::new(),
                )
                .unwrap()
            };
            let (proved, fast) = (made(Proofs::Prove), made(Proofs::Defer));
            assert_eq!(proved.proof(), OffsetProof::Certified, "d {d} aim {aim}");
            assert_eq!(
                fast.proof(),
                OffsetProof::Deferred {
                    ended: Ended::Within,
                    fold: Fold::Clear
                },
                "d {d} aim {aim}"
            );
            assert!(fast.proof().is_deferred_within());
            assert!(
                fast.bound() <= aim,
                "d {d} aim {aim}: stated {}",
                fast.bound()
            );
            let src = Source::new(fast.def(), whole).unwrap();
            let truth = net_bound(
                &src,
                fast.net(),
                fast.bound(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(!truth.past, "d {d} aim {aim}");
            assert!(
                truth.bound <= CEILING * fast.bound() + 1e-12,
                "d {d} aim {aim}: proved {} past the ceiling of {}",
                truth.bound,
                fast.bound()
            );
            let p = Procedural::new(fast).unwrap();
            let NetProof::Deferred { estimate, basis } = p.proof() else {
                panic!("{:?}", p.proof());
            };
            assert!(estimate <= aim);
            assert_eq!(
                basis,
                Basis::Deferred {
                    owed: Owed::OffsetFit
                }
            );
        }
    }
}

/// Row PF2827: a deferred net written with its definition reads back deferred, its stated
/// estimate kept and not proved (`OffsetWritten::deferred`); the fold check runs as ever.
#[test]
fn a_deferred_net_reads_back_deferred_and_unproved() {
    let s = parabola(true);
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    let fast = Offset::regular_on(
        s.clone(),
        Length::from_mm(2.0),
        whole,
        (whole, &WholeBox),
        (1e-5, Proofs::Defer),
        &mut Budget::new(500_000_000),
        &Stop::new(),
    )
    .unwrap();
    let written = OffsetWritten {
        place: Affine::IDENTITY,
        aim: 1e-5,
        stated: fast.bound(),
        ended: Ended::Within,
        deferred: true,
    };
    let read = |written: OffsetWritten| {
        let mut budget = Budget::unlimited();
        let o = Offset::from_written(
            s.clone(),
            Length::from_mm(2.0),
            fast.net().clone(),
            written,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        (o, budget.used())
    };
    let (kept, kept_work) = read(written);
    assert_eq!(kept.proof(), fast.proof());
    assert_eq!(kept.bound(), fast.bound());
    // the same net read as certified is proved: its certificate is the work the deferred
    // read does not do
    let (proved, proved_work) = read(OffsetWritten {
        deferred: false,
        ..written
    });
    assert!(!matches!(proved.proof(), OffsetProof::Deferred { .. }));
    assert!(kept_work < proved_work, "{kept_work} vs {proved_work}");
}

/// A base whose `u` rows have a cusp, `(t^2, t^3)` for `t` in `[-1, 1.5]` (`u = (t + 1) / 2.5`,
/// the cusp at `u = 0.4`, a value no dyadic Greville point reaches), ruled along `z`: the
/// offset is not defined on `u = 0.4`. Fitted over the whole box with the fold proved on
/// `u <= 0.3` alone, it is refused as the cell with no finite enclosure, which holds the cusp,
/// not as a fit that ended past its aim (PF2625: a continuation past a face that lost its
/// normal there).
#[test]
fn an_offset_over_a_cusp_names_the_unbounded_cell() {
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let row = [
        [1.0, -1.0],
        [-2.0 / 3.0, 1.5],
        [-0.25, -2.25],
        [2.25, 3.375],
    ];
    let mut pts = Vec::new();
    for [x, y] in row {
        for z in [0.0, 1.0] {
            pts.push([x, y, z]);
        }
    }
    let base = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let regular = boxed(0.0, 0.0, 0.3, 1.0);
    let made = Offset::regular_on(
        base,
        Length::from_mm(0.1),
        over,
        (regular, &WholeBox),
        (AIM, Proofs::Prove),
        &mut Budget::new(200_000_000),
        &Stop::new(),
    );
    let Err(ProceduralError::Unbounded { cell }) = made else {
        panic!("{made:?}");
    };
    assert!(cell.x_min() <= 0.4 && 0.4 <= cell.x_max(), "{cell:?}");
    let e = ProceduralError::Unbounded { cell };
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "procedural_unbounded")
    );
}

/// The deferred fit's samples read a net's offset on the net's Bézier patches (`fast`, row
/// PF4462, as the pin's sampled fit does): they meet the definition's own reading, and the
/// closed form, at points of every patch, on a rational net of two spans each way and on
/// the biquadratic raised to degree 2 by 7. A placed or flipped base reads the definition.
#[test]
fn a_nets_offset_reads_its_points_on_the_patches() {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    let mut weights = Vec::new();
    for i in 0..4_u32 {
        for j in 0..4_u32 {
            let (a, b) = (f64::from(i) / 3.0, f64::from(j) / 3.0);
            pts.push([
                a + 0.1 * b * b,
                b - 0.2 * a * b,
                0.3 * (a - 0.5) * (b - 0.5) + 0.1 * a,
            ]);
            weights.push(1.0 + 0.25 * f64::from((i * 3 + j) % 4));
        }
    }
    let rational = NurbsSurface::new(
        k(),
        k(),
        Net::new(4, 4, pts).unwrap(),
        Some(Net::new(4, 4, weights).unwrap()),
    )
    .unwrap();
    let Surface::Nurbs(n) = biquadratic() else {
        panic!()
    };
    let raised = n.elevate(ParamAxis::V, 5).unwrap();
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    for (base, d) in [
        (Surface::Nurbs(Arc::new(rational)), 0.05),
        (Surface::Nurbs(Arc::new(raised)), 0.125),
    ] {
        for flip in [[false, false], [true, false]] {
            let def = Def {
                base: &base,
                distance: d,
                place: &Affine::IDENTITY,
                flip,
                poles: &[],
            };
            let source = Source::new(def, whole).unwrap();
            for p in grid(whole, 9) {
                let (u, v) = if flip[0] { (-p.x, p.y) } else { (p.x, p.y) };
                let (fast, slow) = (source.eval_f64(u, v), source.eval(u, v));
                for k in 0..3 {
                    assert!(
                        (fast[k] - slow[k]).abs() < 1e-12,
                        "{u} {v} {k}: {fast:?} {slow:?}"
                    );
                }
            }
            // the patches are read on a plain base only
            assert_eq!(source.patches.get().map(Option::is_some), Some(!flip[0]));
        }
    }
    let base = biquadratic();
    let def = Def {
        base: &base,
        distance: 0.125,
        place: &Affine::IDENTITY,
        flip: [false, false],
        poles: &[],
    };
    let source = Source::new(def, whole).unwrap();
    for p in grid(whole, 7) {
        let want = closed_form(p.x, p.y, 0.125).get(0, 0).unwrap();
        let got = source.eval_f64(p.x, p.y);
        for (k, w) in [want.x, want.y, want.z].into_iter().enumerate() {
            assert!((got[k] - w).abs() < 1e-12, "{p:?} {k}: {got:?} {want:?}");
        }
    }
}

/// The loft of the pin's #33805 tests: through five elliptical sections (station, half width,
/// half height, rise), the half ellipse from keel to crown on `rows` points round the section
/// (degree 12) by the five stations (degree 4), its `u` knots `u_knots`.
fn elliptic_loft(rows: usize, u_knots: Vec<f64>) -> Surface {
    let stations = [
        (-100.0, 300.0, 355.0, 0.0),
        (250.0, 330.0, 370.0, 20.0),
        (600.0, 360.0, 400.0, 60.0),
        (950.0, 320.0, 360.0, 10.0),
        (1100.0, 290.0, 330.0, 0.0),
    ];
    #[allow(clippy::cast_precision_loss)]
    let last = (rows - 1) as f64;
    let points: Vec<[f64; 3]> = (0..rows)
        .flat_map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let th = -core::f64::consts::FRAC_PI_2 + core::f64::consts::PI * i as f64 / last;
            stations.iter().map(move |&(x, a, b, c)| {
                [
                    x,
                    a * scx_num::fmath::sin(th),
                    b * scx_num::fmath::cos(th) + c,
                ]
            })
        })
        .collect();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(12, u_knots).unwrap(),
            KnotVector::new(4, [vec![0.0; 5], vec![1.0; 5]].concat()).unwrap(),
            Net::new(rows, 5, points).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// The degree (12, 4) loft on 24 × 5 points whose two spans join `C1` (an interior knot of
/// multiplicity 11), of the pin's `a_fast_offset_net_is_sampled_and_agrees_with_the_certified_one`.
fn c1_loft() -> Surface {
    elliptic_loft(24, [vec![0.0; 13], vec![0.5; 11], vec![1.0; 13]].concat())
}

fn loft_offset(base: &Surface, d: f64, aim: f64, proofs: Proofs) -> Offset {
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    Offset::regular_on(
        base.clone(),
        Length::from_mm(d),
        whole,
        (whole, &WholeBox),
        (aim, proofs),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// PF5835 (the pin's #33805 `offset_fit_tolerance`): the coarsest aim of a runaway fit is the
/// aim, but never finer than a ten-thousandth of the distance, up to 250 body tolerances.
#[test]
fn a_runaway_fit_s_floor_is_a_ten_thousandth_of_its_distance_up_to_250_zones() {
    // 1.2 mm at the default aim, in the 1e-5 zone: a ten-thousandth of 1.2
    assert_eq!(fit_floor(5e-6, -1.2, 1e-5), 1.2e-4);
    // a file's 1e-7 zone: 250 of it
    assert_eq!(fit_floor(5e-8, 1.2, 1e-7), 250.0 * 1e-7);
    // never finer than the aim
    assert_eq!(fit_floor(1e-3, 1.2, 1e-5), 1e-3);
    assert_eq!(fit_floor(5e-6, 0.0, 1e-5), 5e-6);
}

/// PF10044: where the operation allows a coarser fit ([`Offset::regular_within`], the floor of a
/// 1e-5 zone), a fit that is had at the aim is the one asked for strictly, bit for bit, however
/// many knots it takes: the uneven ring's offset by 0.5 within 1e-8 takes more than the 256 a
/// direction at which the pin gives up. Its seam closes.
#[test]
fn a_fit_had_at_the_aim_is_kept_where_a_coarser_one_is_allowed() {
    let over = boxed(0.0, 0.0, 4.0, 1.0);
    let (d, aim) = (0.5, 1e-8);
    let fit = |coarser: Coarser| {
        Offset::regular_within(
            uneven_ring(),
            Length::from_mm(d),
            over,
            (over, &WholeBox),
            (aim, coarser, Proofs::Prove),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        )
        .unwrap()
    };
    let strict = fit(Coarser::none(aim));
    let allowed = fit(Coarser::allowed(aim, d, (4.0, 1e-5)));
    assert_eq!(allowed.aim(), aim);
    assert!(allowed.proof().is_certified() && allowed.bound() <= aim);
    assert_eq!(allowed.net(), strict.net());
    assert!(allowed.net().knots(ParamAxis::U).len() > 256);
    assert!(allowed.net().clone().with_period(ParamAxis::U).is_ok());
}

/// The pin's `a_fast_offset_net_is_sampled_and_agrees_with_the_certified_one` (#33805): under
/// Sample the net standing for the offset is the pin's sampled fit (deferred, owing
/// `OffsetFit`), under Prove the certified one. On the `C1`-joined degree (12, 4) loft offset by
/// -1.2 at 1e-4, the certified net's bound is proved within its aim, the sampled one states
/// within its own, and the two nets agree within the sum of their bounds at 41 × 41 points.
#[test]
fn a_fast_offset_net_is_sampled_and_agrees_with_the_certified_one() {
    let base = c1_loft();
    let (d, aim) = (-1.2, 1e-4);
    let proved = loft_offset(&base, d, aim, Proofs::Prove);
    let sampled = loft_offset(&base, d, aim, Proofs::Sample);
    assert_eq!(proved.proof(), OffsetProof::Certified);
    assert!(matches!(sampled.proof(), OffsetProof::Deferred { .. }));
    assert!(
        proved.bound() <= proved.aim() && sampled.bound() <= sampled.aim(),
        "{} {}",
        proved.bound(),
        sampled.bound()
    );
    let mut gap: f64 = 0.0;
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
            let a = proved.net().point(uv, [Approach::Above; 2]).unwrap();
            let b = sampled.net().point(uv, [Approach::Above; 2]).unwrap();
            let g = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum::<f64>();
            gap = gap.max(g.sqrt());
        }
    }
    assert!(
        gap <= proved.bound() + sampled.bound(),
        "the nets are {gap} apart"
    );
}

/// PF10044, PF5835 (#33805): the loft's offset by -1.2, sampled in the default 1e-5 zone. Asked as
/// a wall up to [`FINE_FIT_LARGEST`] tolerances large it is within the aim, half the zone, on 519
/// knots round the section, though the operation allows a ten-thousandth of the distance; asked as
/// a larger one it is given up at 256, as the pin's, and fitted again within that, stating so. So
/// is a small one asked within 5e-8, whose net would pass its cap (the pin's took 866 x 512 spans).
#[test]
fn a_sampled_offset_is_fitted_coarser_past_its_cap_or_on_a_large_wall() {
    let (whole, zone) = (boxed(0.0, 0.0, 1.0, 1.0), 1e-5);
    let fit = |aim: f64, size: f64| {
        let made = Offset::regular_within(
            c1_loft(),
            Length::from_mm(-1.2),
            whole,
            (whole, &WholeBox),
            (
                aim,
                Coarser::allowed(aim, -1.2, (size, zone)),
                Proofs::Sample,
            ),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(made.bound() <= made.aim(), "{}", made.bound());
        made
    };
    let points = |o: &Offset| o.net().points().points().len();
    let (aim, line) = (0.5 * zone, FINE_FIT_LARGEST * zone);
    let fine = fit(aim, line);
    assert_eq!(fine.aim(), aim);
    assert!(points(&fine) <= crate::MAX_CAPPED_POINTS);
    for (aim, size) in [(5e-8, line), (aim, line.next_up())] {
        let coarse = fit(aim, size);
        assert_eq!(coarse.aim(), fit_floor(aim, -1.2, zone));
        assert!(points(&coarse) < points(&fine));
    }
}

/// A strip 1 wide and `n / 10` long in `n` spans of degree 4, wavy along it (0.003 high, a wave
/// each 0.8) and straight across.
fn wavy_strip(n: u32) -> Surface {
    let p = 4;
    let at = |i: u32| 0.1 * f64::from(i);
    let mut knots = vec![0.0; p + 1];
    knots.extend((1..n).map(at));
    knots.extend(vec![at(n); p + 1]);
    let u = KnotVector::new(p, knots).unwrap();
    let points: Vec<[f64; 3]> = (0..u.point_count())
        .map(|i| u.knots()[i + 1..=i + p].iter().sum::<f64>() / 4.0)
        .flat_map(|x| {
            let z = 0.003 * scx_num::fmath::cos(core::f64::consts::TAU / 0.8 * x);
            [[x, 0.0, z], [x, 1.0, z]]
        })
        .collect();
    let net = Net::new(u.point_count(), 2, points).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
}

/// Issue #4013: a base of many spans has more knots to spend than the search's cap holds, so its
/// fit ends at the cap and is never given up. The strip of 2,100 spans offset by 0.5 within 1e-9
/// ends so, past the aim but far within the coarser one: that fit is taken, held to the coarser
/// aim, certified under Prove and within it under Sample. With no coarser aim it stays past its
/// own, as before.
#[test]
fn a_fit_ended_at_its_cap_is_taken_where_it_is_within_the_coarser_aim() {
    let (d, aim, zone) = (0.5, 1e-9, 1e-5);
    let over = boxed(0.0, 0.0, 210.0, 1.0);
    let fit = |coarser: Coarser, proofs: Proofs| {
        Offset::regular_within(
            wavy_strip(2_100),
            Length::from_mm(d),
            over,
            (over, &WholeBox),
            (aim, coarser, proofs),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let strict = fit(Coarser::none(aim), Proofs::Sample);
    let OffsetProof::Deferred { ended, .. } = strict.proof() else {
        panic!("{:?}", strict.proof())
    };
    assert_eq!(ended, Ended::Cap);
    assert!(strict.aim() == aim && strict.bound() > aim);
    let floor = fit_floor(aim, d, zone);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let taken = fit(Coarser::allowed(aim, d, (211.0, zone)), proofs);
        assert_eq!(taken.aim(), floor);
        assert!(
            taken.bound() > aim && taken.bound() <= floor,
            "{}",
            taken.bound()
        );
        assert_eq!(taken.proof().is_certified(), !proofs.defers());
        assert_eq!(taken.proof().is_deferred_within(), proofs.defers());
        if proofs.defers() {
            assert_eq!(taken.net(), strict.net());
        }
    }
}

/// The fit taken from the search's cap is paid for once: a grant of what it charged gives it again,
/// and one unit less, or a stop, ends it as such and never as a fit past its aim. Where the last
/// fit is past the coarser aim too, the source is fitted a second time on the same grant.
#[test]
fn a_fit_ended_at_its_cap_is_paid_for_and_hears_a_stop() {
    let (d, aim, zone) = (0.5, 1e-9, 1e-5);
    let over = boxed(0.0, 0.0, 210.0, 1.0);
    let base = wavy_strip(2_100);
    let fit = |coarser: Coarser, budget: &mut Budget, stop: &Stop| {
        Offset::regular_within(
            base.clone(),
            Length::from_mm(d),
            over,
            (over, &WholeBox),
            (aim, coarser, Proofs::Sample),
            budget,
            stop,
        )
    };
    let work = |coarser: Coarser| {
        let mut budget = Budget::unlimited();
        let made = fit(coarser, &mut budget, &Stop::new()).unwrap();
        (made.bound(), budget.used())
    };
    let allowed = Coarser::allowed(aim, d, (211.0, zone));
    let (bound, once) = work(Coarser::none(aim));
    let (taken, paid) = work(allowed);
    assert_eq!(bound, taken);
    // its cells are read once more, one unit each: fewer than the points it was sampled at
    assert!(once < paid && paid - once < once / 4, "{once} {paid}");
    let again = fit(allowed, &mut Budget::new(paid), &Stop::new()).unwrap();
    assert_eq!(again.bound(), taken);
    let short = fit(allowed, &mut Budget::new(paid - 1), &Stop::new());
    assert!(matches!(
        short,
        Err(ProceduralError::Fit(ApproximateError::Exhausted(_)))
    ));
    let stop = Stop::new();
    stop.set();
    let stopped = fit(allowed, &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(stopped.kind(), ErrorKind::Cancelled);
    // a coarser aim under the last fit's bound: both fits are made and paid for
    let tight = Coarser {
        aim: 0.5 * bound,
        ..allowed
    };
    assert!(tight.aim > aim);
    let (_, both) = work(tight);
    assert!(both > paid, "{both} for both, {paid} for the first");
}

/// Issue #4013: under Prove a fit ended at its cap is taken by proved bounds alone. One cell known
/// only at its samples, though within the coarser aim, is no proof; under Sample it is enough. A
/// cell past the aim is never within it.
#[test]
fn a_fit_ended_at_its_cap_is_not_taken_by_an_unproven_bound() {
    let base = wavy_strip(1);
    let over = boxed(0.0, 0.0, 0.1, 1.0);
    let bounds = |last: Bound| {
        let Surface::Nurbs(net) = &base else {
            panic!("a net base")
        };
        let method = Method::Interval;
        let first = Bound::Certified {
            bound: 1e-6,
            method,
        };
        Approximation {
            surface: (**net).clone(),
            cells: [first, last]
                .map(|bound| CellBound { uv: over, bound })
                .to_vec(),
            bound: last,
            fits: 1,
            ended: Ended::Cap,
        }
    };
    let within = |fit: &Approximation<3>, aim: f64, sampled: bool| {
        had_within(fit, aim, sampled, &mut Budget::new(2), &Stop::new()).unwrap()
    };
    let sampled = bounds(Bound::Unproven { sampled: 2e-6 });
    assert!(!within(&sampled, 1e-5, false));
    assert!(within(&sampled, 1e-5, true));
    let proved = bounds(Bound::Certified {
        bound: 2e-6,
        method: Method::Interval,
    });
    assert!(within(&proved, 1e-5, false));
    assert!(!within(&proved, 1.5e-6, false) && !within(&proved, 1.5e-6, true));
    // the two cells are paid for before they are read, and a stop is heard first
    let short = had_within(&proved, 1e-5, false, &mut Budget::new(1), &Stop::new());
    assert!(matches!(short, Err(ApproximateError::Exhausted(_))));
    let stop = Stop::new();
    stop.set();
    let stopped = had_within(&proved, 1e-5, false, &mut Budget::new(0), &stop);
    assert!(matches!(stopped, Err(ApproximateError::Stopped(_))));
}

/// The pin's `a_base_patch_on_its_sample_grid_is_its_points_one_by_one` (#35100): a net base's
/// points and normals read on a 7 × 7 grid of every patch at once
/// (`fast::Patches::grid_point_normals`, each direction's Bernstein values once a parameter,
/// row PF4513) are its point-by-point ones (`point_normal`), bit for bit, on the rational
/// quarter cylinder (r 10, 20 high) and the two-span parabola.
#[test]
fn a_base_patch_on_its_sample_grid_is_its_points_one_by_one() {
    for s in [quarter_cylinder(), parabola(true)] {
        let Surface::Nurbs(n) = &s else {
            panic!("a net base")
        };
        let patches = fast::Patches::of(n).unwrap();
        let breaks = |a: ParamAxis| {
            let mut k = n.knots(a).to_vec();
            k.dedup();
            k
        };
        let (bu, bv) = (breaks(ParamAxis::U), breaks(ParamAxis::V));
        for (u0, u1, v0, v1) in bu
            .windows(2)
            .flat_map(|u| bv.windows(2).map(move |v| (u[0], u[1], v[0], v[1])))
        {
            let us: Vec<f64> = (0..7)
                .map(|i| u0 + (u1 - u0) * (f64::from(i) + 0.5) / 7.0)
                .collect();
            let vs: Vec<f64> = (0..7)
                .map(|j| v0 + (v1 - v0) * (f64::from(j) + 0.5) / 7.0)
                .collect();
            let grid = patches.grid_point_normals(&us, &vs);
            assert_eq!(grid.len(), 49);
            for (k, at) in grid.iter().enumerate() {
                let one = patches.point_normal(us[k / 7], vs[k % 7]);
                assert!(at.is_some() && *at == one, "{at:?} {one:?}");
            }
        }
    }
}

/// The knots of a degree 4 direction over `[0, 1]`, one span but for six simple knots about
/// 0.275: `C3` at each, so no joint of the fit, and control point 5 acts on `(0.23, 0.32)`
/// alone, between the first fit's Greville points (0, 1/3) and its samples (3/14, 5/14).
fn blind_knots() -> KnotVector {
    let mut k = vec![0.0; 5];
    k.extend([0.23, 0.25, 0.265, 0.285, 0.30, 0.32]);
    k.extend([1.0; 5]);
    KnotVector::new(4, k).unwrap()
}

/// The Greville points of [`blind_knots`].
fn blind_places() -> Vec<f64> {
    let k = blind_knots();
    (0..k.point_count())
        .map(|i| k.knots()[i + 1..i + 5].iter().sum::<f64>() / 4.0)
        .collect()
}

/// `base` moved by `d` over `over` under Sample: its estimate is a rounding.
fn sampled_blind(base: &Surface, d: f64, over: Extent2d) -> Surface {
    let o = Offset::regular_on(
        base.clone(),
        Length::from_mm(d),
        over,
        (over, &WholeBox),
        (1e-5, Proofs::Sample),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let p = Procedural::new(o).unwrap();
    assert!(matches!(p.proof(), NetProof::Deferred { .. }));
    assert!(p.net_pad() <= 1e-5, "{}", p.net_pad());
    Surface::Procedural(Arc::new(p))
}

/// A sheet 100 square at `z = 0`, a bump `high` and 9 wide on it between the first fit's samples.
fn bump_sheet(high: f64) -> Surface {
    let g = blind_places();
    let points = g
        .iter()
        .enumerate()
        .flat_map(|(i, &x)| {
            g.iter().enumerate().map(move |(j, &y)| {
                let z = if i == 5 && j == 5 { high } else { 0.0 };
                [100.0 * x, 100.0 * y, z]
            })
        })
        .collect();
    let n = NurbsSurface::new(
        blind_knots(),
        blind_knots(),
        Net::new(g.len(), g.len(), points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Row PF7055 (review 1222pD): a net fitted under Sample states twice what it saw at its
/// samples. A sheet 100 square at `z = 0`, a bump 9 wide on it between them, moved 1 up: the
/// net is the flat sheet at `z = 1`, its estimate a rounding, and the offset's own point at
/// the bump's top (`B + N`, `N` upright there by symmetry) stands clear above it. The
/// certified box, the pieces' boxes and the range along `z` read the definition and hold every
/// point; the net widened by its estimate does not (the box before the row). Away from the bump
/// the box is as tight as the sheet: `z = 1` to a rounding.
#[test]
fn a_deferred_offsets_box_holds_what_its_samples_missed() {
    let base = bump_sheet(1.0);
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    let s = sampled_blind(&base, 1.0, whole);
    let Surface::Procedural(p) = &s else {
        unreachable!()
    };
    let near = boxed(0.23, 0.23, 0.32, 0.32);
    let top = grid(near, 40)
        .into_iter()
        .map(|uv| s.point(uv).z)
        .fold(0.0, f64::max);
    let net = Surface::Nurbs(Arc::clone(p.shared_net()))
        .box_over(whole)
        .unwrap();
    assert!(top > net.max().z + p.net_pad() + 0.1, "{top}: {net:?}");
    for over in [whole, near, boxed(0.2, 0.1, 0.3, 0.9)] {
        let b = s.box_over(over).unwrap();
        let pieces = s.piece_boxes(over).unwrap();
        let along = s.range_along(Vec3::Z, over).unwrap();
        for uv in grid(over, 40) {
            let q = s.point(uv);
            assert!(b.contains_point(q, 0.0), "{uv:?}: {q:?} outside {b:?}");
            assert!(pieces.iter().any(|b| b.contains_point(q, 0.0)), "{uv:?}");
            assert!(along.lo <= q.z && q.z <= along.hi, "{uv:?}: {along:?}");
        }
    }
    let flat = s.box_over(boxed(0.5, 0.5, 0.9, 0.9)).unwrap();
    assert!(
        (flat.min().z - 1.0).abs() < 1e-9 && (flat.max().z - 1.0).abs() < 1e-9,
        "{flat:?}"
    );
}

/// Row PF7055 on a closed face: the ring drawn 20 tall with a belt bulging between the samples,
/// moved 0.5 out. Its box over the belt, on the net's own turn, on the next and across the
/// cut, holds the points; a turn on, it is the first turn's box to a rounding.
#[test]
fn a_deferred_offsets_box_holds_what_its_samples_missed_on_every_turn() {
    let Surface::Nurbs(r) = ring() else {
        unreachable!()
    };
    let g = blind_places();
    let points = r
        .points()
        .rows()
        .flat_map(|row| {
            let [x, y, _] = row[0];
            g.iter()
                .enumerate()
                .map(move |(j, &v)| {
                    let k = if j == 5 { 1.05 } else { 1.0 };
                    [k * x, k * y, 20.0 * v]
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let n = NurbsSurface::new(
        r.knot_vector(ParamAxis::U).clone(),
        blind_knots(),
        Net::new(13, g.len(), points).unwrap(),
        None,
    )
    .unwrap();
    let base = Surface::Nurbs(Arc::new(n).with_smooth_periods());
    // the ring runs anticlockwise about `z`, `u` before `v`: its normal points out. Fitted across
    // the cut, so that the base keeps its period
    let s = sampled_blind(&base, 0.5, boxed(-0.5, 0.0, 3.5, 1.0));
    let Surface::Procedural(p) = &s else {
        unreachable!()
    };
    assert!(matches!(s.domain().u, ParamDomain::Periodic { .. }));
    let net = Surface::Nurbs(Arc::clone(p.shared_net()));
    let at = |u: f64| s.point(Point2::new(u, 0.275)).x;
    let missed = net.point(Point2::new(0.0, 0.275)).x + p.net_pad();
    assert!(at(0.0) > missed + 0.01, "{} {missed}", at(0.0));
    let belt = |u0: f64, u1: f64| s.box_over(boxed(u0, 0.23, u1, 0.32)).unwrap();
    for (u0, u1) in [(0.0, 0.5), (4.0, 4.5), (3.5, 4.5), (0.0, 4.0), (4.0, 8.0)] {
        let b = belt(u0, u1);
        for uv in grid(boxed(u0, 0.23, u1, 0.32), 24) {
            let q = s.point(uv);
            assert!(b.contains_point(q, 1e-12), "{uv:?}: {q:?} outside {b:?}");
        }
    }
    let (a, b) = (belt(0.0, 0.5), belt(4.0, 4.5));
    assert!(a.min().distance(b.min()).max(a.max().distance(b.max())) < 1e-9);
}

/// Row PF7071: the gap a net's estimate stands for, proved. The sheet with the bump its samples
/// missed: the certificate holds the largest distance of the definition from the net, 0.37, and
/// is under twice it; the flat sheet's is within the aim. The net is read as the face under
/// Sample either way (its estimate is a rounding), under Prove only where the proof is within
/// the zone, else the face stands for itself. A second ask gives the same number for the same
/// work, and so does a copy that was never asked; a spent budget keeps nothing.
#[test]
fn a_deferred_nets_gap_is_proved_once_and_charged_every_time() {
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    let zone = 1e-5;
    for (high, missed) in [(0.0, false), (1.0, true)] {
        let s = sampled_blind(&bump_sheet(high), 1.0, whole);
        let Surface::Procedural(p) = &s else {
            unreachable!()
        };
        let read = |s: &Surface, proofs: Proofs| {
            let mut budget = Budget::unlimited();
            let (read, gap) =
                crate::read_as(s, &whole, zone, proofs, &mut budget, &Stop::new()).unwrap();
            (matches!(*read, Surface::Nurbs(_)), gap, budget.used())
        };
        let unasked = Surface::Procedural(Arc::new(Procedural::clone(p)));
        assert_eq!(read(&s, Proofs::Sample), (true, p.net_pad(), 0));
        // the certified readers of the net have no bound to widen it by
        assert!(s.hulls().is_none() && s.hulls_over(&whole).is_none());
        assert!(s.bezier_patches().is_none() && s.pieces_about(&whole, Point3::ORIGIN).is_none());

        let spent = p.proved_gap(&mut Budget::new(1), &Stop::new());
        assert!(
            matches!(spent, Err(SurfaceError::Exhausted(_))),
            "{spent:?}"
        );
        let stopped = || {
            let stop = Stop::new();
            stop.set();
            let mut budget = Budget::unlimited();
            let asked = p.proved_gap(&mut budget, &stop);
            assert_eq!(asked, Err(SurfaceError::Stopped));
            assert_eq!(budget.used(), 0);
        };
        stopped();

        let mut budget = Budget::unlimited();
        let gap = p.proved_gap(&mut budget, &Stop::new()).unwrap();
        // a set stop is met with the proof kept too, and so is a budget short of its work
        stopped();
        let spent = p.proved_gap(&mut Budget::new(1), &Stop::new());
        assert!(
            matches!(spent, Err(SurfaceError::Exhausted(_))),
            "{spent:?}"
        );
        let apart = grid(boxed(0.23, 0.23, 0.32, 0.32), 40)
            .into_iter()
            .map(|uv| {
                let on = p.net().point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
                s.point(uv).distance(Point3::new(on[0], on[1], on[2]))
            })
            .fold(0.0, f64::max);
        assert!(apart <= gap, "{apart} {gap}");
        if missed {
            assert!(apart > 0.3 && gap < 2.0 * apart, "{apart} {gap}");
        } else {
            assert!(gap <= zone, "{gap}");
        }
        let first = read(&s, Proofs::Prove);
        assert_eq!(first.0, !missed);
        assert_eq!(first.1, if missed { 0.0 } else { gap });
        assert!(first.2 > 0 && first.2 == budget.used(), "{first:?}");
        assert_eq!(first, read(&s, Proofs::Prove));
        assert_eq!(first, read(&unasked, Proofs::Prove));
        // what was asked is no part of the value
        assert_eq!(s, sampled_blind(&bump_sheet(high), 1.0, whole));
    }
}

/// Row PF7877: a pcurve's gap from its edge is proved on a net that states an estimate. The sheet
/// with the bump its samples missed, moved 1 up, and lines of the flat net as edges at `z = 1`:
/// the one across the bump lies 0.37 off the face, and the net with its estimate said a rounding.
/// The lines that pass the bump by are within the zone, whatever the samples missed beside them.
/// The work is the same at every ask, and a budget short of it, or a set stop, ends the search.
#[test]
fn a_pcurves_gap_on_a_deferred_net_is_proved_where_it_runs() {
    use crate::{Aim, GapError, Short, pcurve_edge_gap, pcurve_net_proof};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::vector2d::Vec2;
    let s = sampled_blind(&bump_sheet(1.0), 1.0, boxed(0.0, 0.0, 1.0, 1.0));
    let Surface::Procedural(p) = &s else {
        unreachable!()
    };
    let zone = 1e-5;
    let over = Extent1d::new(0.0, 1.0).unwrap();
    // the line `v` of the face over `u` in 0..1, and the flat net's own line there
    let ask = |v: f64, budget: &mut Budget, stop: &Stop| {
        let flat = Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).unwrap();
        let edge = Line::through(
            Point3::new(0.0, 100.0 * v, 1.0),
            Point3::new(100.0, 100.0 * v, 1.0),
        )
        .unwrap();
        let (pc, c) = (Curve2::Line(flat), Curve::Line(edge));
        let gap = pcurve_edge_gap(&s, &pc, &c, &over, Aim::Width(zone / 64.0), budget, stop);
        (gap, pcurve_net_proof(&s, &pc, &over))
    };
    let truth = |v: f64| {
        (0..=1000)
            .map(|i| f64::from(i) / 1000.0)
            .map(|u| {
                s.point(Point2::new(u, v))
                    .distance(Point3::new(100.0 * u, 100.0 * v, 1.0))
            })
            .fold(0.0, f64::max)
    };
    for (v, missed) in [(0.275, true), (0.0, false), (0.6, false), (1.0, false)] {
        let mut budget = Budget::unlimited();
        let (gap, proof) = ask(v, &mut budget, &Stop::new());
        let (gap, (pad, work)) = (gap.unwrap(), proof.unwrap());
        let off = truth(v);
        assert_eq!(off > 0.3, missed, "{v}: {off}");
        assert!(
            gap.lower() <= off && off <= gap.upper(),
            "{v}: {off} {gap:?}"
        );
        // the estimate says a rounding everywhere
        assert!(p.net_pad() < zone / 10.0, "{}", p.net_pad());
        assert_eq!(pad > zone, missed, "{v}: {pad}");
        assert_eq!(gap.upper() > zone, missed, "{v}: {gap:?}");
        assert!(work > 0 && work <= budget.used(), "{v}: {work}");
        let mut again = Budget::unlimited();
        assert_eq!(ask(v, &mut again, &Stop::new()).0.unwrap(), gap);
        assert_eq!(again.used(), budget.used());
        let short = ask(v, &mut Budget::new(work - 1), &Stop::new()).0;
        assert!(
            matches!(
                short,
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                })
            ),
            "{v}: {short:?}"
        );
        let stop = Stop::new();
        stop.set();
        let stopped = ask(v, &mut Budget::unlimited(), &stop).0;
        assert!(
            matches!(
                stopped,
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                })
            ),
            "{v}: {stopped:?}"
        );
    }
}

/// Row PF7877 (review 1243G): one parameter of a pcurve is a range too, and has no piece between
/// two cuts. The gap there is the point's own, on the sampled sheet and on the bump sheet read as
/// its own net: nothing looked at was once said to be nothing off. The same on a surface that has
/// proved nothing yet and on one that has proved every piece.
#[test]
fn a_pcurves_gap_at_one_parameter_is_the_points_own() {
    use crate::{Aim, pcurve_edge_gap, pcurve_net_proof};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::vector2d::Vec2;
    let (fresh, base) = (
        || sampled_blind(&bump_sheet(1.0), 1.0, boxed(0.0, 0.0, 1.0, 1.0)),
        bump_sheet(1.0),
    );
    let aim = Aim::Width(1e-7);
    let line = |v: f64, z: f64| {
        let flat = Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).unwrap();
        let edge = Line::through(
            Point3::new(0.0, 100.0 * v, z),
            Point3::new(100.0, 100.0 * v, z),
        )
        .unwrap();
        (Curve2::Line(flat), Curve::Line(edge))
    };
    let warm = fresh();
    let every = Extent1d::new(0.0, 1.0).unwrap();
    for v in [0.1, 0.24, 0.255, 0.275, 0.29, 0.31, 0.6] {
        assert!(pcurve_net_proof(&warm, &line(v, 1.0).0, &every).is_some());
    }
    for (u, v, high) in [
        (0.275, 0.275, true),
        (0.6, 0.275, false),
        (0.0, 0.275, false),
        (0.275, 1.0, false),
    ] {
        let here = Extent1d::point(u).unwrap();
        let cold = fresh();
        let mut before = None;
        for s in [&cold, &warm] {
            let (pc, c) = line(v, 1.0);
            let off = s
                .point(Point2::new(u, v))
                .distance(Point3::new(100.0 * u, 100.0 * v, 1.0));
            assert_eq!(off > 0.3, high, "{u} {v}: {off}");
            let mut budget = Budget::unlimited();
            let gap = pcurve_edge_gap(s, &pc, &c, &here, aim, &mut budget, &Stop::new()).unwrap();
            assert!(
                gap.lower() <= off && off <= gap.upper(),
                "{u} {v}: {off} {gap:?}"
            );
            let (pad, work) = pcurve_net_proof(s, &pc, &here).unwrap();
            assert!(pad >= off - 1e-9 && work > 0, "{u} {v}: {off} {pad} {work}");
            assert_eq!(pad > 0.3, high, "{u} {v}: {pad}");
            assert!(work <= budget.used());
            let got = (gap, pad, work, budget.used());
            assert_eq!(*before.get_or_insert(got), got, "{u} {v}");
        }
        let (pc, c) = line(v, 0.0);
        let off = base
            .point(Point2::new(u, v))
            .distance(Point3::new(100.0 * u, 100.0 * v, 0.0));
        let mut budget = Budget::unlimited();
        let gap = pcurve_edge_gap(&base, &pc, &c, &here, aim, &mut budget, &Stop::new()).unwrap();
        assert!(
            gap.lower() <= off && off <= gap.upper(),
            "{u} {v}: {off} {gap:?}"
        );
        assert!(gap.width() <= 1e-7, "{u} {v}: {gap:?}");
        assert_eq!(gap.lower() > 0.3, high, "{u} {v}: {gap:?}");
    }
}

/// Row PF7071 (review 1222yP): a net whose weights are one number is read as the rational
/// surface it is, made of its stored products. The unit square at `z = 0` moved by `d =
/// 1.00003`, its written net the square at `z = d`: at weight 1 it is the offset. At `2^-1060`
/// a product keeps 14 bits, `w d` rounds to `w`, and the net lies at `z = 1`, 3e-5 off, past the
/// zone. Prove states no less than that and reads the face itself; a net not deferred is not
/// certified within what it claims.
#[test]
fn a_net_of_one_tiny_weight_is_bounded_by_its_stored_products() {
    let (d, zone) = (1.00003, 1e-5);
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    let square = |z: f64, w: Option<f64>| {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, 0.0, z], [0.0, 1.0, z], [1.0, 0.0, z], [1.0, 1.0, z]];
        let weights = w.map(|w| Net::new(2, 2, vec![w; 4]).unwrap());
        NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), weights).unwrap()
    };
    let written = |w: f64, stated: f64, deferred: bool| {
        Offset::from_written(
            Surface::Nurbs(Arc::new(square(0.0, None))),
            Length::from_mm(d),
            square(d, Some(w)),
            OffsetWritten {
                place: Affine::IDENTITY,
                aim: zone,
                stated,
                ended: Ended::Within,
                deferred,
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for (w, holds) in [(1.0, true), (f64::from_bits(1 << 14), false)] {
        let p = Procedural::new(written(w, 0.0, true).unwrap()).unwrap();
        let on = p.net().point([0.0, 0.0], [Approach::Above; 2]).unwrap();
        let off = (on[2] - d).abs();
        assert_eq!(off < 1e-12, holds, "{w:e} {off:e}");
        let gap = p
            .proved_gap(&mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert!(gap >= off, "{w:e}: {gap:e} {off:e}");
        let face = Surface::Procedural(Arc::new(p));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (read, _) =
            crate::read_as(&face, &whole, zone, Proofs::Prove, &mut budget, &stop).unwrap();
        assert_eq!(matches!(*read, Surface::Nurbs(_)), holds, "{w:e}");
        // the writing side: the bound a certified net is kept with
        match written(w, zone, false) {
            Ok(o) => assert!(o.bound() >= off, "{w:e}: {:e}", o.bound()),
            Err(e) => assert!(!holds, "{w:e}: {e:?}"),
        }
    }
}

/// Row PF7071 (review 1222yP): whether an offset is a point at a place is proved or said to be
/// undecided, and never read from what a sampled net states. A flat triangle `(u v, v, 0)`,
/// one point along `u` at `v = 0`, moved 1 up. Off that line two points of the definition show
/// it is none. On it a net fitted under Prove shows one within a reach past twice its bound; at
/// reach 0 any bound leaves it open, and a sampled net's estimate always does. An answer does
/// not hang on whether the net's gap was proved before.
#[test]
fn an_offsets_collapse_is_proved_or_undecided() {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0; 3], [0.0, 1.0, 0.0], [0.0; 3], [1.0, 1.0, 0.0]];
    let base = NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap();
    let base = Surface::Nurbs(Arc::new(base));
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let o = Offset::regular_on(
            base.clone(),
            Length::from_mm(1.0),
            whole,
            (whole, &WholeBox),
            (1e-5, proofs),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let p = Arc::new(Procedural::new(o).unwrap());
        let s = Surface::Procedural(Arc::clone(&p));
        let ask = || {
            [(0.5, 1e-3), (0.0, 1e-3), (0.0, 0.0)]
                .map(|(v, reach)| s.collapse(Point2::new(0.5, v), reach).ok())
        };
        let cold = ask();
        assert_eq!(cold[0], Some(Collapse::Neither), "{proofs:?}");
        let sampled = proofs == Proofs::Sample;
        assert_eq!(cold[1], (!sampled).then_some(Collapse::U), "{proofs:?}");
        if sampled || p.net_pad() > 0.0 {
            assert_eq!(cold[2], None, "{proofs:?}");
        }
        assert!(s.may_collapse(Point2::new(0.5, 0.0), 0.0).unwrap());
        assert!(!s.may_collapse(Point2::new(0.5, 0.5), 1e-3).unwrap());
        p.proved_gap(&mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(cold, ask(), "{proofs:?}");
    }
}

/// PF7071: a pole row the placement carries onto the origin. The base's row stands at `x = c`, so
/// what is left of a point there after the placement is the rounding of `c`, and nothing in the
/// placed numbers says how large that was: two readings of the one point differ, and only their
/// enclosures say that they may be the same.
#[test]
fn a_pole_row_placed_onto_the_origin_is_not_taken_for_a_line() {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    // S(u, v) = (x + u v, v, 0), one point along v = 0; or with u and v exchanged, along u = 0
    let net = |x: f64, exchanged: bool| {
        let (a, b) = ([x, 0.0, 0.0], [x, 1.0, 0.0]);
        let end = [x + 1.0, 1.0, 0.0];
        let points = if exchanged {
            vec![a, a, b, end]
        } else {
            vec![a, b, a, end]
        };
        NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
    };
    for c in [0.1, 0.3, 1.1, 3.1, 7.7, 1000.1] {
        for (exchanged, deferred) in [(false, true), (true, true), (false, false), (true, false)] {
            // the exchange turns the normal over
            let up = if exchanged { -1.0 } else { 1.0 };
            let o = Offset::from_written(
                Surface::Nurbs(Arc::new(net(c, exchanged))),
                Length::from_mm(1.0),
                net(0.0, exchanged),
                OffsetWritten {
                    place: Affine::translation(Vec3::new(-c, 0.0, -up)),
                    aim: 1e-5,
                    stated: 1e-10,
                    ended: Ended::Within,
                    deferred,
                },
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let s = Surface::Procedural(Arc::new(Procedural::new(o).unwrap()));
            let at = |along: f64, across: f64| {
                if exchanged {
                    Point2::new(across, along)
                } else {
                    Point2::new(along, across)
                }
            };
            let case = format!("c = {c}, exchanged {exchanged}, deferred {deferred}");
            assert!(
                matches!(
                    s.collapse(at(0.5, 0.0), 0.0),
                    Err(SurfaceError::Collapse(CollapseCause::NotCertified { .. }))
                ),
                "{case}"
            );
            assert!(s.may_collapse(at(0.5, 0.0), 0.0).unwrap(), "{case}");
            // off the pole the line is as long as `across`: its far end stands half that from
            // the middle, and is proved to, down to a millionth
            for across in [0.5, 1e-3, 1e-6] {
                let uv = at(0.5, across);
                assert_eq!(s.collapse(uv, 0.0).unwrap(), Collapse::Neither, "{case}");
                assert!(!s.may_collapse(uv, 0.4 * across).unwrap(), "{case}");
                assert!(s.may_collapse(uv, 2.0 * across).unwrap(), "{case}");
            }
        }
    }
}

/// PF9436: an enclosure from the base's breaks alone is the one from the fit's whole source, bit
/// for bit, and [`Offset::jet_beside`] refuses a box of no width on an inner break only, on an
/// offset read either way.
#[test]
fn an_enclosure_needs_the_breaks_and_no_joints() {
    let base = bend_then_straight();
    let d = base.domain();
    let over = |p: ParamDomain| match p {
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        _ => panic!("a bounded net"),
    };
    let ((u0, u1), (v0, v1)) = (over(d.u), over(d.v));
    let whole = boxed(u0, v0, u1, v1);
    let plain = try_offset(&base, 0.1, whole, 1e-3).unwrap();
    for o in [plain.reversed(ParamAxis::U), plain] {
        let own = o.over();
        let source = Source::new(o.def(), own).unwrap();
        let inner = source.breaks(ParamAxis::U).to_vec();
        assert!(!inner.is_empty());
        let (lo, hi) = (own.min(), own.max());
        let v = 0.5 * (lo.y + hi.y);
        let mut read = 0;
        for i in 0..8_u8 {
            let at = |k: f64| lo.x + (hi.x - lo.x) * k / 8.0;
            let (a, b) = (at(f64::from(i)), at(f64::from(i) + 1.0));
            for uv in [
                boxed(a, v, b, v),
                boxed(a, lo.y, b, hi.y),
                boxed(a, lo.y, a, hi.y),
            ] {
                let full = crate::approximate::jet_of(&Source::new(o.def(), uv).unwrap(), uv);
                let same = |x: Option<crate::patch::Jet>, y: Option<crate::patch::Jet>| {
                    assert_eq!(format!("{x:?}"), format!("{y:?}"));
                };
                same(o.defining_jet(uv), full);
                if !inner.contains(&uv.min().x) || uv.min().x < uv.max().x {
                    same(o.jet_beside(uv), full);
                    read += 1;
                }
            }
        }
        assert!(read > 0);
        for &k in &inner {
            assert!(o.jet_beside(boxed(k, lo.y, k, hi.y)).is_none(), "{k}");
        }
    }
}

/// The first partials an offset is read by ([`Offset::moved_jet`]) lie in the definition's own
/// enclosure and beside its series, on nets and on analytic bases, turned, placed and far out; and
/// [`Surface::jets`] gives the same bits (row PF12031).
#[test]
fn first_partials_are_read_from_the_bases_second() {
    let far = Affine::translation(Vec3::new(1e5, -1e5, 1e5));
    let bent = boxed(0.05, 0.05, 0.95, 0.95);
    let torus = Surface::Torus(
        Torus::new(
            tilted(),
            Length::from_mm(9.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let weighted = rational(
        2,
        1,
        &[
            &[([0.0, 0.0, 0.0], 1.0), ([0.0, 4.0, 1.0], 1.0)],
            &[([2.0, 0.0, 2.0], 0.7), ([2.0, 4.0, 3.0], 1.4)],
            &[([4.0, 0.0, 0.0], 1.0), ([4.0, 4.0, 0.0], 2.0)],
        ],
    );
    for (base, over) in [
        (biquadratic(), bent),
        (weighted, bent),
        (torus, boxed(0.2, 0.3, 1.9, 2.1)),
    ] {
        let made = offset(&base, 0.25, over);
        let turned = made.reversed(ParamAxis::U).0;
        let both = turned.reversed(ParamAxis::V).0;
        let moved = made.transformed(&far).unwrap().0;
        for p in [made, turned, both, moved] {
            let Definition::Offset(o) = p.definition() else {
                panic!("an offset");
            };
            let size = if *o.place() == Affine::IDENTITY {
                10.0
            } else {
                1e5
            };
            let on = o.over();
            let surface = Surface::Procedural(Arc::new(p.clone()));
            let mut kept = surface.jets::<1>();
            for uv in grid(on, 6).into_iter().chain(grid(on, 6)) {
                for side in [ABOVE, [Approach::Below; 2]] {
                    let j = p.jet::<1>(uv, side);
                    assert_eq!(kept.jet(uv, side), j, "{uv:?}");
                    let series = series::jet::<1>(&(o.def(), side), uv);
                    let held = o.partials_enclosed(uv, side);
                    for (i, k) in [(0, 0), (1, 0), (0, 1)] {
                        let (a, b) = (j.get(i, k).unwrap(), series.get(i, k).unwrap());
                        assert!(
                            (a - b).length() <= 4e-15 * size,
                            "{uv:?} {i}{k}: {a:?} {b:?}"
                        );
                        for (x, e) in [a.x, a.y, a.z].into_iter().zip(held.get(i, k).unwrap()) {
                            let off = (e.lo - x).max(x - e.hi);
                            assert!(off <= 1e-15 * size, "{uv:?} {i}{k}: {x} in {e:?}");
                        }
                    }
                }
            }
        }
    }
}

/// A fold in one corner that both screens pass over: `(u (1 - a v), v (1 - a u), 0)` has the
/// signed Jacobian `1 - a (u + v)`, so for `a > 1/2` it turns over at the corner `(1, 1)`, while
/// every row and column of its net still advances. [`crate::nurbs_health`] reads at points and
/// [`crate::net_turns_back`] reads the net; only [`Offset::defined_over`], run on from the sound
/// quarter of the square, tells it from the flat copies below `1/2`.
#[test]
fn a_folded_corner_past_both_screens_is_not_defined() {
    for (a, defined) in [(0.2, true), (0.499, true), (0.51, false), (0.8, false)] {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |u: f64, v: f64| [u * (1.0 - a * v), v * (1.0 - a * u), 0.0];
        let net = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
        let s = NurbsSurface::new(k(), k(), Net::new(2, 2, net).unwrap(), None).unwrap();
        assert!(defined || crate::nurbs_health(&s).is_healthy(), "{a}");
        assert!(!crate::net_turns_back(&s), "{a}");
        let said = Offset::defined_over(
            &Surface::Nurbs(Arc::new(s)),
            boxed(0.0, 0.0, 1.0, 1.0),
            boxed(0.0, 0.0, 0.5, 0.5),
            &mut Budget::new(50_000_000),
            &Stop::new(),
        );
        match said {
            Ok(()) => assert!(defined, "{a}"),
            Err(ProceduralError::Unbounded { .. }) => assert!(!defined, "{a}"),
            Err(e) => panic!("{a}: {e:?}"),
        }
    }
}

/// The unit normal's enclosure (#1593) holds `m / |m|` for every `m` tried in the box, its ends and
/// corners too; it is the axis itself where the other two are 0, and the whole range where the box
/// holds 0.
#[test]
fn a_unit_vector_s_enclosure_holds_it_and_is_one_on_an_axis() {
    let spans = [
        (-3.0, -1.0),
        (-1.0, 2.0),
        (-0.5, 0.0),
        (0.0, 0.0),
        (0.0, 1e-9),
        (0.5, 0.5),
        (2.0, 7.0),
    ];
    let steps = [0.0, 0.3, 0.5, 1.0];
    for x in spans {
        for y in spans {
            for z in spans {
                let n = unit_over([x, y, z].map(|(a, b)| Ivl::new(a, b)));
                for (a, b, c) in steps
                    .iter()
                    .flat_map(|&a| steps.iter().map(move |&b| (a, b)))
                    .flat_map(|(a, b)| steps.iter().map(move |&c| (a, b, c)))
                {
                    let at = |(lo, hi): (f64, f64), t: f64| lo + t * (hi - lo);
                    let m = [at(x, a), at(y, b), at(z, c)];
                    let len = m.iter().map(|c| c * c).sum::<f64>().sqrt();
                    if len == 0.0 {
                        continue;
                    }
                    for (e, c) in n.iter().zip(m) {
                        let (c, off) = (c / len, 4.0 * f64::EPSILON);
                        assert!(e.lo <= c + off && c - off <= e.hi, "{c} in {e:?} of {m:?}");
                    }
                }
            }
        }
    }
    let flat = unit_over([Ivl::from(0.0), Ivl::from(0.0), Ivl::new(1.0, 900.0)]);
    assert!(1.0 - flat[2].lo <= 1e-15 && flat[2].hi == 1.0, "{flat:?}");
    let any = unit_over([Ivl::new(-1.0, 1.0); 3]);
    assert!(any.iter().all(|c| (c.lo, c.hi) == (-1.0, 1.0)), "{any:?}");
}
