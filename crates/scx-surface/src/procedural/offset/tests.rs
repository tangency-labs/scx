// Written for solidcorex. Apache-2.0.
//! The offset kind against closed forms: a plane, a sphere (`r + d`), a cylinder and a torus
//! (minor radius `r + d`) with the net within its bound at sampled points; the pin's plane
//! and nesting truths; a biquadratic base's partials to third order against its closed form;
//! reversal and affine maps; the fold check's refusals past the least radius of curvature
//! and its undecided case; and the typed refusals.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::*;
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
    let (read, gap) = crate::read_as(&face, &over, AIM);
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
        (AIM, Proofs::Prove),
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
    let (joints_u, kinks_u) = joints(&base, ParamAxis::U, over.x_interval());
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
        scx_nurbs_surface::Boundary::UMax,
        0.5,
        crate::extend::ContinueAs::Ruled,
    )
    .unwrap();
    let over = ruled.to;
    let (joints_u, kinks_u) = joints(&ruled.extended.surface, ParamAxis::U, over.x_interval());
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
        assert_eq!(joints(&base, ParamAxis::U, over.x_interval()).0, vec![4.0]);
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
            joints(&base, ParamAxis::U, over.x_interval()).0,
            vec![4.0 + turn]
        );
        assert_eq!(
            breaks(&base, ParamAxis::U, over.x_interval()),
            vec![4.0 + turn]
        );
        let o = try_offset(&base, 1.0, over, 1e-5).unwrap();
        assert!(o.proof().is_certified(), "{:?}", o.proof());
        assert!(o.bound() <= 1e-5);
    }
    let across = boxed(6.5, 0.0, 9.5, 1.0);
    assert_eq!(
        joints(&base, ParamAxis::U, across.x_interval()).0,
        vec![7.0, 9.0]
    );
    assert_eq!(
        breaks(&base, ParamAxis::U, across.x_interval()),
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
    assert_eq!(joints(&wide, ParamAxis::U, over.x_interval()).0, vec![1.0]);
    assert_eq!(
        joints(&wide, ParamAxis::V, over.y_interval()).0,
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
            let src = Source::new(fast.def(), whole);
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
