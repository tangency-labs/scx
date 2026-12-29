// Written for solidcorex. Apache-2.0.
//! The certificates against closed forms: exact rational forms proved, perturbed ones
//! refuted with a witness whose bound is at most its true distance, and every proved bound
//! at least the largest sampled distance (research 75 §8.2, MK10's row).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::*;
use crate::cone::Cone;
use crate::cylinder::Cylinder;
use crate::error::SurfaceError;
use crate::nurbs_invert::invert;
use crate::plane::Plane;
use crate::sphere::Sphere;
use crate::surface::Surface;
use crate::torus::Torus;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc(x: f64) -> Accuracy {
    Accuracy::new(mm(x)).unwrap()
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn curve(points: &[[f64; 4]], degree: usize, knots: &[f64]) -> NurbsCurve<3> {
    let pts = points.iter().map(|&[x, y, z, _]| [x, y, z]).collect();
    let w = points.iter().map(|p| p[3]).collect();
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        pts,
        Some(w),
    )
    .unwrap()
}

fn point(c: &NurbsCurve<3>, t: f64) -> Point3 {
    let p = c.point(t, Approach::Above).unwrap();
    Point3::new(p[0], p[1], p[2])
}

// ---------------------------------------------------------------- on_analytic

fn analytic(n: &NurbsSurface<3>, k: &Analytic, tol: Accuracy) -> Proof<Point2> {
    on_analytic(n, k, tol, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn ext(u: (f64, f64), v: (f64, f64)) -> Extent2d {
    Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
}

/// The largest closed-form distance from `kind` over a 41 x 41 grid of `n`'s domain.
fn largest_from(n: &NurbsSurface<3>, kind: &Surface) -> f64 {
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let (tu, tv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let (u0, u1) = (tu[0], tu[tu.len() - 1]);
    let (v0, v1) = (tv[0], tv[tv.len() - 1]);
    let mut worst = 0.0_f64;
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = Point2::new(
                u0 + (u1 - u0) * f64::from(i) / 40.0,
                v0 + (v1 - v0) * f64::from(j) / 40.0,
            );
            worst = worst.max(from_kind(kind, s.point(uv)));
        }
    }
    worst
}

/// The distance of `p` from the cylinder `kind`, in closed form.
fn from_kind(kind: &Surface, p: Point3) -> f64 {
    let Surface::Cylinder(c) = kind else {
        panic!("a cylinder");
    };
    let f = c.frame();
    let d = p - f.origin();
    let z = f.z().as_vec();
    let radial = d - z * d.dot(z);
    (radial.length() - c.radius().mm()).abs()
}

/// Every analytic kind's exact rational image is proved on the kind, its bound rounding;
/// another radius is refuted.
#[test]
fn every_kind_s_exact_image_is_proved() {
    let f = frame([1.5, -2.0, 0.7], [0.3, -0.4, 0.86]);
    let kinds = [
        (Surface::Plane(Plane::new(f)), ext((-3.0, 4.0), (-1.0, 2.0))),
        (
            Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Forward).unwrap()),
            ext((0.2, 3.5), (-1.0, 4.0)),
        ),
        (
            Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Reversed).unwrap()),
            ext((0.2, 3.5), (-1.0, 4.0)),
        ),
        (
            Surface::Cone(Cone::new(f, mm(2.0), 0.4, Sense::Forward).unwrap()),
            ext((0.0, 0.4), (-1.0, 3.0)),
        ),
        (
            Surface::Cone(Cone::new(f, mm(2.0), 0.4, Sense::Reversed).unwrap()),
            ext((0.0, 0.4), (-1.0, 3.0)),
        ),
        (
            Surface::Sphere(Sphere::new(f, mm(3.0), Sense::Forward).unwrap()),
            ext((0.05, 0.3), (0.3, 0.7)),
        ),
        (
            Surface::Torus(Torus::new(f, mm(5.0), mm(1.5), Sense::Forward).unwrap()),
            ext((0.1, 0.3), (-0.1, 0.3)),
        ),
    ];
    for (s, over) in kinds {
        let n = s.to_nurbs(&over).unwrap();
        let k = Analytic::of(&s).unwrap();
        let Proof::Proved { bound } = analytic(&n, &k, acc(1e-9)) else {
            panic!("{s:?} is proved");
        };
        assert!(bound.mm() <= 1e-9, "{s:?}: {bound:?}");
    }
    assert!(
        Analytic::of(&Surface::Nurbs(Arc::new(
            Surface::Plane(Plane::new(f))
                .to_nurbs(&ext((0.0, 1.0), (0.0, 1.0)))
                .unwrap()
        )))
        .is_none()
    );
    let c = Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Forward).unwrap());
    let n = c.to_nurbs(&ext((0.2, 1.5), (-1.0, 4.0))).unwrap();
    let wider = Surface::Cylinder(Cylinder::new(f, mm(2.51), Sense::Forward).unwrap());
    let Proof::Refuted { by, .. } = analytic(&n, &Analytic::of(&wider).unwrap(), acc(1e-6)) else {
        panic!("another radius is refuted");
    };
    assert!(1e-6 < by.mm() && by.mm() <= 0.01 * (1.0 + 1e-9), "{by:?}");
}

/// A cone's exact image up to its apex, whole turn and part: proved at the tolerance, the
/// pieces at the apex bounded by their distance from it, halved only towards it, so the
/// budget stays small; a wider angle is refuted.
#[test]
fn a_cone_through_its_apex_is_proved() {
    let f = frame([1.5, -2.0, 0.7], [0.3, -0.4, 0.86]);
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = Cone::new(f, mm(2.0), -0.6, sense).unwrap();
        let apex = 2.0 / fmath::tan(0.6);
        for over in [ext((0.0, 1.0), (0.0, apex)), ext((0.1, 0.35), (1.0, apex))] {
            let s = Surface::Cone(c);
            let n = s.to_nurbs(&over).unwrap();
            let k = Analytic::of(&s).unwrap();
            let mut budget = Budget::unlimited();
            let proof = on_analytic(&n, &k, acc(5e-7), &mut budget, &Stop::new()).unwrap();
            let Proof::Proved { bound } = proof else {
                panic!("{over:?}: {proof:?}");
            };
            assert!(bound.mm() <= 5e-7, "{bound:?}");
            assert!(budget.used() < 4096, "{}", budget.used());
            let wider = Surface::Cone(Cone::new(f, mm(2.0), -0.61, sense).unwrap());
            let proof = analytic(&n, &Analytic::of(&wider).unwrap(), acc(5e-7));
            assert!(matches!(proof, Proof::Refuted { .. }), "{proof:?}");
        }
    }
}

/// A rational cylinder with one interior control point moved out by 1e-3: refuted at 1e-6,
/// the witness's bound above the tolerance and at most its true distance; proved at 1e-2, the
/// bound at least the largest sampled distance.
#[test]
fn a_perturbed_cylinder_is_refuted_and_bounded() {
    let f = frame([1.5, -2.0, 0.7], [0.3, -0.4, 0.86]);
    let s = Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Forward).unwrap());
    let base = s.to_nurbs(&ext((0.2, 1.5), (-1.0, 4.0))).unwrap();
    let (rows, cols) = (base.points().nrows(), base.points().ncols());
    let mut pts = base.points().points().to_vec();
    // An interior point of the net, moved along its radial direction.
    let at = (rows / 2) * cols + cols / 2;
    let p = Point3::new(pts[at][0], pts[at][1], pts[at][2]);
    let z = f.z().as_vec();
    let d = p - f.origin();
    let out = (d - z * d.dot(z)).normalized().unwrap().as_vec() * 1e-3;
    pts[at] = [p.x + out.x, p.y + out.y, p.z + out.z];
    let n = NurbsSurface::new(
        base.knot_vector(ParamAxis::U).clone(),
        base.knot_vector(ParamAxis::V).clone(),
        Net::new(rows, cols, pts).unwrap(),
        base.weights().cloned(),
    )
    .unwrap();
    let k = Analytic::of(&s).unwrap();
    let Proof::Refuted { at, by } = analytic(&n, &k, acc(1e-6)) else {
        panic!("the bump is refuted");
    };
    let truth = from_kind(&s, Surface::Nurbs(Arc::new(n.clone())).point(at));
    assert!(1e-6 < by.mm() && by.mm() <= truth, "{by:?} {truth}");
    let Proof::Proved { bound } = analytic(&n, &k, acc(1e-2)) else {
        panic!("the bump is within 1e-2");
    };
    let seen = largest_from(&n, &s);
    assert!(
        seen > 1e-5 && seen <= bound.mm() && bound.mm() <= 1e-2,
        "{seen} {bound:?}"
    );
}

/// `n` with the weights of its first line along v scaled by `sqrt(r)` and of its last by
/// `1 / sqrt(r)` (a net one span along v of degree 1): the same surface, its pace along v
/// crushed toward `v`'s start (row `PF1835`).
fn reweighted(n: &NurbsSurface<3>, r: f64) -> NurbsSurface<3> {
    let cols = n.points().ncols();
    let w = n
        .weights()
        .unwrap()
        .points()
        .iter()
        .enumerate()
        .map(|(k, w)| {
            if k % cols == 0 {
                w * r.sqrt()
            } else {
                w / r.sqrt()
            }
        })
        .collect();
    NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        n.points().clone(),
        Some(Net::new(n.points().nrows(), cols, w).unwrap()),
    )
    .unwrap()
}

/// A cylinder's exact net reweighted along its rulings is the same cylinder: proved within
/// rounding for every scale, its weights levelled exactly first (row `PF1835`; on main the
/// bound grew as the scale squared, `6.7e-6` at `1e4`, and was undecided from about `1e10`).
/// A wider radius is refuted with a witness that is a point of the reweighted net at least
/// `by` off it.
#[test]
fn a_reweighted_cylinder_is_proved_and_its_witness_is_its_own() {
    let f = frame([1.5, -2.0, 0.7], [0.3, -0.4, 0.86]);
    let s = Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Forward).unwrap());
    let base = s.to_nurbs(&ext((0.2, 3.5), (-1.0, 4.0))).unwrap();
    assert_eq!(base.points().ncols(), 2);
    let k = Analytic::of(&s).unwrap();
    for r in [1e2, 1e6, 1e10, 1e15, 1e20, 1e30] {
        let n = reweighted(&base, r);
        let Proof::Proved { bound } = analytic(&n, &k, acc(1e-9)) else {
            panic!("{r:e} is proved");
        };
        assert!(bound.mm() <= 1e-12, "{r:e}: {bound:?}");
    }
    let wider = Surface::Cylinder(Cylinder::new(f, mm(2.51), Sense::Forward).unwrap());
    let n = reweighted(&base, 1e20);
    let Proof::Refuted { at, by } = analytic(&n, &Analytic::of(&wider).unwrap(), acc(1e-6)) else {
        panic!("another radius is refuted");
    };
    let truth = from_kind(&wider, Surface::Nurbs(Arc::new(n)).point(at));
    assert!(1e-6 < by.mm() && by.mm() <= truth, "{by:?} {truth}");
}

// ---------------------------------------------------------------- span_bound

/// The circle of radius `r` about the z axis at height `z`, a quarter turn from the x axis:
/// one rational quadratic arc.
fn rail_arc(r: f64, z: f64) -> NurbsCurve<3> {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    curve(
        &[[r, 0.0, z, 1.0], [r, r, z, h], [0.0, r, z, 1.0]],
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
    )
}

/// The cylinder of radius 10 about the z axis, as its exact NURBS image over a half turn
/// (`u` is arc length) and heights 0 to 6.
fn wall() -> (Surface, NurbsSurface<3>) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = Surface::Cylinder(Cylinder::new(f, mm(10.0), Sense::Forward).unwrap());
    let u = (0.0, 10.0 * core::f64::consts::PI);
    let n = s.to_nurbs(&ext(u, (0.0, 6.0))).unwrap();
    (s, n)
}

fn node(n: &NurbsSurface<3>, rail: &NurbsCurve<3>, t: f64) -> Node {
    let foot = invert(
        n,
        point(rail, t),
        None,
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .into_foot();
    Node { t, uv: foot.at }
}

fn bound_of(n: &NurbsSurface<3>, rail: &NurbsCurve<3>, tol: f64) -> f64 {
    let (a, b) = (node(n, rail, 0.0), node(n, rail, 1.0));
    match span_bound(
        n,
        rail,
        a,
        b,
        acc(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    {
        SpanBound::Bounded(b) => b.mm(),
        SpanBound::Unbounded => panic!("a bound holds"),
    }
}

/// A rail circle 0.5 outside the cylinder: the bound is at least the exact distance 0.5 and
/// within the tolerance just above it; a rail on the cylinder is bounded by rounding; a free
/// cubic rail's bound is at least its largest sampled distance from the cylinder.
#[test]
fn span_bound_lies_above_the_exact_distance() {
    let (s, n) = wall();
    let off = bound_of(&n, &rail_arc(10.5, 3.0), 0.5005);
    assert!((0.5..=0.5005).contains(&off), "{off}");
    let on = bound_of(&n, &rail_arc(10.0, 3.0), 1e-6);
    assert!(on <= 1e-6, "{on}");
    let free = curve(
        &[
            [10.2, 0.0, 1.0, 1.0],
            [10.2, 5.6, 2.0, 1.0],
            [5.6, 10.2, 3.0, 1.0],
            [0.0, 10.2, 4.0, 1.0],
        ],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    let b = bound_of(&n, &free, 0.3);
    let seen = (0..=200)
        .map(|i| from_kind(&s, point(&free, f64::from(i) / 200.0)))
        .fold(0.0, f64::max);
    assert!(seen <= b && b < 1.0, "{seen} {b}");
}

/// One certificate over several spans of a rail gives each span `span_bound`'s bound and
/// budget, bit for bit, though it builds the patches once.
#[test]
fn span_certificate_matches_span_bound_over_spans() {
    let (_, n) = wall();
    let rail = curve(
        &[
            [10.2, 0.0, 1.0, 1.0],
            [10.2, 5.6, 2.0, 1.0],
            [5.6, 10.2, 3.0, 1.0],
            [0.0, 10.2, 4.0, 1.0],
        ],
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    let nodes: Vec<Node> = (0..=4)
        .map(|i| node(&n, &rail, f64::from(i) / 4.0))
        .collect();
    let mut shared = SpanCertificate::new(&n, &rail);
    for w in nodes.windows(2) {
        let (a, b) = (w[0], w[1]);
        let (mut one, mut many) = (Budget::unlimited(), Budget::unlimited());
        let alone = span_bound(&n, &rail, a, b, acc(0.3), &mut one, &Stop::new()).unwrap();
        let got = shared
            .bound(a, b, acc(0.3), &mut many, &Stop::new())
            .unwrap();
        assert_eq!(alone, got);
        assert_eq!(one.used(), many.used());
    }
}

/// A node off the rail's domain or the surface's is refused, typed.
#[test]
fn span_bound_refuses_nodes_off_the_domains() {
    let (_, n) = wall();
    let rail = rail_arc(10.5, 3.0);
    let a = node(&n, &rail, 0.0);
    let b = node(&n, &rail, 1.0);
    let run = |a: Node, b: Node| {
        span_bound(
            &n,
            &rail,
            a,
            b,
            acc(0.6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(Node { t: 1.5, ..b }, a),
        Err(SurfaceError::OffRail { at }) if at == 1.5
    ));
    assert!(matches!(
        run(
            a,
            Node {
                uv: Point2::new(a.uv.x, 99.0),
                ..b
            }
        ),
        Err(SurfaceError::OutsideDomain {
            axis: ParamAxis::V,
            ..
        })
    ));
}

/// A span whose end node is off its rail point by more than the tolerance keeps the bound of
/// each piece that end bounds: that end stays an end of one half, so no halving brings the
/// piece within (the pin's `bound_reaching`, solidcore#25084; PF4820, where a dense polyline
/// rail's cuts slid off the skin and each was halved twelve deep). Rail on the cylinder, its
/// last node lifted 0.5 along the axis: the bound is at least that 0.5, and the span is not
/// halved (one budget unit for the span and one for each piece its cut at the cylinder's
/// middle knot line makes).
#[test]
fn a_piece_with_an_end_off_its_rail_point_is_not_halved() {
    let (_, n) = wall();
    let rail = rail_arc(10.0, 3.0);
    let a = node(&n, &rail, 0.0);
    let b = node(&n, &rail, 1.0);
    let lifted = Node {
        uv: Point2::new(b.uv.x, b.uv.y + 0.5),
        ..b
    };
    let mut budget = Budget::unlimited();
    let got = span_bound(&n, &rail, a, lifted, acc(1e-3), &mut budget, &Stop::new()).unwrap();
    let SpanBound::Bounded(at) = got else {
        panic!("a bound holds: {got:?}");
    };
    assert!(at.mm() >= 0.5, "{at:?}");
    assert!(budget.used() <= 3, "halved: {} units", budget.used());
    // The same nodes on the rail: proved within the tolerance, halving as it needs.
    let on = span_bound(
        &n,
        &rail,
        a,
        b,
        acc(1e-3),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(on, Ok(SpanBound::Bounded(x)) if x.mm() <= 1e-3),
        "{on:?}"
    );
}
