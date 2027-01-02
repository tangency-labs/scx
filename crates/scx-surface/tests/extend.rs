// Written for solidcorex. Apache-2.0.
//! `extend` against closed forms (research 78 LO1's truth row):
//! - an extended plane, cylinder, cone, sphere and torus is the surface itself, and its
//!   points past the old box lie on the kind's implicit form; the domain's ends (pole,
//!   apex, a period) are refused;
//! - a NURBS surface continued past its knots is the same surface: bit for bit on the old
//!   domain, the source's own continuation past it, and a rational patch of a sphere stays
//!   on the sphere.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{self, hypot};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::Boundary;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Cone, ContinueAs, Continuity, Cylinder, Extrusion, Joint, Offset, Plane, Procedural,
    Revolution, SideGrown, SideMargins, Sphere, Surface, SurfaceError, Torus, continuation_for,
    distance_is_uniform, extend, extend_by_distance, extend_by_distance_at, extend_by_margin,
    extend_by_side_margins, extend_offset_by_distance, extend_ruled_by_margin, extend_ruling,
    extend_short_of_itself, extend_sides, extend_sides_over, extend_sides_over_by,
    extend_turned_arc, extended_within, grown_to_hold, offset_short_of_crossing,
    ruled_short_of_crossing,
};

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.2, 0.3, 1.0),
        Vec3::new(1.0, 0.0, -0.2),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn grid(e: &Extent2d) -> impl Iterator<Item = Point2> + '_ {
    let n = 12;
    (0..=n).flat_map(move |i| {
        (0..=n).map(move |j| {
            let (a, b) = (e.min(), e.max());
            let (s, t) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            Point2::new(a.x + (b.x - a.x) * s, a.y + (b.y - a.y) * t)
        })
    })
}

/// The point in the kind's frame: (x, y, z) along its axes.
fn local(f: &Frame, p: Point3) -> [f64; 3] {
    let w = p - f.origin();
    [w.dot(*f.x()), w.dot(*f.y()), w.dot(*f.z())]
}

#[test]
fn analytic_kinds_are_themselves_and_on_their_closed_forms() {
    let f = frame();
    let (r, big, half) = (2.0, 5.0, 0.3_f64);
    // Each kind with a box well past where a face of it might have been, and the residual
    // of its implicit form in its frame.
    type Implicit = Box<dyn Fn([f64; 3]) -> f64>;
    let kinds: Vec<(Surface, Extent2d, Implicit)> = vec![
        (
            Surface::Plane(Plane::new(f)),
            boxed(-40.0, -30.0, 25.0, 60.0),
            Box::new(|p: [f64; 3]| p[2]),
        ),
        (
            Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap()),
            boxed(-3.0, -50.0, 3.0 * r, 80.0),
            Box::new(move |p: [f64; 3]| hypot(p[0], p[1]) - r),
        ),
        (
            Surface::Cone(Cone::new(f, mm(r), half, Sense::Forward).unwrap()),
            boxed(-0.3, -r / fmath::tan(half) + 0.5, 0.6, 40.0),
            Box::new(move |p: [f64; 3]| hypot(p[0], p[1]) - (r + fmath::tan(half) * p[2])),
        ),
        (
            Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap()),
            boxed(-0.4, 0.0, 0.5, 1.0),
            Box::new(move |p: [f64; 3]| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt() - r),
        ),
        (
            Surface::Torus(Torus::new(f, mm(big), mm(r), Sense::Forward).unwrap()),
            boxed(-0.5, 0.25, 0.5, 1.25),
            Box::new(move |p: [f64; 3]| hypot(hypot(p[0], p[1]) - big, p[2]) - r),
        ),
    ];
    for (s, to, implicit) in &kinds {
        let e = extend(s, *to).unwrap();
        assert_eq!(&e.surface, s, "an analytic kind is itself");
        assert!(e.joints.is_empty());
        let scale = 1.0 + to.max().x.abs().max(to.max().y.abs());
        for uv in grid(to) {
            let p = e.surface.point(uv);
            let res = implicit(local(&f, p));
            assert!(res.abs() <= 1e-13 * scale * 10.0, "{s:?} at {uv:?}: {res}");
        }
    }
}

#[test]
fn analytic_domain_ends_are_refused() {
    let f = frame();
    let outside = |s: &Surface, to: Extent2d, axis: ParamAxis| {
        let e = extend(s, to).unwrap_err();
        assert!(
            matches!(e, SurfaceError::OutsideDomain { axis: a, .. } if a == axis),
            "{s:?} {to:?}: {e:?}"
        );
    };
    let sphere = Surface::Sphere(Sphere::new(f, mm(2.0), Sense::Forward).unwrap());
    outside(&sphere, boxed(0.0, -0.1, 0.5, 0.5), ParamAxis::V);
    outside(&sphere, boxed(0.0, 0.5, 0.5, 1.01), ParamAxis::V);
    outside(&sphere, boxed(-0.5, 0.2, 0.6, 0.5), ParamAxis::U);
    let cone = Surface::Cone(Cone::new(f, mm(2.0), 0.3, Sense::Forward).unwrap());
    let apex = -2.0 / fmath::tan(0.3);
    outside(&cone, boxed(0.0, apex - 0.5, 0.5, 1.0), ParamAxis::V);
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(2.0), Sense::Forward).unwrap());
    let turn = 2.0 * core::f64::consts::PI * 2.0;
    outside(&cyl, boxed(0.0, 0.0, turn * 1.001, 1.0), ParamAxis::U);
    let torus = Surface::Torus(Torus::new(f, mm(5.0), mm(2.0), Sense::Forward).unwrap());
    outside(&torus, boxed(0.0, 0.0, 0.5, 1.5), ParamAxis::V);
    let e = extend(&sphere, boxed(0.0, 0.3, 0.0, 0.4)).unwrap_err();
    assert!(matches!(
        e,
        SurfaceError::EmptyExtent {
            axis: ParamAxis::U,
            ..
        }
    ));
}

#[test]
fn a_rational_sphere_patch_continues_on_the_sphere() {
    let f = frame();
    let r = 3.0;
    let sphere = Sphere::new(f, mm(r), Sense::Forward).unwrap();
    let old = boxed(0.05, 0.35, 0.2, 0.55);
    let n = Arc::new(sphere.to_nurbs(&old).unwrap());
    let s = Surface::Nurbs(Arc::clone(&n));
    let to = boxed(0.0, 0.3, 0.3, 0.6);
    let e = extend(&s, to).unwrap();
    let joints: Vec<(ParamAxis, f64)> = e.joints.iter().map(|j| (j.axis, j.at)).collect();
    assert_eq!(
        joints,
        vec![
            (ParamAxis::U, 0.05),
            (ParamAxis::U, 0.2),
            (ParamAxis::V, 0.35),
            (ParamAxis::V, 0.55)
        ]
    );
    assert!(
        e.joints
            .iter()
            .all(|j: &Joint| j.continuity == Continuity::SamePiece)
    );
    let Surface::Nurbs(m) = &e.surface else {
        panic!("a NURBS surface stays one");
    };
    assert_eq!(m.domain(), to);
    for uv in grid(&old) {
        let p = n.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        let q = m.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        assert_eq!(p, q, "bit for bit on the old domain at {uv:?}");
    }
    for uv in grid(&to) {
        let p = e.surface.point(uv);
        let d = (p - f.origin()).length();
        assert!((d - r).abs() <= 1e-13 * r * 10.0, "{uv:?}: {d}");
        let q = s.point(uv);
        assert!(
            (p - q).length() <= 1e-13 * r * 10.0,
            "{uv:?}: the source's own continuation"
        );
    }
    // A box inside the domain gives the same surface back.
    let same = extend(&s, old).unwrap();
    assert!(same.joints.is_empty());
    let Surface::Nurbs(k) = &same.surface else {
        panic!();
    };
    assert!(Arc::ptr_eq(k, &n));
}

/// Ported from the pin (81 §9): a degree-1 sheet with corners 1e9 apart, one corner raised,
/// widened by 1% each way (1e7 at its scale) is its bilinear closed form everywhere on the
/// new box, to rounding at that scale, and keeps the old net bit for bit.
#[test]
fn a_huge_bilinear_sheet_extends_as_its_closed_form() {
    let p = [
        [0.0, 0.0, 0.0],
        [0.0, 1e9, 0.0],
        [1e9, 0.0, 62_500_000.0],
        [1e9, 1e9, 187_500_000.0],
    ];
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(knots(), knots(), Net::new(2, 2, p.to_vec()).unwrap(), None).unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let closed = |uv: Point2| {
        let (u, v) = (uv.x, uv.y);
        let w = [(1.0 - u) * (1.0 - v), (1.0 - u) * v, u * (1.0 - v), u * v];
        let c = |i: usize| w.iter().zip(&p).map(|(w, q)| w * q[i]).sum::<f64>();
        Point3::new(c(0), c(1), c(2))
    };
    let to = boxed(-0.01, -0.01, 1.01, 1.01);
    let e = extend(&s, to).unwrap();
    assert_eq!(e.joints.len(), 4);
    for uv in grid(&to) {
        let got = e.surface.point(uv);
        assert!(got.distance(closed(uv)) <= 1e-6, "{uv:?}: {got:?}");
    }
    for uv in grid(&boxed(0.0, 0.0, 1.0, 1.0)) {
        assert_eq!(e.surface.point(uv), s.point(uv), "{uv:?}");
    }
}

/// A short arc of a far cylinder (radius 80, 9 degrees, 94 high), as its rational form, extended
/// 500 down and 1500 up along its rulings and 0.4 rad round its axis: every point of the
/// extension stays on the cylinder, at its radius to rounding at that size (the pin's
/// `extend_short_arc_long_rulings`: its iso was interpolated between rulings 3 m long).
#[test]
fn a_short_far_cylinder_arc_extends_along_long_rulings_on_its_cylinder() {
    let f = Frame::new(
        Point3::new(1.0e3, -2.0e3, 5.0e2),
        Vec3::new(0.2, 0.3, 1.0),
        Vec3::new(1.0, 0.0, -0.2),
    )
    .unwrap();
    let r = 80.0;
    let cyl = Cylinder::new(f, mm(r), Sense::Forward).unwrap();
    let (a0, a1) = (90f64.to_radians(), 99f64.to_radians());
    let old = boxed(a0, 0.0, a1, 94.0);
    let n = Arc::new(cyl.to_nurbs(&old).unwrap());
    let s = Surface::Nurbs(Arc::clone(&n));
    let to = boxed(a0 - 0.4, -500.0, a1 + 0.4, 94.0 + 1500.0);
    let e = extend(&s, to).unwrap();
    let Surface::Nurbs(m) = &e.surface else {
        panic!("a NURBS surface stays one");
    };
    assert_eq!(m.domain(), to);
    let mut worst = 0.0_f64;
    for uv in grid(&to) {
        let l = local(&f, e.surface.point(uv));
        worst = worst.max((hypot(l[0], l[1]) - r).abs());
    }
    assert!(worst <= 1e-9, "farthest off the cylinder: {worst:e}");
    // and the old patch is untouched, bit for bit
    for uv in grid(&old) {
        let p = n.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        let q = m.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
        assert_eq!(p, q, "{uv:?}");
    }
}

/// A small cylinder arc (radius 1, 60 degrees, 1 high) extended along its rulings and round its
/// axis by far more than its own size (1e5 along, 1e3 rad round): every point of the extension
/// is on the cylinder (the pin's `a_small_arc_extends_far_beyond_its_size_on_its_cylinder`).
#[test]
fn a_small_cylinder_arc_extends_far_beyond_its_size_on_its_cylinder() {
    let f = frame();
    let cyl = Cylinder::new(f, mm(1.0), Sense::Forward).unwrap();
    let old = boxed(0.0, 0.0, 60f64.to_radians(), 1.0);
    let n = Arc::new(cyl.to_nurbs(&old).unwrap());
    let s = Surface::Nurbs(n);
    for (du, dv) in [(1.0, 1e2), (1e2, 1e5), (1e3, 1e5)] {
        let to = boxed(-du, -dv, 60f64.to_radians() + du, 1.0 + dv);
        let e = extend(&s, to).unwrap();
        let mut worst = 0.0_f64;
        for uv in grid(&to) {
            let l = local(&f, e.surface.point(uv));
            worst = worst.max((hypot(l[0], l[1]) - 1.0).abs());
        }
        assert!(
            worst <= 1e-9,
            "by ({du}, {dv}): off the cylinder by {worst:e}"
        );
    }
}

/// A cubic tube round z closed in u, its rows leaning outwards and up with v.
fn tube() -> NurbsSurface<3> {
    let ring = [
        [5.0, 0.0],
        [5.0, 4.0],
        [-1.0, 7.0],
        [-6.0, 2.0],
        [-5.0, -5.0],
        [5.0, -4.0],
        [5.0, 0.0],
    ];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [0.0, 1.0].map(|v| [x * (1.0 + v), y * (1.0 + v), 3.0 * v]))
        .collect();
    let u = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    NurbsSurface::new(
        KnotVector::new(3, u.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

/// PF717: a net that closes is continued past its rims only. Across its cut it is met by
/// whole periods, not by the end span's polynomial, and the continued net still closes.
#[test]
fn a_closed_net_is_continued_past_its_rims_only() {
    let open = tube();
    let n = open.clone().with_period(ParamAxis::U).unwrap();
    let s = Surface::from(n.clone());
    // Across the cut alone nothing is continued.
    let across = extend(&s, boxed(0.75, 0.0, 1.25, 1.0)).unwrap();
    assert!(across.joints.is_empty() && across.surface == s);
    let wide = extend(&s, boxed(0.75, -0.25, 1.25, 1.5)).unwrap();
    assert!(wide.joints.iter().all(|j| j.axis == ParamAxis::V));
    assert_eq!(wide.joints.len(), 2);
    let Surface::Nurbs(w) = &wide.surface else {
        panic!("a net")
    };
    assert_eq!(w.period(ParamAxis::U), Some(1.0));
    assert_eq!(w.domain(), boxed(0.0, -0.25, 1.0, 1.5));
    for i in 0..=16 {
        let u = 0.75 + 0.5 * f64::from(i) / 16.0;
        let [x, y, _] = open.point([u % 1.0, 0.0], [Approach::Above; 2]).unwrap();
        for v in [-0.25, 0.5, 1.5] {
            // The tube's rows are the first one scaled and lifted.
            let want = Point3::new(x * (1.0 + v), y * (1.0 + v), 3.0 * v);
            let got = wide.surface.point(Point2::new(u, v));
            assert!(got.distance(want) < 1e-12, "{u} {v} {got:?} {want:?}");
        }
    }
    // A face all the way round is grown past its rims and stays one turn.
    let (_, to) = extend_by_margin(&s, boxed(0.0, 0.0, 1.0, 1.0), 1.0);
    assert_eq!(to.x_interval(), n.domain().x_interval());
    assert!(to.y_interval().min() < 0.0 && 1.0 < to.y_interval().max());
}

/// Each side grown by its own margin (the offset's net sized by its meets, 4567 #3): a side
/// with none stays where it is, one with a margin goes as far as the one margin for every
/// side takes it, and four alike are the pin's one margin.
#[test]
fn a_box_is_grown_past_each_side_by_its_own_margin() {
    let s = parabola();
    let fb = boxed(0.0, 0.0, 1.0, 1.0);
    let (_, all) = extend_by_margin(&s, fb, 0.5);
    let (_, alike) = extend_by_side_margins(&s, fb, SideMargins::all(0.5));
    assert_eq!(all, alike);
    // Only past the least u: the other three sides stay.
    let one = SideMargins {
        u_min: 0.5,
        ..SideMargins::default()
    };
    let (x, to) = extend_by_side_margins(&s, fb, one);
    assert_eq!(to.x_interval().min(), all.x_interval().min());
    assert_eq!(to.x_interval().max(), 1.0);
    assert_eq!(to.y_interval(), fb.y_interval());
    assert_eq!(x.domain().v, s.domain().v);
    // None anywhere: the surface and box as they are.
    let (same, at) = extend_by_side_margins(&s, fb, SideMargins::default());
    assert_eq!(at, fb);
    assert_eq!(same, s);
    // A margin not finite or below zero grows nothing.
    let odd = SideMargins {
        u_min: f64::NAN,
        u_max: -1.0,
        v_min: f64::INFINITY,
        v_max: 0.0,
    };
    assert_eq!(odd.largest(), 0.0);
    assert_eq!(extend_by_side_margins(&s, fb, odd).1, fb);
}

/// The parabola `y = x^2`, `x` in `[0, 1]` along u, extruded along z over `[0, 1]` in v (the
/// pin's `parabola`).
fn parabola() -> Surface {
    let points = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The parabola's arc length from `x = 0` to `x`.
fn parabola_arc(x: f64) -> f64 {
    let t = 2.0 * x;
    0.5 * x * (1.0 + t * t).sqrt() + 0.25 * fmath::ln(t + (t * t + 1.0).sqrt())
}

/// The extension's points along u at the middle v, from the old side to the new one.
fn past(s: &Surface, from: f64, to: f64) -> Vec<Point3> {
    (0..=8)
        .map(|i| s.point(Point2::new(from + (to - from) * f64::from(i) / 8.0, 0.5)))
        .collect()
}

/// Ported from the pin (`natural_continues_the_parabola_on_itself_at_both_ends`): Natural by
/// 0.75 past either end of the parabola stays on it, and the arc from the old end to the new
/// one is 0.75 in closed form.
#[test]
fn natural_by_a_distance_continues_the_parabola_on_itself_at_both_ends() {
    let s = parabola();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let d = 0.75;
    let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert!(e.bound <= 1e-9 * d, "{}", e.bound);
    let pts = past(&e.extended.surface, 1.0, e.to.x_interval().max());
    for p in &pts {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap().x;
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - d).abs() < 1e-7,
        "{end}"
    );
    let e = extend_by_distance(&s, dom, Boundary::UMin, d, ContinueAs::Natural).unwrap();
    let pts = past(&e.extended.surface, 0.0, e.to.x_interval().min());
    for p in &pts {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    assert!((parabola_arc(-pts.last().unwrap().x) - d).abs() < 1e-7);
    // The other box sides are where they were.
    assert_eq!(e.to.y_interval(), dom.y_interval());
}

/// The pin's `extended_by_distance_at`: the length across is met at the middle of `at`'s side,
/// not of the whole box's. On the bilinear sheet `(u (1 + v), v, 0)` the iso curve across the
/// `u = 1` side at height `v` runs at speed `1 + v` and its Natural continuation is that line,
/// so a distance `d` met at `v = m` puts the new side at `u = 1 + d / (1 + m)`: `m = 1/2` for
/// the whole box, `1/4` for its lower half. A box that is not on the side is refused.
#[test]
fn by_a_distance_at_a_piece_meets_the_distance_at_the_piece() {
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [2.0, 1.0, 0.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap(),
    ));
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let d = 0.6;
    let whole = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert!(
        (whole.to.x_max() - (1.0 + d / 1.5)).abs() < 1e-8,
        "{:?}",
        whole.to
    );
    let low = boxed(0.0, 0.0, 1.0, 0.5);
    let at = extend_by_distance_at(&s, dom, low, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert!(
        (at.to.x_max() - (1.0 + d / 1.25)).abs() < 1e-8,
        "{:?}",
        at.to
    );
    // The whole box is grown, not the piece.
    assert_eq!(at.to.y_interval(), dom.y_interval());
    let inner = boxed(0.0, 0.0, 0.5, 0.5);
    let err =
        extend_by_distance_at(&s, dom, inner, Boundary::UMax, d, ContinueAs::Natural).unwrap_err();
    assert!(matches!(err, SurfaceError::NotReached { .. }), "{err:?}");
}

/// Ported from the pin (`bad_asks_are_refused`, the parts that reach a NURBS surface): a
/// distance not finite and positive is refused; a mirror past a side that is not the net's
/// end is refused; an analytic kind is not grown by a distance here.
#[test]
fn bad_asks_by_a_distance_are_refused() {
    let s = parabola();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for x in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let err = extend_by_distance(&s, dom, Boundary::UMax, x, ContinueAs::Natural).unwrap_err();
        assert!(matches!(err, SurfaceError::NotReached { .. }), "{err:?}");
    }
    let inner = boxed(0.0, 0.0, 0.5, 1.0);
    for how in [
        ContinueAs::Tangent,
        ContinueAs::Curvature,
        ContinueAs::Ruled,
    ] {
        let err = extend_by_distance(&s, inner, Boundary::UMax, 0.5, how).unwrap_err();
        assert_eq!(err, SurfaceError::SideNotAtFormEnd { at: 0.5, end: 1.0 });
    }
    let plane = Surface::Plane(Plane::new(frame()));
    let err =
        extend_by_distance(&plane, dom, Boundary::UMax, 0.5, ContinueAs::Natural).unwrap_err();
    assert!(matches!(err, SurfaceError::NotExtendable { .. }), "{err:?}");
}

/// A quarter of the circle of radius 2 about the z axis as a rational quadratic along u,
/// extruded along z over `[0, 1]` in v (the pin's `quarter`).
fn quarter() -> Surface {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let points = [[2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Ported from the pin (`a_circle_continues_on_itself_and_mirrors_tangent_and_curvature_continuous`,
/// its Natural part; row PF1036): the rational quarter circle continued by an arc of 1 stays on
/// the circle and ends at angle 90 degrees + 0.5 radians, the length across met to `1e-9` of
/// the distance. Its Tangent and Curvature parts are
/// `a_circle_mirrors_tangent_and_curvature_continuous` below.
#[test]
fn natural_by_a_distance_continues_a_rational_circle_on_itself() {
    let s = quarter();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let d = 1.0;
    let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert!(e.bound <= 1e-9 * d, "{}", e.bound);
    let pts = past(&e.extended.surface, 1.0, e.to.x_interval().max());
    for p in &pts {
        assert!((hypot(p.x, p.y) - 2.0).abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap();
    let want = std::f64::consts::FRAC_PI_2 + 0.5;
    assert!((fmath::atan2(end.y, end.x) - want).abs() < 1e-7, "{end:?}");
}

/// A mirror or ruled extension met within the stop: its bound at most `1e-9` of the distance
/// (or the rounding that held its bracket, at most `1e-6` of it), its construction's bound at
/// most `1e-6` of it, the source kept (the pin's `meets`).
fn meets(e: &scx_surface::ByDistance, d: f64) {
    assert!(e.bound <= 1e-6 * d, "bound {} for {d}", e.bound);
    let x = e.extension.unwrap();
    assert!((0.0..=1e-6 * d).contains(&x), "extension bound {x} for {d}");
    assert_eq!(e.source, 0.0);
}

/// The unit tangent and the curvature vector of the u iso curve at `v`, either side of `u`.
fn jets(s: &Surface, u: f64, v: f64) -> [(Vec3, Vec3); 2] {
    let Surface::Nurbs(n) = s else { panic!() };
    let c = n.iso(ParamAxis::V, v).unwrap();
    [Approach::Below, Approach::Above].map(|side| {
        let [d1, d2] = c.derivs::<2>(u, side).unwrap();
        let (d1, d2) = (Vec3::from_array(d1), Vec3::from_array(d2));
        let t = d1 / d1.length();
        let kappa = (d2 - t * d2.dot(t)) / d1.dot(d1);
        (t, kappa)
    })
}

/// Ported from the pin (`curvature_on_a_quadratic_is_its_natural_continuation`): a quadratic
/// row matched in value, slope and second derivative is the same quadratic, so Curvature past
/// the parabola stays on it.
#[test]
fn curvature_by_a_distance_on_a_quadratic_is_its_natural_continuation() {
    let s = parabola();
    let e = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        0.4,
        ContinueAs::Curvature,
    )
    .unwrap();
    meets(&e, 0.4);
    assert_eq!(e.extended.joints[0].continuity, Continuity::Curvature);
    for p in past(&e.extended.surface, 1.0, e.to.x_interval().max()) {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
}

/// Ported from the pin (`tangent_is_the_mirror_of_the_boundary_piece`): Tangent past the
/// parabola's end at 1 + t is C(1 - t) mirrored in the plane through (1, 1) normal to the
/// tangent (1, 2).
#[test]
fn tangent_by_a_distance_is_the_mirror_of_the_boundary_piece() {
    let s = parabola();
    let e = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        0.4,
        ContinueAs::Tangent,
    )
    .unwrap();
    meets(&e, 0.4);
    assert_eq!(e.extended.joints[0].continuity, Continuity::Tangent);
    let ext = e.to.x_interval().max() - 1.0;
    let n = Vec3::new(1.0, 2.0, 0.0) / 5f64.sqrt();
    let o = Point3::new(1.0, 1.0, 0.5);
    for i in 1..=4 {
        let t = ext * f64::from(i) / 4.0;
        let c = Point3::new(1.0 - t, (1.0 - t) * (1.0 - t), 0.5);
        let m = c - n * (2.0 * (c - o).dot(n));
        let got = e.extended.surface.point(Point2::new(1.0 + t, 0.5));
        assert!((got - m).length() < 1e-12, "{got:?} vs {m:?}");
    }
}

/// Ported from the pin (`a_circle_continues_on_itself_and_mirrors_tangent_and_curvature_continuous`,
/// its mirror parts): Curvature within the quarter circle's boundary span is the circle's own
/// homogeneous quadratic, so it stays on the circle; Tangent is another conic, tangent
/// continuous at the joint.
#[test]
fn a_circle_mirrors_tangent_and_curvature_continuous() {
    let s = quarter();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let e = extend_by_distance(&s, dom, Boundary::UMax, 1.0, ContinueAs::Curvature).unwrap();
    meets(&e, 1.0);
    for p in past(&e.extended.surface, 1.0, e.to.x_interval().max()) {
        assert!((hypot(p.x, p.y) - 2.0).abs() < 1e-11, "{p:?}");
    }
    let e = extend_by_distance(&s, dom, Boundary::UMax, 1.0, ContinueAs::Tangent).unwrap();
    meets(&e, 1.0);
    let [(tl, _), (tr, _)] = jets(&e.extended.surface, 1.0, 0.5);
    assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
}

/// Ported from the pin (`curvature_is_curvature_continuous_across_interior_knots`): a cubic
/// row with an interior knot, Curvature by 2 (past more than its last span) is tangent and
/// curvature continuous at the joint; Tangent by 30, past the surface's range, mirrors in
/// steps and stays tangent continuous.
#[test]
fn curvature_by_a_distance_is_curvature_continuous_across_interior_knots() {
    let points = [[0.0, 0.0], [1.0, 2.0], [2.0, -1.0], [3.0, 1.0], [4.0, 0.5]]
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let e = extend_by_distance(&s, dom, Boundary::UMax, 2.0, ContinueAs::Curvature).unwrap();
    meets(&e, 2.0);
    let [(tl, kl), (tr, kr)] = jets(&e.extended.surface, 1.0, 0.5);
    assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
    assert!(
        (kl - kr).length() < 1e-9 * kl.length().max(1.0),
        "{kl:?} {kr:?}"
    );
    // longer than the surface's range, mirrored in steps: met, as the pin's
    let e = extend_by_distance(&s, dom, Boundary::UMax, 30.0, ContinueAs::Tangent).unwrap();
    assert!(e.to.x_interval().max() > 2.0, "{:?}", e.to);
    meets(&e, 30.0);
    let [(tl, _), (tr, _)] = jets(&e.extended.surface, 1.0, 0.5);
    assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
}

/// Ported from the pin (`ruled_on_a_rational_row_is_the_straight_tangent_line_at_any_distance`):
/// the quarter cylinder of radius 2 ends at (0, 2) heading -x; Ruled by 50 past either end is
/// its tangent line, equally spaced, C1 at the joint, its construction's bound rounding only.
#[test]
fn ruled_by_a_distance_on_a_rational_row_is_the_straight_tangent_line() {
    let s = quarter();
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for (side, end, u) in [
        (Boundary::UMax, [0.0, 2.0], 1.0),
        (Boundary::UMin, [2.0, 0.0], 0.0),
    ] {
        let e = extend_by_distance(&s, dom, side, 50.0, ContinueAs::Ruled).unwrap();
        meets(&e, 50.0);
        assert!(e.extension.unwrap() < 1e-12 * 50.0, "{:?}", e.extension);
        let to = if side == Boundary::UMax {
            e.to.x_interval().max()
        } else {
            e.to.x_interval().min()
        };
        for (i, p) in past(&e.extended.surface, u, to).iter().enumerate() {
            let t = 50.0 * f64::from(u32::try_from(i).unwrap()) / 8.0;
            let want = if side == Boundary::UMax {
                Point3::new(end[0] - t, end[1], 0.5)
            } else {
                Point3::new(end[0], end[1] - t, 0.5)
            };
            assert!(
                (*p - want).length() < 1e-7,
                "{side:?} {i}: {p:?} vs {want:?}"
            );
        }
        let [(tl, _), (tr, _)] = jets(&e.extended.surface, u, 0.5);
        assert!((tl - tr).length() < 1e-12, "{tl:?} {tr:?}");
    }
}

/// Ported from the pin (`ruled_on_a_polynomial_row_is_the_elevated_tangent_line`): the
/// parabola ends at (1, 1) with tangent (1, 2); Ruled by 3 is the line (1, 1) + s (1, 2) / sqrt
/// 5, its end 3 along it.
#[test]
fn ruled_by_a_distance_on_a_polynomial_row_is_the_tangent_line() {
    let s = parabola();
    let d = 3.0;
    let e = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        d,
        ContinueAs::Ruled,
    )
    .unwrap();
    meets(&e, d);
    let pts = past(&e.extended.surface, 1.0, e.to.x_interval().max());
    for p in &pts {
        let off = (p.y - 1.0) - 2.0 * (p.x - 1.0);
        assert!(off.abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap();
    assert!(((end.x - 1.0) * 5f64.sqrt() - d).abs() < 1e-8, "{end:?}");
}

/// Ported from the pin (`ruled_with_end_weight_ratios_that_differ_is_c1_straight_and_reaches_any_distance`):
/// a rational net whose rows' last two weights differ in ratio. Within the rows' reach (0.1)
/// the source's net is kept; past it (1e3) the ruled surface itself, the source written in its
/// product form within its rounding; straight past the joint and C1 there either way.
#[test]
fn ruled_with_end_weight_ratios_that_differ_reaches_any_distance() {
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.0, 1.0],
        [1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    ];
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, 1.0, 2.0, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for d in [0.1, 10.0, 1e3] {
        let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Ruled).unwrap();
        assert!(e.bound <= 1e-6 * d, "{} for {d}", e.bound);
        assert!(e.source <= 1e-12, "{}", e.source);
        if d == 0.1 {
            assert_eq!(e.source, 0.0);
        } else if d == 1e3 {
            assert!(e.source > 0.0);
        }
        let g = &e.extended.surface;
        for u in [0.0, 0.25, 0.5, 0.75, 1.0] {
            for v in [0.0, 0.3, 0.5, 0.9, 1.0] {
                let uv = Point2::new(u, v);
                assert!((s.point(uv) - g.point(uv)).length() <= e.source, "{u} {v}");
            }
        }
        let end = e.to.x_interval().max();
        for v in [0.0, 0.3, 0.5, 0.9, 1.0] {
            let [(tl, _), (tr, _)] = jets(g, 1.0, v);
            assert!((tl - tr).length() < 1e-12, "{v}: {tl:?} {tr:?}");
            let p0 = g.point(Point2::new(1.0, v));
            let chord = g.point(Point2::new(end, v)) - p0;
            for i in 1..=8 {
                let u = 1.0 + (end - 1.0) * f64::from(i) / 8.0;
                let off = (g.point(Point2::new(u, v)) - p0).cross(chord).length() / chord.length();
                assert!(off <= 1e-9 * chord.length(), "{v} {u}: off {off}");
            }
        }
    }
}

/// A distance the side's least step is proved past is below the side's resolution: refused
/// by name (the pin's `a_rounding_sized_distance_leaves_a_b_spline_side_unchanged`, which
/// answers none).
#[test]
fn a_rounding_sized_mirror_is_below_the_least_step() {
    let s = parabola();
    let err = extend_by_distance(
        &s,
        boxed(0.0, 0.0, 1.0, 1.0),
        Boundary::UMax,
        1e-14,
        ContinueAs::Tangent,
    )
    .unwrap_err();
    assert_eq!(err, SurfaceError::BelowLeastStep { distance: 1e-14 });
}

/// The offset by `d` of [`parabola`] at `(x, z)`: `(x, x^2, z) + d (2x, -1, 0) / sqrt(1 + 4x^2)`
/// (the base's normal `B_u x B_v`).
fn parabola_offset(x: f64, z: f64, d: f64) -> Point3 {
    let r = hypot(1.0, 2.0 * x);
    Point3::new(x + d * 2.0 * x / r, x * x - d / r, z)
}

/// Ported from the pin (`offset_extended`'s rule): an offset extended by a distance is the
/// offset of its base extended by that distance, measured across the base. The parabola's
/// offset by 0.2, past either end of `u` by 0.75 Natural, and again with its `u` reversed: the
/// grown part is on the offset of the continued parabola (closed form), the new end is 0.75
/// of the base's arc from the old one, and the joint is the base's.
#[test]
fn an_offset_extended_by_a_distance_is_the_offset_of_its_base_extended() {
    let d = 0.2;
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let made = Offset::new(
        parabola(),
        Length::from_mm(d),
        dom,
        1e-9,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let off = Surface::Procedural(Arc::new(Procedural::new(made).unwrap()));
    let grow = |s: &Surface, dom: Extent2d, side| {
        extend_offset_by_distance(
            s,
            dom,
            side,
            0.75,
            ContinueAs::Natural,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    // As made, past u = 1 and past u = 0.
    let e = grow(&off, dom, Boundary::UMax);
    let end = e.to.x_interval().max();
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    assert_eq!(e.extended.joints.len(), 1);
    assert_eq!(e.extended.joints[0].at, 1.0);
    for i in 0..=8 {
        let x = 1.0 + (end - 1.0) * f64::from(i) / 8.0;
        let got = e.extended.surface.point(Point2::new(x, 0.5));
        assert!(
            got.distance(parabola_offset(x, 0.5, d)) < 1e-8,
            "{x}: {got:?}"
        );
    }
    let e = grow(&off, dom, Boundary::UMin);
    let end = e.to.x_interval().min();
    assert!((parabola_arc(-end) - 0.75).abs() < 1e-7, "{end}");
    let got = e.extended.surface.point(Point2::new(end, 0.25));
    assert!(
        got.distance(parabola_offset(end, 0.25, d)) < 1e-8,
        "{got:?}"
    );
    // Reversed in u: the offset's u max is the base's u min.
    let (rev, _) = off.reversed(ParamAxis::U);
    let e = grow(&rev, boxed(-1.0, 0.0, 0.0, 1.0), Boundary::UMax);
    let end = e.to.x_interval().max();
    assert!((parabola_arc(end) - 0.75).abs() < 1e-7, "{end}");
    assert_eq!(e.extended.joints[0].at, 0.0);
    let got = e.extended.surface.point(Point2::new(end, 0.5));
    assert!(
        got.distance(parabola_offset(-end, 0.5, d)) < 1e-8,
        "{got:?}"
    );
    // Not an offset: refused.
    assert!(matches!(
        extend_offset_by_distance(
            &parabola(),
            dom,
            Boundary::UMax,
            0.75,
            ContinueAs::Natural,
            &mut Budget::unlimited(),
            &Stop::new(),
        ),
        Err(SurfaceError::NotExtendable { .. })
    ));
}

/// [`parabola`]'s offset by 0.2, and by 0.2 to its other side, grown 0.75 across the offset
/// itself past either end of `u`, and with its `u` reversed (row `PF6493`): the offset's arc is
/// the base's with `d` times the normal's turn, `d (atan 2b - atan 2a)`, so the new end is where
/// that is 0.75 (closed form).
#[test]
fn an_offset_is_extended_by_the_distance_across_itself() {
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for d in [0.2, -0.2] {
        let made = Offset::new(
            parabola(),
            Length::from_mm(d),
            dom,
            1e-9,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let off = Surface::Procedural(Arc::new(Procedural::new(made).unwrap()));
        let (rev, _) = off.reversed(ParamAxis::U);
        let turned = |x: f64| fmath::atan2(2.0 * x, 1.0);
        for (s, dom, side) in [
            (&off, dom, Boundary::UMax),
            (&off, dom, Boundary::UMin),
            (&rev, boxed(-1.0, 0.0, 0.0, 1.0), Boundary::UMax),
        ] {
            let e = scx_surface::extend_offset_across(
                s,
                dom,
                side,
                0.75,
                ContinueAs::Natural,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(e.sampled, None, "{d} {side:?}");
            let e = e.by;
            let to = e.to.x_interval();
            // the parabola is even: read from its vertex, or from x = 1
            let (from, end) = match side {
                Boundary::UMin => (0.0, -to.min()),
                _ if dom.x_min() < 0.0 => (0.0, to.max()),
                _ => (1.0, to.max()),
            };
            let ran = parabola_arc(end) - parabola_arc(from) + d * (turned(end) - turned(from));
            // proved: the closed form's miss is within the bound, but for its own rounding
            assert!((ran - 0.75).abs() < e.bound + 1e-14, "{d} {side:?}: {ran}");
            assert!(e.bound < 1e-7, "{d} {side:?}: {}", e.bound);
        }
    }
}

/// The pin's `a_huge_sheet_extends_ruled_on_every_side_rational_or_not` (#13714, the
/// coordinate-wise ruled bound, pin PF57's first half): a bilinear sheet about 1 across,
/// polynomial and rational with every weight 1, extended Ruled by 5e8 past each side in turn,
/// each side after the others' growth. Every side extends; the result is the bilinear closed
/// form over the new box, and each side's reach at the face's middle is the distance asked
/// (its isos are straight), neither read from the extension's own measure. Bounded at the
/// largest coordinate's size, the later sides were refused `NotExact` in the pin.
#[test]
fn a_huge_sheet_extends_ruled_on_every_side_rational_or_not() {
    let p = [
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0625],
        [1.0, 1.0, 0.1875],
    ];
    let closed = |u: f64, v: f64| {
        let w = [(1.0 - u) * (1.0 - v), (1.0 - u) * v, u * (1.0 - v), u * v];
        let c = |i: usize| w.iter().zip(&p).map(|(w, q)| w * q[i]).sum::<f64>();
        Point3::new(c(0), c(1), c(2))
    };
    let d = 5e8;
    for rational in [false, true] {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let weights = rational.then(|| Net::new(2, 2, vec![1.0; 4]).unwrap());
        let n = NurbsSurface::new(
            knots(),
            knots(),
            Net::new(2, 2, p.to_vec()).unwrap(),
            weights,
        )
        .unwrap();
        let mut s = Surface::Nurbs(Arc::new(n));
        let mut dom = boxed(0.0, 0.0, 1.0, 1.0);
        for side in [
            Boundary::UMin,
            Boundary::UMax,
            Boundary::VMin,
            Boundary::VMax,
        ] {
            let e = extend_by_distance(&s, dom, side, d, ContinueAs::Ruled)
                .unwrap_or_else(|e| panic!("rational {rational} {side:?}: {e:?}"));
            s = e.extended.surface;
            dom = e.to;
        }
        let at = |a: f64, b: f64| {
            Point2::new(
                dom.min().x + a * (dom.max().x - dom.min().x),
                dom.min().y + b * (dom.max().y - dom.min().y),
            )
        };
        for (a, b) in [(0.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.5, 0.5), (0.03, 0.97)] {
            let uv = at(a, b);
            let (got, want) = (s.point(uv), closed(uv.x, uv.y));
            assert!(
                got.distance(want) <= 1e-12 * want.to_vec().length().max(1.0),
                "rational {rational} {uv:?}: {got:?} vs {want:?}"
            );
        }
        let across = [
            closed(dom.min().x, 0.5).distance(closed(0.0, 0.5)),
            closed(dom.max().x, 0.5).distance(closed(1.0, 0.5)),
            closed(0.5, dom.min().y).distance(closed(0.5, 0.0)),
            closed(0.5, dom.max().y).distance(closed(0.5, 1.0)),
        ];
        for l in across {
            assert!(
                (l - d).abs() <= 1e-9 * d,
                "rational {rational}: across {l} vs {d}"
            );
        }
    }
}

/// A side whose rows narrow between the stations (the pin's `shortest_across` test, a
/// narrowing side): the v rows are `D(u) = 40 (1-u)^2 + 8 u (1-u) + 10 u^2` long (along y),
/// least `9.143` at `u = 6/7`, between the box's ends and middle (40, 14.5, 10) where the
/// chord speed is read. The first continuation falls short there; the control-row bound
/// (at most `0.4` of the margin) asks again, and every station of both v sides then reaches the
/// margin (the old reading, at nine stations a side, reached 0.9986 of it at the waist).
#[test]
fn a_margin_is_reached_where_the_rows_narrow_between_stations() {
    let rows = [[0.0, 40.0], [5.0, 4.0], [10.0, 10.0]];
    let points = rows
        .iter()
        .flat_map(|&[x, y]| [[x, 0.0, 0.0], [x, y, 0.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let fb = boxed(0.0, 0.0, 1.0, 1.0);
    let margin = 1.0;
    let (x, to) = extend_by_margin(&s, fb, margin);
    let (v, tv) = (fb.y_interval(), to.y_interval());
    assert!(tv.min() < v.min() && v.max() < tv.max());
    for i in 0..=420 {
        let u = f64::from(i) / 420.0;
        for (near, far) in [(v.min(), tv.min()), (v.max(), tv.max())] {
            let across = x
                .point(Point2::new(u, near))
                .distance(x.point(Point2::new(u, far)));
            assert!(across >= margin * (1.0 - 1e-9), "{u} {near} {across}");
        }
    }
    // Asked again: grown past what the least chord speed alone gives (`margin / 10`).
    assert!(tv.max() - v.max() > 0.1 * (1.0 + 1e-6), "{tv:?}");
}

/// An auger's flank: a ring between the radii 1 and 5 that climbs a little, `quarters` quarters of
/// a turn round, its ends about five times as long outside as inside. The first continuation gives the inner radius
/// a third of the margin. The rows along the turn head every way, so one direction for a
/// whole row bounds nothing from half a turn on (the pin's), and the ends were not asked again
/// (row PF8816).
#[test]
fn a_flank_turned_round_reaches_the_margin_at_its_inner_radius() {
    for quarters in [1_i32, 2, 3, 4] {
        let steps = 4 * quarters;
        let mut knots = vec![0.0];
        knots.extend((0..=steps).map(f64::from));
        knots.push(f64::from(steps));
        let points = (0..=steps)
            .flat_map(|i| {
                let a = f64::from(i) * core::f64::consts::PI / 8.0;
                [1.0, 5.0].map(|r| [r * fmath::cos(a), r * fmath::sin(a), 0.1 * a])
            })
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(steps as usize + 1, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let s = Surface::Nurbs(Arc::new(n));
        let fb = boxed(0.0, 0.0, f64::from(steps), 1.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (x, to, _) = extend_ruled_by_margin(&s, fb, 0.5, &mut budget, &stop);
        for (near, far) in [(0.0, to.x_min()), (f64::from(steps), to.x_max())] {
            let at = |u: f64| x.point(Point2::new(u, 0.0));
            let across = at(near).distance(at(far));
            assert!(across >= 0.5 * (1.0 - 1e-9), "{quarters} {far}: {across}");
        }
    }
}

/// A strip of `rows.len()` stations at the knots `knots` (degree 3), each from its point by its
/// step, straight across: `u` across, `v` along, both weights 1 or a station's own.
fn strip(rows: &[([f64; 3], [f64; 3])], knots: Vec<f64>, weights: Option<&[f64]>) -> Surface {
    let near = rows.iter().map(|r| r.0);
    let far = rows
        .iter()
        .map(|(p, d)| [p[0] + d[0], p[1] + d[1], p[2] + d[2]]);
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(3, knots).unwrap(),
        Net::new(2, rows.len(), near.chain(far).collect()).unwrap(),
        weights.map(|w| Net::new(2, rows.len(), [w, w].concat()).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The least and the greatest reach past the two `u` sides of `fb`, over 2000 stations.
fn across_u(x: &Surface, fb: Extent2d, to: Extent2d) -> (f64, f64) {
    let (u, tu, v) = (fb.x_interval(), to.x_interval(), fb.y_interval());
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for i in 0..=2000 {
        let at = v.min() + (v.max() - v.min()) * f64::from(i) / 2000.0;
        for (near, far) in [(u.min(), tu.min()), (u.max(), tu.max())] {
            let d = x
                .point(Point2::new(near, at))
                .distance(x.point(Point2::new(far, at)));
            (least, most) = (least.min(d), most.max(d));
        }
    }
    (least, most)
}

/// A wall that turns 1.5 times round, 4.47 across everywhere, leaning so that its steps along
/// their one mean direction come to a sixteenth of their length (row PF9008, a coil's wall):
/// continued by 2 it reaches 2 everywhere and passes it by less than a quarter (it reached 29).
#[test]
fn a_margin_past_a_side_that_turns_round_is_not_overshot() {
    use scx_num::fmath::{cos, sin};
    let spans = 60_u32;
    let rows: Vec<_> = (0..spans + 3)
        .map(|i| {
            let a = 3.0 * core::f64::consts::PI * f64::from(i) / f64::from(spans + 2);
            let (c, s) = (cos(a), sin(a));
            ([20.0 * c, 20.0 * s, 2.4 * a], [4.0 * c, 4.0 * s, 2.0])
        })
        .collect();
    let mut knots = vec![0.0; 3];
    knots.extend((0..=spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0; 3]);
    let weights: Vec<f64> = (0..spans + 3)
        .map(|i| 1.0 + 0.2 * f64::from(i % 3))
        .collect();
    let fb = boxed(0.0, 0.0, 1.0, 1.0);
    let sides = SideMargins {
        u_min: 2.0,
        u_max: 2.0,
        ..SideMargins::default()
    };
    for w in [None, Some(weights.as_slice())] {
        let s = strip(&rows, knots.clone(), w);
        let (natural, to) = extend_by_side_margins(&s, fb, sides);
        let (ruled, over, _) =
            extend_ruled_by_margin(&s, fb, 2.0, &mut Budget::unlimited(), &Stop::new());
        for (x, to) in [(natural, to), (ruled, over)] {
            let (least, most) = across_u(&x, fb, to);
            assert!(least >= 2.0 * (1.0 - 1e-9), "{least}");
            assert!(most <= 2.5, "{most}");
        }
    }
}

/// A side of one long span and twenty short ones, its rows 0.5 to 9 across and the parameter
/// running a hundred times faster on the long span than on the short: every station of the
/// side still reaches what was asked, Natural and Ruled, plain and rational.
#[test]
fn a_margin_is_reached_past_a_steep_side_of_uneven_spans() {
    let short = 20_u32;
    let rows: Vec<_> = (0..short + 4)
        .map(|i| {
            let k = f64::from(i);
            let x = if i < 2 { 30.0 * k } else { 60.0 + 0.3 * k };
            // the width falls from 9 to 0.5 over a few short spans and comes back
            let y = 0.5 + 8.5 * fmath::powi((k - 9.0) / 9.0, 2).min(1.0);
            ([x, 0.0, 0.2 * k * k], [0.6 * y, 0.8 * y, 0.0])
        })
        .collect();
    let mut knots = vec![0.0; 4];
    knots.extend((0..=short).map(|i| 0.8 + 0.2 * f64::from(i) / f64::from(short)));
    knots.extend([1.0; 3]);
    let weights: Vec<f64> = (0..short + 4)
        .map(|i| 1.0 + 0.5 * f64::from(i % 2))
        .collect();
    let fb = boxed(0.0, 0.0, 1.0, 1.0);
    let sides = SideMargins {
        u_min: 1.5,
        u_max: 1.5,
        ..SideMargins::default()
    };
    for w in [None, Some(weights.as_slice())] {
        let s = strip(&rows, knots.clone(), w);
        let (natural, to) = extend_by_side_margins(&s, fb, sides);
        let (ruled, over, _) =
            extend_ruled_by_margin(&s, fb, 1.5, &mut Budget::unlimited(), &Stop::new());
        for (x, to) in [(natural, to), (ruled, over)] {
            let (least, _) = across_u(&x, fb, to);
            assert!(least >= 1.5 * (1.0 - 1e-9), "{least}");
        }
    }
}

/// The round of radius `r` between `z = 0` and `y = 0` on the straight spine through
/// `(0, r, r)` along x, as a blend face over spine run `[a, z]`: a quarter cylinder.
fn round(r: f64, a: f64, z: f64) -> (Surface, Extent2d) {
    round_of(r, a, z, scx_surface::blend::Section::Circle)
}

/// [`round`] with the section `section`: the chord's face is the plane through the feet.
fn round_of(r: f64, a: f64, z: f64, section: scx_surface::blend::Section) -> (Surface, Extent2d) {
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::vector2d::Vec2;
    use scx_surface::blend::{Blend, NetFit, Side, Size, Support};
    use scx_surface::{BlendSurface, Procedural};
    let rail = || Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let plane = |z: Vec3, hint: Vec3| {
        Arc::new(Surface::Plane(Plane::new(
            Frame::new(Point3::ORIGIN, z, hint).unwrap(),
        )))
    };
    let b = Blend::new(
        [
            Support::new(
                plane(Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)),
                Side::Front,
                rail(),
            ),
            Support::new(
                plane(Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)),
                Side::Front,
                rail(),
            ),
        ],
        Curve::Line(Line::new(Point3::new(0.0, r, r), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(r)),
        section,
    )
    .unwrap();
    let n = b
        .to_nurbs(
            Extent1d::new(a, z).unwrap(),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let dom = n.net().domain();
    (
        Surface::Procedural(Arc::new(Procedural::new(BlendSurface::from(n)).unwrap())),
        dom,
    )
}

/// Ported from the pin (`surface/extend/blend.rs`, `along`): a blend grown along its spine by
/// a distance is its own definition continued, so the round between two planes stays on its
/// cylinder, and the spine run grows by the distance in closed form (the spine is a unit
/// speed line, the iso curve across the side a ruling of the cylinder): at either end, and
/// measured at a piece of the side. On part of the section it is refused by name.
#[test]
fn a_blend_grown_along_its_spine_by_a_distance_stays_on_its_cylinder() {
    let r = 2.0;
    let (s, dom) = round(r, 0.0, 4.0);
    let (v0, v1) = (dom.y_min(), dom.y_max());
    let on_cylinder = |p: Point3| hypot(p.y - r, p.z - r) - r;
    for (side, d) in [(Boundary::UMax, 1.5), (Boundary::UMin, 0.75)] {
        let e = extend_by_distance(&s, dom, side, d, ContinueAs::Natural).unwrap();
        assert!(e.bound <= 1e-6 * d, "bound {} for {d}", e.bound);
        assert!(e.extension.unwrap().is_finite());
        let (old, new) = match side {
            Boundary::UMax => (dom.x_max(), e.to.x_max()),
            _ => (dom.x_min(), e.to.x_min()),
        };
        assert_eq!(e.to.y_interval(), dom.y_interval());
        for i in 0..=4 {
            let v = v0 + (v1 - v0) * f64::from(i) / 4.0;
            let p = e.extended.surface.point(Point2::new(new, v));
            let q = s.point(Point2::new(old, v));
            assert!(on_cylinder(p).abs() < 1e-6, "{p:?} off the cylinder");
            assert!(((p.x - q.x).abs() - d).abs() < 1e-6, "{p:?} from {q:?}");
            assert!((p.y - q.y).abs() < 1e-6 && (p.z - q.z).abs() < 1e-6);
        }
    }
    let half = Extent2d::from_bounds(dom.x_min(), v0, dom.x_max(), 0.5 * (v0 + v1)).unwrap();
    let at =
        extend_by_distance_at(&s, dom, half, Boundary::UMax, 1.0, ContinueAs::Natural).unwrap();
    assert!(
        (at.to.x_max() - dom.x_max() - 1.0).abs() < 1e-6,
        "{:?}",
        at.to
    );
    let err = extend_by_distance(&s, half, Boundary::UMax, 1.0, ContinueAs::Natural).unwrap_err();
    assert!(matches!(err, SurfaceError::NotExtendable { .. }), "{err:?}");
}

/// The blend face a surface is.
fn blend_face(s: &Surface) -> &scx_surface::BlendSurface {
    let Surface::Procedural(p) = s else {
        panic!("not procedural: {s:?}");
    };
    let scx_surface::Definition::Blend(b) = p.definition() else {
        panic!("not a blend");
    };
    b
}

/// The largest and least control weight of a net.
fn weights(n: &NurbsSurface<3>) -> (f64, f64) {
    n.weights().map_or((1.0, 1.0), |w| {
        w.points()
            .iter()
            .fold((0.0_f64, f64::INFINITY), |(h, l), &x| (h.max(x), l.min(x)))
    })
}

/// Ported from the pin (`surface/extend/tests.rs`,
/// `a_round_continues_on_its_ball_past_a_foot_with_its_bound_grown_in_closed_form`, PF1203):
/// a quarter-cylinder round grown past each foot by a distance stays on its cylinder, the new
/// side an arc of the distance past the foot, and its bound grows by Chebyshev's growth in
/// closed form: `T_4(x)` (the circle's degree 2 plus the net's 2) times the net's weight
/// ratio, `x = |2 te - 1|`, the section's weight at least 1 past the foot, plus the
/// continuation's rounding.
#[test]
fn a_round_grown_past_a_foot_by_a_distance_stays_on_its_cylinder_its_bound_grown_by_t4() {
    let r = 2.0;
    let (s, dom) = round(r, 0.0, 4.0);
    let src = blend_face(&s);
    let eps = src.bound();
    assert!(eps.is_finite() && eps < 1e-6, "{eps}");
    let (vhi, _) = weights(src.net());
    let (u0, u1) = (dom.x_min(), dom.x_max());
    for (side, d) in [(Boundary::VMax, 1.0), (Boundary::VMin, 0.5)] {
        let e = extend_by_distance(&s, dom, side, d, ContinueAs::Natural).unwrap();
        assert!(e.bound <= 1e-6 * d, "bound {} for {d}", e.bound);
        assert!(e.extension.unwrap().is_finite());
        assert_eq!(e.to.x_interval(), dom.x_interval());
        let (old, new) = match side {
            Boundary::VMax => (dom.y_max(), e.to.y_max()),
            _ => (dom.y_min(), e.to.y_min()),
        };
        let out = blend_face(&e.extended.surface);
        let across = out.across().unwrap();
        assert!(across.min() <= 0.0 && across.max() >= 1.0, "{across:?}");
        let te = if side == Boundary::VMax {
            across.max()
        } else {
            across.min()
        };
        let x = (2.0 * te - 1.0).abs();
        let t4 = 8.0 * x * x * x * x - 8.0 * x * x + 1.0;
        let (_, vlo) = weights(out.net());
        let want = eps * t4 * vhi / vlo;
        assert!(
            out.bound() >= want
                && out.bound() <= (want + e.extension.unwrap()) * (1.0 + 1e-12) + 1e-15,
            "{side:?}: {} vs {want}",
            out.bound()
        );
        let angle = |p: Point3| fmath::atan2(p.z - r, p.y - r);
        for i in 0..=4 {
            let u = u0 + (u1 - u0) * f64::from(i) / 4.0;
            let p = e.extended.surface.point(Point2::new(u, new));
            let q = s.point(Point2::new(u, old));
            assert!(
                (hypot(p.y - r, p.z - r) - r).abs() <= out.bound() + 1e-12,
                "{p:?}"
            );
            assert!((p.x - q.x).abs() < 1e-9, "{p:?} {q:?}");
            let turn = (angle(p) - angle(q)).abs();
            assert!(
                (turn * r - d).abs() < 1e-6,
                "{side:?}: arc {} for {d}",
                turn * r
            );
        }
        // the part over the section is the source's, bit for bit
        for (i, j) in [(0, 0), (2, 1), (4, 2)] {
            let uv = Point2::new(
                u0 + (u1 - u0) * f64::from(i) / 4.0,
                dom.y_min() + dom.y_interval().length() * f64::from(j) / 2.0,
            );
            assert_eq!(e.extended.surface.point(uv), s.point(uv), "{uv:?}");
        }
        // no further edit along the spine: its edit rebuilds the section only
        let err = extend_by_distance(
            &e.extended.surface,
            e.to,
            Boundary::UMax,
            1.0,
            ContinueAs::Natural,
        )
        .unwrap_err();
        assert!(
            matches!(
                err,
                SurfaceError::NotExtendable {
                    axis: ParamAxis::U,
                    ..
                }
            ),
            "{err:?}"
        );
    }
}

/// A chord blend (the plane through the feet) grown past a foot by a distance stays on its
/// chord's line, the distance along it; its bound grows by `T_2(x)` (the chord's degree 1
/// plus the net's 1, the section's weight 1).
#[test]
fn a_chord_blend_grown_past_a_foot_by_a_distance_runs_on_along_its_chord() {
    let r = 2.0;
    let (s, dom) = round_of(r, 0.0, 4.0, scx_surface::blend::Section::Chord);
    let eps = blend_face(&s).bound();
    let d = 0.75;
    let e = extend_by_distance(&s, dom, Boundary::VMax, d, ContinueAs::Natural).unwrap();
    assert!(e.bound <= 1e-6 * d, "bound {}", e.bound);
    let out = blend_face(&e.extended.surface);
    let x = 2.0 * out.across().unwrap().max() - 1.0;
    let want = eps * (2.0 * x * x - 1.0);
    assert!(
        out.bound() >= want && out.bound() <= (want + e.extension.unwrap()) * (1.0 + 1e-12) + 1e-15,
        "{} vs {want}",
        out.bound()
    );
    for i in 0..=4 {
        let u = dom.x_min() + dom.x_interval().length() * f64::from(i) / 4.0;
        let p = e.extended.surface.point(Point2::new(u, e.to.y_max()));
        let q = s.point(Point2::new(u, dom.y_max()));
        // on the plane y + z = r through the feet, d along it
        assert!((p.y + p.z - r).abs() < 1e-9, "{p:?}");
        assert!(((p - q).length() - d).abs() < 1e-6, "{p:?} {q:?}");
    }
}

/// Ported from the pin (`surface/extend/tests.rs`,
/// `a_gn_section_continues_past_a_foot_with_its_bound_grown_over_its_weight_in_closed_form`
/// and `an_equal_area_gn_section_continues_over_its_thumbweights_proved_enclosure`, PF1203):
/// an equal-area G² round grown past a foot by a distance builds. Its thumbweight is enclosed
/// over the face, one narrow interval below 0 (a straight round has one wedge; the
/// equal-area weight of a square corner is negative). The bound grows by its closed form:
/// `T_m(2 te - 1)`, `m = 3 n + 1` plus the net's degree across, times the net's weight
/// ratio, times the section weight's ratio. With `w < 0`, `A`, `B = 1 - w + w t` and
/// `C = 1 - w t` are at most 1, `1 - w` and `1 - w` on the source; past the foot they are
/// at least 1, `B(te)` and `1 - w`, so the weight's ratio is `((1 - w) / B(te))^n`. The pin's constant-thumbweight round has no scx twin (scx's Gⁿ fullness is
/// equal area or a middle radius), so its closed form is checked on the equal-area round.
#[test]
fn a_gn_round_grown_past_a_foot_has_its_bound_grown_over_its_thumbweight() {
    use scx_surface::blend::{Fullness, Section, SmoothOrder};
    let smooth = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let (s, dom) = round_of(2.0, 0.0, 4.0, smooth);
    let src = blend_face(&s);
    let eps = src.bound();
    assert!(eps.is_finite(), "{eps}");
    let w = src
        .base()
        .thumbweight()
        .expect("the thumbweight is enclosed");
    assert!(
        w.lo <= w.hi && w.hi < 0.0 && w.hi - w.lo < 1e-6,
        "{} {}",
        w.lo,
        w.hi
    );
    let e = extend_by_distance(&s, dom, Boundary::VMax, 0.3, ContinueAs::Natural).unwrap();
    let out = blend_face(&e.extended.surface);
    let te = out.across().unwrap().max();
    assert!(te > 1.0 && te < 2.0, "{te}");
    let m = 7 + src.net().knot_vector(ParamAxis::V).degree();
    let x = 2.0 * te - 1.0;
    let (mut prev, mut cur) = (1.0_f64, x);
    for _ in 1..m {
        let next = 2.0 * x * cur - prev;
        prev = cur;
        cur = next;
    }
    let (vhi, _) = weights(src.net());
    let (_, vlo) = weights(out.net());
    let b = 1.0 + w.lo * (te - 1.0);
    let want =
        eps * cur * vhi / vlo * fmath::powi(1.0 - w.lo, 4) / (b * b * fmath::powi(1.0 - w.hi, 2));
    assert!(
        out.bound() >= want && out.bound() <= (want + e.extension.unwrap()) * (1.0 + 1e-9) + 1e-15,
        "{} vs {want}",
        out.bound()
    );
    // the part over the section is the source's, bit for bit
    for (i, j) in [(0, 0), (2, 1), (4, 2)] {
        let uv = Point2::new(
            dom.x_min() + dom.x_interval().length() * f64::from(i) / 4.0,
            dom.y_min() + dom.y_interval().length() * f64::from(j) / 2.0,
        );
        assert_eq!(e.extended.surface.point(uv), s.point(uv), "{uv:?}");
    }
    // a long ask stays short of the section weight's zero (B = 0 at t = 1 - 1 / w): met
    // short of it, or refused
    match extend_by_distance(&s, dom, Boundary::VMax, 50.0, ContinueAs::Natural) {
        Ok(long) => {
            let te = blend_face(&long.extended.surface).across().unwrap().max();
            assert!(1.0 + w.lo * (te - 1.0) > 0.0, "{te}");
        }
        Err(e) => assert!(
            matches!(
                e,
                SurfaceError::WeightVanishes { .. } | SurfaceError::NotExtendable { .. }
            ),
            "{e:?}"
        ),
    }
}

/// A lead-in grown past a foot: the usual one as any Gⁿ round, and a short one, whose weight falls
/// to zero sooner past the foot, a shorter way. Either way the bound grows by no less than the
/// closed form `T_m(2 te - 1)`, `m` the section's degree plus the net's, times the net's and the
/// section's weight ratios read at the ends; what is over the section stays bit for bit; and an
/// ask past the weight's zero is refused.
#[test]
fn a_lead_in_grown_past_a_foot_has_its_bound_grown_over_its_weight() {
    use scx_surface::blend::{Fullness, LeadIn, Section, SmoothOrder};
    for (length, degree, d) in [(1.0, 7_usize, 0.3), (0.2, 8, 0.05)] {
        let section = Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::LeadIn(LeadIn::new(length).unwrap()),
        };
        let (s, dom) = round_of(2.0, 0.0, 4.0, section);
        let src = blend_face(&s);
        assert!(src.base().thumbweight().is_some(), "{length}");
        let e = extend_by_distance(&s, dom, Boundary::VMax, d, ContinueAs::Natural).unwrap();
        let out = blend_face(&e.extended.surface);
        let te = out.across().unwrap().max();
        assert!(te > 1.0, "{te}");
        let m = degree + src.net().knot_vector(ParamAxis::V).degree();
        let x = 2.0 * te - 1.0;
        let grown = 0.5
            * (fmath::powi(x + (x * x - 1.0).sqrt(), m as i32)
                + fmath::powi(x - (x * x - 1.0).sqrt(), m as i32));
        assert!(
            out.bound() >= src.bound() * grown,
            "{length}: {} under {}",
            out.bound(),
            src.bound() * grown
        );
        assert!(out.bound() < 1e-3, "{length}: {}", out.bound());
        for (i, j) in [(0, 0), (2, 1), (4, 2)] {
            let uv = Point2::new(
                dom.x_min() + dom.x_interval().length() * f64::from(i) / 4.0,
                dom.y_min() + dom.y_interval().length() * f64::from(j) / 2.0,
            );
            assert_eq!(e.extended.surface.point(uv), s.point(uv), "{uv:?}");
        }
        let far = extend_by_distance(&s, dom, Boundary::VMax, 50.0, ContinueAs::Natural);
        if length < 1.0 {
            let e = far.unwrap_err();
            assert!(
                matches!(
                    e,
                    SurfaceError::WeightVanishes { .. } | SurfaceError::NotExtendable { .. }
                ),
                "{e:?}"
            );
        }
    }
}

/// A middle-radius Gⁿ round past a foot is refused by name: its weight is solved station by
/// station, so it has no enclosure over the face (PF1203).
#[test]
fn a_middle_radius_gn_round_past_a_foot_is_refused_by_name() {
    use scx_surface::blend::{Fullness, Section, SmoothOrder};
    let smooth = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::MiddleRadius(mm(2.5)),
    };
    let (s, dom) = round_of(2.0, 0.0, 4.0, smooth);
    assert!(blend_face(&s).base().thumbweight().is_none());
    let err = extend_by_distance(&s, dom, Boundary::VMax, 0.5, ContinueAs::Natural).unwrap_err();
    assert!(
        matches!(
            err,
            SurfaceError::NotExtendable {
                axis: ParamAxis::V,
                kind,
            } if kind.contains("G^n")
        ),
        "{err:?}"
    );
}

/// The pin's triangle `(x, y) -> (x, y + x v)`, `x = 2u`, its corner (a pole) at u = 0.
fn triangle() -> Surface {
    let points = [0.0, 1.0, 2.0]
        .iter()
        .flat_map(|&x| [[x, 0.0, 0.0], [x, x, 0.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Ported from the pin (`every_side_extends_in_turn_and_closed_or_collapsed_sides_are_left`,
/// its triangle; `sides_extended_in_turn_each_meet_the_distance_at_the_face`): the pole's side
/// is left, the others extended in turn, each v side meeting the distance at the face's middle
/// (u = 0.5) though the u side before it widened the surface there; the source's net is kept
/// inside, bit for bit. Natural and Tangent alike.
#[test]
fn sides_extended_in_turn_leave_the_pole_and_meet_the_distance_at_the_face() {
    let t = triangle();
    let d = 0.5;
    for how in [ContinueAs::Natural, ContinueAs::Tangent] {
        let e = extend_sides(&t, how, d).unwrap();
        assert_eq!(
            e.sides,
            [
                SideGrown::Collapsed,
                SideGrown::Extended,
                SideGrown::Extended,
                SideGrown::Extended
            ],
            "{how:?}"
        );
        assert!(
            e.to.x_min() == 0.0 && e.to.x_max() > 1.0,
            "{how:?} {:?}",
            e.to
        );
        assert!(
            e.to.y_min() < 0.0 && e.to.y_max() > 1.0,
            "{how:?} {:?}",
            e.to
        );
        let at = |u: f64, v: f64| e.surface.point(Point2::new(u, v));
        for (v_face, v_end) in [(0.0, e.to.y_min()), (1.0, e.to.y_max())] {
            let reach = at(0.5, v_end).distance(at(0.5, v_face));
            assert!((reach - d).abs() <= 1e-6 * d, "{how:?} {v_face}: {reach}");
        }
        for p in grid(&boxed(0.0, 0.0, 1.0, 1.0)) {
            assert_eq!(e.surface.point(p), t.point(p), "{how:?} {p:?}");
        }
    }
}

/// A square tube, closed round u: its u sides are left (an extension would lap it), its v
/// sides extended (the pin's full-turn cone in the same test).
#[test]
fn sides_extended_in_turn_leave_a_closed_direction() {
    let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    let e = extend_sides(&s, ContinueAs::Tangent, 0.25).unwrap();
    assert_eq!(
        e.sides,
        [
            SideGrown::Closed,
            SideGrown::Closed,
            SideGrown::Extended,
            SideGrown::Extended
        ]
    );
    assert_eq!(e.to.x_interval(), boxed(0.0, 0.0, 4.0, 1.0).x_interval());
    let z = |v: f64| e.surface.point(Point2::new(0.5, v)).z;
    assert!((z(e.to.y_min()) + 0.25).abs() <= 1e-6 && (z(e.to.y_max()) - 1.25).abs() <= 1e-6);
}

/// Only a NURBS surface is extended side by side: an analytic kind is its callers' to grow.
#[test]
fn sides_extended_in_turn_refuse_an_analytic_kind() {
    let p = Surface::Plane(Plane::new(frame()));
    assert!(matches!(
        extend_sides(&p, ContinueAs::Tangent, 1.0),
        Err(SurfaceError::NotExtendable { .. })
    ));
}

/// Row PF1766: a procedural revolution of a line is grown in `v` to its apex at most (past it
/// the surface turns over itself, as past a pole); a skew line (a hyperboloid) has no apex
/// and grows the whole margin.
#[test]
fn a_revolved_line_grows_to_its_apex_at_most() {
    let rev = |origin: Point3| {
        let r = Revolution::from_generator(
            &scx_surface::Generator::Line {
                origin,
                direction: Vec3::new(0.5, 0.0, 1.0),
            },
            Extent1d::new(0.0, 2.0).unwrap(),
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        )
        .unwrap();
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
    };
    let fb = Extent2d::from_bounds(0.0, 0.0, 0.25, 2.0).unwrap();
    // radius 2 at v = 0, the apex at v = -4
    let g = scx_surface::grown_by(&rev(Point3::new(2.0, 0.0, 0.0)), fb, 100.0);
    assert_eq!(g.y_min(), -4.0);
    assert!(g.y_max() > 50.0, "{g:?}");
    let skew = scx_surface::grown_by(&rev(Point3::new(2.0, 0.5, 0.0)), fb, 100.0);
    assert!(skew.y_min() < -50.0, "{skew:?}");
}

/// A wall on `quarters` quarter arcs of the unit circle in `u` (rational quadratic, one span
/// each, `1/8` wide), straight from `z = 0` to `1` in `v`.
fn arc_wall(quarters: usize) -> Surface {
    let c = std::f64::consts::FRAC_1_SQRT_2;
    let corners = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
    let mut knots = vec![0.0; 3];
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for k in 0..quarters {
        let [a, b] = [corners[k], corners[k + 1]];
        let mut row = vec![(a, 1.0), ([a[0] + b[0], a[1] + b[1]], c)];
        if k + 1 == quarters {
            row.push((b, 1.0));
        }
        for (p, w) in row {
            for z in [0.0, 1.0] {
                pts.push([p[0], p[1], z]);
                ws.push(w);
            }
        }
        let x = (k + 1) as f64 / 8.0;
        knots.extend(vec![x; if k + 1 == quarters { 3 } else { 2 }]);
    }
    let n = pts.len() / 2;
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(2, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 2, pts).unwrap(),
            Some(Net::new(n, 2, ws).unwrap()),
        )
        .unwrap(),
    ))
}

/// solidcore#3481: Natural keeps an edge row on its last span's ellipse, so a wall on three
/// quarters of the unit circle closes after a quarter turn more, an arc of `π/2` across. An
/// ask past it is refused naming that length (to the measure's stop); one within it goes
/// on to the continuation.
#[test]
fn natural_past_a_full_turn_of_an_edge_rows_circle_is_refused() {
    let s = arc_wall(3);
    let dom = boxed(0.0, 0.0, 0.375, 1.0);
    let quarter = std::f64::consts::FRAC_PI_2;
    match extend_by_distance(&s, dom, Boundary::UMax, 2.0, ContinueAs::Natural) {
        Err(SurfaceError::OverATurn {
            workable: Some(lower),
        }) => assert!((lower - quarter).abs() <= 1e-6 * quarter, "{lower}"),
        other => panic!("{other:?}"),
    }
    // within the turn the ask goes on to the continuation, and builds (PF1866)
    assert!(extend_by_distance(&s, dom, Boundary::UMax, 0.5, ContinueAs::Natural).is_ok());
    // the other end turns the same way, back onto (1, 0) from (0, -1)
    assert!(matches!(
        extend_by_distance(&s, dom, Boundary::UMin, 2.0, ContinueAs::Natural),
        Err(SurfaceError::OverATurn { workable: Some(_) })
    ));
    // a Tangent mirror is no ellipse continued: not refused
    assert!(extend_by_distance(&s, dom, Boundary::UMax, 2.0, ContinueAs::Tangent).is_ok());
}

/// PF1866: Natural at the net's end takes the pin's route (the mirror's solve on the rows'
/// own continuation), so the three-quarter unit circle wall, which the iso-row path refused
/// at every distance (`Across(BelowFloor)`), continues on its circle at both ends: the new
/// end is at the old end's angle plus the distance (an arc of the unit circle), the joint the
/// end piece's own, the length met to the stop.
#[test]
fn natural_at_the_net_end_continues_a_three_quarter_circle_on_itself() {
    let s = arc_wall(3);
    let dom = boxed(0.0, 0.0, 0.375, 1.0);
    let d = 0.5;
    for (side, from, end_angle) in [
        (Boundary::UMax, 0.375, -std::f64::consts::FRAC_PI_2 + d),
        (Boundary::UMin, 0.0, -d),
    ] {
        let e = extend_by_distance(&s, dom, side, d, ContinueAs::Natural).unwrap();
        meets(&e, d);
        assert_eq!(e.extended.joints.len(), 1, "{side:?}");
        assert_eq!(e.extended.joints[0].continuity, Continuity::SamePiece);
        assert_eq!(e.extended.joints[0].at, from);
        let to = if side == Boundary::UMax {
            e.to.x_max()
        } else {
            e.to.x_min()
        };
        let pts = past(&e.extended.surface, from, to);
        for p in &pts {
            assert!((hypot(p.x, p.y) - 1.0).abs() < 1e-12, "{side:?} {p:?}");
        }
        let end = pts.last().unwrap();
        let got = fmath::atan2(end.y, end.x);
        assert!((got - end_angle).abs() < 1e-6, "{side:?} {got} {end_angle}");
        for p in grid(&dom) {
            assert_eq!(e.extended.surface.point(p), s.point(p), "{side:?} {p:?}");
        }
    }
}

/// Natural off the net's end (a face box inside the net, which the pin refuses) keeps the
/// iso-row path: the parabola's half box grown past `u = 1/2` stays on the parabola, its arc
/// from the old side the distance in closed form, the surface's own continuation (no
/// construction bound).
#[test]
fn natural_off_the_net_end_continues_the_iso_row() {
    let s = parabola();
    let dom = boxed(0.0, 0.0, 0.5, 1.0);
    let d = 0.25;
    let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Natural).unwrap();
    assert_eq!(e.extension, None);
    let pts = past(&e.extended.surface, 0.5, e.to.x_max());
    for p in &pts {
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    let end = pts.last().unwrap().x;
    assert!(
        (parabola_arc(end) - parabola_arc(0.5) - d).abs() < 1e-7,
        "{end}"
    );
}

/// The pin's Natural arm of `extended_in_turn` (solidcore#3481): round the three-quarter
/// circle the u sides are asked a quarter of the open quarter turn at most, `π/8` of the
/// unit circle, and said so ([`SideGrown::UpToLimit`]); the straight v sides take the whole
/// distance. A full circle's u sides are closed.
#[test]
fn natural_sides_round_an_edge_rows_circle_stop_at_a_quarter_of_the_turn_left() {
    let s = arc_wall(3);
    let d = 1.0;
    let e = extend_sides(&s, ContinueAs::Natural, d).unwrap();
    assert_eq!(
        e.sides,
        [
            SideGrown::UpToLimit,
            SideGrown::UpToLimit,
            SideGrown::Extended,
            SideGrown::Extended
        ]
    );
    let eighth = std::f64::consts::FRAC_PI_8;
    let angle = |u: f64| {
        let p = e.surface.point(Point2::new(u, 0.5));
        assert!((hypot(p.x, p.y) - 1.0).abs() < 1e-12, "{p:?}");
        fmath::atan2(p.y, p.x)
    };
    // the quarter turn's length is met to its measure's stop, the ask a quarter of it
    assert!(
        (angle(e.to.x_min()) + eighth).abs() < 1e-6,
        "{}",
        angle(e.to.x_min())
    );
    assert!(
        (angle(e.to.x_max()) - (-std::f64::consts::FRAC_PI_2 + eighth)).abs() < 1e-6,
        "{}",
        angle(e.to.x_max())
    );
    let z = |v: f64| e.surface.point(Point2::new(0.1, v)).z;
    assert!((z(e.to.y_min()) + d).abs() <= 1e-6 && (z(e.to.y_max()) - 1.0 - d).abs() <= 1e-6);
    // a full circle closes round u
    let full = extend_sides(&arc_wall(4), ContinueAs::Natural, d).unwrap();
    assert_eq!(full.sides[0], SideGrown::Closed);
    assert_eq!(full.sides[1], SideGrown::Closed);
}

/// The pin's `extended_in_turn` on a revolution (ledger-surface-5 slice 2): a quarter turn of
/// the line `x = 5`, `z` in `[0, 10]`, about z (a quarter cylinder) extended 2 past every
/// side leaves its sides round the axis (`AroundAxis`) and runs its ends on along the line,
/// to `z` in `[-2, 12]`; as an extrusion of the quarter circle by `(0, 0, 10)` all four
/// sides grow, the circle run on by `2 / 5` rad each way (Ruled: along its end tangents).
/// Truth: closed form.
#[test]
fn procedural_surfaces_extend_on_every_side_in_turn() {
    use core::f64::consts::FRAC_PI_2;
    use scx_surface::{Extrusion, Procedural, Revolution};
    let line = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let rev: Surface = Procedural::new(
        Revolution::new(
            &Curve::Line(line),
            Extent1d::new(0.0, 10.0).unwrap(),
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
    )
    .unwrap()
    .into();
    let Surface::Procedural(p) = &rev else {
        panic!("a revolution is procedural");
    };
    let d = p.domain();
    let v = match d.v {
        scx_num::domain::ParamDomain::Bounded(e) => e,
        other => panic!("{other:?}"),
    };
    let face = Extent2d::from_intervals(Extent1d::new(0.0, 0.25).unwrap(), v);
    let e = extend_sides_over(
        &rev,
        face,
        ContinueAs::Natural,
        2.0,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(
        e.sides,
        [
            SideGrown::AroundAxis,
            SideGrown::AroundAxis,
            SideGrown::Extended,
            SideGrown::Extended
        ]
    );
    for (uv, z) in [
        ((e.to.x_min(), e.to.y_min()), -2.0),
        ((e.to.x_max(), e.to.y_max()), 12.0),
    ] {
        let p = e.surface.point(Point2::new(uv.0, uv.1));
        assert!((p.z - z).abs() < 1e-6, "{p:?}");
        assert!((hypot(p.x, p.y) - 5.0).abs() < 1e-9, "{p:?}");
    }
    let c = Circle::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
    let ext: Surface = Procedural::new(
        Extrusion::new(
            &Curve::Circle(c),
            Extent1d::new(0.0, FRAC_PI_2).unwrap(),
            Vec3::new(0.0, 0.0, 10.0),
            Extent1d::new(0.0, 1.0).unwrap(),
        )
        .unwrap(),
    )
    .unwrap()
    .into();
    let Surface::Procedural(p) = &ext else {
        panic!("an extrusion is procedural");
    };
    let d = p.domain();
    let b = |x: scx_num::domain::ParamDomain| match x {
        scx_num::domain::ParamDomain::Bounded(e) => e,
        other => panic!("{other:?}"),
    };
    let face = Extent2d::from_intervals(b(d.u), b(d.v));
    let e = extend_sides_over(
        &ext,
        face,
        ContinueAs::Ruled,
        2.0,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(e.sides, [SideGrown::Extended; 4]);
}

/// The revolution of `circle` over `[0, pi/2]` about z, with its face box: a quarter turn in
/// `u` and the generator's whole range in `v`.
fn revolved_arc(circle: Circle) -> (Surface, Extent2d) {
    use core::f64::consts::FRAC_PI_2;
    use scx_surface::{Procedural, Revolution};
    let rev: Surface = Procedural::new(
        Revolution::new(
            &Curve::Circle(circle),
            Extent1d::new(0.0, FRAC_PI_2).unwrap(),
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
    )
    .unwrap()
    .into();
    let Surface::Procedural(p) = &rev else {
        panic!("a revolution is procedural");
    };
    let v = match p.domain().v {
        scx_num::domain::ParamDomain::Bounded(e) => e,
        other => panic!("{other:?}"),
    };
    let face = Extent2d::from_intervals(Extent1d::new(0.0, 0.25).unwrap(), v);
    (rev, face)
}

/// The angle about z from `a` to `b`, radians.
fn turn_about_z(a: Point3, b: Point3) -> f64 {
    fmath::atan2(a.x * b.y - a.y * b.x, a.x * b.x + a.y * b.y)
}

/// The pin's `revolution_turned_on` arm of `extended_in_turn` (ledger-surface-7): a quarter
/// turn about z of a quarter of the circle of radius 3 about `(10, 0, 0)` in the xz plane (a
/// torus but for its label) has its sides round the axis turned on as a torus's: each `u` side
/// moves by the angle that is the distance along the parallel through the side's middle, the
/// radius there times the angle (the pin's measure). Asked past a quarter of the turn the face
/// leaves open (here three quarters), each side stops there and says so (`UpToLimit`). The
/// turned box is on the torus. Truth: closed form (the parallel's arc length, the torus).
#[test]
fn a_revolved_circle_arc_turns_on_round_its_axis_as_a_torus() {
    use core::f64::consts::PI;
    let circle = Circle::new(
        Frame::new(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let (rev, face) = revolved_arc(circle);
    let v_mid = face.y_interval().mid();
    let x = rev.point(Point2::new(0.0, v_mid));
    let radius = hypot(x.x, x.y);
    for how in [ContinueAs::Natural, ContinueAs::Ruled] {
        let d = 2.0;
        let e =
            extend_sides_over(&rev, face, how, d, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(e.sides[0], SideGrown::Extended, "{how:?}");
        assert_eq!(e.sides[1], SideGrown::Extended, "{how:?}");
        let at = |u: f64| e.surface.point(Point2::new(u, v_mid));
        // on the torus over the turned box
        for uv in grid(&Extent2d::from_intervals(
            e.to.x_interval(),
            face.y_interval(),
        )) {
            let p = e.surface.point(uv);
            assert!(
                (hypot(hypot(p.x, p.y) - 10.0, p.z) - 3.0).abs() <= 1e-12,
                "{p:?}"
            );
        }
        let below = turn_about_z(at(e.to.x_min()), at(face.x_min()));
        let above = turn_about_z(at(face.x_max()), at(e.to.x_max()));
        for turned in [below, above] {
            assert!((radius * turned - d).abs() <= 1e-9 * d, "{how:?}: {turned}");
        }
        // the v sides grew as before, on the turned box
        assert!(
            e.to.y_min() < face.y_min() && e.to.y_max() > face.y_max(),
            "{how:?}"
        );
    }
    // past a quarter of the open three quarters of a turn: 3 pi / 8 each way
    let e = extend_sides_over(
        &rev,
        face,
        ContinueAs::Ruled,
        1000.0,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(e.sides[0], SideGrown::UpToLimit);
    assert_eq!(e.sides[1], SideGrown::UpToLimit);
    let at = |u: f64| e.surface.point(Point2::new(u, v_mid));
    let below = turn_about_z(at(e.to.x_min()), at(face.x_min()));
    let above = turn_about_z(at(face.x_max()), at(e.to.x_max()));
    for turned in [below, above] {
        assert!((turned - 3.0 * PI / 8.0).abs() <= 1e-12, "{turned}");
    }
}

/// The pin turns only a revolution that is a torus: a circle arc whose plane is tilted off the
/// axis revolves to no torus (the pin's `lies_on` refuses its form), so its sides round the
/// axis are left (`AroundAxis`), as any other generator's.
#[test]
fn a_revolved_circle_off_the_axis_plane_keeps_its_sides_round_the_axis() {
    let circle = Circle::new(
        Frame::new(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.5),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let (rev, face) = revolved_arc(circle);
    let e = extend_sides_over(
        &rev,
        face,
        ContinueAs::Ruled,
        2.0,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(e.sides[0], SideGrown::AroundAxis);
    assert_eq!(e.sides[1], SideGrown::AroundAxis);
    assert_eq!(e.to.x_interval(), face.x_interval());
}

/// The offset by `d` of `base` over `face`, procedural (its points exact; the coarse aim is
/// only its fit's).
fn offset_of(base: Surface, face: Extent2d, d: f64) -> Surface {
    let made = Offset::new(
        base,
        Length::from_mm(d),
        face,
        1e-2,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(made).unwrap()))
}

/// The pin's `revolution_turned_on` under its offsets (ledger-surface-7): the offset by 0.5 of
/// the quarter torus above has its sides round the axis turned on as its base's, by the angle
/// that is the distance along the base's parallel through the side's middle (the pin measures
/// on the base), and offset again over the turned box; past a quarter of the open turn each
/// side stops there (`UpToLimit`). The grown sheet is on the offset torus (minor radius 3 +/-
/// 0.5). Truth: closed form.
#[test]
fn an_offset_of_a_revolved_circle_arc_turns_on_round_its_axis_as_its_base() {
    use core::f64::consts::PI;
    let circle = Circle::new(
        Frame::new(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let (rev, face) = revolved_arc(circle);
    let v_mid = face.y_interval().mid();
    let b = rev.point(Point2::new(0.0, v_mid));
    let radius = hypot(b.x, b.y);
    let off = offset_of(rev.clone(), face, 0.5);
    let base = rev;
    let minor = |p: Point3| hypot(hypot(p.x, p.y) - 10.0, p.z);
    let r_off = minor(off.point(Point2::new(0.0, v_mid)));
    assert!((r_off - 3.0).abs() > 0.49, "{r_off}");
    let d = 2.0;
    let e = extend_sides_over(
        &off,
        face,
        ContinueAs::Ruled,
        d,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(e.sides[0], SideGrown::Extended);
    assert_eq!(e.sides[1], SideGrown::Extended);
    for uv in grid(&Extent2d::from_intervals(
        e.to.x_interval(),
        face.y_interval(),
    )) {
        let p = e.surface.point(uv);
        assert!((minor(p) - r_off).abs() <= 1e-9, "{p:?}");
    }
    let at = |u: f64| e.surface.point(Point2::new(u, v_mid));
    let below = turn_about_z(at(e.to.x_min()), at(face.x_min()));
    let above = turn_about_z(at(face.x_max()), at(e.to.x_max()));
    for turned in [below, above] {
        assert!((radius * turned - d).abs() <= 1e-9 * d, "{turned}");
    }
    // Nine tenths of the turn made: a quarter of the open tenth, pi / 20, is less than 2 / 10.
    let wide = Extent2d::from_intervals(Extent1d::new(0.0, 0.9).unwrap(), face.y_interval());
    let off = offset_of(base, wide, 0.5);
    let e = extend_sides_over(
        &off,
        wide,
        ContinueAs::Ruled,
        d,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(e.sides[0], SideGrown::UpToLimit);
    assert_eq!(e.sides[1], SideGrown::UpToLimit);
    let at = |u: f64| e.surface.point(Point2::new(u, v_mid));
    let below = turn_about_z(at(e.to.x_min()), at(wide.x_min()));
    let above = turn_about_z(at(wide.x_max()), at(e.to.x_max()));
    for turned in [below, above] {
        assert!((turned - PI / 20.0).abs() <= 1e-12, "{turned}");
    }
}

/// An offset of a revolution whose generator is no circle arc in a plane through the axis
/// keeps its sides round the axis (`AroundAxis`), as the pin leaves its base's.
#[test]
fn an_offset_of_a_revolution_of_no_torus_keeps_its_sides_round_the_axis() {
    let circle = Circle::new(
        Frame::new(
            Point3::new(10.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.5),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let (rev, face) = revolved_arc(circle);
    let off = offset_of(rev, face, 0.5);
    let e = extend_sides_over(
        &off,
        face,
        ContinueAs::Ruled,
        2.0,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(e.sides[0], SideGrown::AroundAxis);
    assert_eq!(e.sides[1], SideGrown::AroundAxis);
    assert_eq!(e.to.x_interval(), face.x_interval());
}

/// PF1974/PF1975: a radius-5 cylinder's exact NURBS form round its whole turn (`u` its arc
/// length over `[u0, u0 + 10 pi]`, closed), its seam moved onto one of its quarter knots
/// whose move by the period rounds, then extended `Tangent` past its open sides. Before, the
/// move left a sliver span an ulp wide beside the knot (refused `NotExact` here) or, where it
/// fell at the end, five knots there (refused `Multiplicity` by the move). Each is now moved
/// and extended, the extension the cylinder continued along `z`.
#[test]
fn a_cylinder_form_with_its_seam_moved_onto_a_rounding_knot_extends() {
    use core::f64::consts::PI;
    let cyl = Cylinder::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap();
    for (u0, t) in [
        (-4.0 * PI, -2.5 * PI),
        (-4.0 * PI, 2.5 * PI),
        (-4.0 * PI, 5.0 * PI),
        (0.0, 5.0 * PI),
        (-2.0 * PI, 5.0 * PI),
        (0.0, 2.5 * PI),
    ] {
        let over = Extent2d::from_bounds(u0, 0.0, u0 + 10.0 * PI, 20.0).unwrap();
        let form = Arc::new(cyl.to_nurbs(&over).unwrap()).with_smooth_periods();
        let moved = form.seam_moved(ParamAxis::U, t).unwrap();
        let grown = extend_sides(&Surface::Nurbs(Arc::new(moved)), ContinueAs::Tangent, 40.0)
            .unwrap_or_else(|e| panic!("u0 {u0} t {t}: {e:?}"));
        let (lo, hi) = (grown.to.x_min(), grown.to.x_max());
        assert!(
            (lo - t).abs() <= 1e-14 * t.abs().max(1.0),
            "u0 {u0} t {t}: {lo}"
        );
        assert_eq!(hi - lo, 10.0 * PI, "u0 {u0} t {t}");
        assert!(grown.to.y_min() <= -40.0 + 1e-9 && grown.to.y_max() >= 60.0 - 1e-9);
        for i in 0..=20 {
            let u = lo + f64::from(i) * (hi - lo) / 20.0;
            for v in [-40.0, -10.0, 10.0, 60.0] {
                let p = grown.surface.point(Point2::new(u, v));
                let r = hypot(p.x, p.y);
                assert!((r - 5.0).abs() < 1e-9, "u0 {u0} t {t} ({u}, {v}): r {r}");
                assert!(
                    (p.z - v).abs() < 1e-9,
                    "u0 {u0} t {t} ({u}, {v}): z {}",
                    p.z
                );
            }
        }
    }
}

/// Row PF1512, the pin's "analytic kinds as themselves" (`extended_sides_with` ->
/// `analytic_extended_sides`): a face's surface that is a torus, as its own kind or written
/// as its exact NURBS form, is continued as itself, [`ContinueAs::Natural`], whatever
/// continuity is asked.
#[test]
fn a_torus_face_continues_as_itself_whatever_is_asked() {
    let torus = Torus::new(frame(), mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let fb = boxed(0.0, 0.0, 0.25, 0.25);
    let s = Surface::Nurbs(Arc::new(torus.to_nurbs(&fb).unwrap()));
    let own = Surface::Torus(torus);
    let zone = Accuracy::new(mm(1e-6)).unwrap();
    let stop = Stop::default();
    let mut budget = Budget::unlimited();
    for asked in [ContinueAs::Ruled, ContinueAs::Natural] {
        for face in [&s, &own] {
            let how = continuation_for(face, fb, asked, zone, &mut budget, &stop).unwrap();
            assert_eq!(how, ContinueAs::Natural);
        }
    }
}

/// Row PF1512: a free-form face (the parabola's extrusion, no analytic within the accuracy)
/// is continued as asked.
#[test]
fn a_free_form_face_continues_as_asked() {
    let s = parabola();
    let fb = boxed(0.0, 0.0, 1.0, 1.0);
    let zone = Accuracy::new(mm(1e-6)).unwrap();
    let stop = Stop::default();
    let mut budget = Budget::unlimited();
    let how = continuation_for(&s, fb, ContinueAs::Ruled, zone, &mut budget, &stop).unwrap();
    assert_eq!(how, ContinueAs::Ruled);
}

/// Ported from the pin (`a_label_its_form_does_not_prove_extends_as_the_form`, row PF1512): a
/// form near a torus but not on it within the accuracy (one middle control point moved 1e-3
/// off) is no analytic kind here, so it continues as asked, Ruled, as the pin drops a label
/// its form does not prove and extends the form.
#[test]
fn a_form_its_certificate_does_not_prove_continues_as_asked() {
    let torus = Torus::new(frame(), mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let fb = boxed(0.0, 0.0, 0.25, 0.25);
    let n = torus.to_nurbs(&fb).unwrap();
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let mut points = net.points().to_vec();
    let mid = (rows / 2) * cols + cols / 2;
    points[mid][2] += 1e-3;
    let moved = n
        .with_points(Net::new(rows, cols, points).unwrap())
        .unwrap();
    let s = Surface::Nurbs(Arc::new(moved));
    let zone = Accuracy::new(mm(1e-6)).unwrap();
    let mut budget = Budget::unlimited();
    let how = continuation_for(
        &s,
        fb,
        ContinueAs::Ruled,
        zone,
        &mut budget,
        &Stop::default(),
    );
    assert_eq!(how.unwrap(), ContinueAs::Ruled);
}

/// A degree 1 by 1 sheet from rows along u of two points along v (`[x, y, z, w]`, Euclidean
/// points and their weights), on `u` knots `u` and `v` in `[0, 1]`.
fn straight_sheet(rows: &[[[f64; 4]; 2]], u: &[f64]) -> Surface {
    let points = rows
        .iter()
        .flatten()
        .map(|&[x, y, z, _]| [x, y, z])
        .collect();
    let weights = rows.iter().flatten().map(|p| p[3]).collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, u.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(rows.len(), 2, points).unwrap(),
        Some(Net::new(rows.len(), 2, weights).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The unit square in `x, z`, straight along u, its weights growing towards `x = 1` by `even`
/// on the edge `z = 0` and by `uneven` on `z = 1` (the pin's `growing_weight(1)` for 2 and 2,
/// and its sheets of 2 and 4, 1.5 and 3).
fn growing_straight(even: f64, uneven: f64) -> Surface {
    straight_sheet(
        &[
            [[0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 1.0, 1.0]],
            [[1.0, 0.0, 0.0, even], [1.0, 0.0, 1.0, uneven]],
        ],
        &[0.0, 0.0, 1.0, 1.0],
    )
}

/// Ported from the pin (`a_straight_side_extends_past_the_limit_of_its_growing_weights`,
/// #30942): a straight side has no end where its weights' growth would hold a mirror's length
/// back. At every `v` a Tangent extension by any `d` stays on the source's line there, past its
/// end; in the middle, where the distance is measured, it is `d` long. The uneven sheet's rows
/// have different weight ratios, as a chamfer's face beside a cone has.
#[test]
fn a_straight_side_extends_past_the_limit_of_its_growing_weights() {
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    for (name, s) in [
        ("even", growing_straight(2.0, 2.0)),
        ("uneven", growing_straight(2.0, 4.0)),
    ] {
        for d in [0.1, 1.0, 2.0, 100.0] {
            let e = extend_by_distance(&s, dom, Boundary::UMax, d, ContinueAs::Tangent)
                .unwrap_or_else(|e| panic!("{name} {d}: {e:?}"));
            let g = &e.extended.surface;
            let end = e.to.x_interval().max();
            for v in [0.0, 0.25, 0.5, 1.0] {
                let at = |s: &Surface, u: f64| s.point(Point2::new(u, v));
                let (from, joint, to) = (at(&s, 0.0), at(&s, 1.0), at(g, end));
                let (line, run) = (joint - from, to - joint);
                let off = line.cross(run).length() / line.length();
                assert!(off < 1e-9 * d, "{name} {d} {v}: {off} off the line");
                assert!(line.dot(run) > 0.0, "{name} {d} {v}: {to:?}");
                if v == 0.5 {
                    assert!((run.length() - d).abs() < 1e-6 * d, "{name} {d}: {to:?}");
                }
            }
            assert!(e.source < 1e-12, "{name} {d}: {}", e.source);
        }
    }
}

/// Ported from the pin (`both_ends_of_a_straight_side_extend_past_the_limit_of_its_growing_weights`,
/// #30942): both ends of a straight direction extended, one after the other. The second is as
/// straight as the first, though its rows have the first's leg by then: read on the source.
#[test]
fn both_ends_of_a_straight_side_extend_past_the_limit_of_its_growing_weights() {
    let s = growing_straight(1.5, 3.0);
    for d in [0.1, 0.5, 2.0, 5.0] {
        let e = extend_sides_over_by(
            &s,
            boxed(0.0, 0.0, 1.0, 1.0),
            ContinueAs::Tangent,
            [Some(d), Some(d), None, None],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{d}: {e:?}"));
        for side in e.sides.iter().take(2) {
            assert_eq!(*side, SideGrown::Extended, "{d}");
        }
        let x = e.to.x_interval();
        assert!(x.min() < 0.0 && x.max() > 1.0, "{d}: {x:?}");
    }
}

/// Ported from the pin (`a_straight_sheet_extended_before_extends_on_its_other_side_too`,
/// #30942): a sheet extended on one side, then on the other in a second call, as Extend Sheet
/// does to a surface an earlier feature already grew. The second call has no source to read,
/// and its rows are two legs on one line by then: they are straight, so the second side runs on
/// along the sheet's line by `d`, both ways round.
#[test]
fn a_straight_sheet_extended_before_extends_on_its_other_side_too() {
    let s = growing_straight(1.5, 3.0);
    let mid = |x: &Surface, u: f64| x.point(Point2::new(u, 0.5));
    let along = mid(&s, 1.0) - mid(&s, 0.0);
    for (first, second) in [
        (Boundary::UMin, Boundary::UMax),
        (Boundary::UMax, Boundary::UMin),
    ] {
        for d in [0.1, 0.5, 2.0] {
            let once =
                extend_by_distance(&s, boxed(0.0, 0.0, 1.0, 1.0), first, d, ContinueAs::Tangent)
                    .unwrap_or_else(|e| panic!("{first:?} {d}: {e:?}"));
            let grown = &once.extended.surface;
            let lo = once.to;
            let twice = extend_by_distance(grown, lo, second, d, ContinueAs::Tangent)
                .unwrap_or_else(|e| panic!("{first:?} then {second:?} {d}: {e:?}"));
            let hi = twice.to;
            let (edge, end) = if second == Boundary::UMax {
                (
                    mid(grown, lo.x_interval().max()),
                    mid(&twice.extended.surface, hi.x_interval().max()),
                )
            } else {
                (
                    mid(grown, lo.x_interval().min()),
                    mid(&twice.extended.surface, hi.x_interval().min()),
                )
            };
            let run = end - edge;
            assert!(
                along.cross(run).length() < 1e-9 * d * along.length(),
                "{d}: {end:?}"
            );
            assert!(
                (run.length() - d).abs() < 1e-6 * d,
                "{first:?} {d}: {end:?}"
            );
        }
    }
}

/// Ported from the pin (`a_bent_side_of_straight_legs_is_mirrored_not_continued_along_its_last_leg`,
/// #30942): a degree 1 side of two legs that bend, from `(0, 0)` by `(1, 0)` to `(1, 1)`. A
/// Tangent extension mirrors the bend too, so one of 2 runs by `(1, 2)` back to `(0, 2)`; it is
/// not the last leg's line, as Ruled's is, which ends at `(1, 3)`.
#[test]
fn a_bent_side_of_straight_legs_is_mirrored_not_continued_along_its_last_leg() {
    let row = |x: f64, y: f64| [[x, y, 0.0, 1.0], [x, y, 1.0, 1.0]];
    let s = straight_sheet(
        &[row(0.0, 0.0), row(1.0, 0.0), row(1.0, 1.0)],
        &[0.0, 0.0, 1.0, 2.0, 2.0],
    );
    for (how, to) in [
        (ContinueAs::Tangent, Point3::new(0.0, 2.0, 0.5)),
        (ContinueAs::Ruled, Point3::new(1.0, 3.0, 0.5)),
    ] {
        let e = extend_by_distance(&s, boxed(0.0, 0.0, 2.0, 1.0), Boundary::UMax, 2.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e:?}"));
        let p = e
            .extended
            .surface
            .point(Point2::new(e.to.x_interval().max(), 0.5));
        assert!((p - to).length() < 1e-6, "{how:?}: {p:?}");
    }
}

/// Ported from the pin (#32926, `curvature_s_bound_does_not_grow_with_the_rows_across_the_side`,
/// its distances): Curvature on a cubic-by-linear lofted strip of ten rows (SolidCraft #32920)
/// meets every distance asked for. With the rows' rounding compounded across the side, its
/// bound passed `1e-6 d` and most of these were refused.
#[test]
fn curvature_on_a_ten_row_lofted_strip_meets_every_distance() {
    let n = 10;
    let rows = [[0.0, 0.0], [30.0, 8.0], [60.0, -4.0], [100.0, 2.4]];
    let points = rows
        .iter()
        .flat_map(|&[x, y]| (0..n).map(move |j| [x, y, 120.0 * j as f64 / (n - 1) as f64]))
        .collect();
    let mut v = vec![0.0];
    v.extend((0..n).map(|j| j as f64 / (n - 1) as f64));
    v.push(1.0);
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, v).unwrap(),
            Net::new(4, n, points).unwrap(),
            None,
        )
        .unwrap(),
    ));
    for d in [1.0, 5.0, 10.0, 22.0, 40.0] {
        let e = extend_by_distance(
            &s,
            boxed(0.0, 0.0, 1.0, 1.0),
            Boundary::UMax,
            d,
            ContinueAs::Curvature,
        )
        .unwrap_or_else(|e| panic!("{d}: {e:?}"));
        meets(&e, d);
    }
}

/// Row `PF6214` (t2 1221zzPC): a blend face over part of its section
/// ([`scx_surface::BlendSurface::over_v`], a sheet face trimmed across its section) is its
/// net restricted on the same parameters: the same points at the same `(u, v)`, the same
/// bound, no support past the part. Extended back across the cut it is the whole face
/// again, and grown along its spine it keeps to its part.
#[test]
fn a_round_over_part_of_its_section_is_its_net_restricted_and_extends_back() {
    let r = 2.0;
    let (s, dom) = round(r, 0.0, 4.0);
    let src = blend_face(&s);
    let (v0, v1) = (dom.y_min(), dom.y_max());
    let cut = v0 + 0.3 * (v1 - v0);
    let part = Extent1d::new(cut, v1).unwrap();
    let on = src.over_v(part).unwrap();
    assert_eq!(on.net().domain().y_interval(), part);
    assert_eq!(on.net().domain().x_interval(), dom.x_interval());
    // the bound grown by the insertions' rounding only (t2 1221zzPY)
    assert!(on.bound() >= src.bound() && on.bound() <= src.bound() + 1e-12);
    assert!(on.across().is_some());
    let face = Surface::Procedural(Arc::new(Procedural::new(on).unwrap()));
    assert_eq!(face.domain().v, scx_num::domain::ParamDomain::Bounded(part));
    for i in 0..=4 {
        for j in 0..=4 {
            let uv = Point2::new(
                dom.x_min() + (dom.x_max() - dom.x_min()) * f64::from(i) / 4.0,
                cut + (v1 - cut) * f64::from(j) / 4.0,
            );
            let (p, q) = (face.point(uv), s.point(uv));
            assert!((p - q).length() < 1e-12, "{uv:?}: {p:?} {q:?}");
        }
    }
    // extended back across the cut: the whole face, from the blend's own net
    let back = extend(&face, dom).unwrap().surface;
    assert_eq!(
        blend_face(&back).net().domain().y_interval(),
        dom.y_interval()
    );
    for j in 0..=4 {
        let uv = Point2::new(1.0, v0 + (cut - v0) * f64::from(j) / 4.0);
        let (p, q) = (back.point(uv), s.point(uv));
        assert!((p - q).length() < 1e-12, "{uv:?}: {p:?} {q:?}");
    }
    // grown along the spine: still over its part, still on its cylinder
    let long = Extent2d::from_bounds(dom.x_min(), cut, dom.x_max() + 1.0, v1).unwrap();
    let grown = extend(&face, long).unwrap().surface;
    let g = blend_face(&grown);
    assert_eq!(g.net().domain().y_interval(), part);
    assert!(g.net().domain().x_max() >= dom.x_max() + 1.0 - 1e-12);
    let p = grown.point(Point2::new(dom.x_max() + 1.0, 0.5 * (cut + v1)));
    assert!((hypot(p.y - r, p.z - r) - r).abs() < 1e-6, "{p:?}");
    // a part off the section is refused
    let off = Extent1d::new(v1 + 0.1, v1 + 0.2).unwrap();
    assert!(src.over_v(off).is_err());
}

/// t2 1221zzPY: a blend face's domain is the range it says it is over, to the bit, a cut an
/// ulp inside an end included: the chord round grown past one foot and cut an ulp short of
/// the other ends there. A strip an ulp wide, whose restriction's rounding would leave its
/// section's direction unresolved (the chord's two controls a rounding apart, the normal
/// turned 45 degrees), is refused by name.
#[test]
fn a_blend_face_cut_an_ulp_inside_its_end_ends_there_and_an_ulp_strip_is_refused() {
    let (s, dom) = round_of(2.0, 0.0, 4.0, scx_surface::blend::Section::Chord);
    let src = blend_face(&s);
    let (v0, v1) = (dom.y_min(), dom.y_max());
    let lo = v0 - 0.25 * (v1 - v0);
    let grown = Extent2d::from_bounds(dom.x_min(), lo, dom.x_max(), v1).unwrap();
    let wide = extend(&s, grown).unwrap().surface;
    let part = Extent1d::new(lo, v1.next_down()).unwrap();
    let on = blend_face(&wide).over_v(part).unwrap();
    assert_eq!(on.net().domain().y_interval(), part);
    assert!(on.across().is_some());
    let mid = v0 + 0.3 * (v1 - v0);
    let strip = Extent1d::new(mid, mid.next_up()).unwrap();
    let err = src.over_v(strip).unwrap_err();
    assert!(matches!(err, SurfaceError::NotExtendable { .. }), "{err:?}");
}

const EVERY_WAY: [ContinueAs; 4] = [
    ContinueAs::Natural,
    ContinueAs::Tangent,
    ContinueAs::Curvature,
    ContinueAs::Ruled,
];
const SIDES: [Boundary; 4] = [
    Boundary::UMin,
    Boundary::UMax,
    Boundary::VMin,
    Boundary::VMax,
];

/// The quadratic of the rows `[x, y, z]` at v = 0 and at v = 1, over the unit box.
fn two_rows(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> Surface {
    let points = a.into_iter().zip(b).flat_map(|(p, q)| [p, q]).collect();
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .into()
}

/// The length of `s` along u at `v`, from `u0` to `u1`, by Simpson's rule on its points' chords
/// refined once (Richardson): under 1e-9 on the smooth rows here.
fn length_at(s: &Surface, v: f64, u0: f64, u1: f64) -> f64 {
    let chords = |n: u32| -> f64 {
        let at = |i: u32| s.point(Point2::new(u0 + (u1 - u0) * f64::from(i) / f64::from(n), v));
        (0..n).map(|i| (at(i + 1) - at(i)).length()).sum()
    };
    (4.0 * chords(2000) - chords(1000)) / 3.0
}

/// The pin's `a_side_is_uniform_where_one_step_makes_one_distance_on_every_row` (solidcore#33017):
/// one step past a side is one distance all along it exactly where the rows across it are one
/// row moved. The parabola extruded meets 0.5 at every point of the side; the loft from
/// `y = x^2` to `y = 2 x^2` meets it at the middle only, and is said not to be uniform.
#[test]
fn a_side_is_uniform_where_one_step_makes_one_distance_on_every_row() {
    let dom = boxed(0.0, 0.0, 1.0, 1.0);
    let past = |s: &Surface, v: f64| {
        let e = extend_by_distance(s, dom, Boundary::UMax, 0.5, ContinueAs::Natural).unwrap();
        length_at(&e.extended.surface, v, 1.0, e.to.max().x)
    };
    let uniform = |s: &Surface| {
        distance_is_uniform(s, dom, Boundary::UMax, 0.5, ContinueAs::Natural).unwrap()
    };
    let s = parabola();
    assert!(uniform(&s));
    for v in [0.1, 0.25, 0.5, 0.75, 0.9] {
        let l = past(&s, v);
        assert!((l - 0.5).abs() < 1e-6, "{l} at v = {v}");
    }
    let row = |y: f64, z: f64| [[0.0, 0.0, z], [0.5, 0.0, z], [1.0, y, z]];
    let loft = two_rows(row(1.0, 0.0), row(2.0, 1.0));
    assert!(!uniform(&loft));
    assert!((past(&loft, 0.5) - 0.5).abs() < 1e-6);
    let (low, high) = (past(&loft, 0.1), past(&loft, 0.9));
    assert!((low - high).abs() > 1e-3, "{low} and {high}");
}

/// The pin's `distance_is_uniform_on_every_kind_and_side` (solidcore#33017), on scx's kinds.
/// Against the pin: a cone, sphere and torus are themselves in every continuation, so their
/// generators are uniform in all of them (the pin's sphere and torus: Natural only).
#[test]
fn distance_is_uniform_on_every_kind_and_side() {
    let f = frame();
    let unit = boxed(0.0, 0.0, 1.0, 1.0);
    let says =
        |what: &str, s: &Surface, dom: Extent2d, want: &dyn Fn(Boundary, ContinueAs) -> bool| {
            for side in SIDES {
                for how in EVERY_WAY {
                    assert_eq!(
                        distance_is_uniform(s, dom, side, 0.5, how).unwrap(),
                        want(side, how),
                        "{what} {side:?} {how:?}"
                    );
                }
            }
        };
    let every = |_: Boundary, _: ContinueAs| true;
    let none = |_: Boundary, _: ContinueAs| false;
    let generators =
        |side: Boundary, _: ContinueAs| matches!(side, Boundary::VMin | Boundary::VMax);
    let natural = |side: Boundary, how: ContinueAs| {
        matches!(side, Boundary::VMin | Boundary::VMax) && how == ContinueAs::Natural
    };
    says("plane", &Plane::new(f).into(), unit, &every);
    let cylinder = Cylinder::new(f, mm(2.0), Sense::Forward).unwrap();
    says("cylinder", &cylinder.into(), unit, &every);
    let cone = Cone::new(f, mm(2.0), 0.3, Sense::Forward).unwrap();
    says("cone", &cone.into(), unit, &generators);
    let ball = Sphere::new(f, mm(2.0), Sense::Forward).unwrap();
    says(
        "sphere",
        &ball.into(),
        boxed(0.0, -0.5, 1.0, 0.5),
        &generators,
    );
    let ring = Torus::new(f, mm(5.0), mm(1.0), Sense::Forward).unwrap();
    says("torus", &ring.into(), unit, &generators);

    // rows moved square to themselves, polynomial and rational; and moved at a slant
    says("parabola", &parabola(), unit, &every);
    says("quarter", &quarter(), unit, &every);
    let row = |x: f64, z: f64| [[x, 0.0, z], [x + 0.5, 0.0, z], [x + 1.0, 1.0, z]];
    says(
        "slanted",
        &two_rows(row(0.0, 0.0), row(0.5, 1.0)),
        unit,
        &none,
    );

    // extrusions of a parabolic arc and of a quarter circle in z = 0
    let arc = |points: Vec<[f64; 3]>, weights: Option<Vec<f64>>| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Curve::from(NurbsCurve::new(knots, points, weights).unwrap())
    };
    let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let swept = |c: &Curve, by: Vec3| {
        let e = Extrusion::new(c, ext(0.0, 1.0), by, ext(0.0, 1.0)).unwrap();
        Surface::from(Procedural::new(e).unwrap())
    };
    let bent = arc(
        vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
        None,
    );
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let round = arc(
        vec![[10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]],
        Some(vec![1.0, h, 1.0]),
    );
    says(
        "extrusion",
        &swept(&bent, Vec3::new(0.0, 0.0, 2.0)),
        unit,
        &every,
    );
    says(
        "oblique",
        &swept(&bent, Vec3::new(1.0, 0.0, 2.0)),
        unit,
        &none,
    );
    says(
        "right cylinder",
        &swept(&round, Vec3::new(0.0, 0.0, 20.0)),
        unit,
        &every,
    );

    // a line turned about z: on a meridian plane at a slant (a cone), uniform along it, Natural;
    // off it, (2, t, t), its turned copies are not square to the parallels: never
    let turned = |b: Point3| {
        let a = Point3::new(2.0, 0.0, 0.0);
        let line = Curve::from(Line::new(a, b - a).unwrap());
        let r =
            Revolution::new(&line, ext(0.0, (b - a).length()), Point3::ORIGIN, Vec3::Z).unwrap();
        Surface::from(Procedural::new(r).unwrap())
    };
    says(
        "meridian",
        &turned(Point3::new(1.0, 0.0, 1.0)),
        unit,
        &natural,
    );
    says("askew", &turned(Point3::new(2.0, 1.0, 1.0)), unit, &none);
    // a ruling skew to the axis by a little, (10, 0.05, 0.1) from (10, 0, 0), is on no meridian
    // plane, wherever it and the axis stand together; one on a meridian is, where the
    // coordinates' own rounding leaves that readable
    let far = |b: Vec3, x: f64| {
        let a = Point3::new(x + 10.0, 0.0, 0.0);
        let line = Curve::from(Line::new(a, b).unwrap());
        let axis = Point3::new(x, 0.0, 0.0);
        let r = Revolution::new(&line, ext(0.0, b.length()), axis, Vec3::Z).unwrap();
        Surface::from(Procedural::new(r).unwrap())
    };
    for x in [0.0, 1e3, 1e6, 1e9] {
        let skew = far(Vec3::new(0.0, 0.05, 0.1), x);
        says(&format!("skew at {x}"), &skew, unit, &none);
        let on = far(Vec3::new(0.0, 0.0, 0.1), x);
        let how = ContinueAs::Natural;
        assert!(
            distance_is_uniform(&on, unit, Boundary::VMax, 0.5, how).unwrap(),
            "a right cylinder at {x}"
        );
    }

    // an offset is as its base is
    let moved = |base: Surface| {
        let mut budget = Budget::unlimited();
        let o = Offset::new(base, mm(0.25), unit, 1e-9, &mut budget, &Stop::new()).unwrap();
        Surface::from(Procedural::new(o).unwrap())
    };
    says("offset parabola", &moved(parabola()), unit, &every);
    let twisted = two_rows(
        [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]],
        [[0.0, 1.0, 0.0], [0.5, 1.0, 0.25], [1.0, 1.0, 0.5]],
    );
    says("offset twist", &moved(twisted), unit, &none);
}

/// Row `PF6493`, reviews 1222lA and 1222mR: a generator is taken for a meridian by what it turns
/// round the axis over the stretch it is run on by, measured against the parallel there.
///
/// The line from (0.01, 0.005, 0) to (1e8, 0, 1e6) turned about z stands off the plane through
/// its far end and the axis by 5e-11 of its length, but by 27 degrees off the meridian where it
/// starts: a step of 1 there is 0.894 square to the small parallel. The line from (0.01, 0, 0) is
/// a meridian at both ends, in any placement of the pair that rounds little beside the radius.
/// The parabola (10, 1e-6 t^2, t) leaves its meridian plane as it goes: 1e-4 past t = 0 by 1e-14,
/// 1 past it by 1e-6.
#[test]
fn a_generator_is_a_meridian_by_the_parallel_it_leaves_and_as_far_as_it_is_run_on() {
    let turned = |c: &Curve, over: f64, x: f64| {
        let over = Extent1d::new(0.0, over).unwrap();
        let r = Revolution::new(c, over, Point3::new(x, 0.0, 0.0), Vec3::Z).unwrap();
        Surface::from(Procedural::new(r).unwrap())
    };
    let ruled = |y: f64, x: f64| {
        let (a, b) = (
            Point3::new(x + 0.01, y, 0.0),
            Point3::new(x + 1e8, 0.0, 1e6),
        );
        Curve::from(Line::new(a, b - a).unwrap())
    };
    let even = |s: &Surface, top: f64, side: Boundary, d: f64| {
        distance_is_uniform(s, boxed(0.0, 0.0, 1.0, top), side, d, ContinueAs::Natural).unwrap()
    };
    let skew = ruled(0.005, 0.0);
    // run on so far along its line that a step of 1e-3 rounds to nothing: unsure is no
    assert!(!even(&turned(&skew, 1e8, 0.0), 1e8, Boundary::VMin, 1e-3));
    let skew = turned(&skew, 1.0, 0.0);
    assert!(!even(&skew, 1.0, Boundary::VMin, 1e-3));
    for d in [1.0, 100.0] {
        assert!(
            !even(&skew, 1.0, Boundary::VMin, d),
            "{d} past the small end"
        );
        // at the great end the parallel's own turn is 5e-3 / 1e8 off the line
        assert!(
            even(&skew, 1.0, Boundary::VMax, d),
            "{d} past the great end"
        );
    }
    for x in [0.0, 16.0] {
        let on = turned(&ruled(0.0, x), 1.0, x);
        assert!(even(&on, 1.0, Boundary::VMin, 1e-3), "a meridian at {x}");
        assert!(even(&on, 1.0, Boundary::VMax, 1.0), "a meridian at {x}");
        // its first point is 0.01 from the axis
        assert!(!even(&on, 1.0, Boundary::VMin, 1.0), "past the axis at {x}");
    }
    // review 1222pB: from (x, 1, 0) a line leaves along (6e-5, 0, 1), beside the axis at x: all
    // its lean is along the parallel, 1.8e-9 of the distance, and is lost in the points' own
    // coordinates at x = 2^30, where a step of 2^-10 moves x by a quarter of what they can show
    let near = |x: f64, dx: f64| {
        let line = Line::new(Point3::new(x, 1.0, 0.0), Vec3::new(dx, 0.0, 1.0)).unwrap();
        turned(&Curve::from(line), 1.0, x)
    };
    for x in [0.0, 1_073_741_824.0] {
        for side in [Boundary::VMin, Boundary::VMax] {
            let d = 1.0 / 1024.0;
            assert!(!even(&near(x, 6e-5), 1.0, side, d), "a lean at {x}");
            assert!(even(&near(x, 0.0), 1.0, side, d), "no lean at {x}");
        }
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[10.0, 0.0, 0.0], [10.0, 0.0, 0.5], [10.0, 1e-6, 1.0]];
    let bent = Curve::from(NurbsCurve::new(knots, points, None).unwrap());
    let s = turned(&bent, 1.0, 0.0);
    assert!(even(&s, 1.0, Boundary::VMin, 1e-4));
    assert!(!even(&s, 1.0, Boundary::VMin, 1.0));
    assert!(!even(&s, 1.0, Boundary::VMax, 1e-4));
}

/// Row `PF6493`, review 1222qQ: a lean is measured in a frame square to the axis, over a stretch
/// proved as long as the distance.
///
/// About the axis along (1, 1, 0) the generator leaves its rim, 8e-6 off the axis, by (5, 5, 7)e6,
/// 9.95e6 long, and then runs along (3, 0, 0)e6, half of whose way is round the axis. A distance of
/// 1e7 takes in 5e4 of that. Seen from an axis point 2^30 away the rim's direction out is lost to
/// rounding: a frame taken from it leans on the axis, reads the first leg too long and stops
/// before the second.
#[test]
fn a_lean_past_a_knot_is_met_wherever_the_axis_is_placed() {
    let far = 1_073_741_824.0;
    for scale in [1.0, 1024.0] {
        let h = 8e-6;
        let points = [
            [-1e6, -1e6, h],
            [0.0, 0.0, h],
            [5e6, 5e6, h + 7e6],
            [8e6, 5e6, h + 7e6],
        ]
        .map(|[x, y, z]| [(far + x) * scale, (far + y) * scale, z * scale]);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let c = Curve::from(NurbsCurve::new(knots, points.to_vec(), None).unwrap());
        for at in [far * scale, 0.0] {
            let over = Extent1d::new(0.0, 3.0).unwrap();
            let axis = Vec3::new(1.0, 1.0, 0.0);
            let r = Revolution::new(&c, over, Point3::new(at, at, 0.0), axis).unwrap();
            let s = Surface::from(Procedural::new(r).unwrap());
            let even = distance_is_uniform(
                &s,
                boxed(0.0, 0.0, 1.0, 1.0),
                Boundary::VMax,
                1e7 * scale,
                ContinueAs::Natural,
            );
            assert!(!even.unwrap(), "axis through {at}, scale {scale}");
        }
    }
}

/// Row `PF6493`: an ordinary meridian is proved one, whatever its axis and wherever it stands: a
/// line, a circle and a spline with inner knots, without weights and with, each in a half-plane of
/// the axis.
#[test]
fn an_ordinary_meridian_is_even_about_any_axis() {
    for x in [0.0, 2000.0] {
        let o = Point3::new(x, -0.5 * x, 0.25 * x);
        for axis in [Vec3::Z, Vec3::new(1.0, 1.0, 0.0), Vec3::new(1.0, 2.0, 3.0)] {
            let z = axis.normalized().unwrap().as_vec();
            let out = Vec3::new(0.3, -1.0, 0.2).cross(z).normalized().unwrap();
            let at = |r: f64, h: f64| o + out.as_vec() * r + z * h;
            let frame = Frame::new(at(10.0, 1.0), out.cross(z), out.as_vec()).unwrap();
            let circle = Circle::new(frame, Length::from_mm(3.0), Sense::Forward).unwrap();
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
            let net = [
                (10.0, 0.0),
                (11.0, 1.0),
                (12.0, 3.0),
                (11.0, 5.0),
                (10.0, 6.0),
                (12.0, 8.0),
            ];
            let points: Vec<_> = net.iter().map(|&(r, h)| at(r, h).to_array()).collect();
            // weighted by 1 + 0.3 t^2, positive however far it is run on
            let spline = |weights: Option<Vec<f64>>| {
                let knots = KnotVector::new(3, knots.clone()).unwrap();
                Curve::from(NurbsCurve::new(knots, points.clone(), weights).unwrap())
            };
            let slope = out.as_vec() * 0.6 + z * 0.8;
            for (c, top) in [
                (Curve::from(Line::new(at(10.0, 0.0), slope).unwrap()), 5.0),
                (Curve::from(circle), 1.2),
                (spline(None), 3.0),
                (spline(Some(vec![1.0, 1.0, 1.2, 2.1, 3.1, 3.7])), 3.0),
            ] {
                let r = Revolution::new(&c, Extent1d::new(0.0, top).unwrap(), o, axis).unwrap();
                let v = r.range();
                let s = Surface::from(Procedural::new(r).unwrap());
                for side in [Boundary::VMin, Boundary::VMax] {
                    for d in [0.1, 1.0, 4.0] {
                        let even = distance_is_uniform(
                            &s,
                            boxed(0.0, v.min(), 1.0, v.max()),
                            side,
                            d,
                            ContinueAs::Natural,
                        );
                        assert!(
                            even.unwrap(),
                            "{c:?} about {axis:?} at {x}, {side:?} by {d}"
                        );
                    }
                }
            }
        }
    }
}

/// Row `PF6493`, review 1222sE: a net with weights states its points twice, `w P` and `P`, each the
/// other rounded, and is a meridian only where both are.
///
/// Three points of a line up beside the axis, `h = 2^-13` apart, the last of weight 5:
/// - about z through (0, K, 0), `K = 0.6 2^30`, every `P` is on `y = K`, but `5 K` rounds, so the
///   curve's points leave that plane by `2^-23 / 5` in `h`;
/// - about z through (k, k, 0), `k = 2^29`, every `w P` is on the half-plane of (1, 3), but the
///   last `P` rounds off it by `2^-23 / sqrt(10)`, and with it the derivatives.
///
/// A distance of 1e-4 allows 1e-13. The same two where nothing rounds are even, as far out.
#[test]
fn a_rational_generator_is_a_meridian_only_where_both_its_nets_are() {
    let even = |c: &NurbsCurve<3>, at: [f64; 2], d: f64| {
        let over = Extent1d::new(0.0, 2.0).unwrap();
        let o = Point3::new(at[0], at[1], 0.0);
        let r = Revolution::new(&Curve::from(c.clone()), over, o, Vec3::Z).unwrap();
        let s = Surface::from(Procedural::new(r).unwrap());
        let unit = boxed(0.0, 0.0, 1.0, 1.0);
        distance_is_uniform(&s, unit, Boundary::VMax, d, ContinueAs::Natural).unwrap()
    };
    let h = 1.0 / 8192.0;
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let weights = vec![1.0, 1.0, 5.0];

    let far = 0.6 * 1_073_741_824.0;
    let points = vec![[1.0, far, -h], [1.0, far, 0.0], [1.0, far, h]];
    let c = NurbsCurve::new(knots(), points, Some(weights.clone())).unwrap();
    assert_eq!(c.weighted_points().unwrap()[2][1], 3_221_225_472.0);
    assert!(c.point(1.234_375, Approach::Above).unwrap()[1] > far);
    assert!(!even(&c, [0.0, far], 1e-4), "the points lean");

    let far = 536_870_912.0;
    let points = vec![[1.0, far, -h], [1.0, far, 0.0], [1.0, far, h]];
    let c = NurbsCurve::new(knots(), points, Some(weights.clone())).unwrap();
    assert!(even(&c, [0.0, far], 1e-4), "5 K is exact");
    let ruled = |more: f64| {
        let (x, y) = (5.0 + more, 3.0 * (5.0 + more));
        let first = [far + 1.0, far + 3.0];
        let weighted = vec![
            [first[0], first[1], -h],
            [first[0], first[1], 0.0],
            [5.0 * far + x, 5.0 * far + y, 5.0 * h],
        ];
        NurbsCurve::from_homogeneous(knots(), weighted, weights.clone()).unwrap()
    };
    assert!(even(&ruled(0.0), [far, far], 1e-4), "P is exact");
    let c = ruled(1.0 / 524_288.0);
    let [x, y, _] = c.weighted_points().unwrap()[2];
    assert_eq!(y - 5.0 * far, 3.0 * (x - 5.0 * far), "no lean in w P");
    let [x, y, _] = c.points()[2];
    assert_eq!((y - far) - 3.0 * (x - far), 1.0 / 8_388_608.0);
    assert!(!even(&c, [far, far], 1e-4), "the derivatives lean");
}

/// Row `PF6493`, review 1222sE: a meridian weighted by 1 + t^2, `P` and `w P` both exact, about an
/// axis through (2000.5, -1000.25, 0). Both readers keep it on `y = -1000.25`, and it is even.
#[test]
fn an_exact_rational_meridian_is_even_far_from_the_origin() {
    let o = Point3::new(2000.5, -1000.25, 0.0);
    let points = [(10.0, 0.0), (12.5, 1.0), (11.0, 3.0), (13.0, 5.0)];
    let points = points.map(|(r, z)| [o.x + r, o.y, z]).to_vec();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let c = NurbsCurve::new(knots, points, Some(vec![1.0, 1.0, 3.0, 5.0])).unwrap();
    let weights = c.weights().unwrap().iter();
    for ((p, q), w) in c
        .points()
        .iter()
        .zip(c.weighted_points().unwrap())
        .zip(weights)
    {
        assert_eq!((p[1], q[1]), (o.y, w * o.y));
    }
    for k in 0..=64 {
        let t = f64::from(k) / 32.0;
        let y = c.point(t, Approach::Above).unwrap()[1];
        let (p, [d]) = c.jet::<1>(t, Approach::Above).unwrap();
        assert!((y - o.y).abs() < 1e-12 && (p[1] - o.y).abs() < 1e-12);
        assert!(d[1].abs() < 1e-11, "{t}: {d:?}");
    }
    let over = Extent1d::new(0.0, 2.0).unwrap();
    let r = Revolution::new(&Curve::from(c), over, o, Vec3::Z).unwrap();
    let s = Surface::from(Procedural::new(r).unwrap());
    for side in [Boundary::VMin, Boundary::VMax] {
        for d in [0.1, 1.0, 4.0] {
            let how = ContinueAs::Natural;
            let even = distance_is_uniform(&s, boxed(0.0, 0.0, 1.0, 2.0), side, d, how);
            assert!(even.unwrap(), "{side:?} by {d}");
        }
    }
}

/// A box grown to hold what is within a margin of it along the surface does, over a ball's pole
/// too, and there is none where the box cannot grow (a cone's apex).
#[test]
fn a_box_grown_to_hold_reaches_past_every_side_or_is_none() {
    let f = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let (r, margin) = (2.0, 0.75);
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
    let torus = Surface::Torus(Torus::new(f, mm(6.0), mm(r), Sense::Forward).unwrap());
    let turn = core::f64::consts::TAU;
    for (s, from) in [
        (&cyl, boxed(0.2, 0.0, 0.4, 3.0)),
        (&torus, boxed(0.2, 0.1, 0.4, 0.3)),
    ] {
        let to = grown_to_hold(s, from, margin).unwrap();
        // On the cylinder's arc, and on the torus's inmost circle the box reaches.
        let u = margin / (turn * r) * (1.0 - 1e-12);
        let across = (from.min().x - to.min().x).min(to.max().x - from.max().x);
        assert!(
            across
                >= if matches!(s, Surface::Cylinder(_)) {
                    u
                } else {
                    margin / (turn * 8.0)
                }
        );
        let up = (from.min().y - to.min().y).min(to.max().y - from.max().y);
        let v = if matches!(s, Surface::Cylinder(_)) {
            margin
        } else {
            margin / (turn * r)
        };
        assert!(up >= v * (1.0 - 1e-12), "{up} for {v}");
    }
    let ball = Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap());
    let to = grown_to_hold(&ball, boxed(0.3, 0.8, 0.5, 1.0), margin).unwrap();
    assert_eq!([to.min().y, to.max().y], [0.0, 1.0]);
    assert!((to.max().x - to.min().x - 1.0).abs() <= f64::EPSILON);
    let half = 0.3;
    let cone = Surface::Cone(Cone::new(f, mm(r), half, Sense::Forward).unwrap());
    let apex = -r / fmath::tan(half);
    assert!(grown_to_hold(&cone, boxed(0.1, apex, 0.3, 1.0), margin).is_none());
}

/// A face's box asked a second time to grow comes to its net's own end but for the roundings of
/// the estimate it is asked by, and stops there: the net gains no knot span a rounding wide. So
/// far from the origin and on a small part, where a fixed share of the growth would be under those
/// roundings. An ask a thousandth more goes past the end.
#[test]
fn a_box_grown_onto_its_nets_end_adds_no_sliver_span() {
    // The net ends at `end`; the face's box ends `g` below it.
    for (end, g) in [
        (10.0, 4.0),
        (1e6, 1e-3),
        (1e6, 4.0),
        (-1e6, 1e-3),
        (0.01, 0.004),
        (0.0, 1e-3),
    ] {
        let low = end - 100.0 * g;
        // x = u, y = v, bent so that it is no plane
        let points = [[0.0, 0.0], [0.5 * g, 0.2 * g], [g, 0.0]]
            .iter()
            .flat_map(|&[x, z]| [[x, low, z], [x, end, z]])
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![low, low, end, end]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let own = n.knots(ParamAxis::V).to_vec();
        let s = Surface::Nurbs(Arc::new(n));
        let fb = boxed(0.0, end - 3.0 * g, 1.0, end - g);
        // Half of `g` past the upper side and `g` past the lower: both are asked again at twice.
        let grown = || {
            let sides = SideMargins {
                v_min: g,
                v_max: 0.5 * g,
                ..SideMargins::default()
            };
            let (x, to) = extend_by_side_margins(&s, fb, sides);
            let Surface::Nurbs(x) = x else { panic!() };
            (to, x.knots(ParamAxis::V).to_vec(), x.domain())
        };
        let (to, knots, net) = grown();
        assert!((to.y_max() - end).abs() <= 1e-4 * g, "{end} {g}: {to:?}");
        assert!(to.y_max() <= end, "{end} {g}: {:e} past", to.y_max() - end);
        assert_eq!(knots, own, "{end} {g}");
        assert!(to.y_max() <= net.y_max(), "the box stated is there");
        let more = SideMargins {
            v_max: 1.001 * g,
            ..SideMargins::default()
        };
        let past = extend_by_side_margins(&s, fb, more).1.y_max() - end;
        assert!((past / g - 0.001).abs() < 1e-4, "{end} {g}: {past:e}");
    }
}

/// The zone, as an accuracy.
fn zone() -> Accuracy {
    Accuracy::new(mm(1e-6)).unwrap()
}

/// The least and the most angle round `axis` of `s` along `u` over `over`, at `v`, from its start:
/// read in 20 000 steps, each far under half a turn on the surfaces here.
fn angles(s: &Surface, axis: &Frame, over: Extent2d, v: f64) -> (f64, f64) {
    use core::f64::consts::PI;
    let u = over.x_interval();
    let at = |i: u32| {
        let p = Point2::new(u.min() + u.length() * f64::from(i) / 20_000.0, v);
        let p = axis.to_local(s.point(p));
        fmath::atan2(p.y, p.x)
    };
    let (mut sum, mut lo, mut hi) = (0.0_f64, 0.0_f64, 0.0_f64);
    for i in 0..20_000 {
        let step = (at(i + 1) - at(i) + 3.0 * PI).rem_euclid(2.0 * PI) - PI;
        assert!(step.abs() < 0.5, "{step}");
        sum += step;
        (lo, hi) = (lo.min(sum), hi.max(sum));
    }
    (lo, hi)
}

/// Row PF8667: a net of 286 degrees of a cylinder (a bore open at a plate's side), asked for a
/// margin of 5 past each side, is continued by half of the 74 degrees it leaves open past each,
/// and along its axis by the margin; the pin stops at a quarter. A net of 90 degrees asked for a
/// little is continued as [`extend_by_margin`] does it.
#[test]
fn a_cylinder_s_net_is_not_continued_round_over_itself() {
    use core::f64::consts::TAU;
    let cylinder = Cylinder::new(frame(), mm(5.0), Sense::Forward).unwrap();
    let known = Surface::Cylinder(cylinder);
    let net = |degrees: f64| {
        // `u` runs as a length
        let n = cylinder.to_nurbs(&boxed(0.0, 0.0, 5.0 * TAU * degrees / 360.0, 10.0));
        let n = Arc::new(n.unwrap());
        (n.domain(), Surface::Nurbs(n))
    };
    let (fb, s) = net(286.0);
    let (u, v) = (fb.x_interval(), fb.y_interval());
    let (grown, to) = extend_short_of_itself(&s, fb, 5.0, &known, zone());
    let angle = |u: f64| cylinder.to_step(Point2::new(u, 0.0)).x;
    let half = 0.5 * (TAU - (angle(u.max()) - angle(u.min())));
    assert!(half > 0.5 && half < 0.7, "{half}");
    for (side, out) in [
        (u.min(), to.x_interval().min()),
        (u.max(), to.x_interval().max()),
    ] {
        let at = |u: f64| cylinder.frame().to_local(grown.point(Point2::new(u, 5.0)));
        let (p, q) = (at(side), at(out));
        // under half a turn, the shorter way round
        let past = fmath::atan2(p.x * q.y - p.y * q.x, p.x * q.x + p.y * q.y).abs();
        // short of it by what keeps the two sides apart, 2.1e-5 mm each
        assert!(
            (half - past - 2.1e-5 / 5.0).abs() < 1e-6,
            "{past} for {half}"
        );
    }
    assert!(to.y_interval().min() <= v.min() - 5.0 && to.y_interval().max() >= v.max() + 5.0);

    let (fb, s) = net(90.0);
    let (_, to) = extend_short_of_itself(&s, fb, 0.5, &known, zone());
    assert_eq!(to, extend_by_margin(&s, fb, 0.5).1);
}

/// Row PF8667 (t2 1280W): 300 degrees of a cylinder of radius 5 in four quadratic arcs, 60, 90, 90
/// and 60 degrees, the middle two over a hundredth of the parameter. Read at 64 points the turn over
/// them was taken the other way round (60 degrees in all), so 150 a side was allowed where 30 is
/// left, and the net was grown to 380 degrees. It is grown to a turn and no more.
#[test]
fn a_net_that_turns_fast_between_close_knots_is_not_continued_over_itself() {
    use core::f64::consts::TAU;
    let axis = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let known = Surface::Cylinder(Cylinder::new(axis, mm(5.0), Sense::Forward).unwrap());
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    let mut put = |degrees: f64, w: f64| {
        let (sin, cos) = (
            fmath::sin(degrees.to_radians()),
            fmath::cos(degrees.to_radians()),
        );
        for z in [0.0, 10.0] {
            points.push([5.0 / w * cos, 5.0 / w * sin, z]);
            weights.push(w);
        }
    };
    let mut from = 0.0;
    put(from, 1.0);
    for turn in [60.0, 90.0, 90.0, 60.0_f64] {
        put(from + 0.5 * turn, fmath::cos((0.5 * turn).to_radians()));
        from += turn;
        put(from, 1.0);
    }
    let us = [
        0.0, 0.0, 0.0, 0.5, 0.5, 0.505, 0.505, 0.51, 0.51, 1.0, 1.0, 1.0,
    ];
    let net = NurbsSurface::new(
        KnotVector::new(2, us.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap();
    let fb = net.domain();
    let s = Surface::Nurbs(Arc::new(net));
    let (grown, to) = extend_short_of_itself(&s, fb, 2.0, &known, zone());
    let (lo, hi) = angles(&grown, &axis, to, 0.5);
    assert!(hi - lo < TAU - 4e-5 / 5.0, "{}", (hi - lo).to_degrees());
    // the most there is, on both sides, but for what keeps them apart
    assert!(hi - lo > TAU - 2e-5, "{}", (hi - lo).to_degrees());
}

/// Row PF8667: a cone's net, 286 degrees round and from 2.5 to 6 from its apex, asked for a margin
/// of 1.5: a turn round and no more, and the margin along it. (Up to its apex and past it:
/// `turn.rs`'s own test.)
#[test]
fn a_cone_s_net_is_not_continued_round_over_itself() {
    use core::f64::consts::TAU;
    let axis = frame();
    // the apex at the frame's origin, 45 degrees
    let cone = Cone::new(axis, mm(0.0), TAU / 8.0, Sense::Forward).unwrap();
    let known = Surface::Cone(cone);
    let turn = known.domain().u.period().unwrap();
    let fb = boxed(0.0, 2.5, turn * 286.0 / 360.0, 6.0);
    let n = Arc::new(cone.to_nurbs(&fb).unwrap());
    let (fb, s) = (n.domain(), Surface::Nurbs(n));
    let (grown, to) = extend_short_of_itself(&s, fb, 1.5, &known, zone());
    assert!(to.y_min() < fb.y_min() && to.y_max() > fb.y_max(), "{to:?}");
    for v in [to.y_min(), fb.mid().y, to.y_max()] {
        let (lo, hi) = angles(&grown, &axis, to, v);
        let round = hi - lo;
        assert!(round < TAU && round > TAU - 2e-5, "{v}: {round}");
    }
}

/// Row PF8667: a torus's net, 286 degrees round its axis and a quarter of its tube, asked for a
/// margin of 2: a turn round the axis and no more, at each place of the tube.
#[test]
fn a_torus_s_net_is_not_continued_round_over_itself() {
    use core::f64::consts::TAU;
    let axis = frame();
    let torus = Torus::new(axis, mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let known = Surface::Torus(torus);
    let turn = known.domain().u.period().unwrap();
    let tube = known.domain().v.period().unwrap();
    let fb = boxed(0.0, 0.0, turn * 286.0 / 360.0, 0.25 * tube);
    let n = Arc::new(torus.to_nurbs(&fb).unwrap());
    let (fb, s) = (n.domain(), Surface::Nurbs(n));
    let (grown, to) = extend_short_of_itself(&s, fb, 2.0, &known, zone());
    assert!(to.y_min() < fb.y_min() && to.y_max() > fb.y_max());
    for v in [to.y_min(), fb.mid().y, to.y_max()] {
        let (lo, hi) = angles(&grown, &axis, to, v);
        let round = hi - lo;
        assert!(round < TAU && round > TAU - 2e-5, "{v}: {round}");
    }
}

/// How far `s` goes round a tube of radius `r` on the line `u` over the heights of `over`, in radians,
/// by chords.
fn round_the_tube(s: &Surface, u: f64, over: Extent2d, r: f64) -> f64 {
    let steps = 4000;
    let at = |i: i32| {
        let v = over.y_min() + (over.y_max() - over.y_min()) * f64::from(i) / f64::from(steps);
        s.point(Point2::new(u, v))
    };
    (0..steps).map(|i| at(i).distance(at(i + 1))).sum::<f64>() / r
}

/// Row PF9549: a torus's net 200 degrees round its tube, asked for a margin of twice the tube's
/// radius at both sides: it goes round the tube no more than once. So does one that repeats round
/// the axis, wherever its face's box stands on it: the line through the middle of the box is read a
/// period away from the net's own knots.
#[test]
fn a_torus_s_net_is_not_continued_round_its_tube_over_itself() {
    use core::f64::consts::TAU;
    let torus = Torus::new(frame(), mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let known = Surface::Torus(torus);
    let turn = known.domain().u.period().unwrap();
    let tube = known.domain().v.period().unwrap();
    for (part, shifts) in [(0.25, &[0.0][..]), (1.0, &[0.0, 1.0, -1.0])] {
        let fb = boxed(0.0, 0.0, part * turn, tube * 200.0 / 360.0);
        let mut n = torus.to_nurbs(&fb).unwrap();
        if part == 1.0 {
            n = n.with_period(ParamAxis::U).unwrap();
        }
        let d = n.domain();
        let s = Surface::Nurbs(Arc::new(n));
        for shift in shifts {
            let by = shift * d.x_interval().length();
            let fb = boxed(d.x_min() + by, d.y_min(), d.x_max() + by, d.y_max());
            let (grown, to) = extend_short_of_itself(&s, fb, 4.0, &known, zone());
            assert!(to.y_min() < fb.y_min() && to.y_max() > fb.y_max());
            let round = round_the_tube(&grown, d.mid().x, to, 2.0);
            // both sides are stopped, each at half of what was open, a thousandth of a radian short
            assert!(round < TAU + 1e-6 && round > TAU - 5e-3, "{shift}: {round}");
        }
    }
}

/// Row PF9549: a face on a part of its net. The net goes on past the face on one side, so what is
/// grown past its other end comes round onto that part of it: a cylinder's 300 degrees with a face
/// of 100, a torus's 300 round its tube with one of 100.
#[test]
fn a_net_is_not_continued_over_the_part_its_face_leaves() {
    use core::f64::consts::TAU;
    let cylinder = Cylinder::new(frame(), mm(2.0), Sense::Forward).unwrap();
    let known = Surface::Cylinder(cylinder);
    let turn = known.domain().u.period().unwrap();
    let n = cylinder
        .to_nurbs(&boxed(0.0, 0.0, turn * 300.0 / 360.0, 1.0))
        .unwrap();
    let (d, s) = (n.domain(), Surface::Nurbs(Arc::new(n)));
    let fb = boxed(
        d.x_min(),
        d.y_min(),
        d.x_interval().length() / 3.0,
        d.y_max(),
    );
    let (grown, to) = extend_short_of_itself(&s, fb, 2.0, &known, zone());
    let Surface::Nurbs(g) = &grown else { panic!() };
    let g = g.domain();
    assert!(to.x_min() < fb.x_min() && g.x_max() == d.x_max(), "{to:?}");
    let at = |i: i32| {
        let u = g.x_min() + g.x_interval().length() * f64::from(i) / 4000.0;
        grown.point(Point2::new(u, d.y_min()))
    };
    let round = (0..4000).map(|i| at(i).distance(at(i + 1))).sum::<f64>() / 2.0;
    assert!((round - TAU * 330.0 / 360.0).abs() < 1e-2, "{round}");

    let torus = Torus::new(frame(), mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let known = Surface::Torus(torus);
    let tube = known.domain().v.period().unwrap();
    let n = torus
        .to_nurbs(&boxed(0.0, 0.0, 0.25, tube * 300.0 / 360.0))
        .unwrap();
    let (d, s) = (n.domain(), Surface::Nurbs(Arc::new(n)));
    let fb = boxed(
        d.x_min(),
        d.y_min(),
        d.x_max(),
        d.y_interval().length() / 3.0,
    );
    let (grown, _) = extend_short_of_itself(&s, fb, 2.0, &known, zone());
    let Surface::Nurbs(g) = &grown else { panic!() };
    let round = round_the_tube(&grown, d.mid().x, g.domain(), 2.0);
    assert!((round - TAU * 330.0 / 360.0).abs() < 1e-2, "{round}");
}

/// A quarter of a cone about z over the heights `z`, 3 wide at height 0 and a fifth wider with each
/// unit up, on `[0, 1]` round it and its heights along it: its apex is 15 below.
fn quarter_cone(z: [f64; 2]) -> NurbsSurface<3> {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let grid: Vec<[f64; 3]> = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        .into_iter()
        .flat_map(|[x, y]| z.map(|z| [x * (3.0 + 0.2 * z), y * (3.0 + 0.2 * z), z]))
        .collect();
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![z[0], z[0], z[1], z[1]]).unwrap(),
        Net::new(3, 2, grid).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, h, h, 1.0, 1.0]).unwrap()),
    )
    .unwrap()
}

/// Row PF9549: a cone's net going on Ruled past its apex, 15 below it, is cut back a little above it,
/// also where the face stops short of that side and asked for no more than the net has.
#[test]
fn a_cone_s_net_going_on_ruled_stops_short_of_its_apex() {
    let own = boxed(0.0, 0.0, 1.0, 7.0);
    let s = Surface::Nurbs(Arc::new(quarter_cone([0.0, 7.0])));
    for from in [0.0, 1.0] {
        let fb = boxed(0.0, from, 1.0, 7.0);
        let (grown, to, _) =
            extend_ruled_by_margin(&s, fb, 20.0, &mut Budget::unlimited(), &Stop::new());
        let Surface::Nurbs(grown) = grown else {
            panic!()
        };
        // the net goes on through the apex, whatever the face asked for
        assert!(grown.domain().y_min() < -20.0, "{from}: {to:?}");
        let cut = ruled_short_of_crossing(grown, own).unwrap();
        let low = cut.domain().y_min();
        assert!((low + 15.0 * 0.999).abs() < 1e-9, "{from}: {low}");
        let end = Surface::Nurbs(cut).point(Point2::new(0.0, low));
        assert!(end.x > 0.0, "{end:?}");
    }
    // nothing comes together above: left as it is
    let n = Arc::new(quarter_cone([-10.0, 7.0]));
    assert!(Arc::ptr_eq(
        &ruled_short_of_crossing(Arc::clone(&n), own).unwrap(),
        &n
    ));
}

/// Row PF12647: a cone's net going on past its apex is cut back above where its offset passes the
/// offset's own: nearer than the net's apex where it is moved toward the axis, by a length `d` where
/// the net is `d cos(b)` wide, `b` the cone's half angle; moved away from the axis, above the net's
/// own apex, past which its normal is the other way round. Continued Natural it is as straight.
#[test]
fn a_cone_s_net_moved_stops_short_of_its_offset_s_apex() {
    let own = boxed(0.0, 0.0, 1.0, 7.0);
    let s = Surface::Nurbs(Arc::new(quarter_cone([0.0, 7.0])));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (ruled, ..) = extend_ruled_by_margin(&s, own, 20.0, &mut budget, &stop);
    let (natural, _) = extend_by_margin(&s, own, 20.0);
    let cos = 1.0 / 1.04_f64.sqrt();
    for (d, wide) in [(-1.0, cos), (-0.25, 0.25 * cos), (0.0, 0.0), (1.0, 0.0)] {
        let apex = (3.0 - wide) / 0.2;
        for (grown, all) in [(&ruled, true), (&natural, false)] {
            let Surface::Nurbs(grown) = grown else {
                panic!()
            };
            let cut = short_of(grown, own, d, [all; 4]);
            let low = cut.domain().y_min();
            assert!((low + apex * 0.999).abs() < 1e-9, "{d} {all}: {low}");
        }
    }
}

fn short_of(
    grown: &Arc<NurbsSurface<3>>,
    own: Extent2d,
    d: f64,
    ruled: [bool; 4],
) -> Arc<NurbsSurface<3>> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    offset_short_of_crossing(
        Arc::clone(grown),
        own,
        (d, mm(1e-5)),
        ruled,
        &mut budget,
        &stop,
    )
    .unwrap()
    .unwrap()
}

/// Row PF12647 (review 1417U): a flat net between two lines that come together, their ends weighted 1
/// and `w`. The lines do not run at one speed, so the width at `v` is `(2 + (w - 2) v) / (1 + (w - 1) v)`
/// and they meet at `2 / (2 - w)`, not at 2. The net stops where it is a thousandth as wide as at its side, whichever way
/// it is moved, on the side of the high parameters and of the low ones. What a section needs short of the
/// apex is still there, and a net that does not come as far as the apex is left whole.
#[test]
fn a_rational_net_stops_short_of_where_its_lines_do_meet() {
    let net = |w: f64, low: bool| {
        let mut rows = [
            [0.0, 0.0, 1.0],
            [2.0, 0.0, 1.0],
            [0.0, 1.0, w],
            [1.0, 1.0, w],
        ];
        if low {
            rows.rotate_left(2);
        }
        let points = [0, 2, 1, 3].map(|i: usize| [rows[i][0], rows[i][1], 0.0]);
        let weights = [0, 2, 1, 3].map(|i: usize| rows[i][2]);
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let weights = Net::new(2, 2, weights.to_vec()).unwrap();
        let points = Net::new(2, 2, points.to_vec()).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), points, Some(weights)).unwrap(),
        ))
    };
    let own = boxed(0.0, 0.0, 1.0, 1.0);
    let grow = |w: f64, low: bool, by: f64| {
        let to = if low {
            boxed(0.0, 1.0 - by, 1.0, 1.0)
        } else {
            boxed(0.0, 0.0, 1.0, by)
        };
        let Surface::Nurbs(grown) = extend(&net(w, low), to).unwrap().surface else {
            panic!()
        };
        grown
    };
    for w in [0.8, 0.9, 1.0, 1.1, 1.2] {
        let apex = 2.0 / (2.0 - w);
        for (d, low) in [(0.1, false), (-0.1, false), (0.1, true), (-0.1, true)] {
            let cut = short_of(&grow(w, low, 2.8), own, d, [false; 4]).domain();
            let end = if low { 1.0 - cut.y_min() } else { cut.y_max() };
            // where it is a thousandth as wide as at 1
            let least = 1e-3;
            let want = (2.0 - least) / (2.0 - w + least * (w - 1.0));
            assert!((end - want).abs() < 1e-8, "{w} {d} {low}: {end} {want}");
            let wide = (2.0 + (w - 2.0) * end) / (1.0 + (w - 1.0) * end);
            assert!(wide > 0.0, "{w}: {wide}");
            // a section at 1.5 is 2/7 wide at a weight of 0.8
            assert!(end > 1.5, "{w}: {end}");
            let near = grow(w, low, 0.5 * (1.0 + apex));
            assert!(Arc::ptr_eq(&short_of(&near, own, d, [false; 4]), &near));
        }
    }
    let (grown, ruled) = (grow(0.8, false, 2.8), [false; 4]);
    let ask = |budget: &mut Budget, stop: &Stop| {
        offset_short_of_crossing(
            Arc::clone(&grown),
            own,
            (0.1, mm(1e-5)),
            ruled,
            budget,
            stop,
        )
    };
    let said = ask(&mut Budget::new(3), &Stop::new());
    assert!(matches!(said, Err(SurfaceError::Exhausted(_))), "{said:?}");
    let stop = Stop::new();
    stop.set();
    let said = ask(&mut Budget::unlimited(), &stop);
    assert!(matches!(said, Err(SurfaceError::Stopped)), "{said:?}");
}

/// A flat ruled net of degree 1 both ways: at the parameter `knots[j]` its line runs from `far` to
/// `far + wide[j]` along x, at `y[j]`. `across` exchanges the parameters.
fn closing_lines(
    knots: &[f64],
    wide: &[f64],
    y: &[f64],
    far: f64,
    across: bool,
) -> NurbsSurface<3> {
    let (first, last) = (knots[0], knots[knots.len() - 1]);
    let along = [&[first][..], knots, &[last][..]].concat();
    let along = KnotVector::new(1, along).unwrap();
    let over = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = wide.iter().zip(y);
    let ends = rows.map(|(w, y)| [[far, *y, 0.0], [far + w, *y, 0.0]]);
    if across {
        let net = Net::new(knots.len(), 2, ends.flatten().collect()).unwrap();
        return NurbsSurface::new(along, over, net, None).unwrap();
    }
    let ends: Vec<_> = ends.collect();
    let points = [0, 1]
        .into_iter()
        .flat_map(|i| ends.iter().map(move |e| e[i]));
    let net = Net::new(2, knots.len(), points.collect()).unwrap();
    NurbsSurface::new(over, along, net, None).unwrap()
}

/// Row PF12647 (review 1419E): two lines that come together `x` spans past the start of a span of 2^-46,
/// the net going on to 3 spans. At 0 every parameter is there; at 1 they stand 1/64 of the span apart, so
/// a share short of the place there may be no parameter, and the nearest one lay on the place or past it. The
/// net as returned is still open at its end, on either side, along either parameter, moved either way, and
/// goes on as far as there is a parameter for it. One whose lines meet 1/300 of the span past it does
/// not go on at 1.
#[test]
fn a_net_far_from_zero_stops_short_of_its_turn_on_its_own_parameters() {
    let h = f64::from_bits(977 << 52);
    // the end in spans, where the parameters stand 1/64 of a span apart
    let cases = [
        (2.0, 127.0 / 64.0),
        (1.999, 127.0 / 64.0),
        (1.98, 126.0 / 64.0),
        (1.02, 1.0 + 1.0 / 64.0),
        (1.0 + 1.0 / 300.0, 1.0),
    ];
    for (x, coarse) in cases {
        for (b, low, across, d) in [0.0, 1.0]
            .into_iter()
            .flat_map(|b| [false, true].map(|low| (b, low)))
            .flat_map(|(b, low)| [false, true].map(|across| (b, low, across)))
            .flat_map(|(b, low, across)| [0.1, -0.1].map(|d| (b, low, across, d)))
        {
            // the low side is the high one mirrored
            let place = |t: f64| if low { -(b + t * h) } else { b + t * h };
            let (mut knots, mut wide) = ([place(0.0), place(1.0)], [x, x - 1.0]);
            let mut y = [0.0, 1.0];
            if low {
                (knots, wide, y) = ([knots[1], knots[0]], [wide[1], wide[0]], [1.0, 0.0]);
            }
            let net = |far: f64| closing_lines(&knots, &wide, &y, far, across);
            let boxed = |v0: f64, v1: f64| {
                let (v0, v1) = (v0.min(v1), v0.max(v1));
                if across {
                    boxed(v0, 0.0, v1, 1.0)
                } else {
                    boxed(0.0, v0, 1.0, v1)
                }
            };
            let own = boxed(place(0.0), place(1.0));
            let cut = |far: f64| {
                let s = Surface::Nurbs(Arc::new(net(far)));
                let grown = extend(&s, boxed(place(0.0), place(3.0))).unwrap().surface;
                let Surface::Nurbs(grown) = grown else {
                    panic!()
                };
                let cut = short_of(&grown, own, d, [false; 4]);
                let ends = cut.domain();
                let ends = if across {
                    ends.x_interval()
                } else {
                    ends.y_interval()
                };
                let end = if low { ends.min() } else { ends.max() };
                let at = |u: f64| {
                    if across {
                        Point2::new(end, u)
                    } else {
                        Point2::new(u, end)
                    }
                };
                let s = Surface::Nurbs(cut);
                let wide = s.point(at(1.0)).x - s.point(at(0.0)).x;
                ((end - place(0.0)).abs() / h, wide)
            };
            let said = format!("{x} {b} low {low} across {across} {d}");
            let (t, wide) = cut(0.0);
            let want = if b == 0.0 {
                // a thousandth of the width, and 4e-5 for each of its four legs
                x - (1e-3 * (x - 1.0)).max(1.6e-4)
            } else {
                coarse
            };
            assert!((t - want).abs() < 1e-9, "{said}: {t} {want}");
            assert!((wide - (x - want)).abs() < 1e-9, "{said}: {wide}");
            assert!(t < x && wide > 0.0, "{said}: {t} {wide}");
            // and with points that stand 1/256 apart
            let (t, wide) = cut(f64::from(1u32 << 22) * f64::from(1u32 << 22));
            assert!(t < x && wide > 0.0, "{said}, far out: {t} {wide}");
        }
    }
}

/// Row PF12647 (review 1419E): the knots of a net are paid as they are walked. Two lines that come together
/// 1.8 on, of `n` spans within `[0, 1]`, go on to 3: the grant it uses is enough, each smaller one runs
/// out, and the work grows with the points read. So it is with the knots along the end instead, each a
/// span with legs of its own.
#[test]
fn stopping_short_of_a_turn_pays_for_the_knots_it_walks() {
    let used = |grown: &Arc<NurbsSurface<3>>, own: Extent2d, every: bool| {
        let ask = |budget: &mut Budget| {
            offset_short_of_crossing(
                Arc::clone(grown),
                own,
                (0.1, mm(1e-5)),
                [false; 4],
                budget,
                &Stop::new(),
            )
        };
        let mut budget = Budget::unlimited();
        let cut = ask(&mut budget).unwrap().unwrap();
        let used = budget.used();
        let same = ask(&mut Budget::new(used)).unwrap().unwrap();
        assert_eq!(same.domain(), cut.domain());
        for grant in if every { 0..used } else { used - 1..used } {
            let said = ask(&mut Budget::new(grant));
            assert!(
                matches!(said, Err(SurfaceError::Exhausted(_))),
                "{grant} of {used}"
            );
        }
        (cut, used)
    };
    let own = boxed(0.0, 0.0, 1.0, 1.0);
    let inside = |n: u32| {
        let knots: Vec<f64> = (0..=n).map(|i| f64::from(i) / f64::from(n)).collect();
        let wide: Vec<f64> = knots.iter().map(|v| 1.8 - v).collect();
        let s = Surface::Nurbs(Arc::new(closing_lines(&knots, &wide, &knots, 0.0, false)));
        let to = boxed(0.0, 0.0, 1.0, 3.0);
        let Surface::Nurbs(grown) = extend(&s, to).unwrap().surface else {
            panic!()
        };
        let (cut, used) = used(&grown, own, n < 200);
        let end = cut.domain().y_max();
        assert!((end - 1.7992).abs() < 1e-9, "{n}: {end}");
        used
    };
    // the two sides that went on read the net's 2 n points: the span that went on, the cut, and the cut's last span
    let (few, many) = (inside(64), inside(4096));
    assert!(many >= few + 3 * 2 * (4096 - 64) / 64, "{few} {many}");
    // the knots along the end: a leg's work for each
    let along = |n: u32| {
        let knots: Vec<f64> = (0..=n).map(|i| f64::from(i) / f64::from(n)).collect();
        let whole = [&[0.0][..], &knots, &[1.0][..]].concat();
        let rows = [0.0, 1.0, 3.0].map(|v: f64| (v, 1.0 - v / 1.8));
        let points = knots
            .iter()
            .flat_map(|u| rows.map(|(v, w)| [u * w, v, 0.0]));
        let net = NurbsSurface::new(
            KnotVector::new(1, whole).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 3.0, 3.0]).unwrap(),
            Net::new(knots.len(), 3, points.collect()).unwrap(),
            None,
        )
        .unwrap();
        let (cut, used) = used(&Arc::new(net), own, n < 50);
        let end = cut.domain().y_max();
        // each of the 4 n legs keeps 4e-5, more than a thousandth of itself
        let want = 1.8 * (1.0 - 1.6e-4 * f64::from(n));
        assert!((end - want).abs() < 1e-9, "{n}: {end} {want}");
        used
    };
    let (few, many) = (along(16), along(256));
    assert!(many >= few + 4 * 3 * (256 - 16), "{few} {many}");
}

/// Row PF12647: half a turn of a torus net, taken for the continuation of a twentieth of one: the
/// legs up the tube have turned past square, and nothing crosses. It stays as it is, unless its
/// sides are said to go on straight.
#[test]
fn a_side_that_bends_on_is_not_cut_back() {
    let torus = Torus::new(frame(), mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let grown = Arc::new(torus.to_nurbs(&boxed(0.0, 0.1, 0.5, 0.2)).unwrap());
    let own = boxed(0.0, 0.1, 0.05, 0.2);
    let cut = |ruled| short_of(&grown, own, 0.1, ruled);
    assert!(Arc::ptr_eq(&cut([false; 4]), &grown));
    assert!(cut([true; 4]).domain().x_max() < 0.5);
}

/// Row PF9549: a net that repeats, its face's box a period away or over the cut: the box it is
/// continued over holds the face.
#[test]
fn a_repeating_net_goes_on_for_a_face_off_its_own_parameters() {
    let cylinder = Cylinder::new(frame(), mm(2.0), Sense::Forward).unwrap();
    let s = Surface::Cylinder(cylinder);
    let turn = s.domain().u.period().unwrap();
    let n = cylinder.to_nurbs(&boxed(0.0, 0.0, turn, 1.0)).unwrap();
    let n = n.with_period(ParamAxis::U).unwrap();
    let s = Surface::Nurbs(Arc::new(n));
    for (a, b) in [(0.0, 1.0), (1.0, 2.0), (-1.0, 0.0), (0.8, 1.2)] {
        let (a, b) = (a * turn, b * turn);
        let fb = boxed(a, 0.0, b, 1.0);
        let (_, to, _) =
            extend_ruled_by_margin(&s, fb, 0.5, &mut Budget::unlimited(), &Stop::new());
        assert!(to.x_min() <= a && to.x_max() >= b, "{a} {b}: {to:?}");
        assert!(to.y_min() <= -0.49 && to.y_max() >= 1.49, "{a} {b}: {to:?}");
    }
}

/// A cylinder's net from end to end that records no period is grown along the axis and not
/// round it, where it would lie over itself; from a face short of its ends it is grown to them
/// (row PF7739, the pin's `SideExtension::Closed`). Three quarters of it closes nowhere and is grown
/// both ways.
#[test]
fn a_net_that_closes_smoothly_is_not_grown_past_its_seam() {
    let c = Cylinder::new(frame(), Length::from_mm(10.0), Sense::Forward).unwrap();
    let net = |turn: f64| {
        let over =
            Extent2d::from_bounds(0.0, 0.0, turn * 20.0 * core::f64::consts::PI, 5.0).unwrap();
        let n = Surface::Cylinder(c).to_nurbs(&over).unwrap();
        let n = n.opened([true, true]);
        Surface::Nurbs(Arc::new(n))
    };
    let whole = net(1.0);
    let Surface::Nurbs(n) = &whole else { panic!() };
    let d = n.domain();
    assert!(n.closes_smoothly(ParamAxis::U) && !n.closes_smoothly(ParamAxis::V));
    let g = scx_surface::grown_by(&whole, d, 2.0);
    assert_eq!(g.x_interval(), d.x_interval());
    assert!(g.y_min() < d.y_min() && g.y_max() > d.y_max());
    let half = 0.5 * (d.x_min() + d.x_max());
    let near = d.x_min() + 1e-3 * (d.x_max() - d.x_min());
    let part = Extent2d::from_bounds(near, d.y_min(), half, d.y_max()).unwrap();
    let g = scx_surface::grown_by(&whole, part, 2.0);
    assert_eq!(g.x_min(), d.x_min());
    assert!(g.x_max() > half && g.x_max() < d.x_max());
    let open = net(0.75);
    let Surface::Nurbs(n) = &open else { panic!() };
    let g = scx_surface::grown_by(&open, n.domain(), 2.0);
    assert!(g.x_min() < n.domain().x_min() && g.x_max() > n.domain().x_max());
}

/// A box grown to hold what is within 2 of a face on a cylinder's net that closes and records no
/// period holds what lies across the net's cut: the face ends a thousandth of a turn (0.063 round
/// the radius of 10) from one end or the other, and a point as far on the other side of the cut, the net's
/// other end, is within the margin. The box is the whole turn, its ends the net's own bit for bit,
/// round `u` and, the net exchanged, round `v`; so it is for a net whose ends stand 1e-3 apart. A
/// face the margin leaves clear of the cut keeps its own box, and a box past an end by a rounding is
/// not cut back (row PF7739).
#[test]
fn a_box_grown_to_hold_goes_round_a_net_that_closes_with_no_period() {
    let c = Cylinder::new(frame(), Length::from_mm(10.0), Sense::Forward).unwrap();
    let round = 20.0 * core::f64::consts::PI;
    let net = |open: f64, swap: bool| {
        // from a parameter no sum meets exactly
        let over = Extent2d::from_bounds(0.1, 0.0, 0.1 + round - open, 5.0).unwrap();
        let n = Surface::Cylinder(c).to_nurbs(&over).unwrap();
        let n = n.opened([true, true]);
        if swap { n.swapped() } else { n }
    };
    for swap in [false, true] {
        let boxed = |lo: f64, hi: f64| {
            if swap {
                Extent2d::from_bounds(1.0, lo, 4.0, hi).unwrap()
            } else {
                Extent2d::from_bounds(lo, 1.0, hi, 4.0).unwrap()
            }
        };
        let along = |e: Extent2d| if swap { e.y_interval() } else { e.x_interval() };
        let across = |e: Extent2d| if swap { e.x_interval() } else { e.y_interval() };
        for open in [0.0, 1e-3] {
            let n = net(open, swap);
            let axis = if swap { ParamAxis::V } else { ParamAxis::U };
            assert_eq!(n.closes_smoothly(axis), open == 0.0);
            let d = along(n.domain());
            let s = Surface::Nurbs(Arc::new(n));
            let at = |f: f64| d.min() + f * d.length();
            let gap = |a: f64, b: f64| {
                let p = |t: f64| s.point(boxed(t, t + 1e-9).min());
                p(at(a)).distance(p(at(b)))
            };
            assert!(gap(0.001, 0.999) < 0.13);
            for (lo, hi, far) in [(0.001, 0.5, 0.999), (0.5, 0.999, 0.001)] {
                let to = grown_to_hold(&s, boxed(at(lo), at(hi)), 2.0).unwrap();
                let g = along(to);
                assert!(
                    g.min() <= at(far) && at(far) <= g.max(),
                    "{swap} {open}: {to:?}"
                );
                if open == 0.0 {
                    assert_eq!(g, d);
                }
                assert!(across(to).min() < 1.0 && across(to).max() > 4.0);
            }
            // a quarter of the turn from the cut on both sides
            let g = along(grown_to_hold(&s, boxed(at(0.25), at(0.75)), 2.0).unwrap());
            assert!(g.min() < at(0.25) && g.max() > at(0.75));
            assert!(g.min() > d.min() && g.max() < d.max());
            if open == 0.0 {
                let over = boxed(d.min() - 1e-13, at(0.5));
                let g = along(scx_surface::grown_by(&s, over, 2.0));
                assert_eq!(g.min(), d.min() - 1e-13);
            }
        }
    }
}

/// A face the whole way round a closed net has no chord there, so its box does not grow and holds
/// nothing. The net: a circle of 10 in `u`, straight up in `v`, each point raised by 4 times its
/// `y`. A point 0.9 from the face's bottom rim at the cut is its own foot 3.594 up in `v`, where a margin of 2
/// read along `v` alone gives 3 past the face (row PF7739). As it is, and the net exchanged.
#[test]
fn a_box_round_the_whole_of_a_skewed_net_holds_nothing() {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [-10.0, 10.0],
        [-10.0, 0.0],
        [-10.0, -10.0],
        [0.0, -10.0],
        [10.0, -10.0],
        [10.0, 0.0],
    ];
    let points = ring
        .iter()
        .flat_map(|[x, y]| [0.0, 30.0].map(|v| [*x, *y, v + 4.0 * y]))
        .collect();
    let weights = (0..9)
        .flat_map(|i| [if i % 2 == 0 { 1.0 } else { c }; 2])
        .collect();
    let u = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let n = NurbsSurface::new(
        KnotVector::new(2, u.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 30.0, 30.0]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap();
    assert!(n.closes_smoothly(ParamAxis::U));
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let foot = s.point(Point2::new(3.9375, 13.594_178));
    assert!(foot.distance(Point3::new(10.0, 0.0, 10.0)) < 0.9);
    let face = Extent2d::from_bounds(0.0, 10.0, 4.0, 11.0).unwrap();
    assert!(grown_to_hold(&s, face, 2.0).is_none());
    let s = Surface::Nurbs(Arc::new(n.swapped()));
    let face = Extent2d::from_bounds(10.0, 0.0, 11.0, 4.0).unwrap();
    assert!(grown_to_hold(&s, face, 2.0).is_none());
}

/// A net that closes at a crease, a square loop of 10 drawn straight up from one of its corners:
/// a face 1 from the corner on one side, and a point 0.5 from it on the other, at the net's other
/// end. The box grown by 2 holds it (row PF7739), as it is and the net exchanged.
#[test]
fn a_box_grown_to_hold_goes_round_a_net_closed_at_a_crease() {
    let loop_ = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [0.0, 0.0],
    ];
    let points = loop_
        .iter()
        .flat_map(|[x, y]| [0.0, 5.0].map(|z| [*x, *y, z]))
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        None,
    )
    .unwrap();
    assert!(n.closes(ParamAxis::U) && !n.closes_smoothly(ParamAxis::U));
    let s = Surface::Nurbs(Arc::new(n.clone()));
    let face = Extent2d::from_bounds(0.1, 1.0, 1.5, 4.0).unwrap();
    let far = Point2::new(3.95, 2.0);
    assert!(s.point(far).distance(s.point(Point2::new(0.1, 2.0))) < 1.2);
    let to = grown_to_hold(&s, face, 2.0).unwrap();
    assert!(
        to.x_min() < 0.1 && to.x_max() >= 4.0 && to.y_min() <= 1.0,
        "{to:?}"
    );
    let s = Surface::Nurbs(Arc::new(n.swapped()));
    let face = Extent2d::from_bounds(1.0, 0.1, 4.0, 1.5).unwrap();
    let to = grown_to_hold(&s, face, 2.0).unwrap();
    assert!(
        to.y_min() < 0.1 && to.y_max() >= 4.0 && to.x_min() <= 1.0,
        "{to:?}"
    );
}

/// Row `PF7972`: a quarter cylinder's net run on past both its ends keeps one segment a ruling,
/// so no knot stands where it ended, and is the cylinder within the bound it gives; [`extend`]'s
/// keeps the old net and a knot at each old end. A net with no ruled direction is run on as
/// `extend` runs it on, and one asked for nothing past it comes back as it is.
#[test]
fn a_ruled_net_is_run_on_without_a_knot_where_it_ended() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ([y, z], w) in [([0.0, 11.0], 1.0), ([0.0, 20.0], half), ([9.0, 20.0], 1.0)] {
        for x in [10.0, 20.0] {
            points.push([x, y, z]);
            weights.push(w);
        }
    }
    let arc = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let along = KnotVector::new(1, vec![10.0, 10.0, 20.0, 20.0]).unwrap();
    let net = Net::new(3, 2, points).unwrap();
    let weights = Net::new(3, 2, weights).unwrap();
    let s = NurbsSurface::new(arc, along, net, Some(weights)).unwrap();
    let s = Surface::Nurbs(Arc::new(s));
    // along the rulings only: across them the arc itself is continued, at `extend`'s own bound
    let to = boxed(0.0, -5.4, 1.0, 29.8);
    let (run, by) = extend_ruling(&s, to).unwrap();
    let by = by.unwrap();
    // each ruling keeps its weight, so the bound is a few last places of the points' own size
    assert!(by < 1e-12, "{by:e}");
    let knots = |s: &Surface| match s {
        Surface::Nurbs(n) => n.knot_vector(ParamAxis::V).knots().to_vec(),
        _ => panic!("not a net"),
    };
    assert_eq!(knots(&run), [-5.4, -5.4, 29.8, 29.8]);
    let old = extend(&s, to).unwrap().surface;
    assert_eq!(knots(&old), [-5.4, -5.4, 10.0, 20.0, 29.8, 29.8]);
    let apart = by + extended_within(&s, to).unwrap() + 1e-13;
    for p in grid(&to) {
        let q = run.point(p);
        assert!((q - old.point(p)).length() <= apart, "{p:?}");
        assert!((q.x - p.y).abs() <= by + 1e-13, "{p:?}");
        assert!(
            (hypot(q.y - 9.0, q.z - 11.0) - 9.0).abs() <= by + 1e-13,
            "{p:?}"
        );
    }
    let inside = boxed(0.2, 11.0, 0.8, 19.0);
    assert_eq!(extend_ruling(&s, inside).unwrap(), (s, Some(0.0)));
    let (sheet, to) = (parabola_square(), boxed(-0.5, 0.0, 1.0, 1.5));
    let (run, by) = extend_ruling(&sheet, to).unwrap();
    assert_eq!(run, extend(&sheet, to).unwrap().surface);
    assert_eq!(by, extended_within(&sheet, to));
}

/// `z = x^2 + y^2` over the unit square, of degree 2 both ways.
fn parabola_square() -> Surface {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let (at, sq) = ([0.0, 0.5, 1.0], [0.0, 0.0, 1.0]);
    let points = (0..9).map(|k| [at[k / 3], at[k % 3], sq[k / 3] + sq[k % 3]]);
    let net = Net::new(3, 3, points.collect()).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
}

/// Row PF9495: the two sides of a cone's net run on round its axis do not run together
/// where they are nearest, at its narrow end: by its health check, with the parameters either
/// way round and with a knot line across the net near that end.
#[test]
fn a_cone_s_net_run_on_stays_apart_at_its_narrow_end() {
    use scx_surface::{Flaw, nurbs_health};
    let mut overlapping = Vec::new();
    for degrees in [10.0_f64, 45.0, 80.0] {
        let cone = Cone::new(frame(), mm(0.0), degrees.to_radians(), Sense::Forward).unwrap();
        let known = Surface::Cone(cone);
        let turn = known.domain().u.period().unwrap();
        for open in [286.0, 340.0, 358.0] {
            for (near, far) in [(2.5, 6.0), (2.0, 20.0), (1.0, 50.0), (0.1, 50.0)] {
                for split in [None, Some(0.003), Some(0.03), Some(0.3)] {
                    for swapped in [false, true] {
                        for within in [1e-6, 1e-5] {
                            let fb = boxed(0.0, near, turn * open / 360.0, far);
                            let mut n = cone.to_nurbs(&fb).unwrap();
                            if let Some(part) = split {
                                let v = n.domain().y_interval();
                                let at = v.min() + part * v.length();
                                n = n.insert_knot(ParamAxis::V, at, 1).unwrap();
                            }
                            if swapped {
                                n = n.swapped();
                            }
                            let (fb, s) = (n.domain(), Surface::Nurbs(Arc::new(n)));
                            let within = Accuracy::new(mm(within)).unwrap();
                            for margin in [0.5 * near, 0.2 * far] {
                                let (grown, _) =
                                    extend_short_of_itself(&s, fb, margin, &known, within);
                                let Surface::Nurbs(g) = &grown else {
                                    panic!("no net");
                                };
                                let flaws = nurbs_health(g).flaws;
                                if flaws.iter().any(|f| matches!(f, Flaw::SidesOverlap { .. })) {
                                    overlapping.push(format!(
                                        "cone {degrees} open {open} {near}..{far} split {split:?} \
                                         swapped {swapped} within {within:?} margin {margin}"
                                    ));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(
        overlapping.is_empty(),
        "{} {:#?}",
        overlapping.len(),
        overlapping.first()
    );
}

/// A quarter turn of radius 8 about an axis 2 past its centre: `(r + 2)^2 + z^2 = 64`, from 0.4 rad
/// below its widest place to `d` above it, the last `d` a span of its own. The point where that one's
/// tangents meet is `e` off to the side.
fn turned_arc(d: f64, e: f64) -> Surface {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (x, y, w) in [(1.0, 0.0, 1.0), (1.0, 1.0, half), (0.0, 1.0, 1.0)] {
        for (a, h, b) in [
            (-0.4, 0.0, 0.0),
            (-0.2, 0.2, 0.0),
            (0.0, 0.0, 0.0),
            (0.5 * d, 0.5 * d, e),
            (d, 0.0, 0.0),
        ] {
            let r = -2.0 + 8.0 * fmath::cos(a) / fmath::cos(h) + b;
            points.push([r * x, r * y, 8.0 * fmath::sin(a) / fmath::cos(h)]);
            weights.push(w * fmath::cos(h));
        }
    }
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let last = 1.0 + d;
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, last, last, last]).unwrap();
    let net = Net::new(3, 5, points).unwrap();
    let weights = Net::new(3, 5, weights).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(u, v, net, Some(weights)).unwrap(),
    ))
}

/// The box the net `s` is defined over.
fn net_box(s: &Surface) -> Extent2d {
    match s {
        Surface::Nurbs(n) => n.domain(),
        _ => panic!("no net"),
    }
}

/// The farthest a point of `s` is found off the circle of [`turned_arc`].
fn off_the_turned_arc(s: &Surface) -> f64 {
    grid(&net_box(s))
        .map(|uv| s.point(uv))
        .map(|p| (hypot(hypot(p.x, p.y) + 2.0, p.z) - 8.0).abs())
        .fold(0.0, f64::max)
}

/// Row PF12664 (t2 1411Y): a net proved an arc turned about an axis is within the accuracy of its
/// circle as far as it goes, and may leave it past there. With a last span of 0.002 whose middle
/// point is 1e-6 off, the span carried on by 2 mm came 0.147 mm off the circle; with one of 1e-6 and
/// the circle's own points it came 8e-4 off. Such a net is not continued as the arc. The same net
/// with a span the arc's roundings are small on is, and all of it is on the circle.
#[test]
fn a_turned_arc_is_carried_on_only_where_the_grown_net_is_on_its_circle() {
    let accuracy = Accuracy::new(mm(1e-5)).unwrap();
    let grown = |s: &Surface| {
        let fb = boxed(0.0, 0.0, 1.0, net_box(s).y_max());
        let made = extend_turned_arc(s, fb, 2.0, accuracy, &mut Budget::unlimited(), &Stop::new());
        (made.unwrap(), fb)
    };
    for (d, e) in [(0.002, 1e-6), (1e-6, 0.0)] {
        let s = turned_arc(d, e);
        assert!(off_the_turned_arc(&s) < 1e-6, "{d} {e}");
        assert!(grown(&s).0.is_none(), "{d} {e}");
    }
    for d in [0.002, 0.1, 0.4] {
        let (made, fb) = grown(&turned_arc(d, 0.0));
        let (made, to) = made.unwrap();
        assert!(to.y_max() > fb.y_max() && to.y_min() < fb.y_min(), "{d}");
        let off = off_the_turned_arc(&made);
        assert!(off < 1e-5, "{d}: {off}");
    }
}

/// t2 1413L: a net that its first knots say is no turn is paid for, and a stop is seen, before they
/// are read.
#[test]
fn a_net_that_is_no_turned_arc_is_paid_and_stops() {
    let rows = 32_769_u32;
    let points = (0..rows)
        .flat_map(|i| [[f64::from(i), 0.0, 0.0], [f64::from(i), 1.0, 0.0]])
        .collect();
    let last = f64::from(rows - 2);
    let mut u = vec![0.0, 0.0];
    u.extend((0..rows - 1).map(f64::from));
    u.extend([last, last]);
    let net = NurbsSurface::new(
        KnotVector::new(2, u).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(rows as usize, 2, points).unwrap(),
        None,
    );
    let s = Surface::Nurbs(Arc::new(net.unwrap()));
    let ask = |budget: &mut Budget, stop: &Stop| {
        extend_turned_arc(&s, net_box(&s), 2.0, zone(), budget, stop)
    };
    let none = ask(&mut Budget::new(0), &Stop::new());
    assert!(matches!(none, Err(SurfaceError::Exhausted(_))));
    let stop = Stop::new();
    stop.set();
    let stopped = ask(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(SurfaceError::Stopped)));
    let mut budget = Budget::unlimited();
    assert!(ask(&mut budget, &Stop::new()).unwrap().is_none());
    // the first block of knots, whose third run is no degree long
    assert_eq!(budget.used(), 1);
}

/// The reading of the net and the measuring of its arc are paid for and end at a stop.
#[test]
fn carrying_a_turned_arc_on_is_paid_and_stops() {
    let s = turned_arc(0.4, 0.0);
    let fb = boxed(0.0, 0.0, 1.0, 1.4);
    let accuracy = Accuracy::new(mm(1e-5)).unwrap();
    let ask =
        |budget: &mut Budget, stop: &Stop| extend_turned_arc(&s, fb, 2.0, accuracy, budget, stop);
    let mut whole = Budget::unlimited();
    let made = ask(&mut whole, &Stop::new()).unwrap();
    assert!(made.is_some());
    let spent = whole.used();
    // five lines of the net in each of three passes over it, and the arc's two spans, twice
    assert!(spent >= 2 * (3 * 5 + 2), "{spent}");
    for limit in 0..spent {
        let e = ask(&mut Budget::new(limit), &Stop::new());
        assert!(
            matches!(e, Err(SurfaceError::Exhausted(_))),
            "{limit} of {spent}"
        );
    }
    assert_eq!(ask(&mut Budget::new(spent), &Stop::new()).unwrap(), made);
    let stop = Stop::new();
    stop.set();
    let e = ask(&mut Budget::unlimited(), &stop);
    assert!(matches!(e, Err(SurfaceError::Stopped)));
}
