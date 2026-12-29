// Written for solidcorex. Apache-2.0.
//! [`fit_drop`] (PF2963) against the closed-form foot: a circle dropped square onto a
//! cylinder (the pin's slot ends, `solidcore-ops/tests/trim.rs`), onto a sphere and onto a
//! ring torus, sampled densely: each fitted point within the approximation tolerance of the
//! exact foot of the source's point at the same parameter, and on the surface. A whole circle
//! drops to a closed curve that leaves and reaches its seam along one tangent. Onto cones
//! and a horn torus (PF4267), judged against the surface's own inversion. A curve through a
//! cylinder's axis, one past a cone's apex and a NURBS surface are refused.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{
    Cone, CurveKind, Cylinder, DropFitError, Projected, Sphere, SpindlePart, Surface, SurfaceKind,
    Torus, TorusPart, fit_drop, trace_drop,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn res() -> Resolution {
    Resolution::new(mm(1e-6)).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn world() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

fn circle(o: Point3, axis: Vec3, r: f64) -> Curve {
    Circle::new(Frame::new(o, axis, Vec3::X).unwrap(), mm(r), Sense::Forward)
        .unwrap()
        .into()
}

fn fit(c: &Curve, e: Extent1d, s: &Surface) -> Result<Projected, DropFitError> {
    fit_drop(
        c,
        e,
        s,
        res(),
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(d, deferred)| {
        assert_eq!(deferred, None, "proved under Prove");
        d
    })
}

/// The largest distance, over 2001 even parameters of `e`, between the fit's point and
/// `foot` of the source's point at the same parameter.
fn worst(c: &Curve, e: Extent1d, d: &Projected, foot: impl Fn(Point3) -> Point3) -> f64 {
    assert_eq!((d.extent, d.from), (e, e));
    (0..=2000)
        .map(|i| {
            let t = e.min() + e.length() * f64::from(i) / 2000.0;
            let image = d.curve.point(d.kept.unwrap().apply(t));
            (image - foot(c.point(t))).length()
        })
        .fold(0.0, f64::max)
}

/// The cylinder of radius `r` about z: the foot keeps the height and the angle.
fn cylinder_foot(r: f64) -> impl Fn(Point3) -> Point3 {
    move |q: Point3| {
        let rho = q.x.hypot(q.y);
        p(r * q.x / rho, r * q.y / rho, q.z)
    }
}

/// The pin's slot ends: half circles of radius 3 in the plane y = 20 (and 40), about z = 28,
/// dropped onto the cylinder of radius 10 about z. The drop lies within the approximation
/// tolerance of the exact foot at every sampled parameter.
#[test]
fn a_slot_end_drops_onto_a_cylinder_within_the_approximation_tolerance() {
    let s = Surface::Cylinder(Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap());
    let aim = res().approx().mm();
    for d in [20.0, 40.0] {
        let c = circle(p(0.0, d, 28.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
        let e = ext(0.0, PI);
        let dropped = fit(&c, e, &s).unwrap();
        let gap = worst(&c, e, &dropped, cylinder_foot(10.0));
        assert!(gap <= aim, "d {d}: {gap}");
    }
}

/// A whole circle drops to a closed curve: its ends meet, along one tangent.
#[test]
fn a_whole_circle_drops_to_a_closed_curve() {
    let s = Surface::Cylinder(Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap());
    let c = circle(p(0.0, 20.0, 20.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
    let e = ext(0.0, TAU);
    let dropped = fit(&c, e, &s).unwrap();
    assert!(worst(&c, e, &dropped, cylinder_foot(10.0)) <= res().approx().mm());
    let Curve::Nurbs(n) = &dropped.curve else {
        panic!("{:?}", dropped.curve)
    };
    let (a, b) = (n.domain().min(), n.domain().max());
    assert!((dropped.curve.point(a) - dropped.curve.point(b)).length() <= 1e-12);
    let start = dropped.curve.jet::<1>(a, Approach::Above).d[0];
    let end = dropped.curve.jet::<1>(b, Approach::Below).d[0];
    let turn = start.cross(end).length() / (start.length() * end.length());
    assert!(turn <= 1e-9, "{turn}");
}

/// Onto a sphere of radius 5: the foot is along the line from the centre.
#[test]
fn a_circle_drops_onto_a_sphere_along_its_radii() {
    let s = Surface::Sphere(Sphere::new(world(), mm(5.0), Sense::Forward).unwrap());
    let c = circle(p(1.0, 2.0, 7.0), Vec3::new(0.3, 0.0, 1.0), 4.0);
    let e = ext(0.0, TAU);
    let dropped = fit(&c, e, &s).unwrap();
    let foot = |q: Point3| {
        let k = 5.0 / (q - p(0.0, 0.0, 0.0)).length();
        p(q.x * k, q.y * k, q.z * k)
    };
    assert!(worst(&c, e, &dropped, foot) <= res().approx().mm());
}

/// Onto the ring torus of radii 5 and 2 about z: the foot is on the meridian circle of the
/// source point's half-plane, along the line from that circle's centre. Checked against the
/// torus's own implicit equation too: `(rho - 5)^2 + z^2 = 4` at every fitted point, within
/// the tolerance.
#[test]
fn a_line_drops_onto_a_ring_torus_on_its_meridians() {
    let s = Surface::Torus(Torus::new(world(), mm(5.0), mm(2.0), Sense::Forward).unwrap());
    let c: Curve = Line::new(p(-8.0, -3.0, 4.0), Vec3::new(16.0, 2.0, -1.0))
        .unwrap()
        .into();
    let e = ext(0.0, 1.0);
    let dropped = fit(&c, e, &s).unwrap();
    let foot = |q: Point3| {
        let rho = q.x.hypot(q.y);
        let centre = p(5.0 * q.x / rho, 5.0 * q.y / rho, 0.0);
        let d = q - centre;
        centre + d * (2.0 / d.length())
    };
    let aim = res().approx().mm();
    assert!(worst(&c, e, &dropped, foot) <= aim);
    for i in 0..=200 {
        let q = dropped.curve.point(f64::from(i) / 200.0);
        let off = ((q.x.hypot(q.y) - 5.0).hypot(q.z) - 2.0).abs();
        assert!(off <= aim, "{i}: {off}");
    }
}

/// A circle through the cylinder's axis has no single foot there; a NURBS surface (the cone's
/// own image) takes no fit here.
#[test]
fn a_curve_through_the_axis_and_a_nurbs_surface_are_refused() {
    let s = Surface::Cylinder(Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap());
    let through = circle(p(3.0, 0.0, 5.0), Vec3::new(0.0, 1.0, 0.0), 3.0);
    assert_eq!(
        fit(&through, ext(0.0, TAU), &s),
        Err(DropFitError::NoSingleFoot)
    );
    let cone = Cone::new(world(), mm(4.0), 0.3, Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 20.0).unwrap();
    let nurbs = Surface::Nurbs(Arc::new(cone.to_nurbs(&over).unwrap()));
    let c = circle(p(0.0, 20.0, 5.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
    assert_eq!(
        fit(&c, ext(0.0, PI), &nurbs),
        Err(DropFitError::NoFitter {
            curve: CurveKind::Circle,
            surface: SurfaceKind::Nurbs
        })
    );
}

/// The foot of `q` on `s` by the surface's own closed-form inversion (each kind's
/// `closest`), the oracle the fit is judged against.
fn inverted(s: &Surface) -> impl Fn(Point3) -> Point3 + '_ {
    move |q: Point3| {
        let at = s
            .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .foot()
            .at;
        s.point(at)
    }
}

/// PF4267: the pin drops a curve onto a cone by its march (`DropAndTrimCurve`); here the
/// cone's foot is closed. A half circle and a skew line (the pin probe's, onto its
/// `make_cone(0, 10, 4, 10)` wall) dropped onto cones opening up and narrowing: within the
/// approximation tolerance of the cone's own inversion at every sampled parameter, and on
/// the cone (`abs(rho - (r + k z)) cos(a)`, its distance from the cone, within the tolerance).
#[test]
fn curves_drop_onto_a_cone_within_the_approximation_tolerance() {
    let aim = res().approx().mm();
    for (r, angle) in [(4.0, 0.3), (10.0, -0.6f64.atan())] {
        let cone = Cone::new(world(), mm(r), angle, Sense::Forward).unwrap();
        let k = cone.slope();
        let s = Surface::Cone(cone);
        let curves = [
            (
                circle(p(0.0, 20.0, 5.0), Vec3::new(0.0, -1.0, 0.0), 3.0),
                ext(0.0, PI),
            ),
            (
                Line::new(p(12.0, -4.0, 2.0), Vec3::new(0.0, 8.0, 6.0))
                    .unwrap()
                    .into(),
                ext(0.0, 1.0),
            ),
        ];
        for (c, e) in curves {
            let dropped = fit(&c, e, &s).unwrap();
            let gap = worst(&c, e, &dropped, inverted(&s));
            assert!(gap <= aim, "r {r} k {k}: {gap}");
            for i in 0..=200 {
                let q = dropped
                    .curve
                    .point(e.min() + e.length() * f64::from(i) / 200.0);
                let off = (q.x.hypot(q.y) - (r + k * q.z)).abs() / k.hypot(1.0);
                assert!(off <= aim, "{i}: {off}");
            }
        }
    }
}

/// Where a cone's foot is its apex (a point past the line through the apex square to the
/// generator), the drop is not a curve: a curve through that region is refused, as one
/// through the axis.
#[test]
fn a_curve_past_a_cones_apex_is_refused() {
    // apex at z = -10 (radius 4, slope 0.4); the line runs below it, off the axis
    let s = Surface::Cone(Cone::new(world(), mm(4.0), 0.4f64.atan(), Sense::Forward).unwrap());
    let c: Curve = Line::new(p(1.0, -5.0, -20.0), Vec3::new(0.0, 10.0, 0.0))
        .unwrap()
        .into();
    assert_eq!(fit(&c, ext(0.0, 1.0), &s), Err(DropFitError::NoSingleFoot));
}

/// A horn torus (both radii 5) takes the near meridian circle's foot, as a ring torus does:
/// a line beside it drops within the tolerance of the torus's own inversion.
#[test]
fn a_line_drops_onto_a_horn_torus() {
    let s = Surface::Torus(Torus::horn(world(), mm(5.0), Sense::Forward).unwrap());
    let c: Curve = Line::new(p(-6.0, 7.0, 3.0), Vec3::new(14.0, 2.0, -1.0))
        .unwrap()
        .into();
    let e = ext(0.0, 1.0);
    let dropped = fit(&c, e, &s).unwrap();
    assert!(worst(&c, e, &dropped, inverted(&s)) <= res().approx().mm());
}

/// PF4267 (Owed `DropTrace`): onto a NURBS surface, with no closed foot, `trace_drop`
/// marches the drop as the pin does. The half circle onto the NURBS image of a cone (over a
/// part of its turn) lies within the approximation tolerance of the analytic cone's foot at
/// every sampled parameter, one piece over the whole half circle, and its basis owes
/// `DropTrace`; a curve off the image's box drops to no piece.
#[test]
fn a_curve_is_marched_onto_a_nurbs_surface() {
    let aim = res().approx().mm();
    let cone = Cone::new(world(), mm(4.0), 0.3, Sense::Forward).unwrap();
    let analytic = Surface::Cone(cone);
    let over = Extent2d::from_bounds(0.15, 0.0, 0.35, 20.0).unwrap();
    let nurbs = Surface::Nurbs(Arc::new(cone.to_nurbs(&over).unwrap()));
    let c = circle(p(0.0, 20.0, 5.0), Vec3::new(0.0, -1.0, 0.0), 3.0);
    let (pieces, basis) = trace_drop(
        &c,
        ext(0.0, PI),
        &nurbs,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::DropTrace
        }
    );
    assert_eq!(pieces.len(), 1, "one piece");
    let got = worst(&c, ext(0.0, PI), &pieces[0], inverted(&analytic));
    assert!(got <= aim, "{got} past {aim}");
    // On the other side of the axis: every foot is off the image's box.
    let away = circle(p(0.0, -20.0, 5.0), Vec3::new(0.0, 1.0, 0.0), 3.0);
    let (none, _) = trace_drop(
        &away,
        ext(0.0, PI),
        &nurbs,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(none.is_empty(), "{} pieces", none.len());
}

/// PF4267: a spindle torus's apple is a revolution (procedural), with no closed foot here:
/// the march drops a skew line onto it within the approximation tolerance of the apple's
/// foot (the tube circle's nearest point in the line point's meridian half-plane).
#[test]
fn a_line_is_marched_onto_a_spindle_torus_apple() {
    let aim = res().approx().mm();
    let (major, minor) = (3.0, 5.0);
    let apple = SpindlePart::new(&world(), mm(major), mm(minor), TorusPart::Apple).unwrap();
    let s = Surface::Procedural(Arc::new(apple.surface().clone()));
    let c = Curve::Line(Line::new(p(12.0, -4.0, 2.0), Vec3::new(0.0, 8.0, 6.0)).unwrap());
    let (pieces, _) = trace_drop(
        &c,
        ext(0.0, 1.0),
        &s,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(pieces.len(), 1, "one piece");
    let foot = |q: Point3| {
        let rho = q.x.hypot(q.y);
        let (dr, dz) = (rho - major, q.z);
        let k = minor / dr.hypot(dz);
        let r = major + dr * k;
        p(r * q.x / rho, r * q.y / rho, dz * k)
    };
    let got = worst(&c, ext(0.0, 1.0), &pieces[0], foot);
    assert!(got <= aim, "{got} past {aim}");
}

/// PF4294: the pin splits a drop where it crosses a NURBS surface's periodic seam
/// (`drop_curve_splitting_seams`, `SeamWrap`, `seam_crossing`, `drop_point_near_seam`);
/// `trace_drop` unwraps the periodic coordinate along its march instead. A line across the
/// seam of a whole cylinder of radius 10 made a periodic NURBS net drops to one piece, a
/// curve with no jump at the seam, within the approximation tolerance of the cylinder's
/// foot at every sampled parameter.
#[test]
fn a_drop_across_a_nurbs_periodic_seam_is_one_piece() {
    let aim = res().approx().mm();
    let cylinder = Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, TAU * 10.0, 40.0).unwrap();
    let net = cylinder.to_nurbs(&over).unwrap().with_periods();
    let nurbs = Surface::Nurbs(Arc::new(net));
    assert!(
        matches!(
            nurbs.domain().u,
            scx_num::domain::ParamDomain::Periodic { .. }
        ),
        "the net is periodic in u: {:?}",
        nurbs.domain().u
    );
    // the seam is the ruling at angle 0, through (10, 0, z); the line crosses it at z 12
    let c = Curve::Line(Line::new(p(12.0, -4.0, 10.0), Vec3::new(0.0, 8.0, 4.0)).unwrap());
    let e = ext(0.0, 1.0);
    let (pieces, basis) =
        trace_drop(&c, e, &nurbs, res(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(
        basis,
        Basis::Sampled {
            owed: Owed::DropTrace
        }
    );
    assert_eq!(pieces.len(), 1, "one piece across the seam");
    let got = worst(&c, e, &pieces[0], cylinder_foot(10.0));
    assert!(got <= aim, "{got} past {aim}");
}

/// A drop's run ends where the foot leaves the surface, wherever on its line the curve's
/// range lies: a tenth of a millimetre at the parameter 1000 has its ends as far apart as two
/// neighbouring numbers, wider than the range's own share the search narrows to. The line runs
/// along a cylinder's NURBS image and passes its end, leaving it or coming onto it.
#[test]
fn a_run_ends_at_the_surfaces_edge_far_along_the_curve() {
    let cylinder = Cylinder::new(world(), mm(10.0), Sense::Forward).unwrap();
    let over = Extent2d::from_bounds(1.0, 0.0, 6.0, 40.0).unwrap();
    let nurbs = Surface::Nurbs(Arc::new(cylinder.to_nurbs(&over).unwrap()));
    let (len, cross) = (0.1, 0.043);
    let (x, y) = (12.0 * 0.3_f64.cos(), 12.0 * 0.3_f64.sin());
    for start in [0.0, 1.0, 1000.0, -1000.1, 4096.0, -70_000.0] {
        for leaves in [true, false] {
            // At `start + cross` the line is at the height 40, the image's end.
            let sign = if leaves { 1.0 } else { -1.0 };
            let at = start + cross;
            let c = Curve::Line(
                Line::new(p(x, y, 40.0 - sign * at), Vec3::new(0.0, 0.0, sign)).unwrap(),
            );
            let e = ext(start, start + len);
            let (pieces, _) = trace_drop(
                &c,
                e,
                &nurbs,
                res(),
                &mut Budget::new(2_000_000),
                &Stop::new(),
            )
            .unwrap_or_else(|x| panic!("from {start}, leaves {leaves}: {x:?}"));
            assert_eq!(pieces.len(), 1, "from {start}, leaves {leaves}");
            let run = pieces[0].extent;
            let (kept, cut) = if leaves {
                (run.min() - e.min(), run.max() - at)
            } else {
                (run.max() - e.max(), run.min() - at)
            };
            assert_eq!(kept, 0.0, "from {start}, leaves {leaves}");
            assert!(cut.abs() < 1e-7, "from {start}, leaves {leaves}: {cut}");
            let got = worst(&c, run, &pieces[0], cylinder_foot(10.0));
            assert!(got <= res().approx().mm(), "from {start}: {got}");
        }
    }
}
