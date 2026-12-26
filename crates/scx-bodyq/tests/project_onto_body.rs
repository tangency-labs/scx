// Written for solidcorex. Apache-2.0.
//! A curve projected onto a body (row `IN4`, the pin's `project_curve_onto_brep` and its
//! `create_curves_by_trimming`): runs judged against the closed form of where the image
//! enters and leaves each face. The pin's own tests (`null_and_zero_inputs`,
//! `each_missing_argument_names_its_cause`) check arguments the types here cannot leave out;
//! its third (`an_owned_conic_without_nurb_projects_the_nurb_of_its_owner`) is about a NURBS
//! copy scx does not keep. Row `IN4b`: the plate's caps are cut exactly (lines and circles
//! in uv, Certified), and a circle onto a cylinder's wall takes the pin's fitter (Sampled).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_bodyq::{BodyqError, OnFace, project_curve_onto_body};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Hyperbola, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_testkit::bodies::made::{Hole, cylinder, plate};

/// The runs' ends are within this of the closed form: the bisection stops within
/// coincidence, and a point within it of an edge is `Near`, on the face.
const TOL: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn project(
    body: &Brep,
    faces: Option<&[FaceId]>,
    c: &Curve,
    e: (f64, f64),
    along: UnitVec3,
) -> Result<Vec<OnFace>, BodyqError> {
    project_curve_onto_body(
        body,
        faces,
        c,
        Extent1d::new(e.0, e.1).unwrap(),
        along,
        body.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn on(runs: &[OnFace], face: FaceId) -> Vec<&OnFace> {
    runs.iter().filter(|r| r.face == face).collect()
}

fn ends(r: &OnFace) -> (Point3, Point3) {
    (r.curve.point(r.extent.min()), r.curve.point(r.extent.max()))
}

fn near(a: Point3, b: Point3) -> bool {
    a.distance(b) <= TOL
}

/// A line over a plate with a hole lands on each cap in two runs, the hole between them, and
/// on no wall: the direction runs along every wall. The caps' boundaries are lines and a
/// circle in uv, so the cut is exact.
#[test]
fn a_line_over_a_holed_plate_lands_in_two_runs_on_each_cap() {
    let holes = [Hole {
        centre: [5.0, 5.0],
        radius: 2.0,
    }];
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &holes,
        &Document::default(),
    )
    .unwrap();
    let line = Curve::Line(Line::new(Point3::new(-5.0, 5.0, 20.0), Vec3::X).unwrap());
    let runs = project(&m.body, None, &line, (0.0, 20.0), -UnitVec3::Z).unwrap();
    assert_eq!(runs.len(), 4, "{runs:?}");
    for (face, z) in [(m.faces.start, 0.0), (m.faces.end, 2.0)] {
        let here = on(&runs, face);
        assert_eq!(here.len(), 2);
        for (r, (x0, x1)) in here.iter().zip([(0.0, 3.0), (7.0, 10.0)]) {
            let (a, b) = ends(r);
            assert!(near(a, Point3::new(x0, 5.0, z)), "{a:?}");
            assert!(near(b, Point3::new(x1, 5.0, z)), "{b:?}");
            let from = r.from.unwrap();
            assert!((from.min() - (x0 + 5.0)).abs() <= TOL);
            assert!((from.max() - (x1 + 5.0)).abs() <= TOL);
            assert!(
                matches!(r.basis, Basis::Certified(c) if c.claim == Claim::CutAtBoundary),
                "{:?}",
                r.basis
            );
        }
    }
}

/// A circle wider than the plate lands in four arcs on each cap, each between the angles at
/// which it crosses the plate's sides: `|6 cos t| <= 5` and `|6 sin t| <= 5`.
#[test]
fn a_circle_wider_than_the_plate_lands_in_four_arcs() {
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(6.0), Sense::Forward).unwrap());
    let runs = project(
        &m.body,
        Some(&[m.faces.end]),
        &circle,
        (0.0, 2.0 * PI),
        -UnitVec3::Z,
    )
    .unwrap();
    assert_eq!(runs.len(), 4, "{runs:?}");
    let (lo, hi) = (
        scx_num::fmath::acos(5.0 / 6.0),
        scx_num::fmath::asin(5.0 / 6.0),
    );
    for (k, r) in runs.iter().enumerate() {
        assert_eq!(r.face, m.faces.end);
        let q = PI / 2.0 * k as f64;
        let from = r.from.unwrap();
        // The bisection is in the image's parameter; on a radius-6 circle `TOL` of length is
        // `TOL / 6` of angle.
        assert!((from.min() - (q + lo)).abs() <= TOL, "{k}: {from:?}");
        assert!((from.max() - (q + hi)).abs() <= TOL, "{k}: {from:?}");
        let (a, b) = ends(r);
        assert!((a.z - 2.0).abs() <= TOL && (b.z - 2.0).abs() <= TOL);
    }
}

/// A circle inside the cap lands whole; `faces` keeps the other cap out.
#[test]
fn a_circle_inside_the_cap_lands_whole_on_the_faces_asked_for() {
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let frame = Frame::new(Point3::new(5.0, 5.0, 7.0), Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(4.0), Sense::Forward).unwrap());
    let both = project(&m.body, None, &circle, (0.0, 2.0 * PI), -UnitVec3::Z).unwrap();
    assert_eq!(both.len(), 2);
    let one = project(
        &m.body,
        Some(&[m.faces.start, m.faces.start]),
        &circle,
        (0.0, 2.0 * PI),
        -UnitVec3::Z,
    )
    .unwrap();
    assert_eq!(one.len(), 1);
    assert_eq!(one[0].face, m.faces.start);
    let from = one[0].from.unwrap();
    assert!(from.min().abs() <= TOL && (from.max() - 2.0 * PI).abs() <= TOL);
}

/// A line beside the plate misses it: nothing lands (the pin's `NoProjectedCurves`).
#[test]
fn a_line_beside_the_plate_lands_nowhere() {
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let line = Curve::Line(Line::new(Point3::new(-5.0, 15.0, 20.0), Vec3::X).unwrap());
    let runs = project(&m.body, None, &line, (0.0, 20.0), -UnitVec3::Z).unwrap();
    assert!(runs.is_empty(), "{runs:?}");
}

/// A line along a cylinder's axis, projected across it, lands on the wall in two rulings cut
/// to the wall's height, at `x = ±sqrt(r² - y²)`, exactly.
#[test]
fn a_line_along_a_cylinder_lands_in_two_rulings_cut_to_its_height() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(4.0), &Document::default()).unwrap();
    let line = Curve::Line(Line::new(Point3::new(10.0, 1.0, -3.0), Vec3::Z).unwrap());
    let runs = project(&m.body, None, &line, (0.0, 10.0), -UnitVec3::X).unwrap();
    let wall = on(&runs, m.faces.wall);
    assert_eq!(runs.len(), 2, "{runs:?}");
    assert_eq!(wall.len(), 2);
    let x = 8.0f64.sqrt();
    let mut xs: Vec<f64> = wall
        .iter()
        .map(|r| {
            let (a, b) = ends(r);
            let (a, b) = if a.z < b.z { (a, b) } else { (b, a) };
            assert!(
                (a.z).abs() <= TOL && (b.z - 4.0).abs() <= TOL,
                "{a:?} {b:?}"
            );
            assert!((a.y - 1.0).abs() <= TOL && (a.x - b.x).abs() <= TOL);
            // The wall's boundary is its rims (angle lines at one height) and its seam: the
            // cut is exact.
            assert!(
                matches!(r.basis, Basis::Certified(c) if c.claim == Claim::CutAtBoundary),
                "{:?}",
                r.basis
            );
            a.x
        })
        .collect();
    xs.sort_by(f64::total_cmp);
    assert!(
        (xs[0] + x).abs() <= TOL && (xs[1] - x).abs() <= TOL,
        "{xs:?}"
    );
}

/// A circle onto a cylinder's wall has no closed form: the pin's fitter sweeps it both ways
/// along the direction and meets the wall, so it lands on the near and the far side. Each
/// point of the image is the source point moved along the direction onto the wall: its
/// `y` and `z` on the circle, `x² + y² = r²`. The runs together are the source twice over.
#[test]
fn a_circle_onto_a_wall_lands_on_both_sides_by_the_fitter() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(4.0), &Document::default()).unwrap();
    let frame = Frame::new(Point3::new(10.0, 0.0, 2.0), Vec3::X, Vec3::Y).unwrap();
    let circle = Curve::Circle(Circle::new(frame, mm(1.0), Sense::Forward).unwrap());
    let runs = project(&m.body, None, &circle, (0.0, 2.0 * PI), -UnitVec3::X).unwrap();
    assert!(runs.len() >= 2, "{runs:?}");
    let (mut near_side, mut far_side) = (0.0, 0.0);
    for r in &runs {
        assert_eq!(r.face, m.faces.wall);
        assert_eq!(
            r.basis,
            Basis::Sampled {
                owed: Owed::ProjectFit
            }
        );
        // the march proves each crossing run here: the tracing took no retry (PF1216)
        assert!(r.owes.is_empty(), "{r:?}");
        for k in 0..=16 {
            let t = r.extent.min() + (r.extent.max() - r.extent.min()) * f64::from(k) / 16.0;
            let p = r.curve.point(t);
            assert!((p.x * p.x + p.y * p.y - 9.0).abs() <= 1e-3, "{p:?}");
            assert!(
                (p.y * p.y + (p.z - 2.0) * (p.z - 2.0) - 1.0).abs() <= 1e-3,
                "{p:?}"
            );
        }
        let from = r.from.unwrap();
        let (a, _) = ends(r);
        let src = circle.point(from.min());
        assert!(
            (a.y - src.y).abs() <= 1e-3 && (a.z - src.z).abs() <= 1e-3 || {
                let s2 = circle.point(from.max());
                (a.y - s2.y).abs() <= 1e-3 && (a.z - s2.z).abs() <= 1e-3
            },
            "{a:?} {from:?}"
        );
        if a.x > 0.0 {
            near_side += from.max() - from.min();
        } else {
            far_side += from.max() - from.min();
        }
    }
    assert!((near_side - 2.0 * PI).abs() <= 1e-3, "{near_side}");
    assert!((far_side - 2.0 * PI).abs() <= 1e-3, "{far_side}");
}

/// Research 98 (PF2329 S3, the sampled trim): a run is cut against the face's own accuracy,
/// not its rim's. A parabola in `z = 20`, `x = -5 + 20 t`, `y = 5 + 6 t (1 - t)`, projected
/// down onto the plate's top crosses its sides `x = 0` and `x = 10` at `t = 1/4` and
/// `t = 3/4`, both at `y = 6.125`. Its image is no conic in uv, so the cut is sampled and
/// bisected. With the side `x = 10` recording 1e-3, the run still ends within `TOL` of the
/// closed form there: the whole rim's reach stopped the bisection within the edge's record.
#[test]
fn a_sampled_cut_is_bisected_to_the_face_not_its_edges_record() {
    use scx_num::cert::Recorded;
    use scx_num::units::Accuracy;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::sync::Arc;
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        mm(2.0),
        &[],
        &Document::default(),
    )
    .unwrap();
    let close = |v: f64, w: f64| (v - w).abs() < 1e-2;
    let side = m
        .body
        .edges()
        .find(|e| {
            e.bounding_box()
                .is_some_and(|b| close(b.mid().x, 10.0) && close(b.mid().z, 2.0))
        })
        .expect("the top's side x = 10");
    let mut d = m.body.edit();
    d.edge_mut(side.id()).expect("edge").accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(1e-3)).unwrap(),
        basis: Basis::Measured,
    }));
    let (body, _) = d.finish(&Document::default()).unwrap();
    let top = m.faces.end;
    assert!(
        body.face(top)
            .and_then(scx_brep::Face::rim_accuracy)
            .is_some_and(|a| a.length().mm() >= 1e-3),
        "the top's rim holds the side's record"
    );
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![[-5.0, 5.0, 20.0], [5.0, 8.0, 20.0], [15.0, 5.0, 20.0]];
    let parabola = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
    let runs = project(&body, Some(&[top]), &parabola, (0.0, 1.0), -UnitVec3::Z).unwrap();
    assert_eq!(runs.len(), 1, "{runs:?}");
    let r = &runs[0];
    assert_eq!(
        r.basis,
        Basis::Sampled {
            owed: Owed::ProjectTrim
        }
    );
    let (a, b) = ends(r);
    let (a, b) = if a.x < b.x { (a, b) } else { (b, a) };
    assert!(near(a, Point3::new(0.0, 6.125, 2.0)), "{a:?}");
    assert!(near(b, Point3::new(10.0, 6.125, 2.0)), "{b:?}");
}

/// An open conic onto a cylinder's wall (row PF2962): the fitter takes its exact form (the
/// parabola's quadratic Bezier, the hyperbola's rational quadratic arc; the pin's
/// `make_nurb`), lands on the near and the far side, and maps each run back to the conic's own
/// parameter. Each image point is on the wall, `x² + y² = 9`, and on the conic's cylinder along
/// x, `z = on(y)`; each run's start is the source point at its `from` start moved along x, and
/// the runs on each side cover the source once.
fn an_open_conic_onto_a_wall(conic: &Curve, e: (f64, f64), on: impl Fn(f64) -> f64) {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(4.0), &Document::default()).unwrap();
    let runs = project(&m.body, None, conic, e, -UnitVec3::X).unwrap();
    assert!(runs.len() >= 2, "{runs:?}");
    let (mut near_side, mut far_side) = (0.0, 0.0);
    for r in &runs {
        assert_eq!(r.face, m.faces.wall);
        assert_eq!(
            r.basis,
            Basis::Sampled {
                owed: Owed::ProjectFit
            }
        );
        for k in 0..=16 {
            let t = r.extent.min() + (r.extent.max() - r.extent.min()) * f64::from(k) / 16.0;
            let p = r.curve.point(t);
            assert!((p.x * p.x + p.y * p.y - 9.0).abs() <= 1e-5, "{p:?}");
            assert!((p.z - on(p.y)).abs() <= 1e-5, "{p:?}");
        }
        let from = r.from.unwrap();
        let (a, b) = ends(r);
        let (s0, s1) = (conic.point(from.min()), conic.point(from.max()));
        let at = |p: Point3, q: Point3| (p.y - q.y).abs() <= TOL && (p.z - q.z).abs() <= TOL;
        assert!(
            at(a, s0) && at(b, s1) || at(a, s1) && at(b, s0),
            "{a:?} {b:?} {from:?}"
        );
        if a.x > 0.0 {
            near_side += from.max() - from.min();
        } else {
            far_side += from.max() - from.min();
        }
    }
    let whole = e.1 - e.0;
    assert!((near_side - whole).abs() <= TOL, "{near_side}");
    assert!((far_side - whole).abs() <= TOL, "{far_side}");
}

/// The parabola `(10, -t, 1 + t²/2)`, `t` in `[-2, 2]` (umbrella-scan-1; the pin builds it
/// from the same parabola's Bezier within 1e-6).
#[test]
fn a_parabola_onto_a_wall_lands_on_both_sides_by_the_fitter() {
    let frame = Frame::new(Point3::new(10.0, 0.0, 1.0), Vec3::X, Vec3::Z).unwrap();
    let parabola = Curve::Parabola(Parabola::new(frame, mm(0.5), Sense::Forward).unwrap());
    assert!(parabola.point(2.0).distance(Point3::new(10.0, -2.0, 3.0)) < 1e-12);
    an_open_conic_onto_a_wall(&parabola, (-2.0, 2.0), |y| 1.0 + 0.5 * y * y);
}

/// The hyperbola `(10, -sinh t, cosh t)`, `t` in `[-1, 1.2]`: its form's parameter is not the
/// hyperbola's, so the runs' `from` checks the map back.
#[test]
fn a_hyperbola_onto_a_wall_lands_on_both_sides_by_the_fitter() {
    let frame = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::X, Vec3::Z).unwrap();
    let h = Hyperbola::new(frame, mm(1.0), mm(1.0), Sense::Forward).unwrap();
    let hyperbola = Curve::Hyperbola(h);
    assert!(
        hyperbola.point(1.0).distance(Point3::new(
            10.0,
            -scx_num::fmath::sinh(1.0),
            scx_num::fmath::cosh(1.0)
        )) < 1e-12
    );
    an_open_conic_onto_a_wall(&hyperbola, (-1.0, 1.2), |y| (1.0 + y * y).sqrt());
}
