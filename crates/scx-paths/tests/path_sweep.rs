// Written for solidcorex. Apache-2.0.
//! `sweep_point_path` (`PT41c`) judged against closed forms: a tube's volume is its section's
//! area times the path's length (Pappus, the centroid on the path), a frustum's, a translated
//! prism's (area times the rise along the plane's normal), and where a planar path's
//! rotation-minimising frame carries the profile (a quarter circle turns it a quarter turn).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, ShellRecord};
use scx_make::{
    MakeError, Orientation, PathFrame, Rail, RailFit, Rails, Refusal, Shape, Unsupported,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    Caused, PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier,
    sweep_point_path, sweep_point_path_open,
};
use scx_planar::{Polycurve, Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn circle(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn square(h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect()
}

/// The plane at `at` square to `t`.
fn plane(at: Point3, t: Vec3) -> Frame {
    let hint = if t.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at, t, hint).unwrap()
}

fn segs(spans: Vec<SpaceBezier>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(
            spans.into_iter().map(PathSeg::Bezier).collect(),
        )],
    }
}

fn sweep(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    shape: Shape,
) -> Result<(Brep, Option<Basis>, usize), PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            path,
            &PathFrame::Shaped(shape),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces.basis, m.faces.stations))
    })
}

const SAMPLED: Option<Basis> = Some(Basis::Sampled {
    owed: Owed::PathSkin,
});

/// A path's length by a fine polyline through its own points (not its quadrature).
fn polyline_length(path: &PointPath) -> f64 {
    path.segs()
        .unwrap()
        .iter()
        .map(|s| match s {
            PathSeg::Bezier(b) => {
                let n = 20_000_u32;
                (0..n)
                    .map(|i| {
                        let a = b.point(f64::from(i) / f64::from(n)).unwrap();
                        let c = b.point(f64::from(i + 1) / f64::from(n)).unwrap();
                        a.distance(c)
                    })
                    .sum::<f64>()
            }
            other => other.length().unwrap(),
        })
        .sum()
}

#[test]
fn a_straight_span_is_a_cylinder() {
    // Collinear controls spaced unevenly: the span is the segment of length 10.
    let path = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 1.0),
            p3(0.0, 0.0, 7.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let (b, basis, stations) = sweep(
        &circle(2.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    assert_eq!(stations, 17, "the least count, 16 spans");
    near(volume(&b), PI * 4.0 * 10.0, 1e-9, "cylinder");
}

#[test]
fn a_quarter_circle_span_carries_the_profile_a_quarter_turn() {
    // The rational quadratic quarter circle of radius 20 about (20, 0, 0) in the xz plane,
    // from the origin along +z to (20, 0, 20) along +x.
    let r = 20.0;
    let path = segs(vec![
        SpaceBezier::weighted(&[
            (p3(0.0, 0.0, 0.0), 1.0),
            (p3(0.0, 0.0, r), FRAC_1_SQRT_2),
            (p3(r, 0.0, r), 1.0),
        ])
        .unwrap(),
    ]);
    let region = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, stations) = sweep(&region, &Frame::WORLD, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    assert_eq!(stations, 91, "a station a degree");
    // Pappus: the square's centroid runs the quarter circle.
    near(
        volume(&b),
        4.0 * r * PI / 2.0,
        1e-4,
        "quarter torus of a square",
    );
    // The plane's x axis (world X) is turned onto -Z, y stays Y: the end square's corners.
    for (dy, dz) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
        let want = p3(r, dy, r + dz);
        let got = b
            .vertices()
            .map(scx_brep::Vertex::point)
            .map(|p| p.distance(want))
            .fold(f64::INFINITY, f64::min);
        assert!(got < 1e-6, "end corner {want:?} off by {got}");
    }
}

#[test]
fn a_drawn_spline_is_swept_with_its_length() {
    // A 3-D Catmull-Rom spline through five points, a circle of radius 1 on it: a tube, its
    // volume the area times the length.
    let fit = vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 2.0, 3.0),
        p3(20.0, -1.0, 8.0),
        p3(30.0, 4.0, 10.0),
        p3(40.0, 0.0, 15.0),
    ];
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    };
    let first = path.segs().unwrap()[0];
    let (_, t0) = first.along(0.0).unwrap();
    let (b, basis, _) = sweep(
        &circle(1.0),
        &plane(Point3::ORIGIN, t0),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), PI * polyline_length(&path), 1e-3, "tube");
}

#[test]
fn a_hollow_profile_and_an_end_scale() {
    let path = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 3.0),
            p3(0.0, 0.0, 6.0),
            p3(0.0, 0.0, 9.0),
        ])
        .unwrap(),
    ]);
    let o = Point2::new(0.0, 0.0);
    let ring = Region::new(
        vec![Segment::circle(o, 3.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 1.0, Sense::Reversed)]],
        doc().resolution(),
    )
    .unwrap();
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    let (b, _, _) = sweep(&ring, &flat, &path, Shape::PLAIN).unwrap();
    near(volume(&b), PI * (9.0 - 1.0) * 9.0, 1e-9, "tube with a bore");
    // End scale 2 on a circle of 1: the frustum of radii 1 and 2, height 9.
    let shape = Shape {
        end_scale: 2.0,
        ..Shape::PLAIN
    };
    let (b, _, _) = sweep(&circle(1.0), &flat, &path, shape).unwrap();
    near(
        volume(&b),
        PI * 9.0 * (1.0 + 2.0 + 4.0) / 3.0,
        1e-6,
        "frustum",
    );
}

#[test]
fn a_parallel_profile_is_translated() {
    // A square kept flat while its corner follows a rising span: the sheared prism's volume is
    // its area times the rise.
    let path = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(3.0, 0.0, 4.0),
            p3(6.0, 5.0, 6.0),
            p3(2.0, 9.0, 12.0),
        ])
        .unwrap(),
    ]);
    let region = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let shape = Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    };
    let (b, basis, _) = sweep(&region, &Frame::WORLD, &path, shape).unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), 4.0 * 12.0, 1e-6, "translated square");
}

#[test]
fn lines_and_arcs_are_the_exact_sweep() {
    let path = PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 5.0)]);
    let (b, basis, stations) = sweep(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!((basis, stations), (None, 0));
    near(volume(&b), PI * 5.0, 1e-9, "cylinder");
}

/// A circle of radius 1 along one rational quadratic B-spline stored from a line of 10, a
/// quarter arc of radius 5 and a line of 15 (each span the line or arc it stores, the arc's
/// weight `1/sqrt 2`) is the exact sweep: no stations, nothing owed, and Pappus's volume
/// `pi (25 + 5 pi / 2)`.
#[test]
fn a_spline_stored_from_lines_and_an_arc_is_the_exact_sweep() {
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
    let points = vec![
        [0.0, 0.0, 0.0],
        [5.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [15.0, 0.0, 0.0],
        [15.0, 5.0, 0.0],
        [15.0, 12.5, 0.0],
        [15.0, 20.0, 0.0],
    ];
    let weights = vec![1.0, 1.0, 1.0, FRAC_1_SQRT_2, 1.0, 1.0, 1.0];
    let wire = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap();
    let segs = scx_paths::curve_segs(
        &scx_curve::Curve::Nurbs(Arc::new(wire)),
        [0.0, 3.0],
        doc().resolution(),
    )
    .unwrap();
    assert!(
        matches!(
            segs.as_slice(),
            [
                PathSeg::Line { .. },
                PathSeg::Arc { .. },
                PathSeg::Line { .. }
            ]
        ),
        "{segs:?}"
    );
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let (b, basis, stations) = sweep(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::X),
        &path,
        Shape::PLAIN,
    )
    .unwrap();
    assert_eq!((basis, stations), (None, 0));
    solid(&b);
    near(volume(&b), PI * (25.0 + 2.5 * PI), 1e-9, "tube");
}

/// PF14310: a closed path stored as one spline that starts along an arc of 240 degrees of radius 20,
/// its chord last, under a bar standing 30 degrees off square to the arc: the sums of the sweep along
/// the arc and the line themselves, `3 ((4 pi / 3)(8 + 40 sqrt 3) + 120 + 8 sqrt 3)`.
#[test]
fn a_bar_aslant_to_a_spline_stored_from_an_arc_is_the_exact_sweep() {
    // three spans of 80 degrees from the left end of the chord over the top, then the chord
    let half = 2.0 * PI / 9.0;
    let weight = fmath::cos(half);
    let on = |k: i32| {
        let r = if k % 2 == 0 { 20.0 } else { 20.0 / weight };
        let (sin, cos) = fmath::sin_cos(7.0 * PI / 6.0 - half * f64::from(k));
        [r * cos, r * sin, 0.0]
    };
    let mut points: Vec<[f64; 3]> = (0..7).map(on).collect();
    points.extend([[0.0, -10.0, 0.0], on(0)]);
    let weights = vec![1.0, weight, 1.0, weight, 1.0, weight, 1.0, 1.0, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let wire = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap();
    let wire = scx_curve::Curve::Nurbs(Arc::new(wire));
    let segs = scx_paths::curve_segs(&wire, [0.0, 4.0], doc().resolution()).unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let bar = [(0.0, 0.0), (4.0, 0.0), (4.0, 3.0), (0.0, 3.0)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(bar[i], bar[(i + 1) % 4]));
    let bar = Region::new(sides.collect(), vec![], doc().resolution()).unwrap();
    // in the plane y = -10, outwards along -x
    let [x, y, _] = on(0);
    let plane = Frame::new(p3(x, y, 0.0), Vec3::Y, -Vec3::X).unwrap();
    let (b, basis, stations) = sweep(&bar, &plane, &path, Shape::PLAIN).unwrap();
    assert_eq!((basis, stations), (None, 0));
    solid(&b);
    let r3 = 3f64.sqrt();
    let want = 3.0 * (4.0 * PI / 3.0 * (8.0 + 40.0 * r3) + 120.0 + 8.0 * r3);
    near(volume(&b), want, 1e-9, "the D");
}

/// A quadratic span is read as a line only where it and its chord are within the zone of
/// each other, at whatever coordinates: a bulge of 1 over a chord of 10 (the span's middle
/// 0.5 off the chord) stays its Bezier near the origin and at 1e8, where the rounding of the
/// coordinates alone is larger than the zone (a review finding on PR 13: the rounding slack
/// alone once read the far bulge as a line); a span whose middle control point is 1e-7 off
/// the chord (the span 5e-8 off, under the zone) is the line, at 1e3 as at the origin.
#[test]
fn a_span_is_read_as_a_line_only_within_the_zone() {
    let segs = |x0: f64, bulge: f64| {
        let points = vec![
            [x0, 0.0, 0.0],
            [x0 + 5.0, bulge, 0.0],
            [x0 + 10.0, 0.0, 0.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let wire = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
        scx_paths::curve_segs(
            &scx_curve::Curve::Nurbs(Arc::new(wire)),
            [0.0, 1.0],
            doc().resolution(),
        )
        .unwrap()
    };
    for x0 in [0.0, 1e8] {
        let got = segs(x0, 1.0);
        assert!(
            matches!(got.as_slice(), [PathSeg::Bezier(_)]),
            "{x0}: {got:?}"
        );
    }
    for x0 in [0.0, 1e3] {
        let got = segs(x0, 1e-7);
        assert!(
            matches!(got.as_slice(), [PathSeg::Line { .. }]),
            "{x0}: {got:?}"
        );
    }
}

#[test]
fn what_a_free_form_path_refuses_is_named() {
    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 3.0),
        p3(2.0, 0.0, 6.0),
        p3(4.0, 0.0, 9.0),
    ])
    .unwrap();
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    // A run between two corners shorter than the mitres at its ends take: up, a short span
    // across, down again.
    let across = SpaceBezier::cubic([
        p3(0.0, 0.0, 10.0),
        p3(0.1, 0.0, 10.0),
        p3(0.2, 0.0, 10.0),
        p3(0.3, 0.0, 10.0),
    ])
    .unwrap();
    let hairpin = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 10.0)]),
            PathPiece::Segs(vec![PathSeg::Bezier(across)]),
            PathPiece::Polyline(vec![p3(0.3, 0.0, 10.0), p3(0.3, 0.0, 0.0)]),
        ],
    };
    let e = sweep(&circle(0.5), &flat, &hairpin, Shape::PLAIN).unwrap_err();
    assert_eq!(e.name(), "mitres_meet", "{e:?}");
    // The plane not square to the start.
    let e = sweep(
        &circle(0.5),
        &plane(Point3::ORIGIN, Vec3::X),
        &segs(vec![span]),
        Shape::PLAIN,
    )
    .unwrap_err();
    assert_eq!(e.name(), "placement", "{e:?}");
    // A rail that does not turn with a path's corner.
    let corner = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(4.0, 0.0, 9.0), p3(4.0, 5.0, 9.0)]),
        ],
    };
    let rail = Rail::Line {
        from: p3(1.0, 0.0, 0.0),
        to: p3(1.0, 0.0, 9.0),
    };
    let e = railed(
        &circle(0.5),
        &flat,
        &corner,
        &Rails::One(rail),
        RailFit::Scale,
    )
    .unwrap_err();
    // a straight rail along a path with a corner: it does not turn with the path there (the
    // pin's `run_rails`, "the guide rails have to turn with it")
    assert_eq!(e.name(), "sweep_law", "{e:?}");
}

fn railed(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    rails: &Rails,
    fit: RailFit,
) -> Result<(Brep, Option<Basis>, usize), PathSweepCause> {
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            path,
            &PathFrame::Railed {
                rails: rails.clone(),
                fit,
            },
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces.basis, m.faces.stations))
    })
}

/// A polyline rail (a degree 1 NURBS curve through the points).
fn polyline_rail(at: &[Point3]) -> Rail {
    let n = at.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    let points = at.iter().map(|q| [q.x, q.y, q.z]).collect();
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    Rail::Nurbs(Arc::new(c))
}

/// The pin's `a_parallel_rail_along_a_polyline_turns_with_its_corners` (`run_rails`): a
/// quarter circle of radius 30 drawn as a 9-point polyline, its 7 corners mitred, and a rail
/// 5 mm out along the same angles (radius 35), which turns with the path at each corner, in
/// the plane halving it. Every run's rail chord is parallel to its path chord, so the rail
/// keeps the r5 circle: a mitred tube, volume `pi r^2 L` over the polyline's length (what the
/// outer side of a mitre gains the inner loses). The pin draws the profile square to the arc's
/// start, tilted d/2 off the first chord (an oblique cylinder); scx takes a profile square to
/// the path where it starts (`Refusal::Placement` otherwise), so here it is square to the
/// first chord. A second rail-cut case: an L path whose rail is offset along the corner's axis.
#[test]
fn a_parallel_rail_along_a_polyline_turns_with_its_corners() {
    let n = 8;
    let arc = |radius: f64| -> Vec<Point3> {
        (0..=n)
            .map(|i| {
                let a = PI / 2.0 * f64::from(i) / f64::from(n);
                p3(30.0 - radius * fmath::cos(a), 0.0, radius * fmath::sin(a))
            })
            .collect()
    };
    let path_points = arc(30.0);
    let path = PointPath {
        pieces: vec![PathPiece::Polyline(path_points.clone())],
    };
    let first = path_points[1] - path_points[0];
    let (b, basis, _) = railed(
        &circle(5.0),
        &plane(Point3::ORIGIN, first),
        &path,
        &Rails::One(polyline_rail(&arc(35.0))),
        RailFit::Scale,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&b);
    let d = PI / 2.0 / f64::from(n);
    let length = f64::from(n) * 60.0 * fmath::sin(d / 2.0);
    near(volume(&b), PI * 25.0 * length, 1e-6, "mitred polyline tube");
    // An L: up 10, then along x 10; the rail 2 out along the corner's axis (y), turning with it.
    let ell = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0),
            p3(10.0, 0.0, 10.0),
        ])],
    };
    let rail = polyline_rail(&[p3(0.0, 2.0, 0.0), p3(0.0, 2.0, 10.0), p3(10.0, 2.0, 10.0)]);
    let (b, _, _) = railed(
        &circle(2.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &ell,
        &Rails::One(rail.clone()),
        RailFit::Scale,
    )
    .unwrap();
    solid(&b);
    near(volume(&b), PI * 4.0 * 20.0, 1e-6, "mitred L tube");
    // A rail that does not turn with the path at its corner (straight on), and rails along a
    // closed path closing on a corner, are refused by name (the pin's `run_rails`).
    let straight = polyline_rail(&[p3(0.0, 2.0, 0.0), p3(0.0, 2.0, 20.0)]);
    let fault = |e: PathSweepCause| match e {
        PathSweepCause::Make(MakeError::Refused(Refusal::Law(scx_make::LawFault::Rail {
            fault,
            ..
        }))) => fault,
        other => panic!("{other:?}"),
    };
    let e = railed(
        &circle(2.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &ell,
        &Rails::One(straight),
        RailFit::Scale,
    )
    .unwrap_err();
    assert_eq!(fault(e), scx_make::RailFault::NoCorner);
    let ring = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0),
            p3(10.0, 0.0, 10.0),
            p3(10.0, 0.0, 0.0),
            p3(0.0, 0.0, 0.0),
        ])],
    };
    let e = railed(
        &circle(2.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &ring,
        &Rails::One(rail),
        RailFit::Scale,
    )
    .unwrap_err();
    assert_eq!(fault(e), scx_make::RailFault::ClosingCorner);
}

/// The pin's `sweep_controlled` with guide rails (`controlled_stations`): along a straight
/// path, a rail from the profile's rim at radius 1 out to radius 2 sizes each section by its
/// distance from the path. Sized evenly it is the frustum `pi h (r^2 + r R + R^2) / 3`;
/// stretched only across, each section an ellipse of area `pi r^2 k`, `k` running from 1 to
/// 2, so `pi r^2 h 3 / 2`. Two rails, the first along the rim and the second out to the
/// far side's 1.5 times the diameter, give the frustum to radius 1.5 (equal sections in
/// parallel planes, Cavalieri). The same along a free-form span lying on the line.
#[test]
fn rails_size_the_profile_along_a_straight_path() {
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    let line = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0),
        ])],
    };
    let span = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 3.0),
            p3(0.0, 0.0, 6.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let out = Rail::Line {
        from: p3(1.0, 0.0, 0.0),
        to: p3(2.0, 0.0, 10.0),
    };
    for path in [&line, &span] {
        let (b, basis, _) = railed(
            &circle(1.0),
            &flat,
            path,
            &Rails::One(out.clone()),
            RailFit::Scale,
        )
        .unwrap();
        assert_eq!(basis, SAMPLED);
        solid(&b);
        near(volume(&b), PI * 10.0 * 7.0 / 3.0, 1e-6, "frustum");
        let (b, ..) = railed(
            &circle(1.0),
            &flat,
            path,
            &Rails::One(out.clone()),
            RailFit::Stretch,
        )
        .unwrap();
        solid(&b);
        near(volume(&b), PI * 15.0, 1e-6, "stretched");
    }
    // A ring stretched.
    let ring = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward)],
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            1.0,
            Sense::Reversed,
        )]],
        doc().resolution(),
    )
    .unwrap();
    let wide = Rail::Line {
        from: p3(2.0, 0.0, 0.0),
        to: p3(4.0, 0.0, 10.0),
    };
    let (b, ..) = railed(&ring, &flat, &line, &Rails::One(wide), RailFit::Stretch).unwrap();
    solid(&b);
    near(volume(&b), PI * 3.0 * 15.0, 1e-6, "stretched ring");
    let two = Rails::Two(
        Rail::Line {
            from: p3(-1.0, 0.0, 0.0),
            to: p3(-1.0, 0.0, 10.0),
        },
        Rail::Line {
            from: p3(1.0, 0.0, 0.0),
            to: p3(2.0, 0.0, 10.0),
        },
    );
    let (b, ..) = railed(&circle(1.0), &flat, &span, &two, RailFit::Scale).unwrap();
    solid(&b);
    near(
        volume(&b),
        PI * 10.0 * (1.0 + 1.5 + 2.25) / 3.0,
        1e-6,
        "two rails",
    );
}

/// PF7366: one closed smooth profile sweeps to one closed wall with one seam, where its sections
/// are ellipses too: a disc or a ring stretched by a rail, along a line, a free-form span, a bent
/// one and round a corner (a wall either side of the mitre), and one leaning under an end scale.
/// The pin's skin takes the full arc as one curve. Each wall has its seam from the circle's
/// start to its image at the end, wherever on the circle it starts, and one edge round each end.
/// Stretched from 1 to `k` across: `pi r^2 h (1 + k) / 2`; by a parallel rail round the corner,
/// `pi r^2` times the path's length. Leaning `g`, the scale sizes the part
/// square to the path alone: `pi r^2 cos g h (1 + e + e^2) / 3`, and a rail that sizes the
/// profile both ways the same (PF7131).
#[test]
fn a_circle_swept_into_ellipses_keeps_one_wall() {
    let disc = |deg: f64| {
        let seam = scx_num::vector2d::UnitVec2::from_angle(deg.to_radians()).unwrap();
        let c = Segment::circle_from(Point2::new(0.0, 0.0), 1.0, seam, Sense::Forward);
        Region::new(vec![c], Vec::new(), doc().resolution()).unwrap()
    };
    let hole = vec![Segment::circle(Point2::new(0.0, 0.0), 0.5, Sense::Reversed)];
    let round = vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)];
    let pipe = Region::new(round, vec![hole], doc().resolution()).unwrap();
    let flat = plane(Point3::ORIGIN, Vec3::Z);
    let line = PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 10.0)]);
    let span = |y: f64| {
        let at = [(0.0, 0.0), (0.0, 3.0), (0.0, 7.0), (y, 10.0)];
        segs(vec![
            SpaceBezier::cubic(at.map(|(y, z)| p3(0.0, y, z))).unwrap(),
        ])
    };
    let corner = PointPath::polyline(vec![
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 10.0),
        p3(0.0, 10.0, 10.0),
    ]);
    let out = |to: Vec<Point3>| PathFrame::Railed {
        rails: Rails::One(polyline_rail(&[vec![p3(1.0, 0.0, 0.0)], to].concat())),
        fit: RailFit::Stretch,
    };
    let across = out(vec![p3(2.0, 0.0, 10.0)]);
    let bent = out(vec![p3(2.0, 2.0, 10.0)]);
    let turned = out(vec![p3(1.0, 0.0, 10.0), p3(1.0, 10.0, 10.0)]);
    let (sin, cos) = fmath::sin_cos(30.0_f64.to_radians());
    let leaning = Frame::new(Point3::ORIGIN, p3(0.0, -sin, cos) - Point3::ORIGIN, Vec3::X);
    let leaning = leaning.unwrap();
    let grown = PathFrame::Shaped(Shape {
        end_scale: 2.0,
        ..Shape::PLAIN
    });
    let sizing = |end: f64| PathFrame::Railed {
        rails: Rails::One(Rail::Line {
            from: p3(3.0, 0.0, 0.0),
            to: p3(3.0 * end, 0.0, 10.0),
        }),
        fit: RailFit::Scale,
    };
    let (by_rail, kept_size) = (sizing(2.0), sizing(1.0));
    let half = |a: f64| {
        let (from, to) = (Point2::new(a, 0.0), Point2::new(-a, 0.0));
        Segment::arc(Point2::new(0.0, 0.0), from, to, Sense::Forward)
    };
    let arcs = Region::new(vec![half(1.0), half(-1.0)], Vec::new(), doc().resolution()).unwrap();
    let stretched = Some(15.0 * PI);
    let sized = Some(PI * cos * 10.0 * 7.0 / 3.0);
    let cases = [
        ("line", disc(0.0), flat, &line, &across, stretched, 1, 1),
        (
            "seam at 50",
            disc(50.0),
            flat,
            &line,
            &across,
            stretched,
            1,
            1,
        ),
        (
            "span",
            disc(0.0),
            flat,
            &span(0.0),
            &across,
            stretched,
            1,
            1,
        ),
        ("bent span", disc(0.0), flat, &span(2.0), &bent, None, 1, 1),
        (
            "corner",
            disc(0.0),
            flat,
            &corner,
            &turned,
            Some(20.0 * PI),
            1,
            2,
        ),
        (
            "pipe",
            pipe.clone(),
            flat,
            &line,
            &across,
            Some(11.25 * PI),
            2,
            1,
        ),
        (
            "leaning",
            disc(0.0),
            leaning,
            &span(0.0),
            &grown,
            sized,
            1,
            1,
        ),
        (
            "leaning, seam at 50",
            disc(50.0),
            leaning,
            &span(0.0),
            &grown,
            sized,
            1,
            1,
        ),
        (
            "leaning, bent",
            disc(0.0),
            leaning,
            &span(2.0),
            &grown,
            None,
            1,
            1,
        ),
        // sized by a rail (PF7131), a plain disc's sections being circles
        (
            "leaning, by a rail",
            disc(0.0),
            leaning,
            &span(0.0),
            &by_rail,
            sized,
            1,
            1,
        ),
        (
            "leaning, by a rail, seam at 50",
            disc(50.0),
            leaning,
            &span(0.0),
            &by_rail,
            sized,
            1,
            1,
        ),
        (
            "leaning, by a rail, two arcs",
            arcs,
            leaning,
            &span(0.0),
            &by_rail,
            sized,
            1,
            1,
        ),
        (
            "leaning pipe, by a rail",
            pipe,
            leaning,
            &span(0.0),
            &by_rail,
            sized.map(|v| 0.75 * v),
            2,
            1,
        ),
        (
            "leaning, by a rail that keeps the size",
            disc(0.0),
            leaning,
            &span(0.0),
            &kept_size,
            Some(PI * cos * 10.0),
            1,
            1,
        ),
        (
            "square, by a rail",
            disc(0.0),
            flat,
            &line,
            &by_rail,
            Some(PI * 10.0 * 7.0 / 3.0),
            1,
            1,
        ),
    ];
    for (what, region, at, path, frame, want, loops, runs) in cases {
        let body = run(|cx| {
            sweep_point_path(&region, &at, path, frame, cx, &mut Budget::unlimited())
                .map(|m| m.body)
        })
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full(&body, what);
        // a wall a run, two caps; a seam a wall, an edge a loop round each section it ends at
        let counts = (body.faces().count(), body.edges().count());
        let rings = loops * (runs + 1);
        assert_eq!(counts, (loops * runs + 2, loops * runs + rings), "{what}");
        if let Some(want) = want {
            near(volume(&body), want, 1e-9, what);
        }
    }
    // an open sweep's circle, by the same rule: a wall with no caps
    let loose = Polycurve::new(disc(0.0).outer().segments().to_vec(), doc().resolution()).unwrap();
    for (what, at, path, frame) in [
        ("sheet", flat, &line, &across),
        ("sheet, span", flat, &span(0.0), &across),
        ("sheet, leaning", leaning, &span(0.0), &grown),
        ("sheet, leaning, by a rail", leaning, &span(0.0), &by_rail),
    ] {
        let (body, ..) = sheet_by(&loose, &at, path, frame);
        let counts = (body.faces().count(), body.edges().count());
        assert_eq!(counts, (1, 3), "{what}");
    }
}

/// A rail concentric with an arc path, through the profile's rim: the profile is carried
/// round unsized and turned with the path, a quarter torus of volume `pi r^2 R pi / 2`
/// (Pappus).
#[test]
fn a_concentric_rail_carries_the_profile_round_an_arc() {
    let s = FRAC_1_SQRT_2;
    let arc = arc_through(
        p3(0.0, 0.0, 0.0),
        p3(10.0 - 10.0 * s, 0.0, 10.0 * s),
        p3(10.0, 0.0, 10.0),
    );
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![arc])],
    };
    let rail = Rail::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: scx_num::vector3d::UnitVec3::Y,
        start: p3(-1.0, 0.0, 0.0),
        angle: PI / 2.0,
    };
    let (b, basis, _) = railed(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        &Rails::One(rail),
        RailFit::Scale,
    )
    .unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&b);
    near(volume(&b), PI * 10.0 * PI / 2.0, 1e-6, "quarter torus");
    // Three quarters round, the rail concentric: the start's plane meets the rail at its start
    // and again across the axis, a half turn on; the walk takes the start and walks on (the
    // pin's `rail_crossing`), three quarters of a torus.
    let three = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            arc_through(p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 10.0), p3(20.0, 0.0, 0.0)),
            arc_through(
                p3(20.0, 0.0, 0.0),
                p3(10.0 + 10.0 * s, 0.0, -10.0 * s),
                p3(10.0, 0.0, -10.0),
            ),
        ])],
    };
    let rail = Rail::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: scx_num::vector3d::UnitVec3::Y,
        start: p3(-1.0, 0.0, 0.0),
        angle: 1.5 * PI,
    };
    let (b, ..) = railed(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &three,
        &Rails::One(rail),
        RailFit::Scale,
    )
    .unwrap();
    solid(&b);
    near(
        volume(&b),
        PI * 10.0 * 1.5 * PI,
        1e-6,
        "three quarter torus",
    );
    // Round a whole circle, closed, the rail a whole circle too: it meets the start's plane at
    // both its ends (and across the axis); the start takes its start and the end, walked on
    // from the station before, its end (the pin's walk, PF1099): the whole torus,
    // `pi r^2 2 pi R` (Pappus).
    let ring = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            arc_through(p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 10.0), p3(20.0, 0.0, 0.0)),
            arc_through(p3(20.0, 0.0, 0.0), p3(10.0, 0.0, -10.0), p3(0.0, 0.0, 0.0)),
        ])],
    };
    let whole = Rail::Arc {
        centre: p3(10.0, 0.0, 0.0),
        axis: scx_num::vector3d::UnitVec3::Y,
        start: p3(-1.0, 0.0, 0.0),
        angle: 2.0 * PI,
    };
    let (b, ..) = railed(
        &circle(1.0),
        &plane(Point3::ORIGIN, Vec3::Z),
        &ring,
        &Rails::One(whole),
        RailFit::Scale,
    )
    .unwrap();
    solid(&b);
    near(volume(&b), PI * 10.0 * 2.0 * PI, 1e-6, "whole torus");
}

/// A closed drawn spline (its last fit point its first) and the profile square to it there.
fn ring(fit: Vec<Point3>) -> (PointPath, Frame) {
    let path = PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    };
    let (_, t0) = path.segs().unwrap()[0].along(0.0).unwrap();
    (path, plane(Point3::ORIGIN, t0))
}

/// The pin's `curve_swept` round a closed path (#2192's stitch): the walls close on each other
/// and there are no caps. A planar loop carries any profile back onto itself, so a circle's and
/// a square's tubes are their areas times the loop's length (Pappus).
#[test]
fn a_closed_planar_spline_closes_on_itself() {
    let (path, start) = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
        p3(0.0, 10.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let length = polyline_length(&path);
    let (b, basis, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), PI * 0.25 * length, 1e-3, "round tube");
    let square = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (b, _, _) = sweep(&square, &start, &path, Shape::PLAIN).unwrap();
    near(volume(&b), length, 1e-3, "square tube");
    assert_eq!(b.faces().count(), 4, "four walls, no caps");
}

/// The tube's walls alone, a closed sheet, look out of it (`PF11954`), whichever way its profile
/// is drawn: with the region behind its faces filled they enclose it.
#[test]
fn a_closed_tube_s_walls_look_outward() {
    let fit = vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
        p3(0.0, 10.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ];
    let (path, start) = ring(fit);
    for sense in [Sense::Forward, Sense::Reversed] {
        let circle = vec![Segment::circle(Point2::ORIGIN, 0.5, sense)];
        let chain = Polycurve::new(circle, doc().resolution()).unwrap();
        let sheet = run(|cx| {
            let plain = PathFrame::Shaped(Shape::PLAIN);
            let budget = &mut Budget::unlimited();
            sweep_point_path_open(&chain, &start, &path, &plain, cx, budget)
                .unwrap()
                .body
        });
        let outside = sheet.shells().next().unwrap().id();
        let faces: Vec<_> = sheet.faces().map(scx_brep::Face::id).collect();
        let mut draft = sheet.edit();
        let region = draft.add_region(true).unwrap();
        let within = draft.add_shell(ShellRecord::new(region)).unwrap();
        for f in faces {
            draft.edit_face(f, |f| f.sides = [outside, within]);
        }
        assert_eq!(draft.shells_enclose(&[within]).as_slice(), [Some(true)]);
        draft.finish(&doc()).unwrap();
    }
}

/// Round a loop that does not lie in a plane, and has no mirror, the frame comes back turned
/// about the path (here a 1 mm square 0.39 mm off itself). The pin spreads that turn evenly
/// over the loop (#18117), so every profile closes: the tubes are still their areas times the
/// loop's length. A twist law that leaves the profile turned is refused.
#[test]
fn a_closed_space_spline_spreads_its_turn() {
    let (path, start) = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 8.0),
        p3(12.0, 10.0, 0.0),
        p3(0.0, 12.0, 8.0),
        p3(-4.0, 5.0, 3.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let length = polyline_length(&path);
    let square = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, _) = sweep(&square, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    near(volume(&b), length, 1e-3, "square tube");
    let (b, _, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    near(volume(&b), PI * 0.25 * length, 1e-3, "round tube");
    // A ring: the bore's tube taken from the outer one's.
    let ring = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 0.5, Sense::Forward)],
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            0.25,
            Sense::Reversed,
        )]],
        doc().resolution(),
    )
    .unwrap();
    let (b, _, _) = sweep(&ring, &start, &path, Shape::PLAIN).unwrap();
    near(
        volume(&b),
        PI * (0.25 - 0.0625) * length,
        1e-3,
        "bored tube",
    );
    let twisted = Shape {
        twist: 0.3,
        ..Shape::PLAIN
    };
    let e = sweep(&square, &start, &path, twisted).unwrap_err();
    assert_eq!(e.name(), "closed_turned", "{e:?}");
}

/// The circle arc from `a` through `m` to `b`.
fn arc_through(a: Point3, m: Point3, b: Point3) -> PathSeg {
    let (u, v) = (a - m, b - m);
    let n = u.cross(v);
    // the circumcentre of the triangle a, m, b
    let c = m + (n.cross(u) * v.dot(v) + v.cross(n) * u.dot(u)) * (0.5 / n.dot(n));
    let (ra, rm, rb) = (a - c, m - c, b - c);
    let axis = ra.cross(rm);
    let unit = axis * (1.0 / axis.dot(axis).sqrt());
    let mut angle = fmath::atan2(ra.cross(rb).dot(unit), ra.dot(rb));
    if angle <= 0.0 {
        angle += 2.0 * PI;
    }
    PathSeg::Arc {
        a,
        centre: c,
        axis,
        angle,
    }
}

/// The pin's #23576 `a_circle_along_tangent_3d_arcs_with_tiny_rounded_bridge_does_not_double_back`
/// (`general_path_sweep.rs`): a pipe of radius 3 along tangent 3D arcs of bend radius 50 in
/// tilted planes, with a straight bridge 0.0009 long whose endpoints, rounded to 6 decimals,
/// tilt its chord by about 7e-4 radians off its neighbours' tangents. The pin's answer is a
/// valid closed solid of volume `pi r^2 L` (to 1e-3; here to 1e-6). scx sweeps the bridge
/// along the arriving arc's tangent and reads the rounded joints smooth for the profile
/// (`scx_make::sweep_path`), so the walls are exact: a clean solid.
#[test]
fn a_circle_along_tangent_3d_arcs_with_a_tiny_rounded_bridge_is_a_tube() {
    let round6 = |v: Point3| {
        p3(
            (v.x * 1e6).round() / 1e6,
            (v.y * 1e6).round() / 1e6,
            (v.z * 1e6).round() / 1e6,
        )
    };
    let (bend_r, pipe_r) = (50.0_f64, 3.0_f64);
    let (ang1, ang2, ang3) = (53f64.to_radians(), 60f64.to_radians(), 45f64.to_radians());
    let (lead, bridge_len) = (20.0_f64, 0.0009_f64);
    let p0 = Point3::ORIGIN;
    let p1_start = p3(lead, 0.0, 0.0);
    let c1 = p3(lead, bend_r, 0.0);
    let on1 = |a: f64| c1 + Vec3::new(bend_r * fmath::sin(a), -bend_r * fmath::cos(a), 0.0);
    let (p1_mid, p1_end) = (on1(ang1 * 0.5), on1(ang1));
    let t1 = Vec3::new(fmath::cos(ang1), fmath::sin(ang1), 0.0);
    let p2_start = p1_end + t1 * bridge_len;
    let n2 = Vec3::Z;
    let on2 =
        |a: f64| p2_start + t1 * (bend_r * fmath::sin(a)) + n2 * (bend_r * (1.0 - fmath::cos(a)));
    let (p2_mid, p2_end) = (on2(ang2 * 0.5), on2(ang2));
    let t2 = t1 * fmath::cos(ang2) + n2 * fmath::sin(ang2);
    let n3 = Vec3::new(-fmath::sin(ang1), fmath::cos(ang1), 0.0);
    let on3 =
        |a: f64| p2_end + t2 * (bend_r * fmath::sin(a)) + n3 * (bend_r * (1.0 - fmath::cos(a)));
    let (p3_mid, p3_end) = (on3(ang3 * 0.5), on3(ang3));
    let t3 = t2 * fmath::cos(ang3) + n3 * fmath::sin(ang3);
    let p_out = p3_end + t3 * lead;
    let (a1, m1, b1) = (round6(p1_start), round6(p1_mid), round6(p1_end));
    let (a2, m2, b2) = (round6(p2_start), round6(p2_mid), round6(p2_end));
    let (m3, b3) = (round6(p3_mid), round6(p3_end));
    let line = |a: Point3, b: Point3| PathSeg::Line { a, b };
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            line(p0, a1),
            arc_through(a1, m1, b1),
            line(b1, a2),
            arc_through(a2, m2, b2),
            arc_through(b2, m3, b3),
            line(b3, round6(p_out)),
        ])],
    };
    let length = 2.0 * lead + bridge_len + bend_r * (ang1 + ang2 + ang3);
    let got = sweep(&circle(pipe_r), &plane(p0, Vec3::X), &path, Shape::PLAIN);
    let (body, basis, _) = got.unwrap();
    assert_eq!(basis, None, "lines and arcs: the exact sweep");
    near(volume(&body), PI * pipe_r * pipe_r * length, 1e-6, "volume");
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(&body, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The body is one solid with no finding at all (`Scope::Full`, nothing undecided).
/// PF5640's sweep: a whole circle seamed off angle 0 (PF1043) sweeps as the circle seamed at
/// angle 0, along a straight span and round a closed loop in a plane and in space (the same
/// point set, so the same volume; the closing test reads the circle's seam where its vertex
/// is), each body Full-clean along the line.
#[test]
fn a_seamed_circle_sweeps_as_the_plain_one() {
    let seamed = |deg: f64| {
        let seam = scx_num::vector2d::UnitVec2::from_angle(deg.to_radians()).unwrap();
        let c = Segment::circle_from(Point2::new(0.0, 0.0), 0.5, seam, Sense::Forward);
        Region::new(vec![c], Vec::new(), doc().resolution()).unwrap()
    };
    let line = PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 5.0)]);
    let upright = plane(Point3::ORIGIN, Vec3::Z);
    let flat = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
        p3(0.0, 10.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let space = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 8.0),
        p3(12.0, 10.0, 0.0),
        p3(0.0, 12.0, 8.0),
        p3(-4.0, 5.0, 3.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let cases = [
        ("line", &line, &upright),
        ("flat ring", &flat.0, &flat.1),
        ("space ring", &space.0, &space.1),
    ];
    for (what, path, start) in cases {
        let (b0, _, _) = sweep(&seamed(0.0), start, path, Shape::PLAIN).unwrap();
        let v0 = volume(&b0);
        for deg in [45.0, 90.0, 180.0, 270.0] {
            let (b, _, _) = sweep(&seamed(deg), start, path, Shape::PLAIN)
                .unwrap_or_else(|e| panic!("{what}, seam {deg}: {e:?}"));
            near(volume(&b), v0, 1e-6, what);
            if what == "line" {
                full(&b, what);
                near(volume(&b), PI * 0.25 * 5.0, 1e-9, what);
            }
        }
    }
}

fn full(body: &Brep, what: &str) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{what}: {:?} {:?}",
        report.list,
        report.undecided
    );
    assert_eq!(report.class, scx_check::Class::Solid, "{what}");
}

/// The body is one valid solid.
fn solid(body: &Brep) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(body, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// A free-form span, then a line at a right angle to it: two runs meeting on a mitre. A
/// profile whose centroid is on the path sweeps `area * length` through a mitre (what the
/// outer side gains the inner side loses), so the volumes are those of the straightened path.
#[test]
fn a_corner_between_free_form_runs_is_mitred() {
    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 3.0),
        p3(2.0, 0.0, 6.0),
        p3(4.0, 0.0, 9.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(4.0, 0.0, 9.0), p3(4.0, 5.0, 9.0)]),
        ],
    };
    let l = polyline_length(&path);
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let (body, basis, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(volume(&body), PI * 0.25 * l, 1e-6, "circle");
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (body, _, _) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), l, 1e-6, "square");
    // A hollow profile: the hole's tube stitched to the caps as the outer one's.
    let hollow = Region::new(
        square(0.5),
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            0.25,
            Sense::Reversed,
        )]],
        doc().resolution(),
    )
    .unwrap();
    let (body, _, _) = sweep(&hollow, &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), (1.0 - PI * 0.0625) * l, 1e-3, "hollow");
}

/// A closed loop in a plane with a free-form side and corners: a 10 by 10 square started
/// halfway along a side, its last side a straight span. Each corner is a mitre; the loop
/// closes on its smooth start.
#[test]
fn a_closed_path_with_corners_mitres_each() {
    let side = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(3.0, 0.0, 0.0),
        p3(5.0, 0.0, 0.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![
                p3(5.0, 0.0, 0.0),
                p3(10.0, 0.0, 0.0),
                p3(10.0, 0.0, 10.0),
                p3(0.0, 0.0, 10.0),
                p3(0.0, 0.0, 0.0),
            ]),
            PathPiece::Segs(vec![PathSeg::Bezier(side)]),
        ],
    };
    let start = plane(p3(5.0, 0.0, 0.0), Vec3::X);
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (body, _, _) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), 40.0, 1e-6, "square");
    let (body, _, _) = sweep(&circle(0.5), &start, &path, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), PI * 0.25 * 40.0, 1e-3, "circle");
}

/// An end scale through a corner: the open ends capped at their own scales.
#[test]
fn a_corner_with_an_end_scale_caps_each_end_at_its_scale() {
    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 2.0),
        p3(0.0, 0.0, 3.0),
        p3(0.0, 0.0, 5.0),
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(0.0, 0.0, 5.0), p3(5.0, 0.0, 5.0)]),
        ],
    };
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let grown = Shape {
        end_scale: 1.5,
        ..Shape::PLAIN
    };
    let (body, _, _) = sweep(&sq, &start, &path, grown).unwrap();
    solid(&body);
    // the area grows as (1 + u / 2)^2 over the length 10
    let want = 10.0 * (1.5 * 1.5 * 1.5 - 1.0) / (3.0 * 0.5);
    near(volume(&body), want, 1e-2, "scaled");
}

/// A closed path that closes on a corner: up a line, then a span over and back to its start,
/// arriving square to the line. The closing mitre is the first run's start and the last's
/// end.
#[test]
fn a_closed_path_closing_on_a_corner_mitres_there() {
    let back = SpaceBezier::cubic([
        p3(0.0, 0.0, 10.0),
        p3(0.0, 0.0, 20.0),
        p3(12.0, 0.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ])
    .unwrap();
    let looped = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 10.0)]),
            PathPiece::Segs(vec![PathSeg::Bezier(back)]),
        ],
    };
    let l = polyline_length(&looped);
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let (body, basis, _) = sweep(&circle(0.5), &start, &looped, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(volume(&body), PI * 0.25 * l, 1e-6, "circle");
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (body, _, _) = sweep(&sq, &start, &looped, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), l, 1e-6, "square");
    // A twist law does not come back onto the start across the closing mitre.
    let twisted = Shape {
        twist: 0.3,
        ..Shape::PLAIN
    };
    let e = sweep(&sq, &start, &looped, twisted).unwrap_err();
    assert_eq!(e.name(), "closed_turned", "{e:?}");
    // A square loop started at a corner, its last side a straight span.
    let side = SpaceBezier::cubic([
        p3(0.0, 0.0, 10.0),
        p3(0.0, 0.0, 7.0),
        p3(0.0, 0.0, 3.0),
        p3(0.0, 0.0, 0.0),
    ])
    .unwrap();
    let square_loop = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![
                p3(0.0, 0.0, 0.0),
                p3(10.0, 0.0, 0.0),
                p3(10.0, 0.0, 10.0),
                p3(0.0, 0.0, 10.0),
            ]),
            PathPiece::Segs(vec![PathSeg::Bezier(side)]),
        ],
    };
    let at_corner = plane(Point3::ORIGIN, Vec3::X);
    let (body, _, _) = sweep(&sq, &at_corner, &square_loop, Shape::PLAIN).unwrap();
    solid(&body);
    near(volume(&body), 40.0, 1e-6, "square loop");
}

/// The pin's regression `closed_sweep_torus_cut` (#2005, its `closing_offset`): an 8 mm square
/// centred on a circle of radius 30, twisted round it by a quarter turn and by a half turn,
/// lands each side on another and closes. The sections are square to the path with their
/// centroid on it, so the volume is the area times the path's length, 64 x 60 pi, whatever
/// the twist (Pappus). A twist that leaves the square on no side of itself (0.3) and a
/// circle twisted by a quarter turn (its seam off itself) stay refused, as the pin's
/// `closing_offset` refuses them.
#[test]
fn a_twist_that_lands_the_profile_on_itself_shifted_closes() {
    let round = PointPath {
        pieces: vec![PathPiece::Segs(vec![PathSeg::Arc {
            a: p3(30.0, 0.0, 0.0),
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            angle: 2.0 * PI,
        }])],
    };
    let start = plane(p3(30.0, 0.0, 0.0), Vec3::Y);
    let sq = Region::new(square(4.0), Vec::new(), doc().resolution()).unwrap();
    let want = 64.0 * 60.0 * PI;
    for twist in [PI / 2.0, PI, -PI / 2.0] {
        let shape = Shape {
            twist,
            ..Shape::PLAIN
        };
        let (body, basis, _) =
            sweep(&sq, &start, &round, shape).unwrap_or_else(|e| panic!("twist {twist}: {e:?}"));
        assert_eq!(basis, SAMPLED);
        solid(&body);
        near(volume(&body), want, 1e-6, &format!("twist {twist}"));
    }
    for (region, twist) in [(&sq, 0.3), (&circle(4.0), PI / 2.0)] {
        let shape = Shape {
            twist,
            ..Shape::PLAIN
        };
        let e = sweep(region, &start, &round, shape).unwrap_err();
        assert_eq!(e.name(), "closed_turned", "twist {twist}: {e:?}");
    }
}

/// The issue's path (#1450): 10 along x, then a quarter circle of radius 10 about
/// (10, 10, 0) turning to +y, ending at (20, 10, 0); its length is 10 + 5 pi.
fn line_then_quarter() -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(vec![
            PathSeg::Line {
                a: Point3::ORIGIN,
                b: p3(10.0, 0.0, 0.0),
            },
            PathSeg::Arc {
                a: p3(10.0, 0.0, 0.0),
                centre: p3(10.0, 10.0, 0.0),
                axis: Vec3::Z,
                angle: PI / 2.0,
            },
        ])],
    }
}

/// A disc of radius 1 centred on the path's start (the origin), drawn in a plane square to
/// +x whose own origin is `origin`, off the path: the sketch profile of #1450.
fn disc_off_origin(origin: Point3) -> (Region, Frame) {
    let plane = Frame::new(origin, Vec3::X, Vec3::Y).unwrap();
    let d = Point3::ORIGIN - plane.origin();
    let centre = Point2::new(d.dot(plane.x().as_vec()), d.dot(plane.y().as_vec()));
    let region = Region::new(
        vec![Segment::circle(centre, 1.0, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    (region, plane)
}

fn swept(region: &Region, plane: &Frame, path: &PointPath) -> (Brep, PathSwept) {
    run(|cx| {
        sweep_point_path(
            region,
            plane,
            path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .map(|m| (m.body, m.faces))
        .unwrap()
    })
}

fn close_to(got: Point3, want: Point3, tol: f64, what: &str) {
    assert!(
        got.distance(want) <= tol,
        "{what}: got {got:?}, want {want:?}"
    );
}

/// A profile whose plane holds the path's start but whose plane origin lies elsewhere keeps
/// its place (the pin's `profile_at_path_start`, #1450): the tube is centred on the path,
/// pi (10 + 5 pi) by Pappus, exact along lines and arcs. The placements carry the profile
/// as given: none at the start, a quarter turn about the arc's axis onto (20, 10, 0) at
/// the end, half way along the path's length on the arc.
#[test]
fn a_profile_off_its_plane_origin_keeps_its_place() {
    let (region, plane) = disc_off_origin(p3(0.0, 3.0, 0.0));
    let (b, s) = swept(&region, &plane, &line_then_quarter());
    assert_eq!((s.basis, s.stations), (None, 0));
    let tube = PI * (10.0 + 5.0 * PI);
    near(volume(&b), tube, 1e-9, "tube round the path");
    let [first, middle, last] = s.placed;
    for q in [Point3::ORIGIN, p3(0.0, 1.0, 0.0), p3(0.0, 3.0, 2.0)] {
        close_to(first.place(q), q, 1e-12, "start");
    }
    close_to(last.place(Point3::ORIGIN), p3(20.0, 10.0, 0.0), 1e-9, "end");
    close_to(
        last.place(p3(0.0, 1.0, 0.0)),
        p3(19.0, 10.0, 0.0),
        1e-9,
        "end rim",
    );
    close_to(
        last.place(p3(0.0, 0.0, 1.0)),
        p3(20.0, 10.0, 1.0),
        1e-9,
        "end up",
    );
    assert!((s.middle - 0.5).abs() < 1e-15);
    // half of 10 + 5 pi is 5 + 2.5 pi: 2.5 pi - 5 along the arc of radius 10
    let (sin, cos) = fmath::sin_cos((2.5 * PI - 5.0) / 10.0);
    let mid = p3(10.0 + 10.0 * sin, 10.0 - 10.0 * cos, 0.0);
    close_to(middle.place(Point3::ORIGIN), mid, 1e-9, "middle");
}

/// The same along a free-form span: a straight cubic of length 10 along x, the disc off its
/// plane's origin swept centred on it (pi 10, the loft's fit), its last placement the path's
/// end.
#[test]
fn a_free_form_sweep_reports_its_placements() {
    let (region, plane) = disc_off_origin(p3(0.0, -2.0, 1.0));
    let span = SpaceBezier::cubic([
        Point3::ORIGIN,
        p3(10.0 / 3.0, 0.0, 0.0),
        p3(20.0 / 3.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
    ])
    .unwrap();
    let (b, s) = swept(&region, &plane, &segs(vec![span]));
    assert_eq!(s.basis, SAMPLED);
    near(volume(&b), PI * 10.0, 1e-6, "cylinder");
    let [first, middle, last] = s.placed;
    close_to(
        first.place(p3(0.0, 1.0, 0.0)),
        p3(0.0, 1.0, 0.0),
        1e-12,
        "start",
    );
    close_to(
        last.place(p3(0.0, 1.0, 0.0)),
        p3(10.0, 1.0, 0.0),
        1e-9,
        "end",
    );
    close_to(
        middle.place(Point3::ORIGIN),
        p3(10.0 * s.middle, 0.0, 0.0),
        1e-9,
        "middle",
    );
    assert!((s.middle - 0.5).abs() <= 0.5 / 16.0, "middle {}", s.middle);
}

/// A path of lines and arcs that starts off the profile's plane carries the profile back to
/// its start, as SolidCraft does (12-06 ruling; the pin carried it on from where it lies,
/// PF1046): the unit disc square to the line 1 along it sweeps the whole path, 10 along the
/// line (`10 pi`), then a quarter about the arc's axis 10 from its centroid
/// (`pi / 2 * pi * 10`).
#[test]
fn a_path_starting_off_the_profile_plane_carries_the_profile_back_to_its_start() {
    let (region, plane) = disc_off_origin(p3(1.0, 3.0, 0.0));
    let (body, faces) = swept(&region, &plane, &line_then_quarter());
    assert_eq!((faces.basis, faces.stations), (None, 0));
    solid(&body);
    near(volume(&body), 10.0 * PI + 5.0 * PI * PI, 1e-9, "carried");
    // it covers the path exactly: its start cap on the plane x = 0 at the path's start, its
    // end cap on y = 10 at the path's end (PF1046's carry started at x = 1 and ended on y = 11)
    let (lo_x, hi_y) = body
        .vertices()
        .map(scx_brep::Vertex::point)
        .fold((f64::MAX, f64::MIN), |(a, b), q| (a.min(q.x), b.max(q.y)));
    assert!(
        lo_x.abs() <= 1e-9 && (hi_y - 10.0).abs() <= 1e-9,
        "x from {lo_x}, y to {hi_y}"
    );
}

/// Shape laws through a corner of lines (PF1275, SolidCraft's `cornered_controlled`): the
/// exact sweep has no walls for them, so the runs are skinned and mitred as a free-form
/// path's are. A square (area 1) up 10 and across 10, twisted a quarter turn: every section
/// is the square, its centroid on the path, so the volume is `20` through the mitre. An
/// upright one (to `(1, 1, 0)`) turns with the corner by 45 degrees off its law and back
/// along the run after it: the same volume.
#[test]
fn shape_laws_through_a_corner_of_lines_are_skinned() {
    let path = PointPath::polyline(vec![
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 10.0),
        p3(10.0, 0.0, 10.0),
    ]);
    let start = plane(Point3::ORIGIN, Vec3::Z);
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let twisted = Shape {
        twist: PI / 2.0,
        ..Shape::PLAIN
    };
    let (body, basis, _) = sweep(&sq, &start, &path, twisted).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(volume(&body), 20.0, 1e-6, "twisted");
    let upright = Shape {
        orientation: Orientation::Direction {
            along: Vec3::new(1.0, 1.0, 0.0).normalized().unwrap(),
            least_sine: 1e-3,
        },
        ..Shape::PLAIN
    };
    let (body, basis, _) = sweep(&sq, &start, &path, upright).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    // the skin through the stations turning back is within 3.3e-6 of the truth here (the
    // straight twisted runs within 1e-6): sampled, owing PathSkin
    near(volume(&body), 20.0, 1e-5, "upright");
    // the plain sweep along the same corner is still the exact one
    let (_, basis, stations) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!((basis, stations), (None, 0));
}

/// Shape laws round a closed path of arcs (PF1275): a square (area 4) kept upright to
/// `(0, 1, 1)` round a circle of radius 10 in `z = 0`, its centroid on the path, has
/// Pappus's volume `4 * 20 pi`; an end scale never lands the last section on the first.
#[test]
fn shape_laws_round_a_closed_path_of_arcs_are_skinned() {
    let a = p3(10.0, 0.0, 0.0);
    let ring = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            arc_through(a, p3(0.0, 10.0, 0.0), p3(-10.0, 0.0, 0.0)),
            arc_through(p3(-10.0, 0.0, 0.0), p3(0.0, -10.0, 0.0), a),
        ])],
    };
    let start = plane(a, Vec3::Y);
    let sq = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let upright = Shape {
        orientation: Orientation::Direction {
            along: Vec3::new(0.0, 1.0, 1.0).normalized().unwrap(),
            least_sine: 1e-3,
        },
        ..Shape::PLAIN
    };
    let (body, basis, _) = sweep(&sq, &start, &ring, upright).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(volume(&body), 80.0 * PI, 1e-6, "ring");
    let grown = Shape {
        end_scale: 1.5,
        ..upright
    };
    let e = sweep(&sq, &start, &ring, grown).unwrap_err();
    assert_eq!(e.name(), "closed_turned", "{e:?}");
}

/// The line `-h..h` along the frame's `x`: an open chain.
fn strip(h: f64) -> Polycurve {
    Polycurve::new(
        vec![Segment::line(Point2::new(-h, 0.0), Point2::new(h, 0.0))],
        doc().resolution(),
    )
    .unwrap()
}

/// `sweep_point_path_open` of `chain` by the plain frame: the body, its basis, and the
/// sheet's area. The check finds nothing wrong and reads one sheet.
fn sheet_of(chain: &Polycurve, plane: &Frame, path: &PointPath) -> (Brep, Option<Basis>, f64) {
    sheet_by(chain, plane, path, &PathFrame::Shaped(Shape::PLAIN))
}

/// [`sheet_of`] by `frame`.
fn sheet_by(
    chain: &Polycurve,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
) -> (Brep, Option<Basis>, f64) {
    let (body, basis) = run(|cx| {
        sweep_point_path_open(chain, plane, path, frame, cx, &mut Budget::unlimited())
            .map(|m| (m.body, m.faces.basis))
    })
    .unwrap();
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(&body, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Sheet);
    let area = scx_mass::area(
        &body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (body, basis, area)
}

/// KC-18 item 3 (SolidCraft's `sweep_sheet_point_path_with`): a chain swept along a free-form
/// path is its walls alone, one sheet, skinned through the stations as a region's tube is
/// (Sampled, `Owed::PathSkin`). A line 2 long centred on the path sweeps a band of twice the
/// path's length: along a straight span (one face), through the mitre between a free-form run
/// and a line (what the outer side gains the inner side loses; the two runs stitched on their
/// shared mitre into one sheet), and round a closed planar spline (one face closing on itself,
/// as the application's `sweep_sheet_along_a_closed_spline_is_one_closed_wall`). Along lines
/// and arcs it is `scx_make::sweep_open`'s exact walls.
#[test]
fn a_chain_along_a_free_form_path_is_one_sheet() {
    let straight = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 1.0),
            p3(0.0, 0.0, 7.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let up = plane(Point3::ORIGIN, Vec3::Z);
    let (body, basis, area) = sheet_of(&strip(1.0), &up, &straight);
    assert_eq!(basis, SAMPLED);
    assert_eq!(body.faces().count(), 1);
    near(area, 20.0, 1e-9, "straight band");

    let span = SpaceBezier::cubic([
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 3.0),
        p3(2.0, 0.0, 6.0),
        p3(4.0, 0.0, 9.0),
    ])
    .unwrap();
    let cornered = PointPath {
        pieces: vec![
            PathPiece::Segs(vec![PathSeg::Bezier(span)]),
            PathPiece::Polyline(vec![p3(4.0, 0.0, 9.0), p3(4.0, 5.0, 9.0)]),
        ],
    };
    let l = polyline_length(&cornered);
    let (body, basis, area) = sheet_of(&strip(1.0), &up, &cornered);
    assert_eq!(basis, SAMPLED);
    assert_eq!(body.faces().count(), 2, "a wall along each run");
    near(area, 2.0 * l, 1e-6, "mitred band");
    // The Bezier is 9.989983 long (quadrature), so the truth is 2 x (9.989983 + 5).
    near(area, 29.979966, 1e-5, "mitred band against the closed form");

    let (ring_path, start) = ring(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
        p3(0.0, 10.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]);
    let length = polyline_length(&ring_path);
    let (body, _, area) = sheet_of(&strip(0.5), &start, &ring_path);
    assert_eq!(body.faces().count(), 1, "one wall round the ring");
    near(area, length, 1e-3, "ring band");

    let exact = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 5.0),
            p3(0.0, 5.0, 5.0),
        ])],
    };
    let (_, basis, area) = sheet_of(&strip(1.0), &up, &exact);
    assert_eq!(basis, None);
    near(area, 20.0, 1e-12, "exact mitred band");
}

/// PF3058: a chain of lines in a plane that holds the path's start tangent, on the line where
/// that plane meets the plane square to the path, is the same points drawn square
/// (`scx_make::square_chain`, as the exact sweep takes it, kc-make8): along a free-form path
/// it sweeps the sheet the square drawing sweeps (main refused it `Refusal::Placement`, the
/// plane holding the tangent). Along a straight span and up a bent one, the two drawings give
/// the same band.
#[test]
fn a_line_in_a_plane_holding_the_path_s_tangent_sweeps_as_drawn_square() {
    let straight = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 1.0),
            p3(0.0, 0.0, 7.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let bent = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 3.0),
            p3(0.0, 2.0, 6.0),
            p3(0.0, 4.0, 9.0),
        ])
        .unwrap(),
    ]);
    let square = plane(Point3::ORIGIN, Vec3::Z);
    // the plane through x and the start's tangent z: the line along x lies where it meets
    // the square plane
    let holding = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    for (path, what) in [(&straight, "straight"), (&bent, "bent")] {
        let (drawn, basis, area) = sheet_of(&strip(1.0), &holding, path);
        let (_, _, want) = sheet_of(&strip(1.0), &square, path);
        assert_eq!(basis, SAMPLED, "{what}");
        assert_eq!(drawn.faces().count(), 1, "{what}");
        near(area, want, 1e-12, what);
    }
}

/// KC-18 item 4: a chain by shape laws along one smooth run, as SolidCraft's
/// `sweep_sheet_with` takes a `SweepControl`: a line 2 long scaled to 2 at the end of a path
/// 10 long sweeps a trapezoid of area 30, along a straight span on the skin (Sampled) and up a
/// polyline on `scx_make::sweep_open`'s procedural walls (exact). Twisted through a corner it
/// is refused `OpenFrameAtCorner`, as the application refuses it.
#[test]
fn a_chain_by_laws_runs_along_one_smooth_run() {
    let scaled = PathFrame::Shaped(Shape {
        end_scale: 2.0,
        ..Shape::PLAIN
    });
    let up = plane(Point3::ORIGIN, Vec3::Z);
    let straight = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 1.0),
            p3(0.0, 0.0, 7.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let (_, basis, area) = sheet_by(&strip(1.0), &up, &straight, &scaled);
    assert_eq!(basis, SAMPLED);
    near(area, 30.0, 1e-6, "scaled along a span");
    let polyline = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 4.0),
            p3(0.0, 0.0, 10.0),
        ])],
    };
    let (_, basis, area) = sheet_by(&strip(1.0), &up, &polyline, &scaled);
    assert_eq!(basis, None);
    near(area, 30.0, 1e-9, "scaled up a polyline");

    let bent = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0),
            p3(0.0, 10.0, 10.0),
        ])],
    };
    let twisted = PathFrame::Shaped(Shape {
        twist: 1.0,
        ..Shape::PLAIN
    });
    let e = run(|cx| {
        sweep_point_path_open(
            &strip(1.0),
            &up,
            &bent,
            &twisted,
            cx,
            &mut Budget::unlimited(),
        )
        .map(|_| ())
    })
    .unwrap_err();
    assert_eq!(
        e,
        PathSweepCause::Make(MakeError::Unsupported(Unsupported::OpenFrameAtCorner))
    );
}

/// The parabola `y = x^2 / 20` from `x = -20` to `20` (a quadratic span), in the `z = 0`
/// plane: its least radius of curvature is 10, at its vertex, and its length is
/// `20 sqrt 5 + 10 asinh 2`.
fn parabola() -> (PointPath, Frame, f64) {
    let span = SpaceBezier::weighted(&[
        (p3(-20.0, 20.0, 0.0), 1.0),
        (p3(0.0, -20.0, 0.0), 1.0),
        (p3(20.0, 20.0, 0.0), 1.0),
    ])
    .unwrap();
    // asinh 2 = ln(2 + sqrt 5)
    let length = 20.0 * 5.0_f64.sqrt() + 10.0 * fmath::ln(2.0 + 5.0_f64.sqrt());
    (
        segs(vec![span]),
        plane(p3(-20.0, 20.0, 0.0), Vec3::new(1.0, -2.0, 0.0)),
        length,
    )
}

/// A free-form span bending tighter than the profile reaches (PF1091): the walls fold at
/// the vertex, so it is refused up front by the span's certified greatest curvature
/// (`TightArc`, its radius the least radius of curvature met), as an arc is. Before, a
/// profile of 12 built a body whose check reported `Folds` and whose mass integration failed;
/// one of 10.5 built one the check passed, its inner wall folded in a small swallowtail at
/// the vertex (its signed volume still Pappus's). A profile short of the vertex's radius of
/// curvature builds, its volume Pappus's.
#[test]
fn a_span_bending_tighter_than_the_profile_reaches_is_refused() {
    let (path, start, length) = parabola();
    for r in [12.0, 10.5] {
        let e = sweep(&circle(r), &start, &path, Shape::PLAIN).unwrap_err();
        let PathSweepCause::Make(MakeError::Refused(Refusal::TightArc {
            piece,
            radius,
            reach,
        })) = e
        else {
            panic!("{r}: {e:?}");
        };
        assert_eq!((piece, reach), (0, r));
        near(radius, 10.0, 1e-6, "least radius of curvature");
    }
    // 5% short of the vertex's radius of curvature: a tube.
    let (body, basis, _) = sweep(&circle(9.5), &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&body);
    near(
        volume(&body),
        PI * 9.5 * 9.5 * length,
        1e-6,
        "near the limit",
    );
}

/// PF1804 (SolidCraft's `a_controlled_sweep_takes_a_profile_drawn_part_way_along_its_path_as_its_start`):
/// by shape laws (a twist and an end scale, along a line and an arc; the end scale round a
/// square corner), a triangle drawn half way up the first line is carried back unchanged to
/// the path's start and is the start section: the same body as the triangle drawn at the
/// start. Its plane's origin lies off the path, as SolidCraft draws it.
#[test]
fn a_profile_by_laws_drawn_part_way_along_its_path_is_its_start_section() {
    // the plane at `(0, y, 0)` facing up the path; its `y` axis is `-z`
    let at = |y: f64| Frame::new(p3(0.0, y, 0.0), Vec3::Y, Vec3::X).unwrap();
    let corners = [(-22.0, 0.0), (-18.0, 0.0), (-22.0, -4.0)];
    let tri = Region::new(
        (0..3)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 3]);
                Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
            })
            .collect(),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let line = PathSeg::Line {
        a: p3(-20.0, -15.0, 0.0),
        b: p3(-20.0, 15.0, 0.0),
    };
    let smooth = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            line,
            PathSeg::Arc {
                a: p3(-20.0, 15.0, 0.0),
                centre: p3(-15.0, 15.0, 0.0),
                axis: -Vec3::Z,
                angle: PI / 2.0,
            },
        ])],
    };
    let cornered = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            line,
            PathSeg::Line {
                a: p3(-20.0, 15.0, 0.0),
                b: p3(10.0, 15.0, 0.0),
            },
        ])],
    };
    let twisted = Shape {
        twist: PI / 3.0,
        ..Shape::PLAIN
    };
    let scaled = Shape {
        end_scale: 1.5,
        ..Shape::PLAIN
    };
    let moments = |b: &Brep| {
        let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
        let m = mass(
            b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        (m.volume, m.first)
    };
    for (what, path, shape) in [
        ("twisted", &smooth, twisted),
        ("scaled", &smooth, scaled),
        ("scaled round a corner", &cornered, scaled),
    ] {
        let (want, _, _) = sweep(&tri, &at(-15.0), path, shape).unwrap();
        let (got, _, _) =
            sweep(&tri, &at(0.0), path, shape).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        solid(&got);
        let ((v, f), (w, g)) = (moments(&got), moments(&want));
        near(v, w, 1e-9, what);
        assert!(
            (f - g).length() <= 1e-9 * g.length(),
            "{what}: {f:?} vs {g:?}"
        );
    }
}

/// A region translated round corners along lines and arcs is the exact sweep (PF1973,
/// `scx_make`'s `along::build_runs`, the pin's translate `sweep_placed`), not the skin: run by
/// run on the procedural walls, each run starting on the run before's end. Every section is the
/// profile, so the volume is its area times the rise along the profile's normal (Cavalieri):
/// a square along an L, a square with a square hole along a path of two corners, and a square
/// along a line then onto a quarter arc at a corner. Each is one valid solid, exact (no
/// stations, no Sampled basis), within 1e-9. The skin took them before, Sampled.
#[test]
fn a_region_translated_round_corners_is_the_exact_sweep() {
    use core::f64::consts::FRAC_PI_2;
    let parallel = Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    };
    let square_hole: Vec<Segment> = square(0.5)
        .into_iter()
        .rev()
        .map(|s| s.reversed())
        .collect();
    let holed = Region::new(square(1.5), vec![square_hole], doc().resolution()).unwrap();
    let plain = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let line_arc = PointPath {
        pieces: vec![PathPiece::Exact(vec![
            scx_make::Piece::Line {
                from: p3(0.0, 0.0, 0.0),
                to: p3(0.0, 0.0, 6.0),
            },
            scx_make::Piece::Arc {
                centre: p3(3.0, 0.0, 9.0),
                axis: Vec3::Y.normalized().unwrap(),
                start: p3(0.0, 0.0, 6.0),
                angle: FRAC_PI_2,
            },
        ])],
    };
    for (what, region, path, want) in [
        (
            "square along an L",
            &plain,
            PointPath::polyline(vec![
                p3(0.0, 0.0, 0.0),
                p3(0.0, 0.0, 6.0),
                p3(3.0, 0.0, 12.0),
            ]),
            4.0 * 12.0,
        ),
        (
            "square with a hole, two corners",
            &holed,
            PointPath::polyline(vec![
                p3(0.0, 0.0, 0.0),
                p3(2.0, 0.0, 5.0),
                p3(2.0, 3.0, 9.0),
                p3(0.0, 3.0, 10.0),
            ]),
            (9.0 - 1.0) * 10.0,
        ),
        (
            "square along a line onto an arc",
            &plain,
            line_arc,
            4.0 * 12.0,
        ),
    ] {
        let (body, basis, stations) = sweep(region, &Frame::WORLD, &path, parallel).unwrap();
        assert_eq!((basis, stations), (None, 0), "{what}: the exact sweep");
        near(volume(&body), want, 1e-9, what);
        solid(&body);
    }
}

/// The cubic Beziers of the centripetal Catmull-Rom spline through `fit`, its ends mirrored
/// (`P(-1) = 2 P(0) - P(1)`), computed apart from `scx_paths::catmull_rom` (the pin test's
/// `catmull_rom_beziers`): between `P1` and `P2` the points `P1`, `P1 + m1 h / 3`,
/// `P2 - m2 h / 3`, `P2`, with knots `t(i+1) = t(i) + |P(i+1) - P(i)|^(1/2)`.
fn catmull_rom_oracle(fit: &[Point3]) -> Vec<[Point3; 4]> {
    let n = fit.len();
    let at = |i: isize| -> Point3 {
        if i < 0 {
            fit[0] + (fit[0] - fit[1])
        } else if (i as usize) < n {
            fit[i as usize]
        } else {
            fit[n - 1] + (fit[n - 1] - fit[n - 2])
        }
    };
    let step = |a: Point3, b: Point3| a.distance(b).sqrt();
    (0..n - 1)
        .map(|k| {
            let k = k as isize;
            let (p0, p1, p2, p3) = (at(k - 1), at(k), at(k + 1), at(k + 2));
            let (a, h, c) = (step(p0, p1), step(p1, p2), step(p2, p3));
            let m1 = (p1 - p0) * (1.0 / a) - (p2 - p0) * (1.0 / (a + h)) + (p2 - p1) * (1.0 / h);
            let m2 = (p2 - p1) * (1.0 / h) - (p3 - p1) * (1.0 / (h + c)) + (p3 - p2) * (1.0 / c);
            [p1, p1 + m1 * (h / 3.0), p2 - m2 * (h / 3.0), p2]
        })
        .collect()
}

/// A cubic Bezier's length by Simpson's rule on its speed over 2000 intervals.
fn bezier_length(b: &[Point3; 4]) -> f64 {
    let speed = |s: f64| {
        let w = [
            3.0 * (1.0 - s) * (1.0 - s),
            6.0 * (1.0 - s) * s,
            3.0 * s * s,
        ];
        let d = (b[1] - b[0]) * w[0] + (b[2] - b[1]) * w[1] + (b[3] - b[2]) * w[2];
        d.length()
    };
    let n = 2000_u32;
    let mut sum = speed(0.0) + speed(1.0);
    for i in 1..n {
        sum += speed(f64::from(i) / f64::from(n)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum / (3.0 * f64::from(n))
}

/// The pin's `a_circle_along_a_spline_with_a_bend_between_its_radius_and_its_control_polygon_builds`
/// (solidcore#27261, SolidCraft#20501): a circle of radius 2 along a 3D drawn spline whose
/// tightest bend (radius 2.624) lies between the circle's radius and its control polygon's
/// corners (2 sqrt 2). The wall's corner rows turn back while the wall does not; scx's check
/// proves the wall unfolded (PF1532) where the pin inserts knots along the profile. Truth:
/// `pi r^2 L`, the sections discs square to the path below its least radius of curvature. The
/// same at a quarter and at four times the size and far from the origin, a radius of 1, and a
/// radius of 3, past the bend, refused.
#[test]
fn a_circle_along_a_spline_with_a_bend_between_its_radius_and_its_control_polygon_builds() {
    const FIT: [[f64; 3]; 10] = [
        [0.0, 0.0, 0.0],
        [0.0, 6.45, 0.0],
        [-4.3408, 10.85, -0.7195],
        [-32.8404, 10.85, -5.4436],
        [-48.625, -5.15, -8.06],
        [-48.625, -139.2158, -8.06],
        [-62.3017, -153.15, -5.3933],
        [-85.7631, -153.15, -0.8188],
        [-89.655, -149.1848, -0.06],
        [-89.655, -145.18, -0.06],
    ];
    let fit_at = |scale: f64, by: f64| -> Vec<Point3> {
        FIT.iter()
            .map(|p| Point3::new(p[0] * scale + by, p[1] * scale + by, p[2] * scale + by))
            .collect()
    };
    let length_of =
        |fit: &[Point3]| -> f64 { catmull_rom_oracle(fit).iter().map(bezier_length).sum() };
    let tube = |radius: f64, scale: f64, by: f64| {
        let fit = fit_at(scale, by);
        let length = length_of(&fit);
        let path = PointPath {
            pieces: vec![PathPiece::Spline {
                fit: fit.clone(),
                reversed: false,
            }],
        };
        let r = radius * scale;
        let start = plane(fit[0], Vec3::new(0.0, 1.0, 0.0));
        (
            sweep(&circle(r), &start, &path, Shape::PLAIN),
            PI * r * r * length,
        )
    };
    // the oracle's length, against the pin test's own figure: L = 254.7384982 (no sweep is
    // needed for it)
    near(
        PI * length_of(&fit_at(1.0, 0.0)),
        PI * 254.738_498_2,
        1e-9,
        "pi L",
    );
    for (radius, scale, by) in [
        (2.0, 1.0, 0.0),
        (2.0, 0.25, 0.0),
        (2.0, 4.0, 0.0),
        (2.0, 1.0, 5000.0),
        (1.0, 1.0, 0.0),
    ] {
        let what = format!("radius {radius} at scale {scale}, moved by {by}");
        let (made, expected) = tube(radius, scale, by);
        let (body, basis, _) = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(basis, SAMPLED, "{what}");
        solid(&body);
        let got = volume(&body);
        eprintln!("{what}: rel {:e}", (got - expected).abs() / expected);
        // perf/accuracy gap, declared: the pin reaches 1e-6 of pi r^2 L; scx's sampled wall is
        // 3.5e-6 off at every scale (test-gaps: sweep-spline-volume).
        near(got, expected, 1e-5, &what);
    }
    let (folded, _) = tube(3.0, 1.0, 0.0);
    let Err(PathSweepCause::Make(MakeError::Refused(Refusal::TightArc { .. }))) = folded else {
        panic!("a radius past the tightest bend: {folded:?}");
    };
}

/// The seam of a coil (a circle of radius 2 about (20, 0, 0) on XZ, one turn of pitch 8 about
/// Z): the screw's path row through (22, 0, 0), a helix of radius 22 held as Bezier spans,
/// as the path of its edge ([`scx_paths::edge_segs`]).
fn coil_seam() -> PointPath {
    let doc = doc();
    let section = Region::new(
        vec![Segment::circle(Point2::new(20.0, 0.0), 2.0, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let xz = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let coil = run(|cx| {
        scx_paths::sweep_helix(
            &section,
            &xz,
            Point3::ORIGIN,
            Vec3::Z,
            &scx_paths::Helix {
                pitch: 8.0,
                turns: 1.0,
                law: &[],
            },
            cx,
        )
        .unwrap()
        .body
    });
    let seam = coil
        .edges()
        .map(|e| scx_paths::edge_segs(&coil, e.id(), doc.resolution()).unwrap())
        .find(|s| {
            s.first().unwrap().start().distance(p3(22.0, 0.0, 0.0)) < 1e-9
                && s.last().unwrap().end().distance(p3(22.0, 0.0, 8.0)) < 1e-9
        })
        .unwrap();
    assert!(seam.iter().all(|s| matches!(s, PathSeg::Bezier(_))));
    PointPath {
        pieces: vec![PathPiece::Segs(seam)],
    }
}

/// PF2693: a plain profile not square to a free-form path where it starts is carried rigidly
/// from where it lies (the pin's curve sweep; `scx_make::sweep` along lines and arcs,
/// PF1046). Along the coil's seam (a helix of radius R = 22, pitch p = 8, held as Bezier
/// spans whose start tangent is 2.9e-5 rad off the helix's), a circle of radius r = 0.5
/// drawn square to the helix (so oblique to the spans by that much), and one drawn on XZ
/// (leaning by g = atan(p / 2 pi R), its normal either way), both build. The volume a plane
/// region sweeps with its centroid on the path, carried rigidly, is its area times the path's
/// length times `|n . t0|` (the normal's part along the start tangent, which the rigid
/// rotation-minimising carry keeps); against the helix itself, pi r^2 L and pi r^2 2 pi R,
/// within the spans' tangent error (1 - cos 2.9e-5 and 2.9e-5 tan g, under 2e-6).
#[test]
fn an_oblique_profile_is_carried_along_a_coil_seam() {
    use core::f64::consts::TAU;
    let (r, big_r, p) = (0.5, 22.0, 8.0);
    let path = coil_seam();
    let segs = path.segs().unwrap();
    let length: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
    let t0 = segs[0].tangents().unwrap().0.normalized().unwrap().as_vec();
    let helix = Vec3::new(0.0, TAU * big_r, p)
        .normalized()
        .unwrap()
        .as_vec();
    // the spans' start tangent is off the helix's: the profile square to it is oblique
    assert!((t0 - helix).length() > 1e-5, "{t0:?}");
    let at = p3(22.0, 0.0, 0.0);
    let area = PI * r * r;
    let square = plane(at, helix);
    let leaning = Frame::new(at, Vec3::Y, Vec3::X).unwrap();
    let back = Frame::new(at, -Vec3::Y, Vec3::X).unwrap();
    for (what, pl, helix_volume) in [
        (
            "square to the helix",
            &square,
            area * TAU * (big_r * big_r + (p / TAU) * (p / TAU)).sqrt(),
        ),
        ("leaning", &leaning, area * TAU * big_r),
        ("leaning, facing back", &back, area * TAU * big_r),
    ] {
        let (body, basis, _) = sweep(&circle(r), pl, &path, Shape::PLAIN).unwrap();
        assert_eq!(
            basis,
            Some(Basis::Sampled {
                owed: Owed::PathSkin
            }),
            "{what}"
        );
        let v = volume(&body);
        let carried = area * length * pl.z().dot(t0).abs();
        // the skin between stations (Sampled): 1.5e-8 leaning
        near(v, carried, 5e-8, what);
        near(v, helix_volume, 2e-6, what);
    }
}

/// PF2693: an oblique profile whose walls would not cross its plane one way is refused as
/// the bend that folds it (`LawFault::Folds`): the coil's radial plane holds the
/// helix's tangent (the spans' to rounding), so the bend carries its points back across it. A plane holding a straight
/// span's tangent is `Refusal::Placement`, as before.
#[test]
fn an_oblique_profile_that_would_fold_is_refused() {
    let path = coil_seam();
    let at = p3(22.0, 0.0, 0.0);
    // the radial plane holds the helix's tangent at the start
    let along = Frame::new(at, Vec3::X, Vec3::Y).unwrap();
    let e = sweep(&circle(0.5), &along, &path, Shape::PLAIN).unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Law(
                scx_make::LawFault::Folds { .. }
            )))
        ),
        "{e:?}"
    );
    // a straight span along Z and a plane holding Z: it sweeps nothing
    let straight = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 1.0),
            p3(0.0, 0.0, 2.0),
            p3(0.0, 0.0, 3.0),
        ])
        .unwrap(),
    ]);
    let flat = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let e = sweep(&circle(0.5), &flat, &straight, Shape::PLAIN).unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Placement { .. }))
        ),
        "{e:?}"
    );
    let leaning = Frame::new(at, Vec3::Y, Vec3::X).unwrap();
    let twisted = Shape {
        twist: 1.0,
        ..Shape::PLAIN
    };
    // PF3565: a twist turns the leaning circle about the start's tangent, through its
    // centre, as the pin's `controlled_stations` does (no longer `Placement`). With the
    // centroid on the path the twist's term integrates to nothing, so the volume is the
    // carried one, `pi r^2 |n . t0| L`, held to the plain sweep's bound above (1.1e-8 by
    // the skin), and the body is Full clean.
    let segs = path.segs().unwrap();
    let length: f64 = segs.iter().map(|s| s.length().unwrap()).sum();
    let t0 = segs[0].tangents().unwrap().0.normalized().unwrap().as_vec();
    let (body, basis, _) = sweep(&circle(0.5), &leaning, &path, twisted).unwrap();
    full(&body, "twisted leaning");
    assert_eq!(
        basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    let carried = PI * 0.25 * length * Vec3::Y.dot(t0).abs();
    near(volume(&body), carried, 5e-8, "twisted leaning");
}

/// PF2805 on the skin route: cs-review-1's back-loop as Bezier spans (up 10, round a half
/// turn of radius 5, down past the start, round and back across `d` behind it). A disc of
/// radius `r < d` square to the path clears itself and is built; turned 60 degrees about the
/// binormal it sticks out behind its start cap into the returning tube (the pin skins it, and
/// Full finds the body crossing itself) and is refused, between the start and the return. A
/// U-turn whose runs lie 8 apart is built leaning 60 degrees.
#[test]
fn an_oblique_profile_that_would_meet_itself_where_the_path_comes_back_is_refused() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    for (r, d) in [(0.5_f64, 0.55_f64), (1.0, 1.1)] {
        let y = -d;
        let back = segs(vec![
            cubic([
                p3(0.0, 0.0, 0.0),
                p3(0.0, 3.0, 0.0),
                p3(0.0, 7.0, 0.0),
                p3(0.0, 10.0, 0.0),
            ]),
            cubic([
                p3(0.0, 10.0, 0.0),
                p3(0.0, 16.0, 0.0),
                p3(10.0, 16.0, 0.0),
                p3(10.0, 10.0, 0.0),
            ]),
            cubic([
                p3(10.0, 10.0, 0.0),
                p3(10.0, 4.0, 0.0),
                p3(10.0, y, 0.0),
                p3(4.0, y, 0.0),
            ]),
            cubic([
                p3(4.0, y, 0.0),
                p3(0.0, y, 0.0),
                p3(-5.0, y, 0.0),
                p3(-10.0, y, 0.0),
            ]),
        ]);
        for theta in [0.0_f64, 60.0] {
            let th = theta.to_radians();
            let plane = Frame::new(
                Point3::ORIGIN,
                Vec3::new(fmath::sin(th), fmath::cos(th), 0.0),
                Vec3::Z,
            )
            .unwrap();
            let got = sweep(&circle(r), &plane, &back, Shape::PLAIN);
            if theta == 0.0 {
                solid(&got.unwrap().0);
                continue;
            }
            let e = got.unwrap_err();
            let PathSweepCause::Make(MakeError::Refused(Refusal::MeetsItself { first, second })) =
                e
            else {
                panic!("r {r}: {e:?}");
            };
            assert!(first < 0.05 && second > 0.75, "r {r}: {first} {second}");
        }
    }
    let u_turn = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(10.0, 0.0, 0.0),
            p3(10.0, 0.0, 0.0),
            p3(20.0, 0.0, 0.0),
        ]),
        cubic([
            p3(20.0, 0.0, 0.0),
            p3(25.4, 0.0, 0.0),
            p3(25.4, 8.0, 0.0),
            p3(20.0, 8.0, 0.0),
        ]),
        cubic([
            p3(20.0, 8.0, 0.0),
            p3(10.0, 8.0, 0.0),
            p3(10.0, 8.0, 0.0),
            p3(0.0, 8.0, 0.0),
        ]),
    ]);
    let th = 60.0_f64.to_radians();
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(fmath::cos(th), fmath::sin(th), 0.0),
        Vec3::Z,
    )
    .unwrap();
    solid(
        &sweep(&circle(1.0), &plane, &u_turn, Shape::PLAIN)
            .unwrap()
            .0,
    );
}

/// PF2805 lets through what keeps clear: a disc carried 350 degrees round a ring of five
/// cubic spans (radius 10) turned 60 degrees off square, its end caps 1.7 apart, under the
/// two reaches (each section crosses the planes of those near it one way, and the ends' planes
/// lie apart); and a thin disc leaning 75 degrees along a space S-curve.
#[test]
fn an_oblique_profile_round_a_near_ring_or_an_s_curve_is_built() {
    let (n, step) = (5_u32, 350.0_f64.to_radians() / 5.0);
    let h = 4.0 / 3.0 * fmath::tan(step / 4.0) * 10.0;
    let at = |a: f64| p3(10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0);
    let tan = |a: f64| Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
    let ring = segs(
        (0..n)
            .map(|i| {
                let (a0, a1) = (step * f64::from(i), step * f64::from(i + 1));
                SpaceBezier::cubic([at(a0), at(a0) + tan(a0) * h, at(a1) - tan(a1) * h, at(a1)])
                    .unwrap()
            })
            .collect(),
    );
    let th = 60.0_f64.to_radians();
    let plane = Frame::new(
        p3(10.0, 0.0, 0.0),
        Vec3::new(fmath::sin(th), fmath::cos(th), 0.0),
        Vec3::Z,
    )
    .unwrap();
    solid(&sweep(&circle(1.5), &plane, &ring, Shape::PLAIN).unwrap().0);
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let s_curve = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(6.0, 0.0, 0.0),
            p3(4.0, 10.0, 2.0),
            p3(10.0, 10.0, 3.0),
        ]),
        cubic([
            p3(10.0, 10.0, 3.0),
            p3(16.0, 10.0, 4.0),
            p3(14.0, 20.0, 0.0),
            p3(20.0, 20.0, 1.0),
        ]),
    ]);
    let th = 75.0_f64.to_radians();
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(fmath::cos(th), fmath::sin(th), 0.0),
        Vec3::Z,
    )
    .unwrap();
    solid(
        &sweep(&circle(0.3), &plane, &s_curve, Shape::PLAIN)
            .unwrap()
            .0,
    );
}

/// PF2825: near the fold limit (`kappa R / a` from 0.81 to 0.98) the sections of a planar path
/// stack only just clear of each other, past the reach of PF2805's local window. The bent
/// window and the pieces' closed-form normals prove them apart, so a disc leaning round a
/// quarter ring (one cubic span, radius 10: 60 degrees r 4.9, 80 degrees r 1.7) and round a
/// U-turn hairpin (70 degrees r 1, 80 degrees r 0.6) is built, Full-clean, with the carried
/// volume `pi r^2 L a`. The back-loop that runs into itself is still refused (the test
/// above).
#[test]
fn an_oblique_profile_near_the_fold_limit_on_a_planar_path_is_built() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let quarter = 0.5 * PI;
    let h = 4.0 / 3.0 * fmath::tan(quarter / 4.0) * 10.0;
    let ring = segs(vec![cubic([
        p3(10.0, 0.0, 0.0),
        p3(10.0, h, 0.0),
        p3(h, 10.0, 0.0),
        p3(0.0, 10.0, 0.0),
    ])]);
    let hairpin = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(10.0, 0.0, 0.0),
            p3(10.0, 0.0, 0.0),
            p3(20.0, 0.0, 0.0),
        ]),
        cubic([
            p3(20.0, 0.0, 0.0),
            p3(25.4, 0.0, 0.0),
            p3(25.4, 8.0, 0.0),
            p3(20.0, 8.0, 0.0),
        ]),
        cubic([
            p3(20.0, 8.0, 0.0),
            p3(10.0, 8.0, 0.0),
            p3(10.0, 8.0, 0.0),
            p3(0.0, 8.0, 0.0),
        ]),
    ]);
    // the path's length, by a fine chord sum (within 1e-9 of it)
    let length = |path: &PointPath| -> f64 {
        path.segs()
            .unwrap()
            .iter()
            .map(|s| {
                let PathSeg::Bezier(b) = s else {
                    unreachable!()
                };
                let n = 20_000_u32;
                (0..n)
                    .map(|i| {
                        let x = |k: u32| f64::from(k) / f64::from(n);
                        b.point(x(i)).unwrap().distance(b.point(x(i + 1)).unwrap())
                    })
                    .sum::<f64>()
            })
            .sum()
    };
    let cases = [
        ("quarter 60 r 4.9", &ring, 60.0_f64, 4.9, true),
        ("quarter 80 r 1.7", &ring, 80.0, 1.7, true),
        ("hairpin 70 r 1", &hairpin, 70.0, 1.0, false),
        ("hairpin 80 r 0.6", &hairpin, 80.0, 0.6, false),
    ];
    for (what, path, theta, r, on_ring) in cases {
        let th = theta.to_radians();
        // the ring's plane leans from square to the start tangent Y about Z, at the start;
        // the hairpin's from square to X, at the origin
        let (origin, n) = if on_ring {
            (
                p3(10.0, 0.0, 0.0),
                Vec3::new(fmath::sin(th), fmath::cos(th), 0.0),
            )
        } else {
            (
                Point3::ORIGIN,
                Vec3::new(fmath::cos(th), fmath::sin(th), 0.0),
            )
        };
        let plane = Frame::new(origin, n, Vec3::Z).unwrap();
        let body = match sweep(&circle(r), &plane, path, Shape::PLAIN) {
            Ok((body, ..)) => body,
            Err(e) => panic!("{what}: {e:?}"),
        };
        let d = doc();
        let mut plain = scx_brep::op::PlainCx::new();
        let report = scx_check::check(&body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "{what}: {:?} {:?}",
            report.list,
            report.undecided
        );
        assert_eq!(report.class, scx_check::Class::Solid, "{what}");
        let a = fmath::cos(th);
        let want = PI * r * r * length(path) * a;
        let got = volume(&body);
        assert!(
            ((got - want) / want).abs() < 1e-5,
            "{what}: {got} against {want}"
        );
    }
}

/// A planar path drawn as a turtle from the origin heading +X (a line `(l, 0)`, a left turn
/// of radius `rho` through `phi`, right where `phi < 0`) as cubic spans: a line degree-raised,
/// an arc cut into spans of at most a quarter turn (the usual cubic arc, end tangents of
/// length `4/3 tan(step/4) rho`).
fn turtle_skin(cmds: &[(f64, f64)]) -> PointPath {
    let (mut p, mut psi) = (Point3::ORIGIN, 0.0_f64);
    let mut spans = Vec::new();
    let dir = |psi: f64| Vec3::new(fmath::cos(psi), fmath::sin(psi), 0.0);
    for &(a, phi) in cmds {
        if phi == 0.0 {
            let q = p + dir(psi) * a;
            let d = q - p;
            spans.push(
                SpaceBezier::cubic([p, p + d * (1.0 / 3.0), p + d * (2.0 / 3.0), q]).unwrap(),
            );
            p = q;
            continue;
        }
        let rho = a;
        let centre = p + Vec3::new(-fmath::sin(psi), fmath::cos(psi), 0.0) * (phi.signum() * rho);
        let n = (phi.abs() / (0.5 * PI) - 1e-9).ceil().max(1.0);
        let step = phi / n;
        let h = 4.0 / 3.0 * fmath::tan(step.abs() / 4.0) * rho;
        for _ in 0..n as u32 {
            let v = p - centre;
            let (c, s) = (fmath::cos(step), fmath::sin(step));
            let q = centre + Vec3::new(v.x * c - v.y * s, v.x * s + v.y * c, 0.0);
            let (t0, t1) = (dir(psi), dir(psi + step));
            spans.push(SpaceBezier::cubic([p, p + t0 * h, q - t1 * h, q]).unwrap());
            p = q;
            psi += step;
        }
    }
    segs(spans)
}

/// PF2848 (cs-review-2): a disc leaning about the binormal round a U-turn of radius 4 (50
/// degrees, `r = 0.99 rho cos 50`) and round 350 degrees of a ring of radius 10, both as
/// cubic spans: the cubic quarter arc's curvature reaches `1.008 / rho`, so the sections stack
/// at `kappa R / a` 0.998, a few thousandths short of folding. Without the quarter-turn rule
/// the guard needed 278K and 358K pairs of parts to prove them apart; with it (PF4864) a few
/// hundred to 1,750. They build Full-clean with the carried volume `pi r^2 L a`, as the pin
/// builds them, and so do they at `r = 0.9915 rho cos 50` (`kappa R / a` 0.9995 by the cubic;
/// PF4865, refused `MeetsItself` before). At `r = 0.995 rho cos 50` the cubic's sections
/// turn back (`kappa R / a` 1.003) but its walls keep clear of each other: it builds too, as
/// the pin's does (PF6369, refused before). cs-review-2's paperclip (a half turn, back 6, a tighter half turn,
/// forward 12 at `g = 3 r` off the start) runs its return through its own first turn, so it
/// meets itself whatever the lean, and stays refused (the pin builds it: docs/12).
#[test]
fn an_oblique_skin_within_thousandths_of_the_fold_limit_is_built() {
    let length = |path: &PointPath| -> f64 {
        path.segs()
            .unwrap()
            .iter()
            .map(|s| {
                let PathSeg::Bezier(b) = s else {
                    unreachable!()
                };
                let n = 20_000_u32;
                (0..n)
                    .map(|i| {
                        let x = |k: u32| f64::from(k) / f64::from(n);
                        b.point(x(i)).unwrap().distance(b.point(x(i + 1)).unwrap())
                    })
                    .sum::<f64>()
            })
            .sum()
    };
    let th = 50.0_f64.to_radians();
    let a = fmath::cos(th);
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(a, fmath::sin(th), 0.0), Vec3::Z).unwrap();
    let cases = [
        (
            "hairpin",
            turtle_skin(&[(10.0, 0.0), (4.0, PI), (10.0, 0.0)]),
            4.0,
        ),
        (
            "ring 350",
            turtle_skin(&[(10.0, 350.0_f64.to_radians())]),
            10.0,
        ),
    ];
    for (what, path, rho) in cases {
        for q in [0.99, 0.9915, 0.995] {
            let r = q * rho * a;
            let body = match sweep(&circle(r), &plane, &path, Shape::PLAIN) {
                Ok((body, ..)) => body,
                Err(e) => panic!("{what} {q}: {e:?}"),
            };
            full(&body, what);
            let want = PI * r * r * length(&path) * a;
            near(volume(&body), want, 1e-6, what);
        }
    }
    let r = 0.5 * 2.0 * a;
    let g = 3.0 * r;
    let clip = turtle_skin(&[(2.0 + 0.5 * g, PI), (6.0, 0.0), (2.0, PI), (12.0, 0.0)]);
    let e = sweep(&circle(r), &plane, &clip, Shape::PLAIN).unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::MeetsItself { .. }))
        ),
        "{e:?}"
    );
}

/// PF4865 (cs-review-2): the same hairpin and ring with the disc leaning out of the path's
/// plane (its normal `(a, 0, sin theta)`, tilted about the path's start tangent's square in
/// the plane), `r = q rho a` for `q` 0.995 and 0.999, past where the disc leaning about the
/// binormal folds. Truth: the frame carrying the profile along a path in one plane turns about
/// its normal `B`, so a carried point keeps its `f = (B x n0) . (q - p0)`, and the walls cross
/// the carried plane one way while `kappa |f| < a`. Leaning about `B`, `|B x n0| = 1` and
/// `max |f| = r`: they fold at `kappa r = a`, and the cubic quarter arc's curvature reaches
/// `1.0080049671807778 / rho` (at `t` 0.1875), so at `q` 0.9921 (refused `Crossing` above).
/// Leaning out of the plane, `|B x n0| = a` and `max |f| = r a`: they fold only at `kappa r =
/// 1`, here `kappa r` at most `1.008 q a`, 0.65. They build Full-clean with the carried volume
/// `pi r^2 L a`, as the pin builds them (refused `Crossing` before: the fold rule read the
/// reach over `a` whatever the lean's direction).
#[test]
fn an_oblique_skin_leaning_out_of_the_path_s_plane_is_built_past_the_in_plane_fold() {
    let length = |path: &PointPath| -> f64 {
        path.segs()
            .unwrap()
            .iter()
            .map(|s| {
                let PathSeg::Bezier(b) = s else {
                    unreachable!()
                };
                let n = 20_000_u32;
                (0..n)
                    .map(|i| {
                        let x = |k: u32| f64::from(k) / f64::from(n);
                        b.point(x(i)).unwrap().distance(b.point(x(i + 1)).unwrap())
                    })
                    .sum::<f64>()
            })
            .sum()
    };
    let th = 50.0_f64.to_radians();
    let a = fmath::cos(th);
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(a, 0.0, fmath::sin(th)), Vec3::Y).unwrap();
    let cases = [
        (
            "hairpin",
            turtle_skin(&[(10.0, 0.0), (4.0, PI), (10.0, 0.0)]),
            4.0,
        ),
        (
            "ring 350",
            turtle_skin(&[(10.0, 350.0_f64.to_radians())]),
            10.0,
        ),
    ];
    for (what, path, rho) in cases {
        for q in [0.995, 0.999] {
            let r = q * rho * a;
            let body = match sweep(&circle(r), &plane, &path, Shape::PLAIN) {
                Ok((body, ..)) => body,
                Err(e) => panic!("{what} {q}: {e:?}"),
            };
            full(&body, what);
            let want = PI * r * r * length(&path) * a;
            near(volume(&body), want, 1e-6, what);
        }
    }
}

/// PF2847: an oblique profile's walls crease at a joint where the path's curvature jumps (the
/// carrying turn `kappa B` jumps there, and with it the walls' speed along the profile's
/// normal), and the skin is cut there as the exact sweep's walls are. A disc of radius 1.54
/// leaning 70 degrees about Z along an S-curve of two quarter arcs of radius 5 (left, then
/// right; each a cubic span), and along a line of 3 run on into a quarter arc, has the carried
/// volume `pi r^2 L a` to 1e-9 (one skin across the joint rounded the crease off: -4.4e-5 and
/// +2.9e-5, the pin's curve sweep -5.8e-6 on the S-curve), Full-clean, one wall per span. The
/// same disc square to the path has no crease (a turn about B carries a point square to the
/// path along it).
#[test]
fn an_oblique_profile_is_cut_where_the_path_s_curvature_jumps() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let (rho, quarter) = (5.0, 0.5 * PI);
    let h = 4.0 / 3.0 * fmath::tan(quarter / 4.0) * rho;
    // left round (0, 5), then right round (10, -5)... each quarter a cubic span
    let s_curve = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(h, 0.0, 0.0),
            p3(rho, rho - h, 0.0),
            p3(rho, rho, 0.0),
        ]),
        cubic([
            p3(rho, rho, 0.0),
            p3(rho, rho + h, 0.0),
            p3(2.0 * rho - h, 2.0 * rho, 0.0),
            p3(2.0 * rho, 2.0 * rho, 0.0),
        ]),
    ]);
    let line_arc = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(2.0, 0.0, 0.0),
            p3(3.0, 0.0, 0.0),
        ]),
        cubic([
            p3(3.0, 0.0, 0.0),
            p3(3.0 + h, 0.0, 0.0),
            p3(3.0 + rho, rho - h, 0.0),
            p3(3.0 + rho, rho, 0.0),
        ]),
    ]);
    // the path's length, by a fine chord sum (within 1e-9 of it)
    let length = |path: &PointPath| -> f64 {
        path.segs()
            .unwrap()
            .iter()
            .map(|s| {
                let PathSeg::Bezier(b) = s else {
                    unreachable!()
                };
                let n = 20_000_u32;
                (0..n)
                    .map(|i| {
                        let x = |k: u32| f64::from(k) / f64::from(n);
                        b.point(x(i)).unwrap().distance(b.point(x(i + 1)).unwrap())
                    })
                    .sum::<f64>()
            })
            .sum()
    };
    let r = 1.54;
    for (what, path) in [("s-curve", &s_curve), ("line, arc", &line_arc)] {
        for theta in [70.0_f64, 0.0] {
            let th = theta.to_radians();
            let n = Vec3::new(fmath::cos(th), fmath::sin(th), 0.0);
            let plane = Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap();
            let (body, basis, _) = match sweep(&circle(r), &plane, path, Shape::PLAIN) {
                Ok(made) => made,
                Err(e) => panic!("{what} {theta}: {e:?}"),
            };
            assert_eq!(basis, SAMPLED, "{what} {theta}");
            let d = doc();
            let mut plain = scx_brep::op::PlainCx::new();
            let report =
                scx_check::check(&body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
            assert!(
                report.list.is_empty() && report.undecided.is_empty(),
                "{what} {theta}: {:?} {:?}",
                report.list,
                report.undecided
            );
            let want = PI * r * r * length(path) * fmath::cos(th);
            let got = volume(&body);
            // square, uncut: the skin's own sampling (about 1e-7)
            let rel = if theta > 0.0 { 1e-9 } else { 1e-6 };
            near(got, want, rel, &format!("{what} {theta}"));
            // two caps and a wall per span where it leans; one wall when square
            let walls = if theta > 0.0 { 2 } else { 1 };
            assert_eq!(body.faces().count(), walls + 2, "{what} {theta}");
        }
    }
}

/// PF6371: an oblique skin is cut at a joint only where its walls may turn there by the half
/// degree under which two faces run on smoothly. A line of 3 run on into a cubic quarter of
/// radius 5 (handles `h`): the curvature jumps by the quarter's own at its start, `k = 2 (5 -
/// h) / (3 h^2)` = 0.19571, and a disc of radius `r` leaning `theta` turns its wall by the
/// angle between `d x t` and `d x V`, `d` the disc's tangent and `V` its point's velocity on the
/// quarter: at most 0.5 degrees over the disc at theta 1.159 (read here at 3600 of its points). Just under it one wall, just over it two; either way the volume is `pi r^2 L
/// cos(theta)`, Full clean, proved and sampled. Clear of the limit on both sides, a free-form
/// oval too (four cubics, mirror images whose tangents and curvatures meet: one wall, PF7381).
#[test]
fn an_oblique_skin_is_cut_only_where_its_wall_turns_by_half_a_degree() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let (rho, r) = (5.0_f64, 1.54_f64);
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let path = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(2.0, 0.0, 0.0),
            p3(3.0, 0.0, 0.0),
        ]),
        cubic([
            p3(3.0, 0.0, 0.0),
            p3(3.0 + h, 0.0, 0.0),
            p3(3.0 + rho, rho - h, 0.0),
            p3(3.0 + rho, rho, 0.0),
        ]),
    ]);
    let bend = 2.0 * (rho - h) / (3.0 * h * h);
    let turn = |theta: f64| {
        let across = Vec3::new(fmath::sin(theta), -fmath::cos(theta), 0.0);
        (0..3600_u32)
            .map(|i| {
                let (s, c) = fmath::sin_cos(f64::from(i) * PI / 1800.0);
                let w = (Vec3::Z * c + across * s) * r;
                let d = across * c - Vec3::Z * s;
                let v = Vec3::X * (1.0 - bend * w.y) + Vec3::Y * (bend * w.x);
                let (a, b) = (d.cross(Vec3::X), d.cross(v));
                fmath::atan2(a.cross(b).length(), a.dot(b)).to_degrees()
            })
            .fold(0.0, f64::max)
    };
    // quarters of handle `e` over half axes `r` and `k`: each `r k (1/2 + 3 e / 5 - 3 e^2 / 20)`
    let (k, e) = (1.5, 0.55);
    let on = |x: f64, y: f64| Point2::new(r * x, k * y);
    let quarters = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
        .map(|(x, y)| {
            Segment::cubic(
                on(x, y),
                on(x - e * y, y + e * x),
                on(e * x - y, x + e * y),
                on(-y, x),
            )
        })
        .to_vec();
    let oval = Region::new(quarters, Vec::new(), doc().resolution()).unwrap();
    // the profile, its area, the lean, the walls along the path
    let disc = (circle(r), PI * r * r);
    let oval = (oval, 4.0 * r * k * (0.5 + 0.6 * e - 0.15 * e * e));
    for ((region, area), theta, walls) in [
        (&disc, 0.3_f64, 1),
        (&disc, 1.15, 1),
        (&disc, 1.17, 2),
        (&disc, 2.0, 2),
        (&oval, 0.3, 1),
        (&oval, 2.0, 2),
    ] {
        let th = theta.to_radians();
        assert_eq!(turn(th) >= 0.5, walls == 2, "{theta}: {}", turn(th));
        let n = Vec3::new(fmath::cos(th), fmath::sin(th), 0.0);
        let plane = Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let d = doc();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let body = sweep_point_path(
                region,
                &plane,
                &path,
                &PathFrame::Shaped(Shape::PLAIN),
                &mut cx,
                &mut Budget::unlimited(),
            )
            .unwrap_or_else(|e| panic!("{theta} {proofs:?}: {e:?}"))
            .body;
            // the pin's stations (Sample) also start a new skin where a straight span ends
            let walls = if proofs == Proofs::Sample { 2 } else { walls };
            assert_eq!(body.faces().count(), walls + 2, "{theta} {proofs:?}");
            let mut plain = scx_brep::op::PlainCx::new();
            let report =
                scx_check::check(&body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
            assert!(
                report.list.is_empty() && report.undecided.is_empty(),
                "{theta} {proofs:?}: {:?} {:?}",
                report.list,
                report.undecided
            );
            let want = area * polyline_length(&path) * fmath::cos(th);
            near(volume(&body), want, 1e-6, &format!("{theta} {proofs:?}"));
        }
    }
}

/// PF6371, t2's review: where a side of the profile runs nearly along the path, the wall turns
/// much farther at a joint than any point's track does. A rectangle of half sides 1 along `d =
/// (0.1, 0, sqrt(0.99))` and 0.05 along y, centred on a path that leaves along z: a line of 3,
/// then a parabola bending towards y at `k`. The wall along `d` has its normal along `d x V`,
/// of length 0.1 where the point moves at 1, and at `w = 0.8 d + 0.05 y` it turns by
/// `atan(0.8 k 0.99 / 0.1)` nearly: 2.28 degrees at `k = 0.005`, though the track turns by 0.23;
/// 0.23 degrees at a tenth of that. So the first is cut there and the second is one skin. The
/// volume is `A L |n . t|`, the sections' area times the path's length across them.
#[test]
fn a_side_nearly_along_the_path_creases_by_its_normals_turn() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let (s, c) = (0.1_f64, 0.99_f64.sqrt());
    let along = Vec3::new(s, 0.0, c);
    let normal = along.cross(Vec3::Y);
    let plane = Frame::new(Point3::ORIGIN, normal, along).unwrap();
    let on = |x: f64, y: f64| Point2::new(x, y);
    let corners = [
        on(-1.0, -0.05),
        on(1.0, -0.05),
        on(1.0, 0.05),
        on(-1.0, 0.05),
    ];
    let sides = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, Vec::new(), doc().resolution()).unwrap();
    for (k, walls) in [(0.005_f64, 2), (0.0005, 1)] {
        // the wall's own turn at that point, from the two velocities
        let w = along * 0.8 + Vec3::Y * 0.05;
        let v = Vec3::Z * (1.0 - k * w.y) + Vec3::Y * (k * w.z);
        let (n1, n2) = (along.cross(Vec3::Z), along.cross(v));
        let turn = fmath::atan2(n1.cross(n2).length(), n1.dot(n2)).to_degrees();
        assert_eq!(turn > 0.5, walls == 2, "{turn}");
        let l = 4.0;
        let path = segs(vec![
            cubic([0.0, 1.0, 2.0, 3.0].map(|z| p3(0.0, 0.0, z))),
            cubic([
                p3(0.0, 0.0, 3.0),
                p3(0.0, 0.0, 3.0 + l / 3.0),
                p3(0.0, k * l * l / 6.0, 3.0 + 2.0 * l / 3.0),
                p3(0.0, k * l * l / 2.0, 3.0 + l),
            ]),
        ]);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{k} {proofs:?}");
            let d = doc();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let body = sweep_point_path(
                &region,
                &plane,
                &path,
                &PathFrame::Shaped(Shape::PLAIN),
                &mut cx,
                &mut Budget::unlimited(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
            // the pin's stations (Sample) also start a new skin where a straight span ends
            let walls = if proofs == Proofs::Sample { 2 } else { walls };
            assert_eq!(body.faces().count(), 4 * walls + 2, "{what}");
            let mut plain = scx_brep::op::PlainCx::new();
            let report =
                scx_check::check(&body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
            assert!(
                report.list.is_empty() && report.undecided.is_empty(),
                "{what}: {:?} {:?}",
                report.list,
                report.undecided
            );
            near(volume(&body), 0.2 * polyline_length(&path) * s, 1e-6, &what);
        }
    }
}

/// PF2846: near-fold oblique skins (a disc leaning 85 degrees about Z, radius `0.99 rho cos
/// theta`) are Full-clean with nothing undecided. Along a ring of 330 degrees the cap and the
/// wall meet where their angle dips under its radial spread while its sine stays certified
/// one-signed (before: `RadialOrder` Precision); along an S of two 240 degree turns of radius 3
/// (cubic spans of 80 degrees) and two 170 degree turns of radius 5 the walls meet at the cut
/// section near the disc's top, where the crease goes through zero and the walls run within a
/// few degrees of the section's plane (before: `SsiRefused` between the walls, the band beside
/// the section not proved).
#[test]
fn near_fold_oblique_skins_are_decided() {
    // turns of radius rho by the angles, each as cubic spans of at most 90 degrees
    let turns = |rho: f64, angles: &[f64]| {
        let (mut p, mut psi, mut out) = (Point3::ORIGIN, 0.0_f64, Vec::new());
        for &phi in angles {
            let left = Vec3::new(-fmath::sin(psi), fmath::cos(psi), 0.0);
            let centre = p + left * (phi.signum() * rho);
            let n = (phi.abs() / (0.5 * PI)).ceil();
            let step = phi / n;
            let h = 4.0 / 3.0 * fmath::tan(step.abs() / 4.0) * rho;
            for _ in 0..n as usize {
                let t0 = Vec3::new(fmath::cos(psi), fmath::sin(psi), 0.0);
                let v = p - centre;
                let (c, s) = (fmath::cos(step), fmath::sin(step));
                let q = centre + Vec3::new(v.x * c - v.y * s, v.x * s + v.y * c, 0.0);
                psi += step;
                let t1 = Vec3::new(fmath::cos(psi), fmath::sin(psi), 0.0);
                out.push(SpaceBezier::cubic([p, p + t0 * h, q - t1 * h, q]).unwrap());
                p = q;
            }
        }
        segs(out)
    };
    let th = 85.0_f64.to_radians();
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(fmath::cos(th), fmath::sin(th), 0.0),
        Vec3::Z,
    )
    .unwrap();
    let deg = |d: f64| d.to_radians();
    for (what, rho, path) in [
        ("ring 330", 10.0, turns(10.0, &[deg(330.0)])),
        ("S rho 3 240", 3.0, turns(3.0, &[deg(240.0), -deg(240.0)])),
        ("S rho 5 170", 5.0, turns(5.0, &[deg(170.0), -deg(170.0)])),
    ] {
        let r = 0.99 * rho * fmath::cos(th);
        let (body, _, _) = match sweep(&circle(r), &plane, &path, Shape::PLAIN) {
            Ok(made) => made,
            Err(e) => panic!("{what}: {e:?}"),
        };
        let d = doc();
        let mut plain = scx_brep::op::PlainCx::new();
        let report = scx_check::check(&body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "{what}: {:?} {:?}",
            report.list,
            report.undecided
        );
    }
}

/// PF2847: the curvature vectors a joint's crease is read from. A rational quadratic quarter
/// circle of radius 5 has the vector `(centre - p) / 25` everywhere; a cubic's end has `2 / 3
/// |d0 x d1| / |d0|^3` square to its tangent (`d0`, `d1` its first two control legs), the
/// same at both ends of a circle's symmetric cubic; an arc's is `(centre - p) / rho^2` and a
/// line's none.
#[test]
fn spans_and_arcs_give_their_curvature_vectors() {
    let w = FRAC_1_SQRT_2;
    let quarter = SpaceBezier::new(&[
        [5.0, 0.0, 0.0, 1.0],
        [5.0 * w, 5.0 * w, 0.0, w],
        [0.0, 5.0, 0.0, 1.0],
    ])
    .unwrap();
    for x in [0.0, 0.3, 1.0] {
        let k = quarter.curvature(x).unwrap();
        let want = (Point3::ORIGIN - quarter.point(x).unwrap()) * (1.0 / 25.0);
        assert!((k - want).length() < 1e-12, "{x}: {k:?} {want:?}");
    }
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * 5.0;
    let c = [
        p3(5.0, 0.0, 0.0),
        p3(5.0, h, 0.0),
        p3(h, 5.0, 0.0),
        p3(0.0, 5.0, 0.0),
    ];
    let cubic = SpaceBezier::cubic(c).unwrap();
    let (d0, d1) = (c[1] - c[0], c[2] - c[1]);
    let end = 2.0 / 3.0 * d0.cross(d1).length() / (h * h * h);
    let (k0, k1) = PathSeg::Bezier(cubic).curvatures().unwrap();
    assert!((k0 - Vec3::new(-end, 0.0, 0.0)).length() < 1e-12, "{k0:?}");
    assert!((k1 - Vec3::new(0.0, -end, 0.0)).length() < 1e-12, "{k1:?}");
    let arc = PathSeg::Arc {
        a: p3(5.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::Z,
        angle: 0.5 * PI,
    };
    let (a0, a1) = arc.curvatures().unwrap();
    assert!((a0 - Vec3::new(-0.2, 0.0, 0.0)).length() < 1e-12, "{a0:?}");
    assert!((a1 - Vec3::new(0.0, -0.2, 0.0)).length() < 1e-12, "{a1:?}");
    let line = PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(1.0, 2.0, 3.0),
    };
    assert_eq!(line.curvatures(), Some((Vec3::ZERO, Vec3::ZERO)));
}

/// PF2862: an oblique chain's sheet (`sweep_point_path_open`) is cut where the path's curvature
/// jumps, as an oblique region's skin is (PF2847). The chain is carried by a motion turning at
/// `kappa Z` (the path in the `z = 0` plane, the profile's plane holding Z and leaning
/// `theta` from square), so the sheet's area is known: a point `z Z + s u` of the profile
/// (`u` its horizontal axis, at `cos theta` to the path's normal) moves at `t + kappa s (Z x
/// u)` per unit of path, and
/// - a line along `u`, `s` in `[-h, h]`, sweeps a flat band of area `2 h L cos theta` (the
///   `kappa s` term is along `u` and cancels over `s`);
/// - a circle of radius `r` sweeps a tube of area `A(kappa)` per unit of path, `A` the integral
///   over the circle's angle `psi` of `r |(-kappa r sin^2 psi c, sin psi (1 - kappa r sin psi
///   s), cos psi (s - kappa r sin psi))|` (`c = -sin theta`, `s = cos theta`), even in kappa,
///   integrated along the path by its own curvature.
///
/// Along the S-curve and the line into a quarter arc of PF2847's test (cubic spans), both
/// leaning 70 degrees: within 1e-9 of those (one skin across the joint rounded the crease
/// off), a face per span, Import-clean.
#[test]
fn an_oblique_chain_is_cut_where_the_path_s_curvature_jumps() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let (rho, quarter) = (5.0, 0.5 * PI);
    let h = 4.0 / 3.0 * fmath::tan(quarter / 4.0) * rho;
    let s_curve = [
        [
            p3(0.0, 0.0, 0.0),
            p3(h, 0.0, 0.0),
            p3(rho, rho - h, 0.0),
            p3(rho, rho, 0.0),
        ],
        [
            p3(rho, rho, 0.0),
            p3(rho, rho + h, 0.0),
            p3(2.0 * rho - h, 2.0 * rho, 0.0),
            p3(2.0 * rho, 2.0 * rho, 0.0),
        ],
    ];
    let line_arc = [
        [
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(2.0, 0.0, 0.0),
            p3(3.0, 0.0, 0.0),
        ],
        [
            p3(3.0, 0.0, 0.0),
            p3(3.0 + h, 0.0, 0.0),
            p3(3.0 + rho, rho - h, 0.0),
            p3(3.0 + rho, rho, 0.0),
        ],
    ];
    let theta = 70.0_f64.to_radians();
    let (c, s) = (-fmath::sin(theta), fmath::cos(theta));
    let r = 1.54;
    // the tube's area per unit of path at curvature k: the trapezoid rule, exact to rounding
    // for this smooth periodic integrand
    let tube = |k: f64| {
        let n = 512_u32;
        (0..n)
            .map(|i| {
                let psi = 2.0 * PI * f64::from(i) / f64::from(n);
                let (sp, cp) = (fmath::sin(psi), fmath::cos(psi));
                let x = -k * r * r * sp * sp * c;
                let y = r * sp * (1.0 - k * r * sp * s);
                let z = r * cp * (s - k * r * sp);
                (x * x + y * y + z * z).sqrt()
            })
            .sum::<f64>()
            * (2.0 * PI / f64::from(n))
    };
    // integral over a cubic span of f(kappa) ds: Simpson's rule on its parameter (the
    // integrand is smooth on the span)
    let along = |b: &[Point3; 4], f: &dyn Fn(f64) -> f64| {
        let [p0, p1, p2, p3] = *b;
        let n = 2000_u32;
        let at = |t: f64| {
            let u = 1.0 - t;
            let d1 =
                (p1 - p0) * (3.0 * u * u) + (p2 - p1) * (6.0 * u * t) + (p3 - p2) * (3.0 * t * t);
            let d2 = ((p2 - p1) - (p1 - p0)) * (6.0 * u) + ((p3 - p2) - (p2 - p1)) * (6.0 * t);
            let speed = d1.length();
            f(d1.cross(d2).length() / (speed * speed * speed)) * speed
        };
        let dt = 1.0 / f64::from(n);
        (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * at(f64::from(i) * dt)
            })
            .sum::<f64>()
            * dt
            / 3.0
    };
    let n = Vec3::new(fmath::cos(theta), fmath::sin(theta), 0.0);
    let plane = Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap();
    // the profile's local y is its horizontal axis u
    let band = Polycurve::new(
        vec![Segment::line(Point2::new(0.0, -r), Point2::new(0.0, r))],
        doc().resolution(),
    )
    .unwrap();
    let ring = Polycurve::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        doc().resolution(),
    )
    .unwrap();
    for (what, spans) in [("s-curve", &s_curve), ("line, arc", &line_arc)] {
        let path = segs(spans.iter().map(|&b| cubic(b)).collect());
        let length: f64 = spans.iter().map(|b| along(b, &|_| 1.0)).sum();
        let tubed: f64 = spans.iter().map(|b| along(b, &tube)).sum();
        for (name, chain, want) in [
            ("band", &band, 2.0 * r * length * s),
            ("ring", &ring, tubed),
        ] {
            let (body, basis, area) = sheet_of(chain, &plane, &path);
            assert_eq!(basis, SAMPLED, "{what} {name}");
            near(area, want, 1e-9, &format!("{what} {name}"));
            assert_eq!(body.faces().count(), 2, "{what} {name}");
        }
    }
}

/// SolidCraft's `a_helical_rail_twists_a_square` (`crates/kernel-solidcore/src/
/// sweep_rails_tests.rs`, PF3018 batch B1): a 10 x 10 square swept 40 up the z axis with a
/// rail from its corner `(5, 5)` turning a quarter turn about the path at the corner's radius
/// (a 201-point polyline on the helix), fitted by scale, is the square twisted a quarter turn:
/// every section is the square turned, so the volume stays 4000 (to the polyline's chords,
/// 2e-3), halfway up its corners stand on the axes (the box reaches `5 sqrt 2`), and the edge
/// up from `(5, 5, 0)` ends at `(-5, 5, 40)`, none at `(5, 5, 40)`.
#[test]
fn a_helical_rail_twists_a_square() {
    let r = 50f64.sqrt();
    let rail: Vec<Point3> = (0..=200)
        .map(|i| {
            let u = f64::from(i) / 200.0;
            let a = PI / 4.0 + u * PI / 2.0;
            p3(r * fmath::cos(a), r * fmath::sin(a), 40.0 * u)
        })
        .collect();
    let path = PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 40.0),
        ])],
    };
    let region = Region::new(square(5.0), vec![], doc().resolution()).unwrap();
    let (b, ..) = railed(
        &region,
        &plane(Point3::ORIGIN, Vec3::Z),
        &path,
        &Rails::One(polyline_rail(&rail)),
        RailFit::Scale,
    )
    .unwrap();
    solid(&b);
    near(volume(&b), 4000.0, 2e-3, "volume");
    // the box's x and y reach, over points along the edges (the corners' paths)
    let (mut mx, mut my) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
    for e in b.edges() {
        if let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=400 {
                let q = curve.point(interval.min() + interval.length() * f64::from(i) / 400.0);
                mx = mx.max(q.x);
                my = my.max(q.y);
            }
        }
    }
    assert!((mx - r).abs() < 0.05 && (my - r).abs() < 0.05, "{mx} {my}");
    let ends: Vec<(Point3, Point3)> = b
        .edges()
        .filter_map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                Some((curve.point(interval.min()), curve.point(interval.max())))
            }
            scx_brep::EdgeShape::Collapsed => None,
        })
        .collect();
    let joins = |p: Point3, q: Point3| {
        ends.iter().any(|&(a, b)| {
            ((a - p).length() < 1e-3 && (b - q).length() < 1e-3)
                || ((a - q).length() < 1e-3 && (b - p).length() < 1e-3)
        })
    };
    assert!(joins(p3(5.0, 5.0, 0.0), p3(-5.0, 5.0, 40.0)), "{ends:?}");
    assert!(!joins(p3(5.0, 5.0, 0.0), p3(5.0, 5.0, 40.0)));
}

/// Case 1 of SolidCraft's `sweep_pipe_along_contiguous_tangent_3d_arcs_in_different_planes`
/// (`crates/kernel-solidcore/src/tests.rs`, PF3018 batch B1; its case 2 is
/// [`a_circle_along_tangent_3d_arcs_with_a_tiny_rounded_bridge_is_a_tube`]): a radius 3 pipe
/// along three directly joined exact arcs of bend radius 50 (53, 60 and 45 degrees), each
/// in a plane square to the last's: a clean solid of volume `pi r^2 50 (53 + 60 + 45)` degrees
/// in radians (the app's bound 1e-3; the walls are exact, so 1e-6).
#[test]
fn a_circle_along_three_joined_tangent_3d_arcs_is_a_tube() {
    let (bend_r, pipe_r) = (50.0_f64, 3.0_f64);
    let (ang1, ang2, ang3) = (53f64.to_radians(), 60f64.to_radians(), 45f64.to_radians());
    let p1_end = p3(
        bend_r * fmath::sin(ang1),
        bend_r * (1.0 - fmath::cos(ang1)),
        0.0,
    );
    let t1 = Vec3::new(fmath::cos(ang1), fmath::sin(ang1), 0.0);
    let n2 = Vec3::Z;
    let p2_end =
        p1_end + t1 * (bend_r * fmath::sin(ang2)) + n2 * (bend_r * (1.0 - fmath::cos(ang2)));
    let t2 = t1 * fmath::cos(ang2) + n2 * fmath::sin(ang2);
    let n3 = Vec3::new(-fmath::sin(ang1), fmath::cos(ang1), 0.0);
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![
            PathSeg::Arc {
                a: Point3::ORIGIN,
                centre: p3(0.0, bend_r, 0.0),
                axis: Vec3::Z,
                angle: ang1,
            },
            PathSeg::Arc {
                a: p1_end,
                centre: p1_end + n2 * bend_r,
                axis: t1.cross(n2),
                angle: ang2,
            },
            PathSeg::Arc {
                a: p2_end,
                centre: p2_end + n3 * bend_r,
                axis: t2.cross(n3),
                angle: ang3,
            },
        ])],
    };
    let got = sweep(
        &circle(pipe_r),
        &plane(Point3::ORIGIN, Vec3::X),
        &path,
        Shape::PLAIN,
    );
    let (body, ..) = got.unwrap();
    near(
        volume(&body),
        PI * pipe_r * pipe_r * bend_r * (ang1 + ang2 + ang3),
        1e-6,
        "volume",
    );
    solid(&body);
}

/// PF3158 (sweep-review-1): an L-chain, a leg across the path and a leg along it, in a plane a
/// hair (1e-10) off holding the path's start tangent. Carried rigidly, the leg along the path
/// sweeps a wall 1e-10 wide, an edge at the kernel's zone, not a face (it built a sheet that
/// failed the Full check, area `L + 1e-9`). Refused as the plane holding the tangent exactly
/// is: `Refusal::Placement` along a straight free-form span, `LawFault::Crossing` along a line
/// (the exact sweep's walls). In the same plane a line across the path, through its start or
/// half a unit along it, still builds its band of area `2 L`, and the L in a plane leaning
/// 30 degrees builds its two walls, `L (1 + |y x t|)`, Full-clean.
#[test]
fn an_l_chain_a_hair_off_holding_the_tangent_is_refused() {
    let chain = |pts: &[(f64, f64)]| {
        Polycurve::new(
            pts.windows(2)
                .map(|w| Segment::line(Point2::new(w[0].0, w[0].1), Point2::new(w[1].0, w[1].1)))
                .collect(),
            doc().resolution(),
        )
        .unwrap()
    };
    let ell = chain(&[(-1.0, 0.0), (0.0, 0.0), (0.0, -1.0)]);
    let across = chain(&[(-1.0, 0.0), (1.0, 0.0)]);
    let off = chain(&[(-1.0, 0.5), (1.0, 0.5)]);
    // the plane's y runs along +Z to 1e-10; a plane leaning 30 degrees from holding it
    let hair = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 1e-10), Vec3::X).unwrap();
    let (s, c) = (0.5, 0.75_f64.sqrt());
    let leaning = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -c, s), Vec3::X).unwrap();
    let straight = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0 / 3.0),
            p3(0.0, 0.0, 20.0 / 3.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    let line = PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 5.0)]);
    let open = |chain: &Polycurve, plane: &Frame, path: &PointPath| {
        run(|cx| {
            sweep_point_path_open(
                chain,
                plane,
                path,
                &PathFrame::Shaped(Shape::PLAIN),
                cx,
                &mut Budget::unlimited(),
            )
            .map(|_| ())
        })
    };
    let e = open(&ell, &hair, &straight).unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Placement { .. }))
        ),
        "straight: {e:?}"
    );
    let e = open(&ell, &hair, &line).unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Law(
                scx_make::LawFault::Crossing {
                    stop: scx_make::Stop::At(0.0)
                }
            )))
        ),
        "line: {e:?}"
    );
    for (path, length, what) in [(&straight, 10.0, "straight"), (&line, 5.0, "line")] {
        for (band, name) in [(&across, "across"), (&off, "off")] {
            let (.., area) = sheet_of(band, &hair, path);
            near(area, 2.0 * length, 1e-9, &format!("{what} {name}"));
        }
        let wide = leaning.y().as_vec().cross(Vec3::Z).length();
        let (.., area) = sheet_of(&ell, &leaning, path);
        near(
            area,
            length * (1.0 + wide),
            1e-9,
            &format!("{what} leaning L"),
        );
    }
}

/// The pin's #34115 `a_sheet_sweep_with_a_leg_along_its_path_is_refused` (docs/12
/// `sheet-sweep-drops-leg-along-path`): the L chain (-1, 0)-(0, 0)-(0, -1) in the plane through
/// the origin with x = X whose y runs along the path, exactly or 1e-10 off, swept open along a
/// straight free-form span of length 10. The leg along the path sweeps a wall with no width:
/// both are refused (the pin returned the first leg's band alone). The first leg alone is
/// still its band, of area 1 x 10.
#[test]
fn a_sheet_sweep_with_a_leg_along_its_path_is_refused_hair_off_or_exact() {
    let chain = |pts: &[(f64, f64)]| {
        Polycurve::new(
            pts.windows(2)
                .map(|w| Segment::line(Point2::new(w[0].0, w[0].1), Point2::new(w[1].0, w[1].1)))
                .collect(),
            doc().resolution(),
        )
        .unwrap()
    };
    let ell = chain(&[(-1.0, 0.0), (0.0, 0.0), (0.0, -1.0)]);
    let leg = chain(&[(-1.0, 0.0), (0.0, 0.0)]);
    let straight = segs(vec![
        SpaceBezier::cubic([
            p3(0.0, 0.0, 0.0),
            p3(0.0, 0.0, 10.0 / 3.0),
            p3(0.0, 0.0, 20.0 / 3.0),
            p3(0.0, 0.0, 10.0),
        ])
        .unwrap(),
    ]);
    for off in [1e-10, 0.0] {
        let plane = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, off), Vec3::X).unwrap();
        let got = run(|cx| {
            sweep_point_path_open(
                &ell,
                &plane,
                &straight,
                &PathFrame::Shaped(Shape::PLAIN),
                cx,
                &mut Budget::unlimited(),
            )
            .map(|_| ())
        });
        assert!(
            matches!(got, Err(PathSweepCause::Make(MakeError::Refused(_)))),
            "off {off}: {got:?}"
        );
        let (.., area) = sheet_of(&leg, &plane, &straight);
        near(
            area,
            10.0,
            1e-9,
            &format!("off {off}: the first leg's band"),
        );
    }
}

/// PF3350: along lines and arcs `sweep_point_path` is `scx_make::sweep`, and what that sweep
/// says of its result reaches the caller. A circle of radius 1 a half turn about an axis it
/// falls short of by `5e-6` (under the zone) snaps to the horn torus, the sliver left out
/// (PF3346): its `FeatureRemoved` warning is on [`PathSwept::warnings`] and comes back from
/// `Outcome::warnings`.
#[test]
fn the_exact_sweep_s_removal_reaches_the_caller() {
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let region = Region::new(
        vec![Segment::circle(
            Point2::new(1.0 - 5e-6, 0.0),
            1.0,
            Sense::Forward,
        )],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Exact(vec![scx_make::Piece::Arc {
            centre: p3(2.0, 0.0, 0.0),
            axis: scx_num::vector3d::UnitVec3::Y,
            start: Point3::ORIGIN,
            angle: PI,
        }])],
    };
    let made = run(|cx| {
        sweep_point_path(
            &region,
            &plane,
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            cx,
            &mut Budget::unlimited(),
        )
        .unwrap()
    });
    assert!(!made.body.removed().is_empty());
    let gone = |w: &&scx_brep::op::Warning| {
        matches!(w.kind, scx_brep::op::WarningKind::FeatureRemoved { .. })
    };
    // PF3374: one per record on the body
    assert_eq!(
        made.faces.warnings.iter().filter(gone).count(),
        made.body.removed().len(),
        "{:?}",
        made.faces.warnings
    );
    let out: &dyn scx_brep::op::Outcome = &made;
    let got = out.warnings();
    assert_eq!(
        got.iter().filter(gone).count(),
        made.faces.warnings.iter().filter(gone).count(),
        "{got:?}"
    );
    for w in &made.faces.warnings {
        assert!(got.contains(w), "{w:?} not in {got:?}");
    }
}

/// The pin's `rounded_loop` (solidcore-sweep `sweep/segments.rs` tests, a6b0e4fa843): legs
/// `(direction, length)` from the origin, each line followed by a quarter arc of radius `r`
/// onto the next leg's direction.
fn rounded_loop(legs: &[(Vec3, f64)], r: f64) -> PointPath {
    let mut at = Point3::ORIGIN;
    let mut out = Vec::new();
    for (i, &(d, leg)) in legs.iter().enumerate() {
        let (next, _) = legs[(i + 1) % legs.len()];
        let end = at + d * leg;
        out.push(PathSeg::Line { a: at, b: end });
        let centre = end + next * r;
        out.push(PathSeg::Arc {
            a: end,
            centre,
            axis: d.cross(next),
            angle: core::f64::consts::FRAC_PI_2,
        });
        at = centre + d * r;
    }
    PointPath {
        pieces: vec![PathPiece::Segs(out)],
    }
}

/// The pin's twisted loop (its `a_closed_path_whose_frame_comes_back_turned_is_refused`):
/// legs +x 6, +y 4, +z 4, +y 4, -z 4, -y 2, -x 6, -y 6 rounded with radius 1, closed and
/// smooth everywhere but not flat, so the frame carried round it comes back with its y and z
/// axes turned half a turn. Its length is `36 + 4 pi`.
fn twisted_loop() -> (PointPath, f64) {
    let (x, y, z) = (Vec3::X, Vec3::Y, Vec3::Z);
    let legs = [
        (x, 6.0),
        (y, 4.0),
        (z, 4.0),
        (y, 4.0),
        (-z, 4.0),
        (-y, 2.0),
        (-x, 6.0),
        (-y, 6.0),
    ];
    (rounded_loop(&legs, 1.0), 36.0 + 4.0 * PI)
}

/// PF4922 (the pin's a6b0e4fa843, #30761 review): round a closed loop of lines and arcs whose
/// carried frame comes back turned, the pin's exact segments sweep refuses
/// (`frame_comes_back`) and its curve sweep spreads the closing turn evenly over the loop
/// (#18117), so the loop builds. scx decides it up front (`scx_make::comes_back_turned`) and
/// takes the skin, which spreads the turn the same way (`spread_closing`): Sampled, a valid
/// solid, and a profile whose centroid is on the path sweeps its area times the loop's length
/// (Cavalieri: every section square to the path is the profile). The pin (22d4cd3e4c, its
/// curve sweep) gives 7.769256471 for the 0.4 square, 1.8e-4 under `0.16 L`. A rectangle off
/// the path (the pin's own profile, `0 <= u <= 0.5`, `|v| <= 0.15`) builds too: no closed
/// form for its volume (the spread turn moves its centroid about the path); the pin's
/// 7.024935541. The exact walls themselves still refuse the loop (`Refusal::ClosedTurned`, as
/// the pin's segments sweep refuses it: scx-make's `a_closed_loop_whose_frame_comes_back_turned_is_refused`).
#[test]
fn a_closed_loop_of_lines_and_arcs_whose_frame_comes_back_turned_is_skinned() {
    let (path, length) = twisted_loop();
    let start = plane(Point3::ORIGIN, Vec3::X);
    let sq = Region::new(square(0.2), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, stations) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    assert!(stations > 0);
    solid(&b);
    near(volume(&b), 0.16 * length, 1e-3, "square tube");
    let (b, _, _) = sweep(&circle(0.2), &start, &path, Shape::PLAIN).unwrap();
    solid(&b);
    near(volume(&b), PI * 0.04 * length, 1e-3, "round tube");
    let off = Region::new(
        {
            let c = [(0.0, -0.15), (0.5, -0.15), (0.5, 0.15), (0.0, 0.15)];
            (0..4)
                .map(|i| {
                    Segment::line(
                        Point2::new(c[i].0, c[i].1),
                        Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
                    )
                })
                .collect()
        },
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let (b, basis, _) = sweep(&off, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&b);
    near(
        volume(&b),
        7.024_935_541,
        2e-3,
        "rectangle off the path (the pin's)",
    );
    // an open chain round it: one sheet, closing on its seam
    let (_, basis, _) = sheet_of(&strip(0.2), &start, &path);
    assert_eq!(basis, SAMPLED);
}

/// The pin's flat control (the same test): a rounded square in `z = 0`, whose turns add up to
/// one whole turn about `z`, brings the frame back, so it stays on the exact walls: Pappus,
/// `0.16 (16 + 2 pi)` (the pin's segments sweep: 3.565309649).
#[test]
fn a_flat_closed_loop_of_lines_and_arcs_stays_exact() {
    let (x, y) = (Vec3::X, Vec3::Y);
    let path = rounded_loop(&[(x, 4.0), (y, 4.0), (-x, 4.0), (-y, 4.0)], 1.0);
    let start = plane(Point3::ORIGIN, Vec3::X);
    let sq = Region::new(square(0.2), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, stations) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!((basis, stations), (None, 0));
    near(volume(&b), 0.16 * (16.0 + 2.0 * PI), 1e-9, "flat loop");
}

/// scx-make's `refuses_a_closed_path_that_turns_the_profile`: a closed polyline out of its
/// plane (corners throughout, closing on one) brings the plain frame back turned by 60
/// degrees, which the exact walls refuse. Here it takes the skin, each run mitred and the
/// closing turn spread along the loop: a valid solid of the square's area times the
/// length, `20 + 10 sqrt 3 + 10` (a mitre loses on one side what it gains on the other).
/// The pin refuses this loop (status 1001: its curve sweep through the corners); docs/12
/// `closed-polyline-turned-frame-refused`.
#[test]
fn a_closed_polyline_that_turns_the_profile_is_skinned() {
    let line = |a: Point3, b: Point3| PathSeg::Line { a, b };
    let p = [
        Point3::ORIGIN,
        p3(0.0, 0.0, 10.0),
        p3(10.0, 0.0, 10.0),
        p3(0.0, 10.0, 0.0),
        Point3::ORIGIN,
    ];
    let path = PointPath {
        pieces: vec![PathPiece::Segs(
            p.windows(2).map(|w| line(w[0], w[1])).collect(),
        )],
    };
    let start = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let (b, basis, _) = sweep(&sq, &start, &path, Shape::PLAIN).unwrap();
    assert_eq!(basis, SAMPLED);
    solid(&b);
    let length = 30.0 + 10.0 * scx_num::vector3d::sqrt(3.0);
    near(volume(&b), length, 1e-3, "polyline tube");
}

/// PF6916: round a smooth closed path the pin's stations (Sample) are as uneven as along an open
/// one, a few long chords on a straight beside many short ones on a bend, and one skin through
/// them strayed from the sweep by 3.0e-3 (1.1e-5 of the volume). It is cut where the pin's
/// straight and curved runs meet, a wall a side for each, as the pin cuts it. A stadium of
/// cubics, two straights of 3 between half turns of radius 5: 16 walls whether it starts where a
/// straight does or in its middle, where nothing is cut. One skin all round in Prove. Square to
/// the path, so each body is its area times the path's length, a bore's taken off.
#[test]
fn a_skin_round_a_smooth_closed_path_is_cut_where_its_runs_meet() {
    let rho = 5.0_f64;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let line = |a: Point3, b: Point3| {
        let d = (b - a) * (1.0 / 3.0);
        cubic([a, a + d, a + d * 2.0, b])
    };
    let quarter = |c: Point3, a: Vec3, b: Vec3| {
        let (from, to) = (c + a * rho, c + b * rho);
        cubic([from, from + b * h, to + a * h, to])
    };
    let (x, y) = (Vec3::X, Vec3::Y);
    let (c0, c1) = (p3(0.0, rho, 0.0), p3(3.0, rho, 0.0));
    let bends = [
        quarter(c1, -y, x),
        quarter(c1, x, y),
        line(p3(3.0, 2.0 * rho, 0.0), p3(0.0, 2.0 * rho, 0.0)),
        quarter(c0, y, -x),
        quarter(c0, -x, -y),
    ];
    let (a, m, b) = (p3(0.0, 0.0, 0.0), p3(1.5, 0.0, 0.0), p3(3.0, 0.0, 0.0));
    let whole: Vec<_> = core::iter::once(line(a, b)).chain(bends).collect();
    let halved: Vec<_> = core::iter::once(line(m, b))
        .chain(bends)
        .chain([line(a, m)])
        .collect();
    let bore = Segment::circle(Point2::new(0.0, 0.0), 0.5, Sense::Reversed);
    let bored = Region::new(square(1.2), vec![vec![bore]], doc().resolution()).unwrap();
    let plain = Region::new(square(1.2), Vec::new(), doc().resolution()).unwrap();
    for (spans, start, what) in [(whole, a, "from a joint"), (halved, m, "from a middle")] {
        let path = segs(spans);
        let plane = Frame::new(start, x, y).unwrap();
        let length = polyline_length(&path);
        for (region, area, curves) in [(&plain, 5.76, 4), (&bored, 5.76 - 0.25 * PI, 5)] {
            for (proofs, runs) in [(Proofs::Prove, 1), (Proofs::Sample, 4)] {
                let what = format!("{what}, {curves} curves, {proofs:?}");
                let d = doc();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
                let body = sweep_point_path(
                    region,
                    &plane,
                    &path,
                    &PathFrame::Shaped(Shape::PLAIN),
                    &mut cx,
                    &mut Budget::unlimited(),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
                assert_eq!(body.faces().count(), curves * runs, "{what}");
                full(&body, &what);
                near(volume(&body), area * length, 1e-6, &what);
            }
        }
    }
}

/// The lens `|x| <= t`, `|y| <= w` of two arcs, or of the same arcs as rational quadratics,
/// and its area.
fn lens(t: f64, w: f64, free: bool) -> (Region, f64) {
    let radius = (t * t + w * w) / (2.0 * w);
    let half = fmath::asin(t / radius);
    let (left, right) = (Point2::new(-t, 0.0), Point2::new(t, 0.0));
    let arc = |from: Point2, to: Point2, side: f64| {
        if free {
            // the tangents at the tips meet on the lens's axis
            let mid = Point2::new(0.0, side * t * fmath::tan(half));
            Segment::rational(from, mid, to, fmath::cos(half)).unwrap()
        } else {
            let centre = Point2::new(0.0, side * (w - radius));
            Segment::arc(centre, from, to, Sense::Forward)
        }
    };
    let region = Region::new(
        vec![arc(left, right, -1.0), arc(right, left, 1.0)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let area = 2.0 * radius * radius * (half - fmath::sin(half) * fmath::cos(half));
    (region, area)
}

/// PF6369: a leaning profile's sections may turn back round a bend without its walls crossing,
/// and it then builds; a square one's cross, and are refused. A bow of two cubics through (0,
/// 0, 0), (1, 0, 5), (0, 0, 10), its ends free (`x1 = 1/2`, tightest radius 25/3) or by
/// neighbour chords (`x1 = 1/3`, 25/4), both tightest half way, the profile on `z = 0` leaning
/// by `tan g = 3 x1 / 5`. A section crosses its place at `cos g - kappa f`, `f` the reach
/// towards the centre: a lens of half length `t` in the bow's plane turns back past `rho cos
/// g` (7.98 and 6.13). Its body is `A L cos g` before and past that, in the pin's 527.057850
/// and 538.918368 at `t = 10`. So it is at 12; at 25 the tip's walls run through
/// the body's others, and it is refused. A disc
/// 8 to the outside of the bend builds at `A (L cos g + 2 * 8 g)`. The same disc to the inside
/// turns back whole, so its near and far walls cross, and it is refused with the bend named.
#[test]
fn a_leaning_profile_builds_until_its_walls_cross() {
    leaning_profiles(false);
}

/// The same, every sampled body given the full check too: the rational lens and the profile
/// facing back are other fitted bodies than the lens of arcs, which alone has it above.
#[test]
#[ignore = "PF6925: the full check of each sampled lens, 6 to 28 s: CI's slow tier"]
fn every_sampled_leaning_profile_passes_the_full_check() {
    leaning_profiles(true);
}

fn leaning_profiles(all_full: bool) {
    for (x1, rho, before, past, pin) in [
        (0.5_f64, 25.0 / 3.0, 7.95_f64, 8.01_f64, 527.057_850),
        (1.0 / 3.0, 25.0 / 4.0, 6.1, 6.16, 538.918_368),
    ] {
        let at = |x: f64, k: f64| p3(x, 0.0, 5.0 * k / 3.0);
        let path = segs(vec![
            SpaceBezier::cubic([at(0.0, 0.0), at(x1, 1.0), at(1.0, 2.0), at(1.0, 3.0)]).unwrap(),
            SpaceBezier::cubic([at(1.0, 3.0), at(1.0, 4.0), at(x1, 5.0), at(0.0, 6.0)]).unwrap(),
        ]);
        let g = fmath::atan2(3.0 * x1, 5.0);
        let cos = fmath::cos(g);
        let length = polyline_length(&path);
        assert!(before < rho * cos && rho * cos < past);
        let ahead = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let back = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap();
        // square to the path where it starts
        let t0 = Vec3::new(fmath::sin(g), 0.0, cos);
        let square = Frame::new(Point3::ORIGIN, t0, Vec3::Y).unwrap();
        let on = |region: &Region, plane: &Frame, proofs: Proofs| {
            let d = doc();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            sweep_point_path(
                region,
                plane,
                &path,
                &PathFrame::Shaped(Shape::PLAIN),
                &mut cx,
                &mut Budget::unlimited(),
            )
            .map(|made| made.body)
        };
        let builds = |region: &Region, plane: &Frame, proofs: Proofs, want: f64, what: &str| {
            let body = on(region, plane, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            // the full check of a sampled lens takes 6 to 28 s, of a proved one under 1 s: below,
            // one sampled lens for each path has it
            if all_full || proofs == Proofs::Prove {
                full(&body, what);
            } else {
                solid(&body);
            }
            near(volume(&body), want, 1e-6, what);
            body
        };
        let folds = |region: &Region, proofs: Proofs, shown: Option<bool>, r: f64, what: &str| {
            // a reach past the bend the path starts with is refused there: a cubic's from its
            // first three points, 3/2 |d|^3 / |d x e|
            let (d, e) = (at(x1, 1.0) - at(0.0, 0.0), at(1.0, 2.0) - at(x1, 1.0));
            let first = 1.5 * d.length_squared() * d.length() / d.cross(e).length();
            let (rho, place) = if r / cos > first {
                (first, 0.0)
            } else {
                (rho, 0.5)
            };
            let e = on(region, &ahead, proofs).unwrap_err();
            let PathSweepCause::Make(MakeError::Refused(Refusal::Law(scx_make::LawFault::Folds {
                stop: scx_make::Stop::At(stop),
                radius,
                reach,
                needs,
                crosses,
            }))) = e
            else {
                panic!("{what}: {e:?}");
            };
            near(radius, rho, 1e-6, what);
            near(reach, r, 1e-6, what);
            near(needs, r / cos, 1e-6, what);
            near(stop, place, 1e-3, what);
            assert!(shown.is_none_or(|s| s == crosses), "{what}: {crosses}");
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for free in [false, true] {
                for t in [before, past, 10.0, 12.0, 25.0] {
                    let what = format!("x1 {x1}, reach {t}, free {free}, {proofs:?}");
                    let (region, area) = lens(t, 2.0, free);
                    let want = area * length * cos;
                    if t == 10.0 {
                        near(want, pin, 1e-7, &what);
                    }
                    if t < 25.0 {
                        let body = builds(&region, &ahead, proofs, want, &what);
                        if t == 10.0 && !free && proofs == Proofs::Sample && !all_full {
                            full(&body, &what);
                        }
                        if t == 10.0 {
                            builds(&region, &back, proofs, want, &what);
                        }
                    } else {
                        folds(&region, proofs, None, t, &what);
                    }
                }
                // a disc to one side of the path
                let disc = |x: f64| {
                    let (c, r) = (Point2::new(x, 0.0), 1.5);
                    let loops = if free {
                        let on = |i: f64, j: f64| Point2::new(x + i * r, j * r);
                        [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
                            .map(|(i, j)| {
                                let (from, mid, to) = (on(i, j), on(i - j, j + i), on(-j, i));
                                Segment::rational(from, mid, to, FRAC_1_SQRT_2).unwrap()
                            })
                            .to_vec()
                    } else {
                        vec![Segment::circle(c, r, Sense::Forward)]
                    };
                    Region::new(loops, Vec::new(), doc().resolution()).unwrap()
                };
                let what = format!("x1 {x1}, a disc to one side, free {free}, {proofs:?}");
                let want = PI * 2.25 * (length * cos + 16.0 * g);
                builds(&disc(8.0), &ahead, proofs, want, &what);
                folds(&disc(-8.0), proofs, Some(true), 9.5, &what);
            }
            // square to the path: just inside the bend it builds, just past it is refused
            let what = format!("x1 {x1}, square, {proofs:?}");
            let inside = PI * (0.98 * rho) * (0.98 * rho) * length;
            builds(&circle(0.98 * rho), &square, proofs, inside, &what);
            let e = on(&circle(1.02 * rho), &square, proofs).unwrap_err();
            assert!(
                matches!(
                    e,
                    PathSweepCause::Make(MakeError::Refused(Refusal::TightArc { .. }))
                ),
                "{what}: {e:?}"
            );
        }
    }
}

/// PF6369: an open profile leaning on the bow of [`a_leaning_profile_builds_until_its_walls_cross`]
/// (`x1 = 1/2`), its first and last lines both rising through the heights 0.2 to 0.9. At `x =
/// -14` and `-12` their tracks cross in the bend, and the sheet is refused; at `-10` and
/// `-8.5` they keep clear and it builds, though its sections turn back there past 7.98.
#[test]
fn an_open_leaning_profile_s_ends_are_not_one_wall() {
    let at = |x: f64, k: f64| p3(x, 0.0, 5.0 * k / 3.0);
    let path = segs(vec![
        SpaceBezier::cubic([at(0.0, 0.0), at(0.5, 1.0), at(1.0, 2.0), at(1.0, 3.0)]).unwrap(),
        SpaceBezier::cubic([at(1.0, 3.0), at(1.0, 4.0), at(0.5, 5.0), at(0.0, 6.0)]).unwrap(),
    ]);
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let hook = |first: f64, last: f64| {
        let points = [
            (first, 0.2),
            (first, 1.5),
            (0.0, 2.0),
            (0.0, -1.0),
            (-6.0, -1.5),
            (last, 0.0),
            (last, 0.9),
        ]
        .map(|(x, y)| Point2::new(x, y));
        let lines = points.windows(2).map(|w| Segment::line(w[0], w[1]));
        Polycurve::new(lines.collect(), doc().resolution()).unwrap()
    };
    let open = |chain: &Polycurve, budget: &mut Budget| {
        let (d, settings) = (doc(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let frame = PathFrame::Shaped(Shape::PLAIN);
        sweep_point_path_open(chain, &plane, &path, &frame, &mut cx, budget)
    };
    let e = open(&hook(-14.0, -12.0), &mut Budget::unlimited()).unwrap_err();
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Law(
                scx_make::LawFault::Folds { .. }
            )))
        ),
        "{e:?}"
    );
    let mut budget = Budget::unlimited();
    let made = open(&hook(-10.0, -8.5), &mut budget).unwrap();
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(&made.body, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(made.body.faces().count(), 6);
    // the proof is the operation's work, and the first of it (it ends between 28,890 and 28,900
    // units: a pair is charged for each of the 32 parts the path is read in, PF11780), then the
    // stations (to 29000, PF6801), then the search of the sheet for a place where it passes
    // through itself (PF10040): a budget that ends in any of them says so
    let all = budget.used();
    assert!(all > 29_000 + 4173, "{all}");
    for (limit, name) in [
        (2000, "property_exhausted"),
        (28_950, "exhausted"),
        ((29_000 + all) / 2, "exhausted"),
        (all - 1, "exhausted"),
    ] {
        let e = open(&hook(-10.0, -8.5), &mut Budget::new(limit)).unwrap_err();
        assert_eq!(e.name(), name, "{limit} of {all}: {e:?}");
    }
}

/// A path of cubics round a 100 x 60 rectangle from the middle of its lower side, the corners
/// quarter turns (a cubic's, off a circle by 0.03 %) of the radii `corner`, that comes back
/// over its start `s` higher, along the direction it left in.
fn round_and_back(corner: [f64; 4], s: f64) -> PointPath {
    let k = 0.552_284_749_830_793_4;
    let line = |a: [f64; 2], b: [f64; 2]| {
        let at = |t: f64| p3(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), 0.0);
        SpaceBezier::cubic([at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)]).unwrap()
    };
    let turns = [
        ([50.0, 0.0], [1.0, 0.0], [0.0, 1.0]),
        ([50.0, 60.0], [0.0, 1.0], [-1.0, 0.0]),
        ([-50.0, 60.0], [-1.0, 0.0], [0.0, -1.0]),
        ([-50.0, s], [0.0, -1.0], [1.0, 0.0]),
    ];
    let mut at = [0.0, 0.0];
    let mut spans = Vec::new();
    for ((c, from, to), r) in turns.into_iter().zip(corner) {
        let on = |d: [f64; 2], by: f64| [c[0] + d[0] * by, c[1] + d[1] * by];
        let (a, b) = (on(from, -r), on(to, r));
        spans.push(line(at, a));
        let p = [a, on(from, -r * (1.0 - k)), on(to, r * (1.0 - k)), b];
        spans.push(SpaceBezier::cubic(p.map(|q| p3(q[0], q[1], 0.0))).unwrap());
        at = b;
    }
    spans.push(line(at, [0.0, s]));
    segs(spans)
}

/// A tube of radius 5 that goes once round and ends over its own start (PF3287, t2's control on
/// batch 1222iH): no bend is tight, so nothing local is wrong, but 2.5 off the start its end
/// disc overlaps the start's in one plane. Refused by name. Asked to keep its folds, it is
/// refused all the same: with none to mark, and with one marked at a corner of radius 3 a
/// hundred away. Twelve off, clear of its start, it is the tube of its path's length.
#[test]
fn a_tube_that_ends_over_its_own_start_is_refused() {
    use scx_make::loft::{LoftError, LoftRefusal};
    use scx_paths::{SweepFold, sweep_point_path_with};
    let made = |corner: [f64; 4], s: f64, fold: SweepFold| {
        run(|cx| {
            sweep_point_path_with(
                &circle(5.0),
                &[],
                &plane(Point3::ORIGIN, Vec3::X),
                &round_and_back(corner, s),
                &PathFrame::Shaped(Shape::PLAIN),
                fold,
                cx,
                &mut Budget::unlimited(),
            )
            .map(|m| (m.body, m.faces.folds.len()))
        })
    };
    let on_cap = |r: Result<(Brep, usize), PathSweepCause>| {
        assert!(
            matches!(
                r,
                Err(PathSweepCause::Make(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::BackOnCap { .. }
                ))))
            ),
            "{:?}",
            r.map(|(_, folds)| folds)
        );
    };
    let (wide, tight) = ([20.0; 4], [20.0, 3.0, 20.0, 20.0]);
    on_cap(made(wide, 2.5, SweepFold::Refuse));
    on_cap(made(wide, 2.5, SweepFold::Allow));
    on_cap(made(tight, 2.5, SweepFold::Allow));
    let (_, folds) = made(tight, 12.0, SweepFold::Allow).unwrap();
    assert_eq!(folds, 1);
    let (b, folds) = made(wide, 12.0, SweepFold::Refuse).unwrap();
    assert_eq!(folds, 0);
    let sides = 2.0 * 100.0 + 60.0 + 48.0 - 8.0 * 20.0;
    near(
        volume(&b),
        25.0 * PI * (sides + 2.0 * PI * 20.0),
        1e-3,
        "tube round and back",
    );
}

/// PF6916: an open chain round the same stadium is one sheet of walls, a wall a segment and run
/// under the pin's stations as a region's are, though no seam crosses it from edge to edge where
/// the path closes. Upright 1.5 on the path and 0.8 inward from it: `1.5 L` and, the path turning
/// once, `0.8 L - 0.8^2 pi`.
#[test]
fn a_chain_round_a_smooth_closed_path_is_cut_where_its_runs_meet() {
    let rho = 5.0_f64;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let line = |a: Point3, b: Point3| cubic([a, a.lerp(b, 1.0 / 3.0), a.lerp(b, 2.0 / 3.0), b]);
    let quarter = |c: Point3, a: Vec3, b: Vec3| {
        let (from, to) = (c + a * rho, c + b * rho);
        cubic([from, from + b * h, to + a * h, to])
    };
    let (x, y) = (Vec3::X, Vec3::Y);
    let (c0, c1) = (p3(0.0, rho, 0.0), p3(3.0, rho, 0.0));
    let bends = [
        quarter(c1, -y, x),
        quarter(c1, x, y),
        line(p3(3.0, 2.0 * rho, 0.0), p3(0.0, 2.0 * rho, 0.0)),
        quarter(c0, y, -x),
        quarter(c0, -x, -y),
    ];
    let at = [(0.0, -1.0), (0.0, 0.5), (0.8, 0.5)].map(|(x, y)| Point2::new(x, y));
    let chain = Polycurve::new(
        vec![Segment::line(at[0], at[1]), Segment::line(at[1], at[2])],
        doc().resolution(),
    )
    .unwrap();
    let (a, b) = (Point3::ORIGIN, p3(3.0, 0.0, 0.0));
    for start in [0.0, 1.5] {
        let m = p3(start, 0.0, 0.0);
        let mut spans = vec![line(m, b)];
        spans.extend(bends);
        if start > 0.0 {
            spans.push(line(a, m));
        }
        let path = segs(spans);
        let plane = Frame::new(m, x, y).unwrap();
        for (proofs, runs) in [(Proofs::Prove, 1), (Proofs::Sample, 4)] {
            let what = format!("from {start}, {proofs:?}");
            let d = doc();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let body = sweep_point_path_open(
                &chain,
                &plane,
                &path,
                &PathFrame::Shaped(Shape::PLAIN),
                &mut cx,
                &mut Budget::unlimited(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
            assert_eq!(body.faces().count(), 2 * runs, "{what}");
            let report = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
            assert!(report.list.is_empty(), "{what}: {:?}", report.list);
            assert_eq!(report.class, scx_check::Class::Sheet, "{what}");
            let area = scx_mass::area(
                &body,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            near(area, 2.3 * polyline_length(&path) - 0.64 * PI, 1e-6, &what);
        }
    }
}

/// PF6801: the walls crease where the path's curvature jumps, whatever law carries the profile,
/// and the skin is cut there. An S-curve of two cubic quarters of radius 5 (the curvature
/// turning over, 0.39 in all, at the joint). A disc leaning 30 or 70 degrees keeps its crease
/// (18 and 32 degrees) under a twist of a millionth of a degree or a scale of `1 + 1e-9`: as
/// many walls along the path as with no law, and `pi r^2 L cos(lean)`, where one skin across
/// the joint was off by 2.6e-6 to 4.4e-5. Square to the path nothing creases by the plain
/// frame, nor a disc however it is twisted (it slides round in its own wall), nor a profile
/// kept parallel; a square twisted a quarter turn and a disc halved do. The centre stays on
/// the path, so each body is `A cos(lean) L (1 + e + e^2) / 3`, `e` the end scale.
#[test]
fn a_skin_is_cut_where_its_walls_crease_whatever_carries_it() {
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let rho = 5.0_f64;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let path = segs(vec![
        cubic([
            p3(0.0, 0.0, 0.0),
            p3(h, 0.0, 0.0),
            p3(rho, rho - h, 0.0),
            p3(rho, rho, 0.0),
        ]),
        cubic([
            p3(rho, rho, 0.0),
            p3(rho, rho + h, 0.0),
            p3(2.0 * rho - h, 2.0 * rho, 0.0),
            p3(2.0 * rho, 2.0 * rho, 0.0),
        ]),
    ]);
    let length = polyline_length(&path);
    let region = Region::new(square(1.2), Vec::new(), doc().resolution()).unwrap();
    // the profile, its area and its curves
    let (disc, square) = ((circle(1.54), PI * 1.54 * 1.54, 1), (region, 5.76, 4));
    let degree = PI / 180.0;
    let by = |twist: f64, end_scale: f64| Shape {
        twist,
        end_scale,
        ..Shape::PLAIN
    };
    // a scale makes a leaning circle ellipses, still one closed wall a piece (PF7366)
    for ((region, area, curves), lean, shape, pieces) in [
        (&disc, 30.0_f64, Shape::PLAIN, 2),
        (&disc, 30.0, by(1e-6 * degree, 1.0), 2),
        (&disc, 30.0, by(0.0, 1.0 + 1e-9), 2),
        (&disc, 30.0, by(90.0 * degree, 1.0), 2),
        (&disc, 70.0, by(1e-6 * degree, 1.0), 2),
        (&disc, 70.0, by(0.0, 1.0 + 1e-9), 2),
        (&square, 0.0, Shape::PLAIN, 1),
        (&square, 0.0, by(1e-6 * degree, 1.0), 1),
        (&square, 0.0, by(90.0 * degree, 1.0), 2),
        (&disc, 0.0, by(90.0 * degree, 1.0), 1),
        (&disc, 0.0, by(0.0, 0.5), 2),
    ] {
        let th = lean.to_radians();
        let n = Vec3::new(fmath::cos(th), fmath::sin(th), 0.0);
        let plane = Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap();
        let e = shape.end_scale;
        let want = area * length * fmath::cos(th) * (1.0 + e + e * e) / 3.0;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("lean {lean}, {shape:?}, {proofs:?}");
            let d = doc();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let body = sweep_point_path(
                region,
                &plane,
                &path,
                &PathFrame::Shaped(shape),
                &mut cx,
                &mut Budget::unlimited(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
            assert_eq!(body.faces().count(), curves * pieces + 2, "{what}");
            full(&body, &what);
            near(volume(&body), want, 3e-7, &what);
        }
    }
}

/// A line of 3 into a cubic quarter of radius 5, flat on z = 0.
fn line_into_quarter() -> Vec<SpaceBezier> {
    let rho = 5.0_f64;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    vec![
        cubic([1.0, 2.0, 3.0, 4.0].map(|x| p3(x - 1.0, 0.0, 0.0))),
        cubic([
            p3(3.0, 0.0, 0.0),
            p3(3.0 + h, 0.0, 0.0),
            p3(3.0 + rho, rho - h, 0.0),
            p3(3.0 + rho, rho, 0.0),
        ]),
    ]
}

/// PF6801: guide rails carry the same crease. A disc of radius 1.54 leaning 70 degrees on a line
/// into a quarter, a rail 3 above the path all along: nothing sizes or turns it past the plain
/// frame, so the wall creases at the joint and the body is `pi r^2 L cos 70`; one skin across
/// it was 2.9e-5 over. A rail's own corner creases the walls too, where the path has no joint:
/// a square of side 1 up a straight path of 8, its rail 3 off for 4 and then rising to 6,
/// is a prism of 4 and a frustum of ends 1 and 4, `4 + 4 (1 + 2 + 4) / 3`.
#[test]
fn a_skin_by_rails_is_cut_at_the_path_s_joint_and_the_rail_s_corner() {
    let spans = line_into_quarter();
    let path = segs(spans.clone());
    let up = |q: Point3| [q.x, q.y, q.z + 3.0];
    let points = [spans[0], spans[1]]
        .iter()
        .flat_map(|b| {
            b.ctrl()
                .iter()
                .map(|&[x, y, z, w]| up(p3(x / w, y / w, z / w)))
        })
        .enumerate()
        .filter(|(i, _)| *i != 4)
        .map(|(_, q)| q)
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let above = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
    let th = 70.0_f64.to_radians();
    let n = Vec3::new(fmath::cos(th), fmath::sin(th), 0.0);
    let plane = Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap();
    let rails = Rails::One(Rail::Nurbs(Arc::new(above)));
    let (b, _, _) = railed(&circle(1.54), &plane, &path, &rails, RailFit::Scale).unwrap();
    assert_eq!(b.faces().count(), 4);
    full(&b, "parallel rail");
    let want = PI * 1.54 * 1.54 * polyline_length(&path) * fmath::cos(th);
    near(volume(&b), want, 3e-7, "parallel rail");

    let straight = [0.0, 8.0 / 3.0, 16.0 / 3.0, 8.0].map(|x| p3(x, 0.0, 0.0));
    let path = segs(vec![SpaceBezier::cubic(straight).unwrap()]);
    let rail = polyline_rail(&[p3(0.0, 0.0, 3.0), p3(4.0, 0.0, 3.0), p3(8.0, 0.0, 6.0)]);
    let sq = Region::new(square(0.5), Vec::new(), doc().resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let (b, _, _) = railed(&sq, &plane, &path, &Rails::One(rail), RailFit::Scale).unwrap();
    assert_eq!(b.faces().count(), 10);
    full(&b, "rail with a corner");
    near(volume(&b), 4.0 + 28.0 / 3.0, 1e-9, "rail with a corner");
}

/// PF6917: a square of half width 1.2 kept upright to `(0, 1, 1)` along a line into a quarter
/// of radius 5 spins about the path as it bends. Leaning 70 degrees, one of its corners runs
/// back through its own section on the quarter (at -0.031 of the path's speed, closed form):
/// refused, where it was built and called clean. At 65 the least is +0.066: built, `A L cos 65`,
/// its centre on the path.
#[test]
fn a_leaning_profile_kept_upright_is_refused_where_it_folds() {
    let path = segs(line_into_quarter());
    let sq = Region::new(square(1.2), Vec::new(), doc().resolution()).unwrap();
    let along = Vec3::new(0.0, 1.0, 1.0).normalized().unwrap();
    let shape = Shape {
        orientation: Orientation::Direction {
            along,
            least_sine: 1e-6,
        },
        ..Shape::PLAIN
    };
    let leaning = |lean: f64| {
        let th = lean.to_radians();
        let n = Vec3::new(fmath::cos(th), fmath::sin(th), 0.0);
        Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap()
    };
    let e = sweep(&sq, &leaning(70.0), &path, shape).unwrap_err();
    assert_eq!(e.name(), "sweep_law", "{e:?}");
    let (b, _, _) = sweep(&sq, &leaning(65.0), &path, shape).unwrap();
    full(&b, "65");
    let want = 5.76 * polyline_length(&path) * fmath::cos(65.0_f64.to_radians());
    near(volume(&b), want, 3e-7, "65");
}

/// PF6801, PF6916: a square of half width 1.2 twisted once round a stadium creases at its four
/// joints (by up to 4.5 degrees), wherever the path starts: at a joint, in the middle of a
/// straight, or a thousandth from a joint, where the sections before the start and after it
/// are one piece. Twisted a quarter turn each side lands on the next, so its wall ends at the
/// start too.
/// The centre stays on the path: `A L`.
#[test]
fn a_twisted_skin_round_a_smooth_closed_path_is_cut_at_its_creases() {
    let rho = 5.0_f64;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    let cubic = |c: [Point3; 4]| SpaceBezier::cubic(c).unwrap();
    let line = |a: Point3, b: Point3| cubic([a, a.lerp(b, 1.0 / 3.0), a.lerp(b, 2.0 / 3.0), b]);
    let quarter = |c: Point3, a: Vec3, b: Vec3| {
        let (from, to) = (c + a * rho, c + b * rho);
        cubic([from, from + b * h, to + a * h, to])
    };
    let (x, y) = (Vec3::X, Vec3::Y);
    let (c0, c1) = (p3(0.0, rho, 0.0), p3(3.0, rho, 0.0));
    let bends = [
        quarter(c1, -y, x),
        quarter(c1, x, y),
        line(p3(3.0, 2.0 * rho, 0.0), p3(0.0, 2.0 * rho, 0.0)),
        quarter(c0, y, -x),
        quarter(c0, -x, -y),
    ];
    let (a, b) = (Point3::ORIGIN, p3(3.0, 0.0, 0.0));
    let sq = Region::new(square(1.2), Vec::new(), doc().resolution()).unwrap();
    for start in [0.0, 1.5, 0.001] {
        let m = p3(start, 0.0, 0.0);
        let mut spans = vec![line(m, b)];
        spans.extend(bends);
        if start > 0.0 {
            spans.push(line(a, m));
        }
        let path = segs(spans);
        let plane = Frame::new(m, x, y).unwrap();
        for turns in [1.0, 0.25] {
            let what = format!("from {start}, {turns} turns");
            let shape = Shape {
                twist: turns * 2.0 * PI,
                ..Shape::PLAIN
            };
            let (body, _, _) =
                sweep(&sq, &plane, &path, shape).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            // a side that comes back onto the next one ends at the start, cut or not
            let runs = if turns < 1.0 && start > 0.0 { 5 } else { 4 };
            assert_eq!(body.faces().count(), 4 * runs, "{what}");
            full(&body, &what);
            near(volume(&body), 5.76 * polyline_length(&path), 1e-6, &what);
        }
    }
}

/// Issue 638: a point path that comes back through its first leg, square, is one body, what the two
/// legs share in it once: `16 / 3` for a round bar and 2 by 2 by 2 for a square one, 2 across.
/// Lifted 4 over the first leg, the same path is its area times its length. A square tube, 2 across
/// and its bore 1, is united too: its walls share `8 - 4 + 1`.
#[test]
fn a_point_path_that_crosses_itself_is_united() {
    let square_bar = Region::new(square(1.0), Vec::new(), doc().resolution()).unwrap();
    let points = |up: f64| PointPath {
        pieces: vec![PathPiece::Polyline(vec![
            p3(0.0, 0.0, 0.0),
            p3(20.0, 0.0, 0.0),
            p3(20.0, 10.0, up),
            p3(10.0, 10.0, up),
            p3(10.0, -10.0, up),
        ])],
    };
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    for (name, bar, area, shared) in [
        ("disc", circle(1.0), PI, 16.0 / 3.0),
        ("square", square_bar, 4.0, 8.0),
    ] {
        for (up, shared) in [(0.0, shared), (4.0, 0.0)] {
            let (body, ..) = sweep(&bar, &at, &points(up), Shape::PLAIN).unwrap();
            full(&body, name);
            let length = 50.0 + fmath::hypot(10.0, up);
            near(volume(&body), area * length - shared, 1e-9, name);
        }
    }
    let holes = vec![square(0.5)];
    let tube = Region::new(square(1.0), holes, doc().resolution()).unwrap();
    let (body, ..) = sweep(&tube, &at, &points(0.0), Shape::PLAIN).unwrap();
    full(&body, "tube");
    near(volume(&body), 3.0 * 60.0 - 5.0, 1e-9, "tube");
}

/// A tube swept as a sheet along a line, a sharp corner, a second line, three quarters of a turn and
/// a last line that comes back through the second one beside the corner: every wall stays whole, so
/// the area is the circle's length times the path's. The mitre at the corner cuts only the two runs
/// that meet there.
#[test]
fn a_sheet_swept_back_beside_a_sharp_corner_keeps_its_walls() {
    for (r, second, turn) in [(1.0, 6.0, 3.5), (0.5, 6.0, 3.5), (1.0, 6.0, 4.0)] {
        let y = 18.0;
        let back = second - turn;
        let quarter_turns = -1.5 * PI;
        let path = PointPath {
            pieces: vec![PathPiece::Segs(vec![
                PathSeg::Line {
                    a: Point3::ORIGIN,
                    b: p3(0.0, y, 0.0),
                },
                PathSeg::Line {
                    a: p3(0.0, y, 0.0),
                    b: p3(second, y, 0.0),
                },
                PathSeg::Arc {
                    a: p3(second, y, 0.0),
                    centre: p3(second, y - turn, 0.0),
                    axis: Vec3::Z,
                    angle: quarter_turns,
                },
                PathSeg::Line {
                    a: p3(back, y - turn, 0.0),
                    b: p3(back, y - turn + 14.0, 0.0),
                },
            ])],
        };
        let ring = vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
        let chain = Polycurve::new(ring, doc().resolution()).unwrap();
        let at = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
        let (body, _, area) = sheet_of(&chain, &at, &path);
        assert_eq!(body.faces().count(), 4, "one wall a piece");
        let length = y + second - quarter_turns * turn + 14.0;
        near(area, 2.0 * PI * r * length, 1e-9, "walls");
    }
}
