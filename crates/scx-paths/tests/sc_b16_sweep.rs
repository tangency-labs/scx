// Written for solidcorex. Apache-2.0.
//! SolidCraft's path-sweep tests (PF3018 batch B16): `crates/kernel-solidcore/src/sweep_path.rs`
//! (polylines in space, the slanted profile at every mitre, the frustum of an end scale, the
//! twist, the parallel and direction orientations) and `crates/kernel-solidcore/src/
//! sweep_rails_tests.rs` (guide rails), restated on `sweep_point_path` and
//! `sweep_point_path_open`, each judged against its closed form.
//!
//! The application measured on meshes (tolerances of 2e-3 to 3e-2); scx measures the exact
//! walls, so the closed forms are held tighter where the walls are exact (lines and arcs) and to
//! the application's bound where they are a skin through stations (Sampled, `Owed::PathSkin`).
//! Removed from the application's tests, on purpose: the counts of union operands of
//! `a_rail_along_a_dense_polyline_joins_its_runs_in_a_balanced_union` (the application's
//! SMLib wrapper's instrumentation, not geometry), and the "three rails" and "rails with a twist
//! or scale" refusals of `rails_the_sweep_cannot_follow_are_refused` (a `PathFrame` cannot hold
//! either: `Rails` is one or two, rails and a `Shape` are separate variants).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // closed forms in std's libm; the tested paths use fmath
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{
    LawFault, MakeError, Orientation, PathFrame, Rail, RailFault, RailFit, Rails, Refusal, Shape,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PointPath, sweep_point_path, sweep_point_path_open,
};
use scx_planar::{Polycurve, Region, Segment};

fn doc() -> Document {
    Document::default()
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

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn unit(v: Vec3) -> UnitVec3 {
    v.normalized().unwrap()
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn sheet_area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want} (relative {rel:e})"
    );
}

/// The body is one valid solid (`Class::Sheet` for a sheet).
fn checked(body: &Brep, class: scx_check::Class) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, class);
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn circle(r: f64) -> Region {
    region(
        vec![Segment::circle(p2(0.0, 0.0), r, Sense::Forward)],
        vec![],
    )
}

fn square_loop(h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect()
}

fn square(h: f64) -> Region {
    region(square_loop(h), vec![])
}

/// SolidCraft's `Plane::XY`.
fn xy() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The plane at `at` square to `t` (SolidCraft's `Plane::from_normal`).
fn from_normal(at: Point3, t: Vec3) -> Frame {
    let hint = if t.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at, t, hint).unwrap()
}

fn polyline(points: Vec<Point3>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Polyline(points)],
    }
}

fn segs(s: Vec<PathSeg>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(s)],
    }
}

/// The z axis from 0 to `h`, one line.
fn up(h: f64) -> PointPath {
    segs(vec![PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(0.0, 0.0, h),
    }])
}

fn shaped(orientation: Orientation, twist: f64, end_scale: f64) -> PathFrame {
    PathFrame::Shaped(Shape {
        orientation,
        twist,
        end_scale,
    })
}

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn solid_by(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
) -> Result<Brep, PathSweepCause> {
    run(|cx| {
        sweep_point_path(region, plane, path, frame, cx, &mut Budget::unlimited()).map(|m| m.body)
    })
}

fn sheet_by(
    chain: &Polycurve,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
) -> Result<Brep, PathSweepCause> {
    run(|cx| {
        sweep_point_path_open(chain, plane, path, frame, cx, &mut Budget::unlimited())
            .map(|m| m.body)
    })
}

fn chain(s: Vec<Segment>) -> Polycurve {
    Polycurve::new(s, doc().resolution()).unwrap()
}

/// A polyline rail (a degree 1 NURBS curve through the points); two points are a line.
fn rail(at: &[Point3]) -> Rail {
    if let [from, to] = *at {
        return Rail::Line { from, to };
    }
    let n = at.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    let points = at.iter().map(|q| [q.x, q.y, q.z]).collect();
    let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    Rail::Nurbs(Arc::new(c))
}

fn railed(rails: Rails, fit: RailFit) -> PathFrame {
    PathFrame::Railed { rails, fit }
}

/// Points along every edge curve of `b`, `n` a curve.
fn edge_points(b: &Brep, n: u32) -> Vec<Vec<Point3>> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => Some(
                (0..=n)
                    .map(|i| {
                        curve
                            .point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                    })
                    .collect(),
            ),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// The box of `b`'s edges, by points along them.
fn edge_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p3(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for q in edge_points(b, 400).into_iter().flatten() {
        lo = p3(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p3(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    (lo, hi)
}

fn polyline_length(p: &[Point3]) -> f64 {
    p.windows(2).map(|w| w[0].distance(w[1])).sum()
}

/// SolidCraft's `sweeps_along_3d_paths` (`sweep_path.rs`): a circle of radius 2 along a
/// 41-point polyline on a quarter of a helix-like curve, mitred at each point, is
/// `area x length` (a mitre loses on the inside what it gains on the outside); a wall per line
/// and two caps. A holed square (6 x 6 less 2 x 2) along an L of two 20 mm legs is
/// `32 x 40`. A path of one point, or with a point not finite, is refused.
#[test]
fn sweeps_along_3d_paths() {
    let path: Vec<Point3> = (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0 * FRAC_PI_2;
            p3(30.0 * t.sin(), 30.0 * (1.0 - t.cos()), 10.0 * t)
        })
        .collect();
    let len = polyline_length(&path);
    let plane = from_normal(path[0], path[1] - path[0]);
    let b = solid_by(&circle(2.0), &plane, &polyline(path), &PLAIN).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, PI * 4.0 * len, 1e-6, "tube volume");
    assert_eq!(
        b.faces().len(),
        40 + 2,
        "a wall along each line and two caps"
    );
    let ell = polyline(vec![
        Point3::ORIGIN,
        p3(0.0, 0.0, 20.0),
        p3(20.0, 0.0, 20.0),
    ]);
    let holed = region(
        square_loop(3.0),
        vec![
            square_loop(1.0)
                .iter()
                .rev()
                .map(Segment::reversed)
                .collect(),
        ],
    );
    let b = solid_by(&holed, &xy(), &ell, &PLAIN).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 32.0 * 40.0, 1e-9, "holed L volume");
    let one = solid_by(&holed, &xy(), &polyline(vec![Point3::ORIGIN]), &PLAIN);
    assert!(one.is_err(), "{one:?}");
    let nan = solid_by(
        &holed,
        &xy(),
        &polyline(vec![Point3::ORIGIN, p3(f64::NAN, 0.0, 0.0)]),
        &PLAIN,
    );
    assert!(nan.is_err(), "{nan:?}");
}

/// SolidCraft's `a_slanted_profile_meets_itself_at_every_mitre` (`sweep_path.rs`): a 4 x 4
/// square drawn flat on the XY plane, swept along a polyline rising steeply from it
/// (`(10 sin 0.2 i, 0, i)`, i = 0 to 20) whose lines are shorter than the slant: each line's
/// walls reach both its mitres, so the volume is the section square to the path times its
/// length, `16 cos(slant) L` (a line carried short of a mitre leaves a notch).
#[test]
#[ignore = "PF3091: a profile not square to a cornered path's start is refused Placement"]
fn a_slanted_profile_meets_itself_at_every_mitre() {
    let path: Vec<Point3> = (0..=20)
        .map(|i| p3((f64::from(i) * 0.2).sin() * 10.0, 0.0, f64::from(i)))
        .collect();
    let len = polyline_length(&path);
    let slant = unit(path[1] - path[0]).z;
    let b = solid_by(&square(2.0), &xy(), &polyline(path), &PLAIN).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        16.0 * slant * len,
        1e-6,
        "slanted volume",
    );
}

/// SolidCraft's `scaled_sweep_is_a_frustum` (`sweep_path.rs`): a circle of radius 10 swept 40
/// up a line to an end scale of a half is the cone frustum, its volume and lateral area
/// analytic; its end cap is the circle of radius 5; the sheet sweep of the circle's curve is
/// the lateral face alone.
#[test]
fn scaled_sweep_is_a_frustum() {
    let (big, h, k) = (10.0, 40.0, 0.5);
    let small = big * k;
    let frame = shaped(Orientation::Perpendicular, 0.0, k);
    let b = solid_by(&circle(big), &xy(), &up(h), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    let m = measure(&b);
    let volume = PI * h * (big * big + big * small + small * small) / 3.0;
    let lateral = PI * (big + small) * (h * h + (big - small).powi(2)).sqrt();
    let caps = PI * (big * big + small * small);
    near(m.volume, volume, 1e-6, "frustum volume");
    near(m.area - caps, lateral, 1e-6, "frustum lateral area");
    let top = edge_points(&b, 400)
        .into_iter()
        .flatten()
        .filter(|q| (q.z - h).abs() < 1e-6)
        .map(|q| q.x.hypot(q.y))
        .fold(0.0, f64::max);
    assert!((top - small).abs() < 1e-6, "end radius {top}");
    let rim = chain(vec![Segment::circle(p2(0.0, 0.0), big, Sense::Forward)]);
    let sheet = sheet_by(&rim, &xy(), &up(h), &frame).unwrap();
    checked(&sheet, scx_check::Class::Sheet);
    near(sheet_area(&sheet), lateral, 1e-6, "sheet lateral area");
}

/// The angles about the z axis at which `b`'s edges cross the plane at height `z`.
fn corner_angles(b: &Brep, z: f64) -> Vec<f64> {
    let mut out = Vec::new();
    for e in edge_points(b, 4000) {
        for w in e.windows(2) {
            let (a, c) = (w[0], w[1]);
            if (a.z - z) * (c.z - z) <= 0.0 && (a.z - c.z).abs() > 1e-9 {
                let t = (z - a.z) / (c.z - a.z);
                let (x, y) = (a.x + (c.x - a.x) * t, a.y + (c.y - a.y) * t);
                out.push(y.atan2(x));
            }
        }
    }
    out
}

/// SolidCraft's `twisted_sweep_turns_in_proportion` (`sweep_path.rs`): a 10 x 10 square swept
/// 40 up a line with a quarter turn of twist: the section a quarter, half and all the way up is
/// turned by that share of the twist (its corners, at 45 degrees and every quarter turn on,
/// turned with it), right hand about the path, and the volume is the prism's, 4000. One wall a
/// side and two caps.
#[test]
fn twisted_sweep_turns_in_proportion() {
    let (h, twist) = (40.0, 90f64.to_radians());
    let b = solid_by(
        &square(5.0),
        &xy(),
        &up(h),
        &shaped(Orientation::Perpendicular, twist, 1.0),
    )
    .unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 100.0 * h, 1e-6, "twisted prism volume");
    let off = |a: f64, want: f64| {
        let d = (a - want).rem_euclid(FRAC_PI_2);
        d.min(FRAC_PI_2 - d)
    };
    for (z, turned) in [(h / 2.0, twist / 2.0), (h, twist), (h / 4.0, twist / 4.0)] {
        let angles = corner_angles(&b, z);
        assert!(angles.len() >= 4, "seams at {z}: {angles:?}");
        for a in &angles {
            assert!(
                off(*a, FRAC_PI_4 + turned) < 0.2f64.to_radians(),
                "at {z}: {} vs {}",
                a.to_degrees(),
                (FRAC_PI_4 + turned).to_degrees()
            );
        }
    }
    // right hand about +z: the corner at 45 degrees reaches 135 degrees at the top
    let end = corner_angles(&b, h);
    assert!(
        end.iter()
            .any(|a| (a - (FRAC_PI_4 + twist)).abs() < 0.2f64.to_radians()),
        "{end:?}"
    );
    assert_eq!(b.faces().len(), 6);
}

/// The helicoid strip of SolidCraft's `twist_turns_about_the_path_whatever_the_profiles_plane`
/// (`sweep_path.rs`, solidcraft#12337): a line 20 long from the path, drawn on `plane`, swept 40
/// along x with a quarter turn of twist: its far end stands along z (the box reaches 20 in y
/// and z) and its area is the strip's, `40 int_0^20 sqrt(1 + (k r)^2) dr`, `k = (pi / 2) / 40`.
fn twisted_strip(name: &str, plane: &Frame, line: Segment) {
    let path = segs(vec![PathSeg::Line {
        a: Point3::ORIGIN,
        b: p3(40.0, 0.0, 0.0),
    }]);
    let k = FRAC_PI_2 / 40.0;
    let strip = |r: f64| 0.5 * r * (1.0 + (k * r).powi(2)).sqrt() + (k * r).asinh() / (2.0 * k);
    let area = 40.0 * strip(20.0);
    let frame = shaped(Orientation::Perpendicular, FRAC_PI_2, 1.0);
    let sheet = sheet_by(&chain(vec![line]), plane, &path, &frame)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    checked(&sheet, scx_check::Class::Sheet);
    let (_, hi) = edge_box(&sheet);
    assert!(
        (hi.z - 20.0).abs() < 0.05 && (hi.y - 20.0).abs() < 0.05,
        "{name}: y to {}, z to {}",
        hi.y,
        hi.z
    );
    near(sheet_area(&sheet), area, 1e-3, name);
}

/// The twisted strip drawn on the YZ plane, square to the path (sketch x along y, normal x).
#[test]
fn twist_turns_about_the_path_whatever_the_profiles_plane() {
    let yz = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    twisted_strip("YZ", &yz, Segment::line(p2(0.0, 0.0), p2(20.0, 0.0)));
}

/// The twisted strip drawn on the XY plane, the path's own plane: the twist turns it about the
/// path as on the YZ plane.
#[test]
#[ignore = "PF3091: a twisted profile drawn in the path's plane is refused Placement"]
fn twist_turns_about_the_path_drawn_in_the_path_s_plane() {
    twisted_strip("XY", &xy(), Segment::line(p2(0.0, 0.0), p2(0.0, 20.0)));
}

/// An eighth (`turn` = pi / 4) or a quarter of the circle of radius 30 in the XZ plane, from
/// the origin rising up z: 61 points.
fn arc_xz(turn: f64) -> Vec<Point3> {
    (0..=60)
        .map(|i| {
            let t = f64::from(i) / 60.0 * turn;
            p3(30.0 * (1.0 - t.cos()), 0.0, 30.0 * t.sin())
        })
        .collect()
}

/// SolidCraft's `parallel_sweep_keeps_the_profile_square_to_its_normal` (`sweep_path.rs`): a
/// 6 x 6 square kept as drawn along a polyline on an eighth of a circle of radius 30 (the path
/// ends leaning 45 degrees from the profile's normal): the volume is its area times the path's
/// rise, and the body tops out flat at the path's end. A path that turns to run along the
/// profile's plane (a quarter circle) is refused. SolidCraft's least crossing angle is 5
/// degrees.
#[test]
fn parallel_sweep_keeps_the_profile_square_to_its_normal() {
    let rise = 30.0 * FRAC_PI_4.sin();
    let frame = shaped(
        Orientation::Parallel {
            least_crossing: 5f64.to_radians(),
        },
        0.0,
        1.0,
    );
    let b = solid_by(&square(3.0), &xy(), &polyline(arc_xz(FRAC_PI_4)), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 36.0 * rise, 1e-6, "translated volume");
    let (lo, hi) = edge_box(&b);
    assert!(
        (hi.z - rise).abs() < 1e-6 && lo.z.abs() < 1e-6,
        "{lo:?} {hi:?}"
    );
    // the top is flat: its four corners at the path's end height
    let tops = b
        .vertices()
        .filter(|v| (v.point().z - rise).abs() < 1e-6)
        .count();
    assert!(tops >= 4, "flat top: {tops} vertices");
    let quarter = solid_by(&square(3.0), &xy(), &polyline(arc_xz(FRAC_PI_2)), &frame);
    assert!(quarter.is_err(), "{quarter:?}");
}

/// SolidCraft's `direction_orientation_follows_the_vector` (`sweep_path.rs`): a 6 x 6 square
/// kept square to y along a polyline on a quarter circle in the XZ plane: in a plane square to
/// the direction that is the rotation-minimising frame too, so the volume is the area times
/// the path's length and the sides facing +-y stay at y = +-3. A path running along the
/// direction is refused. SolidCraft's least sine is 1e-3. `plane` is the profile's.
fn upright_square(plane: &Frame) {
    let path = arc_xz(FRAC_PI_2);
    let len = polyline_length(&path);
    let frame = shaped(
        Orientation::Direction {
            along: unit(Vec3::Y),
            least_sine: 1e-3,
        },
        0.0,
        1.0,
    );
    let b = solid_by(&square(3.0), plane, &polyline(path), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 36.0 * len, 1e-6, "upright volume");
    let (lo, hi) = edge_box(&b);
    assert!(
        (hi.y - 3.0).abs() < 1e-6 && (lo.y + 3.0).abs() < 1e-6,
        "{lo:?} {hi:?}"
    );
    let along = shaped(
        Orientation::Direction {
            along: unit(Vec3::Z),
            least_sine: 1e-3,
        },
        0.0,
        1.0,
    );
    let e = solid_by(&square(3.0), &xy(), &up(10.0), &along);
    assert!(e.is_err(), "{e:?}");
}

/// The upright square drawn square to the polyline's first line (the case as scx takes it).
#[test]
fn direction_orientation_follows_the_vector() {
    let path = arc_xz(FRAC_PI_2);
    let first = path[1] - path[0];
    upright_square(&Frame::new(Point3::ORIGIN, first, Vec3::X).unwrap());
}

/// The upright square drawn on the XY plane, as the application draws it: half a step (0.75
/// degrees) off square to the polyline's first line.
#[test]
#[ignore = "PF3091: a profile not square to a cornered path's start is refused Placement"]
fn direction_orientation_follows_the_vector_drawn_flat() {
    upright_square(&xy());
}

/// The polyline z axis from 0 to 40 (the rails tests' `up`).
fn up_points() -> PointPath {
    polyline(vec![Point3::ORIGIN, p3(0.0, 0.0, 40.0)])
}

/// SolidCraft's `a_rail_closing_in_scales_a_circle_into_a_frustum` (`sweep_rails_tests.rs`):
/// a rail from the circle's edge at radius 10 in to radius 5 at the top scales the circle into
/// the frustum: volume `pi h (R^2 + R r + r^2) / 3`, area `pi (R + r)` times the slant height
/// and the two discs; the body ends at z = 40.
#[test]
fn a_rail_closing_in_scales_a_circle_into_a_frustum() {
    let frame = railed(
        Rails::One(rail(&[p3(10.0, 0.0, 0.0), p3(5.0, 0.0, 40.0)])),
        RailFit::Scale,
    );
    let b = solid_by(&circle(10.0), &xy(), &up_points(), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    let m = measure(&b);
    let volume = PI * 40.0 / 3.0 * (100.0 + 50.0 + 25.0);
    let area = PI * 15.0 * (40.0f64 * 40.0 + 25.0).sqrt() + PI * 100.0 + PI * 25.0;
    near(m.volume, volume, 2e-3, "frustum volume");
    near(m.area, area, 2e-3, "frustum area");
    let (_, hi) = edge_box(&b);
    assert!((hi.z - 40.0).abs() < 1e-9, "{hi:?}");
}

/// SolidCraft's `a_stretching_rail_widens_a_square_one_way` (`sweep_rails_tests.rs`): a
/// stretching rail from x = 5 out to x = 10 doubles the square's width along x by the top and
/// leaves its depth along y: sections `10 x 10 k` with `k = 1 + z / 40`, volume `100 40 1.5`.
#[test]
fn a_stretching_rail_widens_a_square_one_way() {
    let frame = railed(
        Rails::One(rail(&[p3(5.0, 0.0, 0.0), p3(10.0, 0.0, 40.0)])),
        RailFit::Stretch,
    );
    let b = solid_by(&square(5.0), &xy(), &up_points(), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(measure(&b).volume, 6000.0, 1e-3, "stretched volume");
    let (lo, hi) = edge_box(&b);
    assert!(
        (hi.x - 10.0).abs() < 1e-3 && (lo.x + 10.0).abs() < 1e-3,
        "{lo:?} {hi:?}"
    );
    assert!(
        (hi.y - 5.0).abs() < 1e-3 && (lo.y + 5.0).abs() < 1e-3,
        "{lo:?} {hi:?}"
    );
}

/// SolidCraft's `a_scaling_rail_grows_a_square_both_ways` (`sweep_rails_tests.rs`): the same
/// rail scaling evenly grows the square both ways, sections `100 k^2`, volume
/// `100 int (1 + z / 40)^2 dz = 100 40 7 / 3`; the box reaches y = 10.
#[test]
fn a_scaling_rail_grows_a_square_both_ways() {
    let frame = railed(
        Rails::One(rail(&[p3(5.0, 0.0, 0.0), p3(10.0, 0.0, 40.0)])),
        RailFit::Scale,
    );
    let b = solid_by(&square(5.0), &xy(), &up_points(), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        100.0 * 40.0 * 7.0 / 3.0,
        2e-3,
        "scaled volume",
    );
    let (_, hi) = edge_box(&b);
    assert!((hi.y - 10.0).abs() < 1e-3, "{hi:?}");
}

/// SolidCraft's `a_parallel_rail_along_a_curved_path_keeps_the_section`
/// (`sweep_rails_tests.rs`): along a quarter circle of radius 30 (one arc), a rail 5 mm out
/// from the path (a 181-point polyline on the quarter circle of radius 35) leaves the circle of
/// radius 5 as it is: the quarter torus, `pi r^2 R pi / 2` (Pappus).
#[test]
fn a_parallel_rail_along_a_curved_path_keeps_the_section() {
    let path = segs(vec![PathSeg::Arc {
        a: Point3::ORIGIN,
        centre: p3(30.0, 0.0, 0.0),
        axis: Vec3::Y,
        angle: FRAC_PI_2,
    }]);
    let points: Vec<Point3> = (0..=180)
        .map(|i| {
            let a = FRAC_PI_2 * f64::from(i) / 180.0;
            p3(30.0 - 35.0 * a.cos(), 0.0, 35.0 * a.sin())
        })
        .collect();
    let frame = railed(Rails::One(rail(&points)), RailFit::Scale);
    let b = solid_by(&circle(5.0), &xy(), &path, &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        PI * 25.0 * 30.0 * FRAC_PI_2,
        1e-6,
        "quarter torus volume",
    );
}

/// The quarter circles of radius 30 (path) and 35 (rail) as 33-point polylines, 31 mitres.
fn dense_quarter(radius: f64) -> Vec<Point3> {
    let n = 32;
    (0..=n)
        .map(|i| {
            let a = FRAC_PI_2 * f64::from(i) / f64::from(n);
            p3(30.0 - radius * a.cos(), 0.0, radius * a.sin())
        })
        .collect()
}

/// SolidCraft's `a_rail_along_a_dense_polyline_joins_its_runs_in_a_balanced_union`
/// (`sweep_rails_tests.rs`, #14451) as scx takes it, the circle of radius 5 drawn square to
/// the first line: every run's rail chord is parallel to its path chord, so the rail keeps the
/// r5 circle, a mitred tube of volume `pi r^2 L` over the polyline's length `L` (the outer side
/// of a mitre gains what the inner loses). (The application's count of union operands, its
/// SMLib wrapper's, is not geometry and is not ported.)
#[test]
fn a_rail_along_a_dense_polyline_joins_its_runs_in_a_balanced_union() {
    let path = dense_quarter(30.0);
    let plane = Frame::new(Point3::ORIGIN, path[1] - path[0], Vec3::Y).unwrap();
    let frame = railed(Rails::One(rail(&dense_quarter(35.0))), RailFit::Scale);
    let b = solid_by(&circle(5.0), &plane, &polyline(path.clone()), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    near(
        measure(&b).volume,
        PI * 25.0 * polyline_length(&path),
        1e-6,
        "mitred tube volume",
    );
}

/// The application's case: the circle drawn flat on the XY plane at the path's start, tilted
/// half a step `d / 2` off the first line. Each run carries that section as it is, oblique
/// cylinders whose sections parallel to the profile are the r5 circle, volume
/// `pi r^2 L cos(d / 2)`.
#[test]
#[ignore = "PF3091: a profile not square to a cornered path's start is refused Placement"]
fn a_rail_along_a_dense_polyline_carries_a_profile_drawn_flat() {
    let frame = railed(Rails::One(rail(&dense_quarter(35.0))), RailFit::Scale);
    let b = solid_by(&circle(5.0), &xy(), &polyline(dense_quarter(30.0)), &frame).unwrap();
    checked(&b, scx_check::Class::Solid);
    let d = FRAC_PI_2 / 32.0;
    let length = 32.0 * 60.0 * (d / 2.0).sin();
    near(
        measure(&b).volume,
        PI * 25.0 * length * (d / 2.0).cos(),
        1e-6,
        "oblique runs' volume",
    );
}

/// SolidCraft's `two_rails_carry_a_line_between_arcs` (`sweep_rails_tests.rs`): two rails
/// bulging apart along arcs of radius 25 about `(-+5, 0, 20)`, through `x = +-10` at z = 0 and
/// z = 40 (401-point polylines), carry a line between them 40 up z: the sheet lies in the XZ
/// plane between the arcs, area `2 (a sqrt(R^2 - a^2) + R^2 asin(a / R)) - 400`, a = 20, scaled
/// or stretched.
#[test]
fn two_rails_carry_a_line_between_arcs() {
    let arc = |side: f64| -> Vec<Point3> {
        (0..=400)
            .map(|i| {
                let z = 40.0 * f64::from(i) / 400.0;
                let x = -5.0 + (625.0 - (z - 20.0) * (z - 20.0)).sqrt();
                p3(side * x, 0.0, z)
            })
            .collect()
    };
    let line = chain(vec![Segment::line(p2(-10.0, 0.0), p2(10.0, 0.0))]);
    let area = 2.0 * (20.0 * 15.0 + 625.0 * 0.8f64.asin()) - 400.0;
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let frame = railed(Rails::Two(rail(&arc(-1.0)), rail(&arc(1.0))), fit);
        let b = sheet_by(&line, &xy(), &up_points(), &frame)
            .unwrap_or_else(|e| panic!("{fit:?}: {e:?}"));
        checked(&b, scx_check::Class::Sheet);
        near(sheet_area(&b), area, 1e-3, &format!("{fit:?} area"));
        let (lo, hi) = edge_box(&b);
        assert!(
            lo.y.abs() < 1e-6 && hi.y.abs() < 1e-6,
            "{fit:?}: {lo:?} {hi:?}"
        );
    }
}

/// SolidCraft's `rails_the_sweep_cannot_follow_are_refused` (`sweep_rails_tests.rs`): a rail
/// with a point not finite (the rail is not made), a rail starting on the path, a rail that
/// stops short, two rails starting at the same point, and a straight rail along a path with a
/// corner (a rail must turn with the path at its corners) are each refused by name.
#[test]
fn rails_the_sweep_cannot_follow_are_refused() {
    let bad = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [f64::NAN, 0.0, 1.0]],
        None,
    );
    assert!(bad.is_err(), "a rail with a point not finite is not made");
    let rail0 = rail(&[p3(10.0, 0.0, 0.0), p3(5.0, 0.0, 40.0)]);
    let refuse = |rails: Rails, path: &PointPath| -> LawFault {
        match solid_by(&circle(10.0), &xy(), path, &railed(rails, RailFit::Scale)) {
            Err(PathSweepCause::Make(MakeError::Refused(Refusal::Law(f)))) => f,
            other => panic!("{other:?}"),
        }
    };
    let on_path = refuse(
        Rails::One(rail(&[Point3::ORIGIN, p3(5.0, 0.0, 40.0)])),
        &up_points(),
    );
    assert!(matches!(on_path, LawFault::RailsMeet { .. }), "{on_path:?}");
    let short = refuse(
        Rails::One(rail(&[p3(10.0, 0.0, 0.0), p3(8.0, 0.0, 20.0)])),
        &up_points(),
    );
    assert!(
        matches!(
            short,
            LawFault::Rail {
                rail: 0,
                fault: RailFault::Short,
                ..
            }
        ),
        "{short:?}"
    );
    let same = refuse(Rails::Two(rail0.clone(), rail0), &up_points());
    assert!(matches!(same, LawFault::RailsMeet { .. }), "{same:?}");
    let bent = refuse(
        Rails::One(rail(&[p3(10.0, 0.0, 0.0), p3(10.0, 0.0, 30.0)])),
        &polyline(vec![
            Point3::ORIGIN,
            p3(0.0, 0.0, 20.0),
            p3(20.0, 0.0, 20.0),
        ]),
    );
    assert!(
        matches!(
            bent,
            LawFault::Rail {
                fault: RailFault::NoCorner,
                ..
            }
        ),
        "{bent:?}"
    );
}

/// The frame of SolidCraft's plane at `o` with sketch axes `x` and `y`.
fn sketch(o: Point3, x: Vec3, y: Vec3) -> Frame {
    Frame::new(o, x.cross(y), x).unwrap()
}

fn rect(x0: f64, x1: f64, y0: f64, y1: f64) -> Region {
    let c = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    region(
        (0..4)
            .map(|i| Segment::line(p2(c[i].0, c[i].1), p2(c[(i + 1) % 4].0, c[(i + 1) % 4].1)))
            .collect(),
        vec![],
    )
}

fn helix(
    profile: &Region,
    plane: &Frame,
    pitch: f64,
    turns: f64,
) -> Result<Brep, scx_paths::HelixCause> {
    run(|cx| {
        scx_paths::sweep_helix(
            profile,
            plane,
            Point3::ORIGIN,
            Vec3::Z,
            &scx_paths::Helix {
                pitch,
                turns,
                law: &[],
            },
            cx,
        )
        .map(|m| m.body)
    })
}

/// SolidCraft's `a_coil_across_the_axis_is_refused_with_the_reason` (`tests.rs`, #23808): a
/// coil whose section crosses the axis on a plane through it (a 4 x 2 rectangle centred on the
/// axis, pitch 8, 3 turns): its two sides' coils meet along the axis, which no solid holds, so
/// it is refused as crossing the axis. (The application's own feature check,
/// `require_unfolded_screw_section`, is the application's and is not ported.)
#[test]
fn a_coil_across_the_axis_is_refused_with_the_reason() {
    let xz = sketch(Point3::ORIGIN, Vec3::X, Vec3::Z);
    let e = helix(&rect(-2.0, 2.0, -1.0, 1.0), &xz, 8.0, 3.0).unwrap_err();
    assert!(
        matches!(
            e,
            scx_paths::HelixCause::Make(MakeError::Refused(Refusal::Screw(
                scx_make::ScrewFault::Axis { .. }
            )))
        ),
        "{e:?}"
    );
}

/// SolidCraft's `a_cut_by_a_screwed_disc_touching_a_groove_is_refused_not_returned_unchanged`
/// (`tests.rs`, #23570): a ring sector (8 to 12 out, 2 high, a sixth of a turn) with a screwed
/// groove (9 to 11 out, 1 high, lead 0.5, 280 degrees from -140), its volume `20 pi`, cut by
/// the screw sweep of a disc of radius 1 lying square to the axis at the groove's top or bottom
/// wall, whose wall touches the groove's corner helices. The right cut is `479 pi / 24`; a cut
/// returned unchanged (`20 pi`) is wrong. A refusal by name is accepted (the application's
/// bound), a built cut must be the right one.
#[test]
fn a_cut_by_a_screwed_disc_touching_a_groove_is_refused_not_returned_unchanged() {
    use scx_boolean::{BooleanOp, boolean};
    let (lead, a0, turns) = (0.5, (-140f64).to_radians(), 280.0 / 360.0);
    let lift = lead * a0 / (2.0 * PI);
    let turned = |v: Vec3| {
        Vec3::new(
            a0.cos() * v.x - a0.sin() * v.y,
            a0.sin() * v.x + a0.cos() * v.y,
            v.z,
        )
    };
    let xz = sketch(Point3::ORIGIN, Vec3::X, Vec3::Z);
    let sector = run(|cx| {
        scx_make::revolve(
            &rect(8.0, 12.0, -1.0, 1.0),
            &xz,
            scx_make::Turn::Partial {
                from: 0.0,
                to: PI / 3.0,
            },
            cx,
        )
        .map(|m| m.body)
    })
    .unwrap();
    let section = sketch(p3(0.0, 0.0, lift), turned(Vec3::X), Vec3::Z);
    let groove = helix(&rect(9.0, 11.0, -0.5, 0.5), &section, lead, turns).unwrap();
    let cut = |a: &Brep, b: &Brep| run(|cx| boolean(a, b, BooleanOp::Subtract, cx).map(|d| d.body));
    let cut1 = cut(&sector, &groove).unwrap();
    checked(&cut1, scx_check::Class::Solid);
    near(measure(&cut1).volume, 20.0 * PI, 5e-5, "grooved sector");
    for wall in [0.5, -0.5] {
        let at = sketch(p3(0.0, 0.0, wall + lift), turned(Vec3::X), turned(Vec3::Y));
        let disc = region(
            vec![Segment::circle(p2(10.0, 0.0), 1.0, Sense::Forward)],
            vec![],
        );
        let ramp = helix(&disc, &at, lead, turns).unwrap();
        match cut(&cut1, &ramp) {
            Err(e) => assert_eq!(
                e.kind(),
                scx_num::error::ErrorKind::Refused,
                "wall {wall}: {e:?}"
            ),
            Ok(b) => {
                checked(&b, scx_check::Class::Solid);
                near(
                    measure(&b).volume,
                    479.0 * PI / 24.0,
                    1e-4,
                    &format!("wall {wall}"),
                );
            }
        }
    }
}

/// The length of the cubic Bezier `p` (Simpson's rule, 2000 intervals, on its smooth speed).
fn bezier_length(p: [Point3; 4]) -> f64 {
    let speed = |t: f64| {
        let s = 1.0 - t;
        let d = (p[1] - p[0]) * (3.0 * s * s)
            + (p[2] - p[1]) * (6.0 * s * t)
            + (p[3] - p[2]) * (3.0 * t * t);
        d.dot(d).sqrt()
    };
    let n = 2000;
    let h = 1.0 / f64::from(n);
    let mut sum = speed(0.0) + speed(1.0);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * speed(h * f64::from(i));
    }
    sum * h / 3.0
}

/// Eight fit points round the circle of radius 20, at heights `z(i)`, the first repeated last.
fn ring_fit(z: impl Fn(usize) -> f64) -> Vec<Point3> {
    (0..=8)
        .map(|i| {
            let t = TAU * (i % 8) as f64 / 8.0;
            p3(20.0 * t.cos(), 20.0 * t.sin(), z(i % 8))
        })
        .collect()
}

fn closed_spline(fit: Vec<Point3>) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Spline {
            fit,
            reversed: false,
        }],
    }
}

/// SolidCraft's `sweep_sheet_along_a_closed_spline_is_one_closed_wall` (`surfaces.rs`, #17828):
/// a line 5 long swept along a closed 3D spline through eight points round a circle of radius
/// 20 follows the spline: one wall closed round the path (its seam and the line's two ends round
/// the path, three edges), and in the plane, the line square to it, a band of the line's length
/// times the spline's, the spline's length by quadrature of its Catmull-Rom spans (equal chords:
/// the handles a sixth of the chord across each fit point).
#[test]
fn sweep_sheet_along_a_closed_spline_is_one_closed_wall() {
    let fit = ring_fit(|_| 0.0);
    let length: f64 = (0..8)
        .map(|i| {
            let q = |k: usize| fit[k % 8];
            let (a, b) = (q(i), q(i + 1));
            bezier_length([
                a,
                a + (b - q(i + 7)) * (1.0 / 6.0),
                b - (q(i + 2) - a) * (1.0 / 6.0),
                b,
            ])
        })
        .sum();
    // x along -x, y up: the plane faces along the path (+y) at its start
    let plane = sketch(p3(20.0, 0.0, 0.0), -Vec3::X, Vec3::Z);
    let line = chain(vec![Segment::line(p2(0.0, 0.0), p2(0.0, 5.0))]);
    let band = sheet_by(&line, &plane, &closed_spline(fit), &PLAIN).unwrap();
    checked(&band, scx_check::Class::Sheet);
    assert_eq!((band.faces().count(), band.edges().count()), (1, 3));
    near(sheet_area(&band), 5.0 * length, 1e-6, "band");
}

/// The closed spline's band drawn as SolidCraft draws it, on the plane with x along x and y up,
/// which faces back along the path at its start (square to it all the same).
#[test]
#[ignore = "PF3091: a profile square to the path's start but facing back along it is refused Placement"]
fn sweep_sheet_along_a_closed_spline_drawn_facing_back() {
    let plane = sketch(p3(20.0, 0.0, 0.0), Vec3::X, Vec3::Z);
    let line = chain(vec![Segment::line(p2(0.0, 0.0), p2(0.0, 5.0))]);
    let band = sheet_by(&line, &plane, &closed_spline(ring_fit(|_| 0.0)), &PLAIN).unwrap();
    checked(&band, scx_check::Class::Sheet);
    assert_eq!((band.faces().count(), band.edges().count()), (1, 3));
}

/// The rest of `sweep_sheet_along_a_closed_spline_is_one_closed_wall`, as the reported path:
/// the fit points up and down by 5 in turn, a line out from it in the plane of the path's
/// start: its frame closes round the path, so the wall does too, one face of three edges.
#[test]
#[ignore = "PF3058: a radial line swept round the closed wavy spline is refused (Placement)"]
fn sweep_sheet_along_a_wavy_closed_spline_is_one_closed_wall() {
    let wavy = ring_fit(|i| if i % 2 == 0 { 9.0 } else { 4.0 });
    let flat_at = sketch(p3(0.0, 0.0, 9.0), Vec3::X, Vec3::Y);
    let radial = chain(vec![Segment::line(p2(20.0, 0.0), p2(28.0, 0.0))]);
    let wall = sheet_by(&radial, &flat_at, &closed_spline(wavy), &PLAIN).unwrap();
    checked(&wall, scx_check::Class::Sheet);
    assert_eq!((wall.faces().count(), wall.edges().count()), (1, 3));
}
