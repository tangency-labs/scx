// Written for solidcorex. Apache-2.0.
//! `sweep_joined` and `sweep_open_joined` (PF2611): each run of free-form segments drawn as
//! one curve (the spans of one spline) sweeps one wall over the one B-spline the spans are,
//! and `SweepFaces::walls` names that wall for every segment of the run. The pin's
//! `sweep_whole_sides` / `sweep_sheet_whole_curves`, through which SolidCraft sweeps a spline
//! in a profile. As in the pin (`whole_side_pieces`), only free-form segments of one degree
//! join; a line or an arc keeps its own wall, and the routes by shape laws read no joins.
//!
//! Truths: the face counts (one wall per run plus the caps); the run's segments share one
//! wall; the full check is clean; the volume is the closed form: the region's exact area
//! times the length along a straight path, Pappus's `A (L + (r + x_c) theta)` along a line
//! then a tangent arc, `A (L1 + L2 - 2 x_c tan(theta / 2))` through a mitred corner (the
//! profile's centroid `x_c` toward the inside of the turn, by exact Gauss quadrature of
//! Green's moments of the cubic spans); with no runs the body is `sweep`'s.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{
    JoinedRoute, Made, MakeError, Orientation, Path, PathFrame, Piece, Shape, SweepFaces,
    Unsupported, Wall, sweep, sweep_joined, sweep_open_joined,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

type Cubic = [Point2; 4];

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    p(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t)
}

/// The cubic `c` split at `t` (de Casteljau).
fn split(c: Cubic, t: f64) -> (Cubic, Cubic) {
    let [a, b, d, e] = c;
    let (ab, bd, de) = (lerp(a, b, t), lerp(b, d, t), lerp(d, e, t));
    let (abd, bde) = (lerp(ab, bd, t), lerp(bd, de, t));
    let m = lerp(abd, bde, t);
    ([a, ab, abd, m], [m, bde, de, e])
}

fn cubic(c: Cubic) -> Segment {
    Segment::cubic(c[0], c[1], c[2], c[3])
}

/// The pin test's spline: the cubic `(0, 0), (8, 12), (22, 12), (30, 0)` split at a third and
/// the rest at a half, three spans of one curve.
fn spans() -> Vec<Cubic> {
    let whole = [p(0.0, 0.0), p(8.0, 12.0), p(22.0, 12.0), p(30.0, 0.0)];
    let (a, rest) = split(whole, 1.0 / 3.0);
    let (b, c) = split(rest, 0.5);
    vec![a, b, c]
}

/// The three spans closed by the line back along `x`: cubic, cubic, cubic, line.
fn arch() -> (Region, Vec<Cubic>) {
    let s = spans();
    let mut outer: Vec<Segment> = s.iter().map(|&c| cubic(c)).collect();
    outer.push(Segment::line(p(30.0, 0.0), p(0.0, 0.0)));
    (region(outer), s)
}

/// The arch's joins: the second and third spans go on the curve of the one before.
fn arch_joins() -> Vec<Vec<bool>> {
    vec![vec![false, true, true, false]]
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, vec![], doc().resolution()).unwrap()
}

/// Green's area and first moment in `x` over the arch: the cubic spans then the closing line
/// along `y = 0` (which adds nothing), the loop read anticlockwise, by 5-point Gauss-Legendre, exact for these
/// polynomials (degree at most 8).
fn area_and_x_moment(spans: &[Cubic]) -> (f64, f64) {
    const X: [f64; 5] = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let (mut area, mut mx) = (0.0, 0.0);
    for c in spans {
        for (x, w) in X.iter().zip(W) {
            let t = 0.5 * (x + 1.0);
            let u = 1.0 - t;
            let b = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
            let d = [
                -3.0 * u * u,
                3.0 * u * u - 6.0 * u * t,
                6.0 * u * t - 3.0 * t * t,
                3.0 * t * t,
            ];
            let at = |f: &dyn Fn(Point2) -> f64, k: &[f64; 4]| {
                c.iter().zip(k).map(|(q, k)| f(*q) * k).sum::<f64>()
            };
            let (px, py) = (at(&|q| q.x, &b), at(&|q| q.y, &b));
            let (dx, dy) = (at(&|q| q.x, &d), at(&|q| q.y, &d));
            // area = 1/2 ∮ x dy - y dx, x moment = 1/2 ∮ x^2 dy
            area += 0.5 * w * 0.5 * (px * dy - py * dx);
            mx += 0.5 * w * 0.5 * px * px * dy;
        }
    }
    // the spans run clockwise (over the top from the origin): turn both to the region's sense
    (-area, -mx)
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

/// The straight path `l` up `+z` from the origin.
fn up(l: f64) -> Path {
    path(&[Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(0.0, 0.0, l),
    }])
}

fn at_origin() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn plain() -> PathFrame {
    PathFrame::Shaped(Shape::PLAIN)
}

fn joined(r: &Region, joins: &[Vec<bool>], path: &Path, frame: &PathFrame) -> Made<SweepFaces> {
    sweep_joined(
        r,
        joins,
        &at_origin(),
        path,
        frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn apart(r: &Region, path: &Path, frame: &PathFrame) -> Made<SweepFaces> {
    sweep(r, &at_origin(), path, frame, &mut PlainCx::new().cx(&doc())).unwrap()
}

fn clean(b: &Brep, class: Class) {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, class);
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

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "got {got}, want {want}"
    );
}

/// The faces a wall names.
fn face(w: &Wall) -> scx_brep::FaceId {
    match w {
        Wall::Face(f) => *f,
        w => panic!("not one face: {w:?}"),
    }
}

/// Every piece's walls of loop 0: segments `run` name one face, no other segment names it.
fn one_wall(m: &Made<SweepFaces>, run: &[usize]) {
    for piece in &m.faces.walls {
        let ws = &piece[0];
        let f = face(&ws[run[0]]);
        for (i, w) in ws.iter().enumerate() {
            let named = matches!(w, Wall::Face(g) if *g == f);
            assert_eq!(named, run.contains(&i), "segment {i}");
        }
    }
}

/// The pin's `a_sweep_with_whole_sides_makes_one_wall_over_the_spans_of_one_curve`: the three
/// spans and a line swept 20 up the path make three walls and a plane apart, one wall and a
/// plane whole, the same volume, the area times 20 (exact Green's area), every span naming
/// the one wall.
#[test]
fn a_joined_sweep_makes_one_wall_over_the_spans_of_one_curve() {
    let (r, s) = arch();
    let (area, _) = area_and_x_moment(&s);
    close(r.area(), area, 1e-12);
    let path = up(20.0);
    let a = apart(&r, &path, &plain());
    let w = joined(&r, &arch_joins(), &path, &plain());
    assert_eq!(a.body.faces().len(), 3 + 1 + 2);
    assert_eq!(w.body.faces().len(), 1 + 1 + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1, 2]);
    close(volume(&w.body), area * 20.0, 1e-9);
    close(volume(&w.body), volume(&a.body), 1e-9);
}

/// Along a line then a tangent quarter arc of radius 60 (its axis 60 off the profile's
/// origin, beyond the arch's far side): one wall per piece, Pappus's volume.
#[test]
fn a_joined_run_along_a_line_and_an_arc_has_pappus_s_volume() {
    let (r, s) = arch();
    let (area, mx) = area_and_x_moment(&s);
    let xc = mx / area;
    let (l, radius) = (20.0, 60.0);
    let route = path(&[
        Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, l),
        },
        Piece::Arc {
            centre: Point3::new(-radius, 0.0, l),
            axis: -UnitVec3::Y,
            start: Point3::new(0.0, 0.0, l),
            angle: FRAC_PI_2,
        },
    ]);
    let w = joined(&r, &arch_joins(), &route, &plain());
    assert_eq!(w.body.faces().len(), 2 * (1 + 1) + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1, 2]);
    let want = area * (l + (radius + xc) * FRAC_PI_2);
    close(volume(&w.body), want, 1e-9);
}

/// Through a right-angle corner toward `+x` (the arch's inside): each leg cut at the mitre,
/// one wall per leg; `A (L1 + L2 - 2 x_c)`.
#[test]
fn a_joined_run_through_a_mitred_corner_has_the_mitre_s_volume() {
    let (r, s) = arch();
    let (area, mx) = area_and_x_moment(&s);
    let xc = mx / area;
    let (l1, l2) = (50.0, 60.0);
    let corner = Point3::new(0.0, 0.0, l1);
    let route = path(&[
        Piece::Line {
            from: Point3::ORIGIN,
            to: corner,
        },
        Piece::Line {
            from: corner,
            to: corner + Vec3::X * l2,
        },
    ]);
    let w = joined(&r, &arch_joins(), &route, &plain());
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1, 2]);
    // tan(theta / 2) = 1 at a right angle
    let want = area * (l1 + l2 - 2.0 * xc);
    close(volume(&w.body), want, 1e-9);
    close(
        volume(&w.body),
        volume(&apart(&r, &route, &plain()).body),
        1e-9,
    );
}

/// A loop all of whose spans join: one wall closing on itself, one seam, two caps.
#[test]
fn a_loop_of_one_curve_sweeps_one_wall() {
    // four spans of a smooth closed curve, each joint tangent
    let k = 4.0;
    let c = [
        [p(10.0, 0.0), p(10.0, k), p(k, 6.0), p(0.0, 6.0)],
        [p(0.0, 6.0), p(-k, 6.0), p(-10.0, k), p(-10.0, 0.0)],
        [p(-10.0, 0.0), p(-10.0, -k), p(-k, -6.0), p(0.0, -6.0)],
        [p(0.0, -6.0), p(k, -6.0), p(10.0, -k), p(10.0, 0.0)],
    ];
    let r = region(c.iter().map(|&q| cubic(q)).collect());
    let path = up(15.0);
    let w = joined(&r, &[vec![true; 4]], &path, &plain());
    assert_eq!(w.body.faces().len(), 1 + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1, 2, 3]);
    close(volume(&w.body), r.area() * 15.0, 1e-9);
}

/// The open chain of the three spans swept as a sheet: one wall, every span naming it.
#[test]
fn an_open_chain_of_one_curve_sweeps_one_wall() {
    let chain = Polycurve::new(
        spans().iter().map(|&c| cubic(c)).collect(),
        doc().resolution(),
    )
    .unwrap();
    let m = sweep_open_joined(
        &chain,
        &[false, true, true],
        &at_origin(),
        &up(20.0),
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(m.body.faces().len(), 1);
    clean(&m.body, Class::Sheet);
    one_wall(&m, &[0, 1, 2]);
}

/// The pin joins only free-form segments of one degree: a join asked between a span and the
/// line is not made, so asking every joint of the arch makes the arch's walls, and asking
/// only those joints is `sweep` itself.
#[test]
fn a_line_keeps_its_own_wall() {
    let (r, _) = arch();
    let path = up(20.0);
    let all = joined(&r, &[vec![true; 4]], &path, &plain());
    assert_eq!(all.body.faces().len(), 1 + 1 + 2);
    one_wall(&all, &[0, 1, 2]);
    let lines = joined(&r, &[vec![true, false, false, true]], &path, &plain());
    assert_eq!(lines.body.faces().len(), 3 + 1 + 2);
    close(
        volume(&lines.body),
        volume(&apart(&r, &path, &plain()).body),
        1e-12,
    );
}

/// The gears' route: a twist along a straight line is the controlled sweep, which reads no
/// joins (the pin's `sweep_controlled`): the same body as `sweep`, volume `A L`.
#[test]
fn a_twisted_sweep_reads_no_joins() {
    let (r, s) = arch();
    let (area, _) = area_and_x_moment(&s);
    let frame = PathFrame::Shaped(Shape {
        twist: FRAC_PI_4,
        ..Shape::PLAIN
    });
    let path = up(20.0);
    let w = joined(&r, &arch_joins(), &path, &frame);
    let a = apart(&r, &path, &frame);
    assert_eq!(w.body.faces().len(), a.body.faces().len());
    // the procedural walls' pairs are undecided by the full check, as for `sweep` (no finding)
    let found = scx_check::check(&w.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    close(volume(&w.body), area * 20.0, 1e-8);
}

/// A run kept parallel round a corner is on the procedural walls, which do not join yet:
/// refused by name, while joins that leave no run (only lines asked) sweep as `sweep`.
#[test]
fn a_parallel_run_is_refused_by_name() {
    let (r, _) = arch();
    let corner = Point3::new(0.0, 0.0, 20.0);
    let route = path(&[
        Piece::Line {
            from: Point3::ORIGIN,
            to: corner,
        },
        Piece::Line {
            from: corner,
            to: corner + Vec3::new(10.0, 10.0, 10.0),
        },
    ]);
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    let e = sweep_joined(
        &r,
        &arch_joins(),
        &at_origin(),
        &route,
        &frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Unsupported(Unsupported::JoinedRun {
            route: JoinedRoute::Along
        })
    );
    assert_eq!(e.name(), "joined_run");
    let lines = sweep_joined(
        &r,
        &[vec![true, false, false, true]],
        &at_origin(),
        &route,
        &frame,
        &mut PlainCx::new().cx(&doc()),
    );
    let a = sweep(
        &r,
        &at_origin(),
        &route,
        &frame,
        &mut PlainCx::new().cx(&doc()),
    );
    assert_eq!(lines.is_ok(), a.is_ok());
}

/// An ellipse drawn as two halves is one curve (the pin joins an ellipse's rational pieces):
/// one wall, one seam, volume `pi a b L`.
#[test]
fn an_ellipse_in_halves_sweeps_one_wall() {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Vec2;
    let (a, b, l) = (9.0, 4.0, 12.0);
    let (e, w) = (p(a, 0.0), p(-a, 0.0));
    let m = Vec2::new(a, 0.0);
    let r = region(vec![
        Segment::ellipse(p(0.0, 0.0), m, b / a, [e, w], Sense::Forward),
        Segment::ellipse(p(0.0, 0.0), m, b / a, [w, e], Sense::Forward),
    ]);
    let s = joined(&r, &[vec![true, true]], &up(l), &plain());
    assert_eq!(s.body.faces().len(), 1 + 2);
    clean(&s.body, Class::Solid);
    one_wall(&s, &[0, 1]);
    close(volume(&s.body), core::f64::consts::PI * a * b * l, 1e-9);
}
