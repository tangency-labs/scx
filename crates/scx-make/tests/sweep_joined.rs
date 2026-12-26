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
    Made, Orientation, Path, PathFrame, Piece, Rail, RailFit, Rails, Shape, Span, SweepFaces, Wall,
    extrude_joined, merged_straight, straight_runs, sweep, sweep_joined, sweep_open_joined,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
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

/// PF7381: under a twist, with and without an end scale, a pipe whose loops are drawn in pieces
/// has one wall a loop, which every piece of the loop names, whichever way round the loops are
/// given. Each wall's seam starts at its loop's drawn start. The oval's ends where the twist by
/// 1 radian carries it; a circle's, whose wall is a cylinder or a cone about the path, where the
/// same circle drawn whole has it. Of area `A` and end scale `k` it holds
/// `A L (1 + k + k^2) / 3`.
#[test]
fn a_twisted_pipe_of_pieces_names_one_wall_a_loop_and_keeps_its_drawn_start() {
    use scx_num::fmath;
    use scx_num::frame::Sense;
    let on = |r: f64, degrees: f64| {
        let (sin, cos) = fmath::sin_cos(degrees.to_radians());
        p(r * cos, r * sin)
    };
    let arcs = |r: f64, at: &[f64]| -> Vec<Segment> {
        (0..at.len())
            .map(|i| {
                let to = on(r, at[(i + 1) % at.len()]);
                Segment::arc(p(0.0, 0.0), on(r, at[i]), to, Sense::Forward)
            })
            .collect()
    };
    // a smooth oval in four quarters, mirror images of the first in both axes
    let quarter = [p(4.0, 0.0), p(4.0, 1.8), p(2.0, 2.7), p(0.0, 2.7)];
    let mirror = |x: f64, y: f64| quarter.map(|q| p(x * q.x, y * q.y));
    let back = |c: Cubic| [c[3], c[2], c[1], c[0]];
    let quarters = [
        quarter,
        back(mirror(-1.0, 1.0)),
        mirror(-1.0, -1.0),
        back(mirror(1.0, -1.0)),
    ];
    // drawn anticlockwise, the other way round than the arch's spans
    let oval_area = -area_and_x_moment(&quarters).0;
    let oval: Vec<Segment> = quarters.into_iter().map(cubic).collect();
    let turned =
        |loop_: &[Segment]| -> Vec<Segment> { loop_.iter().rev().map(Segment::reversed).collect() };
    // a loop of arcs as the one circle it is, from the same start; any other as it is
    let drawn_whole = |loop_: &[Segment]| match loop_[0] {
        Segment::Arc {
            centre,
            start,
            sense,
            ..
        } => {
            let seam = (start - centre).normalized().unwrap();
            let radius = start.distance(centre);
            vec![Segment::circle_from(centre, radius, seam, sense)]
        }
        _ => loop_.to_vec(),
    };
    let pi = core::f64::consts::PI;
    let bore = arcs(1.0, &[200.0, 330.0]);
    for (outer, area, is_circle) in [
        (arcs(3.0, &[50.0, 170.0, 300.0]), 9.0 * pi, true),
        (oval, oval_area, false),
    ] {
        for (outer, bore) in [
            (outer.clone(), bore.clone()),
            (turned(&outer), bore.clone()),
            (outer.clone(), turned(&bore)),
        ] {
            let starts = [outer[0].start(), bore[0].start()];
            let whole = Region::new(
                drawn_whole(&outer),
                vec![drawn_whole(&bore)],
                doc().resolution(),
            );
            let whole = whole.unwrap();
            let r = Region::new(outer, vec![bore], doc().resolution()).unwrap();
            for k in [1.0, 0.8] {
                let twisted = PathFrame::Shaped(Shape {
                    twist: 1.0,
                    end_scale: k,
                    ..Shape::PLAIN
                });
                let m = apart(&r, &up(10.0), &twisted);
                assert_eq!(m.body.faces().count(), 4);
                assert_eq!(m.body.edges().count(), 6);
                let [walls] = &m.faces.walls[..] else {
                    panic!("one piece of path");
                };
                let of: Vec<_> = walls.iter().map(|l| face(&l[0])).collect();
                assert_ne!(of[0], of[1]);
                for (l, f) in walls.iter().zip(&of) {
                    assert!(l.iter().all(|w| face(w) == *f), "{l:?}");
                }
                let ends = |b: &Brep| -> Vec<Point3> {
                    b.vertices().map(scx_brep::Vertex::point).collect()
                };
                let at = |all: &[Point3], want: Point3| {
                    let far = all.iter().map(|q| q.distance(want));
                    let far = far.fold(f64::MAX, f64::min);
                    assert!(far < 1e-9, "{want:?} off by {far}");
                };
                let got = ends(&m.body);
                assert_eq!(got.len(), 4);
                for q in starts {
                    at(&got, Point3::new(q.x, q.y, 0.0));
                }
                if !is_circle {
                    let ((sin, cos), q) = (fmath::sin_cos(1.0), starts[0]);
                    let end = p(k * (cos * q.x - sin * q.y), k * (sin * q.x + cos * q.y));
                    at(&got, Point3::new(end.x, end.y, 10.0));
                }
                for want in ends(&apart(&whole, &up(10.0), &twisted).body) {
                    at(&got, want);
                }
                let want = (area - pi) * 10.0 * (1.0 + k + k * k) / 3.0;
                close(volume(&m.body), want, 1e-7);
                clean(&m.body, Class::Solid);
            }
        }
    }
}

/// PF7381: a rail that stretches the profile holds each circle as two halves, after its arcs were
/// made one circle: every arc still names its loop's one wall. Stretched from 1 to 2 across, a
/// profile of area `A` holds `3 A L / 2`.
#[test]
fn arcs_of_a_stretched_circle_name_its_one_wall() {
    use scx_num::frame::Sense;
    let arc = |r: f64, a: (f64, f64), b: (f64, f64)| {
        let at = |q: (f64, f64)| p(r * q.0, r * q.1);
        Segment::arc(p(0.0, 0.0), at(a), at(b), Sense::Forward)
    };
    let (e, n, w, s) = ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0));
    let outer = vec![arc(3.0, n, w), arc(3.0, w, e), arc(3.0, e, n)];
    let bore = vec![arc(1.0, s, n), arc(1.0, n, s)];
    let turned =
        |l: &[Segment]| -> Vec<Segment> { l.iter().rev().map(Segment::reversed).collect() };
    let rail = Rail::Line {
        from: Point3::new(3.0, 0.0, 0.0),
        to: Point3::new(6.0, 0.0, 10.0),
    };
    let frame = PathFrame::Railed {
        rails: Rails::One(rail),
        fit: RailFit::Stretch,
    };
    for (outer, bore) in [
        (outer.clone(), bore.clone()),
        (turned(&outer), bore.clone()),
        (outer.clone(), turned(&bore)),
    ] {
        let r = Region::new(outer, vec![bore], doc().resolution()).unwrap();
        let m = apart(&r, &up(10.0), &frame);
        assert_eq!((m.body.faces().count(), m.body.edges().count()), (4, 6));
        let [walls] = &m.faces.walls[..] else {
            panic!("one piece of path");
        };
        assert_eq!([walls[0].len(), walls[1].len()], [3, 2]);
        let of: Vec<_> = walls.iter().map(|l| face(&l[0])).collect();
        assert_ne!(of[0], of[1]);
        for (l, f) in walls.iter().zip(&of) {
            assert!(l.iter().all(|w| face(w) == *f), "{l:?}");
        }
        let want = 1.5 * (9.0 - 1.0) * core::f64::consts::PI * 10.0;
        close(volume(&m.body), want, 1e-7);
        clean(&m.body, Class::Solid);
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

fn parallel() -> PathFrame {
    PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    })
}

/// Kept parallel with no twist or scale (the pin's translated sweep, which joins: PF2617) up
/// a straight line, on the procedural walls: one wall over the run, every span naming it;
/// the volume the area times the length, as `sweep`'s.
#[test]
fn a_parallel_run_sweeps_one_procedural_wall() {
    let (r, s) = arch();
    let (area, _) = area_and_x_moment(&s);
    let route = up(20.0);
    let a = apart(&r, &route, &parallel());
    let w = joined(&r, &arch_joins(), &route, &parallel());
    assert_eq!(a.body.faces().len(), 3 + 1 + 2);
    assert_eq!(w.body.faces().len(), 1 + 1 + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1, 2]);
    close(volume(&w.body), area * 20.0, 1e-8);
    close(volume(&w.body), volume(&a.body), 1e-8);
}

/// Kept parallel round a corner (the pin's translate `sweep_placed`, scx's run-by-run
/// procedural walls): one wall per path run over the profile's run, each run starting on the
/// one before's rims. A translated section is the profile itself, so the volume is the area
/// times the rise along the profile's normal, `A (20 + 10)`.
#[test]
fn a_parallel_run_round_a_corner_sweeps_one_wall_per_path_run() {
    let (r, s) = arch();
    let (area, _) = area_and_x_moment(&s);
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
    let w = joined(&r, &arch_joins(), &route, &parallel());
    assert_eq!(w.body.faces().len(), 2 * (1 + 1) + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1, 2]);
    close(volume(&w.body), area * 30.0, 1e-8);
    // joins that leave no run (only lines asked) sweep as `sweep`
    let lines = joined(&r, &[vec![true, false, false, true]], &route, &parallel());
    assert_eq!(lines.body.faces().len(), 2 * (3 + 1) + 2);
}

/// The open chain kept parallel up a line: one sheet face over the spans.
#[test]
fn an_open_chain_kept_parallel_sweeps_one_wall() {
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
        &parallel(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(m.body.faces().len(), 1);
    clean(&m.body, Class::Sheet);
    one_wall(&m, &[0, 1, 2]);
}

/// Along a helix the plain profile is on the skin through the stations (the pin sweeps it
/// along the helix, joined): the run's segments go into the sections as one curve, so the
/// skin makes one wall over the run, every span naming it; the same point set as `sweep`'s
/// skin to the skin's sampling (Sampled, `PathSkin`), fewer faces.
#[test]
fn a_run_along_a_helix_skins_one_wall() {
    let (r, _) = arch();
    let (radius, rise) = (50.0, 2.0);
    let route = path(&[Piece::Helix {
        centre: Point3::new(0.0, -radius, 0.0),
        axis: UnitVec3::X,
        start: Point3::ORIGIN,
        angle: 1.0,
        rise,
    }]);
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(rise, 0.0, radius), Vec3::Y).unwrap();
    let run = |joins: &[Vec<bool>]| {
        sweep_joined(
            &r,
            joins,
            &plane,
            &route,
            &plain(),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
    };
    let a = run(&[]);
    let w = run(&arch_joins());
    assert_eq!(a.body.faces().len(), 3 + 1 + 2);
    assert_eq!(w.body.faces().len(), 1 + 1 + 2);
    one_wall(&w, &[0, 1, 2]);
    close(volume(&w.body), volume(&a.body), 1e-6);
}

/// An open chain's run on the skin along a helix is one wall of four edges, as the pin joins it
/// (PF7381; refused by name before).
#[test]
fn an_open_chain_s_run_along_a_helix_sweeps_one_wall() {
    let (radius, rise) = (50.0, 2.0);
    let route = path(&[Piece::Helix {
        centre: Point3::new(0.0, -radius, 0.0),
        axis: UnitVec3::X,
        start: Point3::ORIGIN,
        angle: 1.0,
        rise,
    }]);
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(rise, 0.0, radius), Vec3::Y).unwrap();
    let chain = Polycurve::new(
        spans().iter().map(|&c| cubic(c)).collect(),
        doc().resolution(),
    )
    .unwrap();
    let made = sweep_open_joined(
        &chain,
        &[false, true, true],
        &plane,
        &route,
        &parallel(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(made.body.faces().count(), 1);
    assert_eq!(made.body.edges().count(), 4);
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

/// Past a bend's axis (PF2617, the pin's `swept_run` with `halves_across`): up 20, a quarter
/// turn of radius 15 about `+y` and on 20 along `+x`, the arch's middle span cut by the axis
/// at `x = 15`. The bend's sides take the spans (their rigid images) and revolve each side's
/// part of the run as one wall (`bent::side_joins`, unit-tested there); the far side lies
/// inside both stretches. Joined, the next stretch's start edge (the whole section, lying on
/// both sides' walls through their pole) is decided on the near side's wall
/// (`scx_surface`'s across-axis curve, PF2641), the stretch's start cap against that wall by
/// the plane through the axis (`scx_ssi`'s meridian plane), and each stretch's wall against
/// it across the plane of its end meridian (`scx_ssi`'s meridian apart): one wall per run, and
/// a Full-clean body of the exact volume. The arch `y(x)` has area `A = 936/5`, and its half
/// past the axis the moment `M = 17307/32` about it; the stretches overlap by `2 M` (the arch
/// decreasing there, `min(y(x), y(z)) = y(max(x, z))`) and the near side adds `M pi/2`
/// (Pappus). Unjoined, the stretch's middle span wall and the far side's revolution are tangent
/// along the section's rim (an unresolved NURBS-procedural pair, PF2641's rest). The Sample
/// arm now passes over the pairs near that rim, as the pin passes over those near its boundary
/// curves (PF3638), so the same body builds, in 11 faces, Full clean at the same volume.
#[test]
fn a_joined_run_past_a_bend_s_axis_builds_exact() {
    let (r, _) = arch();
    let (l, rho) = (20.0, 15.0);
    let route = path(&[
        Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, l),
        },
        Piece::Arc {
            centre: Point3::new(rho, 0.0, l),
            axis: UnitVec3::Y,
            start: Point3::new(0.0, 0.0, l),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: Point3::new(rho, 0.0, l + rho),
            to: Point3::new(rho + l, 0.0, l + rho),
        },
    ]);
    let run = |joins: &[Vec<bool>]| {
        sweep_joined(
            &r,
            joins,
            &at_origin(),
            &route,
            &plain(),
            &mut PlainCx::new().cx(&doc()),
        )
    };
    let s = run(&arch_joins()).unwrap();
    assert_eq!(s.body.faces().len(), 7);
    clean(&s.body, Class::Solid);
    let (area, moment) = (936.0 / 5.0, 17307.0 / 32.0);
    let want = 2.0 * l * area - 2.0 * moment + moment * FRAC_PI_2;
    close(volume(&s.body), want, 1e-9);
    let w = run(&[]).unwrap();
    assert_eq!(w.body.faces().len(), 11);
    clean(&w.body, Class::Solid);
    close(volume(&w.body), want, 1e-9);
}

/// A 10 by 6 rectangle whose bottom is drawn as two lines meeting at `x = 4`, counter-clockwise
/// from the origin (`clockwise` reverses the loop as given, the split then at segments 3, 4).
fn split_rectangle(clockwise: bool) -> Region {
    let corners = [
        p(0.0, 0.0),
        p(4.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 6.0),
        p(0.0, 6.0),
    ];
    let mut segs: Vec<Segment> = (0..5)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 5]))
        .collect();
    if clockwise {
        segs = segs.iter().rev().map(Segment::reversed).collect();
    }
    region(segs)
}

/// PF2632, the pin's whole sides (`merged_lines(continues_straight)`, #1788): two lines the
/// joins join that carry on straight sweep as the one line they are, one plane named by both;
/// the volume is `60 x 20` exactly, as apart; a joint not asked keeps two planes.
#[test]
fn collinear_lines_joined_sweep_one_plane() {
    let r = split_rectangle(false);
    let route = up(20.0);
    let w = joined(
        &r,
        &[vec![false, true, false, false, false]],
        &route,
        &plain(),
    );
    assert_eq!(w.body.faces().len(), 4 + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1]);
    close(volume(&w.body), 60.0 * 20.0, 1e-12);
    let a = joined(&r, &[vec![true, false, true, true, true]], &route, &plain());
    assert_eq!(a.body.faces().len(), 5 + 2);
    assert_eq!(apart(&r, &route, &plain()).body.faces().len(), 5 + 2);
}

/// The loop given clockwise (the region turns it): the split's segments as given (3 and 4,
/// the joint at 4) name one wall on each piece of a line and a quarter arc, one wall fewer per
/// piece than apart, the same volume.
#[test]
fn collinear_lines_of_a_turned_loop_name_one_wall_along_an_arc() {
    let r = split_rectangle(true);
    let (l, radius) = (20.0, 30.0);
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
    let w = joined(
        &r,
        &[vec![false, false, false, false, true]],
        &route,
        &plain(),
    );
    let a = apart(&r, &route, &plain());
    assert_eq!(w.body.faces().len() + 2, a.body.faces().len());
    clean(&w.body, Class::Solid);
    one_wall(&w, &[3, 4]);
    close(volume(&w.body), volume(&a.body), 1e-9);
}

/// Kept parallel round a corner (the procedural walls, run by run): one wall per path run
/// over both lines.
#[test]
fn collinear_lines_kept_parallel_round_a_corner_name_one_wall() {
    let r = split_rectangle(false);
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
    let w = joined(
        &r,
        &[vec![false, true, false, false, false]],
        &route,
        &parallel(),
    );
    assert_eq!(w.body.faces().len(), 2 * 4 + 2);
    clean(&w.body, Class::Solid);
    one_wall(&w, &[0, 1]);
    close(volume(&w.body), 60.0 * 30.0, 1e-9);
}

/// The lines through `at` and back to its first point.
fn polygon(at: &[Point2]) -> Region {
    let n = at.len();
    region(
        (0..n)
            .map(|i| Segment::line(at[i], at[(i + 1) % n]))
            .collect(),
    )
}

/// `r`'s outer loop with what is one line or one circle made one, unasked; as given where
/// nothing is.
fn unasked(r: &Region) -> Vec<Segment> {
    let merged = merged_straight(r, &[], true, || Some(1.0)).unwrap();
    merged.map_or_else(
        || r.outer().segments().to_vec(),
        |m| m.region.outer().segments().to_vec(),
    )
}

/// 128 lines `2^-28 i (i - 128)` deep, each pair of neighbours straight to `2^-28`, the whole run
/// `2^-16` (more than the resolution) off its chord: no line of it is dropped, near the origin or
/// far from it. Cut on one line exactly, the same side is one line.
#[test]
fn a_shallow_run_of_lines_is_not_its_chord() {
    let side = |far: f64, deep: f64| {
        let mut at: Vec<Point2> = (0..=128)
            .map(f64::from)
            .map(|i| p(far + 16.0 * i, deep * i * (i - 128.0)))
            .collect();
        at.extend([p(far + 2048.0, 16.0), p(far, 16.0)]);
        polygon(&at)
    };
    let sag = 1.0 / f64::from(1_u32 << 28);
    assert!(64.0 * 64.0 * sag > doc().resolution().zone().mm());
    for far in [0.0, f64::from(1_u32 << 19)] {
        assert_eq!(unasked(&side(far, sag)).len(), 131, "at {far}");
        assert_eq!(unasked(&side(far, 0.0)).len(), 4, "at {far}");
    }
}

/// A side of 128 lines each `long`, `deep i (i - 128)` deep, closed by a rectangle `long` high,
/// drawn either way round, and the joints inside the side asked to join.
fn shallow_side(long: f64, deep: f64, back: bool) -> (Region, Vec<Vec<bool>>) {
    let mut at: Vec<Point2> = (0..=128)
        .map(f64::from)
        .map(|i| p(long * i, deep * i * (i - 128.0)))
        .collect();
    at.extend([p(128.0 * long, long), p(0.0, long)]);
    let mut asked: Vec<bool> = (0..131).map(|i| (1..128).contains(&i)).collect();
    if back {
        // the corners back from the first one: the side is the last 128 lines
        at[1..].reverse();
        asked = (0..131).map(|i| i > 3).collect();
    }
    (polygon(&at), vec![asked])
}

/// The same side asked to be one wall (PF8291). Each pair of neighbours is straight to `2^-28`, the
/// pin's bar, but the one line over all 128 misses the middle joint by `4096 deep`: 1.5 zones for
/// lines 16 long, 24 for lines 256 long. The line made of `m` of them misses the middle one by
/// `deep m^2 / 4`, so at most 103 and 25 of them stay within the zone: two lines, and six. Half as
/// deep, the side of the short lines is one line within the zone, and is made one.
///
/// Swept to twice the size, the line may miss the joints by half the zone in the profile: at most
/// 103 of the half as deep lines, 73 and 18 of the others.
#[test]
fn a_side_asked_to_be_one_wall_is_one_only_where_one_line_follows_it() {
    let turn = 1.0 / f64::from(1_u32 << 28);
    let scaled = PathFrame::Shaped(Shape {
        end_scale: 2.0,
        ..Shape::PLAIN
    });
    for (long, deep, lines, twice) in [
        (16.0, 0.5 * turn, 1, 2),
        (16.0, turn, 2, 2),
        (256.0, 16.0 * turn, 6, 8),
    ] {
        for back in [false, true] {
            let (r, asked) = shallow_side(long, deep, back);
            let name = format!("{long} long, {deep:e} deep, back {back}");
            for (lines, k) in [(lines, 1.0), (twice, 2.0)] {
                let made = merged_straight(&r, &asked, false, || Some(k))
                    .unwrap()
                    .unwrap();
                let out = made.region.outer().segments();
                assert_eq!(out.len(), lines + 3, "{name}, {k} times");
                holds_the_joints(&times(out, k), &times(r.outer().segments(), k), &name);
            }
            let taper = straight_runs(&r, &asked).unwrap().region;
            assert_eq!(taper.outer().segments().len(), lines + 3, "{name}");
            holds_the_joints(taper.outer().segments(), r.outer().segments(), &name);

            let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
            let pulled = extrude_joined(
                &r,
                &asked,
                &at_origin(),
                span,
                &mut PlainCx::new().cx(&doc()),
            );
            for (body, lines, k, by) in [
                (
                    joined(&r, &asked, &up(10.0), &plain()).body,
                    lines,
                    1.0,
                    1.0,
                ),
                (pulled.unwrap().body, lines, 1.0, 1.0),
                (
                    joined(&r, &asked, &up(10.0), &scaled).body,
                    twice,
                    2.0,
                    7.0 / 3.0,
                ),
            ] {
                assert_eq!(body.faces().len(), lines + 5, "{name}, {k} times");
                holds_the_joints(&top(&body), &times(r.outer().segments(), k), &name);
                let off = (volume(&body) - 10.0 * by * r.area()).abs();
                let most = 10.0 * 128.0 * long * doc().resolution().zone().mm();
                assert!(off <= by * most, "{name}, {k} times: {off} off");
                // The full check of the long side at two sizes takes minutes, and leaves walls
                // undecided.
                if k == 1.0 || long < 100.0 {
                    clean(&body, Class::Solid);
                }
            }
        }
    }
}

/// The outline `out`, `k` times as large.
fn times(out: &[Segment], k: f64) -> Vec<Segment> {
    let at = |q: Point2| p(k * q.x, k * q.y);
    let line = |s: &Segment| Segment::line(at(s.start()), at(s.end()));
    out.iter().map(line).collect()
}

/// The outline of straight edges `body` ends in at `z = 10`.
fn top(body: &Brep) -> Vec<Segment> {
    body.edges()
        .map(|e| [e.start().point(), e.end().point()])
        .filter(|ends| ends.iter().all(|q| (q.z - 10.0).abs() < 1e-9))
        .map(|[a, b]| Segment::line(p(a.x, a.y), p(b.x, b.y)))
        .collect()
}

/// Every joint of `given` is within the zone of the outline `out`.
#[track_caller]
fn holds_the_joints(out: &[Segment], given: &[Segment], name: &str) {
    let zone = doc().resolution().zone().mm();
    for q in given.iter().map(Segment::start) {
        let off = out.iter().map(|l| off_line(q, l)).fold(f64::MAX, f64::min);
        assert!(off <= 1.000_001 * zone, "{name}: {q:?} is {off:e} off");
    }
}

/// Along a rail to three times the size a line may miss the joints by a third of the zone, less
/// what the rail's bound is over: at most 59 of the lines, so three.
///
/// Up to 65,536 times across the guide (t2 1276G): two lines 5000 long that meet `2^-32` off the
/// line between their ends, far less than the pin's bar and than rounding along `x`, end `2^-16` off
/// it. Both stay. Cut on one line exactly they are one.
#[test]
fn a_side_sized_by_a_rail_keeps_its_joints_at_the_size_it_gets() {
    let railed = |from: Point3, to: Point3, fit| PathFrame::Railed {
        rails: Rails::One(Rail::Line { from, to }),
        fit,
    };
    let thrice = railed(
        Point3::new(2048.0, 0.0, 0.0),
        Point3::new(6144.0, 0.0, 10.0),
        RailFit::Scale,
    );
    let wide = railed(
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, 65536.0, 10.0),
        RailFit::Stretch,
    );
    for back in [false, true] {
        let (r, asked) = shallow_side(16.0, 1.0 / f64::from(1_u32 << 28), back);
        let body = joined(&r, &asked, &up(10.0), &thrice).body;
        assert_eq!(body.faces().len(), 8, "back {back}");
        holds_the_joints(&top(&body), &times(r.outer().segments(), 3.0), "thrice");

        for (dip, faces) in [(1.0 / 65536.0 / 65536.0, 7), (0.0, 6)] {
            let mut at = vec![
                p(0.0, 0.0),
                p(5000.0, -dip),
                p(10000.0, 0.0),
                p(10000.0, 1.0),
                p(0.0, 1.0),
            ];
            let mut asked = vec![false, true, false, false, false];
            if back {
                at[1..].reverse();
                asked = vec![false, false, false, false, true];
            }
            let r = polygon(&at);
            let body = joined(&r, &[asked], &up(10.0), &wide).body;
            assert_eq!(body.faces().len(), faces, "dip {dip:e}, back {back}");
            let stretched = |q: Point2| p(q.x, 65536.0 * q.y);
            let want: Vec<Segment> = (r.outer().segments().iter())
                .map(|s| Segment::line(stretched(s.start()), stretched(s.end())))
                .collect();
            holds_the_joints(&top(&body), &want, "wide");
        }
    }
}

/// How far `q` is from the line segment `l`.
fn off_line(q: Point2, l: &Segment) -> f64 {
    let (a, b) = (l.start(), l.end());
    let (u, w) = (b - a, q - a);
    let t = ((u.x * w.x + u.y * w.y) / (u.x * u.x + u.y * u.y)).clamp(0.0, 1.0);
    q.distance(lerp(a, b, t))
}

/// The side of short lines carried round a right angle, asked to be one wall. The mitre stretches it
/// by `sqrt(2)` the way it bends, so a line may miss the joints by the zone over that: at most 87 of
/// them, two walls a leg. Every joint is held at the mitre, where 103 lines were 1.4 zones off. With
/// the second leg an arc the mitre is bounded where the profile is small beside the arc, and a side
/// that dips by 6e-9 is one line there. Beside a tight arc nothing bounds it, and the dip stays.
#[test]
fn a_side_that_turns_too_far_for_one_wall_goes_round_a_corner() {
    let zone = doc().resolution().zone().mm();
    let corner = Point3::new(0.0, 0.0, 100.0);
    let leg = Piece::Line {
        from: Point3::ORIGIN,
        to: corner,
    };
    let bend = path(&[
        leg,
        Piece::Line {
            from: corner,
            to: Point3::new(0.0, -100.0, 100.0),
        },
    ]);
    for back in [false, true] {
        let (r, asked) = shallow_side(16.0, 1.0 / f64::from(1_u32 << 28), back);
        let made = joined(&r, &asked, &bend, &plain());
        assert_eq!(made.body.faces().len(), 12, "back {back}");
        clean(&made.body, Class::Solid);
        let want = volume(&apart(&r, &bend, &plain()).body);
        assert!((volume(&made.body) - want).abs() <= 250.0 * 2048.0 * zone);
        // the mitre plane is z = 100 + y; read across it, y is sqrt(2) as long
        let steep = core::f64::consts::SQRT_2;
        let mitre: Vec<Segment> = (made.body.edges())
            .map(|e| [e.start().point(), e.end().point()])
            .filter(|ends| ends.iter().all(|q| (q.z - 100.0 - q.y).abs() < 1e-9))
            .map(|[a, b]| Segment::line(p(a.x, steep * a.y), p(b.x, steep * b.y)))
            .collect();
        assert_eq!(mitre.len(), 5, "back {back}");
        let given: Vec<Segment> = (r.outer().segments().iter())
            .map(|s| [s.start(), s.end()].map(|q| p(q.x, steep * q.y)))
            .map(|[a, b]| Segment::line(a, b))
            .collect();
        holds_the_joints(&mitre, &given, "mitre");
    }
    // an arc of radius `sqrt(2) off` from the corner on
    let turned = |off: f64, way: Vec3, axis: UnitVec3| {
        path(&[
            leg,
            Piece::Arc {
                centre: corner + way * off + Vec3::new(0.0, 0.0, off),
                axis,
                start: corner,
                angle: 0.5,
            },
        ])
    };
    // 6e-9 over 16 turns by less than the 1e-9 a run carries on through
    let cut = |dip: f64| {
        polygon(&[
            p(0.0, 0.0),
            p(16.0, -dip),
            p(32.0, 0.0),
            p(32.0, 16.0),
            p(0.0, 16.0),
        ])
    };
    let asked = [vec![false, true, false, false, false]];
    for (way, to, axis) in [
        ("in", Vec3::new(0.0, -1.0, 0.0), UnitVec3::X),
        ("out", Vec3::new(0.0, 1.0, 0.0), -UnitVec3::X),
        ("side", Vec3::new(1.0, 0.0, 0.0), UnitVec3::Y),
    ] {
        for (off, one) in [(400.0, true), (40.0, false)] {
            let bent = turned(off, to, axis);
            let made = joined(&cut(6e-9), &asked, &bent, &plain());
            clean(&made.body, Class::Solid);
            let level = volume(&joined(&cut(0.0), &asked, &bent, &plain()).body);
            // the dip is 9.6e-8 of area, over at least 90 of path
            let dip = volume(&made.body) - level;
            assert_eq!(dip < 1e-6, one, "{way} {off}: {dip:e}");
            assert!(one || dip > 8e-6, "{way} {off}: {dip:e}");
        }
    }
}

/// Eight arcs about one centre round a half circle, each ending `1.3e-14` farther out than it
/// starts: any two are of one circle to rounding, all eight are not. Every end lies on the
/// circle its arc is made of, to the bound for one pair.
#[test]
fn arcs_that_drift_off_the_first_ones_circle_are_not_one_arc() {
    let half = |drift: f64| {
        let on = |i: u32| {
            let r = 1.0 + drift * f64::from(i);
            let (sin, cos) = fmath::sin_cos(FRAC_PI_4 * 0.5 * f64::from(i));
            p(r * cos, r * sin)
        };
        let mut segs: Vec<Segment> = (0..8)
            .map(|i| Segment::arc(p(0.0, 0.0), on(i), on(i + 1), Sense::Forward))
            .collect();
        segs.push(Segment::line(on(8), on(0)));
        region(segs)
    };
    assert_eq!(unasked(&half(0.0)).len(), 2);
    let kept = unasked(&half(1.3e-14));
    assert!(kept.len() > 2, "{kept:?}");
    let origin = p(0.0, 0.0);
    for s in kept.iter().filter(|s| matches!(s, Segment::Arc { .. })) {
        let off = s.end().distance(origin) - s.start().distance(origin);
        assert!(off.abs() <= 3e-14, "{s:?}");
    }
}

/// Three lines nearly along `x`: the short middle one is on one line exactly with one neighbour,
/// and its joint with the other, which turns by `2^-30`, is asked for.
/// The asked pair is made one line, as without `own`, and the third is not on that line: one chord
/// over all three would pass a corner by `2^-16`, more than the resolution. With the asked joint
/// after the unasked one and before it, the loop given either way round.
#[test]
fn a_line_made_unasked_is_not_carried_on_through_an_asked_turn() {
    let (l, rise) = (65537.0, 1.0 / 32768.0);
    let after = [
        p(0.0, 0.0),
        p(32768.0, 0.0),
        p(32769.0, 0.0),
        p(l, rise),
        p(l, 16.0),
        p(0.0, 16.0),
    ];
    let before = [
        p(0.0, rise),
        p(32768.0, 0.0),
        p(32769.0, 0.0),
        p(l, 0.0),
        p(l, 16.0),
        p(0.0, 16.0),
    ];
    for (at, joint) in [(after, 2), (before, 1)] {
        for turned in [false, true] {
            // the turned loop starts at the same corner, so corner `i` becomes corner `6 - i`
            let (at, joint) = if turned {
                let mut back = at;
                back[1..].reverse();
                (back, 6 - joint)
            } else {
                (at, joint)
            };
            let mut joins = vec![vec![false; 6]];
            joins[0][joint] = true;
            let r = polygon(&at);
            let lines = |own: bool| -> Vec<[Point2; 2]> {
                let m = merged_straight(&r, &joins, own, || Some(1.0))
                    .unwrap()
                    .unwrap();
                let segs = m.region.outer().segments();
                segs.iter().map(|s| [s.start(), s.end()]).collect()
            };
            let got = lines(true);
            assert_eq!(got.len(), 5, "joint {joint}, turned {turned}: {got:?}");
            assert_eq!(got, lines(false), "joint {joint}, turned {turned}");
        }
    }
}

/// PF7381: a side in three lines on one line, the loop started inside it, scaled to half over 10:
/// one wall, which each of the three names, whichever of its joints are asked for, and the other
/// sides name their own. Of area 300 it holds `300 * 10 (1 + 1/2 + 1/4) / 3`.
#[test]
fn a_side_joined_in_part_names_one_wall_under_a_scale() {
    let r = polygon(&[
        p(10.0, 0.0),
        p(20.0, 0.0),
        p(30.0, 0.0),
        p(30.0, 10.0),
        p(0.0, 10.0),
        p(0.0, 0.0),
    ]);
    let half = PathFrame::Shaped(Shape {
        end_scale: 0.5,
        ..Shape::PLAIN
    });
    for asked in [&[][..], &[0], &[1], &[0, 1]] {
        let mut joins = vec![vec![false; 6]];
        for &i in asked {
            joins[0][i] = true;
        }
        let m = joined(&r, &joins, &up(10.0), &half);
        assert_eq!(m.body.faces().count(), 6, "{asked:?}");
        one_wall(&m, &[5, 0, 1]);
        for i in 2..5 {
            one_wall(&m, &[i]);
        }
        close(volume(&m.body), 1750.0, 1e-9);
        clean(&m.body, Class::Solid);
    }
}
