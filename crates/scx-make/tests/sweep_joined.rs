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

/// An open chain on the skin along a helix is lofted as one sheet through sections of
/// segments, which do not join a run yet: refused by name rather than swept a wall per span
/// where the pin joins.
#[test]
fn an_open_chain_s_run_along_a_helix_is_refused_by_name() {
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
    let e = sweep_open_joined(
        &chain,
        &[false, true, true],
        &plane,
        &route,
        &parallel(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Unsupported(Unsupported::JoinedRun {
            route: JoinedRoute::Skin
        })
    );
    assert_eq!(e.name(), "joined_run");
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
/// (Pappus). Unjoined, the stretch's middle span wall and the far side's revolution, tangent
/// along the section's rim, are not yet intersected at the span joint on the rim (an
/// unresolved NURBS-procedural pair, PF2641's rest): a typed refusal, never a wrong body.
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
    let w = run(&[]).unwrap_err();
    assert!(
        matches!(w, MakeError::Unsupported(Unsupported::CornerJoin(_))),
        "{w:?}"
    );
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
