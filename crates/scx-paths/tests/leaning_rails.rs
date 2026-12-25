// Written for solidcorex. Apache-2.0.
//! Leaning profiles sized fast by a guide rail along a free-form path, judged as along a line
//! (`scx-make` `tests/sweep_skin.rs`): the path here is a straight cubic span, or two, the free-form
//! twin of the line there.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{LawFault, MakeError, PathFrame, Rail, RailFit, Rails, Refusal};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PointPath, SpaceBezier, sweep_point_path,
    sweep_point_path_open,
};
use scx_planar::{Polycurve, Region, Segment};

const L: f64 = 10.0;

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn leaning(deg: f64) -> Frame {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    Frame::new(p3(0.0, 0.0, 0.0), Vec3::new(0.0, -s, c), Vec3::X).unwrap()
}

fn spans(of: &[[Point3; 4]]) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(
            of.iter()
                .map(|c| PathSeg::Bezier(SpaceBezier::cubic(*c).unwrap()))
                .collect(),
        )],
    }
}

fn straight() -> PointPath {
    spans(&[[
        p3(0., 0., 0.),
        p3(0., 0., 3.),
        p3(0., 0., 6.),
        p3(0., 0., L),
    ]])
}

/// [`straight`] in two spans.
fn in_two() -> PointPath {
    spans(&[
        [
            p3(0., 0., 0.),
            p3(0., 0., 1.),
            p3(0., 0., 3.),
            p3(0., 0., 4.),
        ],
        [
            p3(0., 0., 4.),
            p3(0., 0., 6.),
            p3(0., 0., 8.),
            p3(0., 0., L),
        ],
    ])
}

enum Drawn<'a> {
    Chain(&'a [Point2]),
    Region(Vec<Segment>),
    /// A circle about the path, by its radius, and a hole in it.
    Ring(f64, Vec<Segment>),
}

/// A circle of radius `r` about `(0, y)`.
fn circle(y: f64, r: f64, way: Sense) -> Segment {
    Segment::circle(Point2::new(0.0, y), r, way)
}

/// `d` leaning 30 degrees, swept along `path` by a rail from `(1, 0, 0)` that sizes it both ways from
/// 1 to `k`.
fn sized(d: &Drawn<'_>, path: &PointPath, k: f64) -> Result<Brep, PathSweepCause> {
    let rail = Rail::Line {
        from: p3(1.0, 0.0, 0.0),
        to: p3(k, 0.0, L),
    };
    by(d, path, rail)
}

fn by(d: &Drawn<'_>, path: &PointPath, rail: Rail) -> Result<Brep, PathSweepCause> {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = PathFrame::Railed {
        rails: Rails::One(rail),
        fit: RailFit::Scale,
    };
    let b = &mut Budget::unlimited();
    match d {
        Drawn::Chain(at) => {
            let lines = at.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
            let c = Polycurve::new(lines, doc.resolution()).unwrap();
            sweep_point_path_open(&c, &leaning(30.0), path, &frame, &mut cx, b).map(|m| m.body)
        }
        Drawn::Region(s) => {
            let r = Region::new(s.clone(), Vec::new(), doc.resolution()).unwrap();
            sweep_point_path(&r, &leaning(30.0), path, &frame, &mut cx, b).map(|m| m.body)
        }
        Drawn::Ring(o, hole) => {
            let outer = vec![circle(0.0, *o, Sense::Forward)];
            let r = Region::new(outer, vec![hole.clone()], doc.resolution()).unwrap();
            sweep_point_path(&r, &leaning(30.0), path, &frame, &mut cx, b).map(|m| m.body)
        }
    }
}

fn pts(at: &[(f64, f64)]) -> Vec<Point2> {
    at.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

fn full(b: &Brep, what: &str) {
    let report =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{what}: {:?} {:?}",
        report.list,
        report.undecided
    );
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// A sheet of a wall for each line of `at`, no finding on it, of the law's own area: the point `f`
/// along a line at a height `z` of the path goes to `(m x, m y cos 30, z + y / 2)`, `m = 1 + (k - 1)
/// z / L`, and the area is the integral of the cross of its two partials (Simpson's rule).
fn assert_walls_of(b: &Brep, at: &[Point2], k: f64) {
    let (s, c) = fmath::sin_cos(PI / 6.0);
    let g = (k - 1.0) / L;
    let n = 200;
    let rule = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut want = 0.0;
    for w in at.windows(2) {
        let d = w[1] - w[0];
        for i in 0..=n {
            for j in 0..=n {
                let (f, z) = (f64::from(i) / f64::from(n), L * f64::from(j) / f64::from(n));
                let (q, m) = (w[0] + d * f, 1.0 + g * z);
                let along = Vec3::new(m * d.x, m * c * d.y, s * d.y);
                let up = Vec3::new(g * q.x, g * c * q.y, 1.0);
                want += rule(i) * rule(j) * along.cross(up).length();
            }
        }
    }
    want *= L / (9.0 * f64::from(n) * f64::from(n));
    let got = area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    near(got.value, want, 1e-8, "walls");
    assert_eq!(b.faces().count(), at.len() - 1);
    full(b, "walls");
}

/// A square, a disc and an open chain round the path are sized as fast as asked. At 1 to 41 over 10
/// mm a side of each runs back through its own section (`1 - 4 w < 0`, `w` up to `sin 30` times its
/// reach ahead), and still only flares outside the start's cap: seen along the path no wall comes over
/// another. The solids are the closed form `A cos 30 L (1 + k + k^2) / 3`, the sheet the law's area.
#[test]
fn a_leaning_profile_round_the_path_is_sized_as_fast_as_asked() {
    let corners = pts(&[(1., -1.), (1., 1.), (-1., 1.), (-1., -1.)]);
    let square: Vec<Segment> = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let disc = |r: f64| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    for (n, path) in [("one span", straight()), ("two spans", in_two())] {
        for k in [2.0, 41.0] {
            for (what, drawn, area, faces) in [
                ("square", square.clone(), 4.0, 6),
                ("disc 0.5", disc(0.5), 0.25 * PI, 3),
                ("disc 1", disc(1.0), PI, 3),
            ] {
                let what = format!("{what}, {n}, 1 to {k}");
                let b = sized(&Drawn::Region(drawn), &path, k).unwrap();
                assert_eq!(b.faces().count(), faces, "{what}");
                full(&b, &what);
                let got = volume(
                    &b,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let want = area * fmath::cos(PI / 6.0) * L * (1.0 + k + k * k) / 3.0;
                near(got.value, want, 1e-8, &what);
            }
            let chain = sized(&Drawn::Chain(&corners), &path, k).unwrap();
            assert_walls_of(&chain, &corners, k);
        }
    }
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `f` from 0 to 1 by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    let n = 400;
    let of = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let sum: f64 = (0..=n)
        .map(|i| of(i) * f(f64::from(i) / f64::from(n)))
        .sum();
    sum / (3.0 * f64::from(n))
}

/// A cubic span in the plane `x = 0`, 10 up z and bending to `y = h` at its end, and a rail beside it
/// along x at `m(t)`, the cubic of the four control values `m`.
///
/// The path turns about x alone, so its frame does too: with `T = (0, sin f, cos f)` the tangent and `N =
/// (0, cos f, -sin f)`, the point `(x, y)` of a profile leaning 30 degrees goes to `c(t) + (y / 2) T + m
/// (x X + y cos 30 N)`.
struct Bent {
    h: f64,
    m: [f64; 4],
}

impl Bent {
    /// Sized evenly from 1 to `k`.
    fn up_to(h: f64, k: f64) -> Self {
        let g = (k - 1.0) / 3.0;
        Self {
            h,
            m: [1.0, 1.0 + g, 1.0 + 2.0 * g, k],
        }
    }

    /// The size at `t` and how fast it grows.
    fn size(&self, t: f64) -> (f64, f64) {
        let ([a, b, c, d], u) = (self.m, 1.0 - t);
        (
            u * u * u * a + 3.0 * u * u * t * b + 3.0 * u * t * t * c + t * t * t * d,
            3.0 * (u * u * (b - a) + 2.0 * u * t * (c - b) + t * t * (d - c)),
        )
    }

    fn ctrl(&self) -> [Point3; 4] {
        let h = self.h;
        [
            p3(0., 0., 0.),
            p3(0., 0., 3.),
            p3(0., h / 3.0, 6.),
            p3(0., h, L),
        ]
    }

    fn sweep(&self, d: &Drawn<'_>) -> Result<Brep, PathSweepCause> {
        let at = self.ctrl();
        let points = at
            .iter()
            .zip(self.m)
            .map(|(q, m)| [q.x + m, q.y, q.z])
            .collect();
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let rail = Rail::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        by(d, &spans(&[at]), rail)
    }

    /// The path's velocity at `t`, and how fast its tangent turns.
    fn moves(&self, t: f64) -> (Vec3, f64) {
        let c = self.ctrl();
        let u = 1.0 - t;
        let leg = |i: usize| c[i + 1] - c[i];
        let v = (leg(0) * (u * u) + leg(1) * (2.0 * u * t) + leg(2) * (t * t)) * 3.0;
        let a = ((leg(1) - leg(0)) * u + (leg(2) - leg(1)) * t) * 6.0;
        (v, (a.y * v.z - v.y * a.z) / v.dot(v))
    }

    /// The volume swept by a profile of area `a` centred on the path: the volume element is linear over
    /// the profile, and at the centre `m^2 cos 30` times the path's speed.
    fn volume(&self, a: f64) -> f64 {
        let m = |t: f64| self.size(t).0;
        a * fmath::cos(PI / 6.0) * simpson(|t| m(t) * m(t) * self.moves(t).0.length())
    }

    /// The area swept by the lines through `at`: the cross of the point's two partials.
    fn area(&self, at: &[Point2]) -> f64 {
        let (sin, cos) = fmath::sin_cos(PI / 6.0);
        let wall = |a: Point2, d: Vec2, t: f64, f: f64| {
            let (v, turn) = self.moves(t);
            let tangent = v * (1.0 / v.length());
            let n = Vec3::new(0.0, tangent.z, -tangent.y);
            let (q, (m, g)) = (a + d * f, self.size(t));
            let across = tangent * (sin * d.y) + (Vec3::X * d.x + n * (cos * d.y)) * m;
            let on = v + n * (sin * q.y * turn) + (Vec3::X * q.x + n * (cos * q.y)) * g
                - tangent * (m * cos * q.y * turn);
            across.cross(on).length()
        };
        at.windows(2)
            .map(|w| {
                let d = w[1] - w[0];
                simpson(|t| simpson(|f| wall(w[0], d, t, f)))
            })
            .sum()
    }
}

fn assert_sized_past(e: &PathSweepCause, what: &str) {
    assert!(
        matches!(
            e,
            PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::SizedPast { .. })))
        ),
        "{what}: {e:?}"
    );
}

/// PF8122: beside the path the walls of such a profile cross, along a free-form path as along a line:
/// a chain whose first line at `s = 3/4` and last at `s = 1/4` both hold `(0, 4 cos 30, 1.25)`; a disc whose
/// one wall holds `(0, 4 cos 30, 1.25)` twice too, its points `(0, 1)` and `(0, 2)` there; and a chain round
/// the path whose ends lie on one ray. Each is refused at 1 to 41, straight or bent, and at 1 to 2 is the
/// law's sheet or solid.
#[test]
fn a_leaning_profile_beside_a_free_form_path_is_refused_where_its_walls_may_cross() {
    let chain = pts(&[(-1., 1.), (1., 1.), (1., 2.), (-1., 2.)]);
    let ending = |x: f64| pts(&[(0., 1.75), (-2., 0.), (0., -2.), (2., 0.), (x, 3.)]);
    let disc = Drawn::Region(vec![circle(1.5, 0.5, Sense::Forward)]);
    let ends = ending(0.0);
    for (what, d) in [
        ("chain", &Drawn::Chain(&chain)),
        ("ends on one ray", &Drawn::Chain(&ends)),
        ("disc", &disc),
    ] {
        for path in [straight(), in_two()] {
            assert_sized_past(&sized(d, &path, 41.0).unwrap_err(), what);
        }
        for h in [0.1, 1.5, -1.5] {
            let e = Bent::up_to(h, 41.0).sweep(d).unwrap_err();
            assert_sized_past(&e, &format!("{what}, bent {h}"));
        }
        full(&sized(d, &straight(), 2.0).unwrap(), what);
    }
    for at in [&chain, &ends] {
        assert_walls_of(
            &sized(&Drawn::Chain(at), &straight(), 2.0).unwrap(),
            at,
            2.0,
        );
    }
    // stopped short of the ray it is the law's sheet
    let short = ending(0.5);
    assert_walls_of(
        &sized(&Drawn::Chain(&short), &straight(), 41.0).unwrap(),
        &short,
        41.0,
    );
}

/// Round a path that bends a square, a disc and an open chain are sized as fast as asked too: seen along
/// the path's start, every section holds the one before it. Volumes and areas are the law's integral.
#[test]
fn a_leaning_profile_round_a_bent_path_is_sized_as_fast_as_asked() {
    let corners = pts(&[(1., -1.), (1., 1.), (-1., 1.), (-1., -1.)]);
    let square: Vec<Segment> = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let square = Drawn::Region(square);
    let disc = Drawn::Region(vec![circle(0.0, 0.5, Sense::Forward)]);
    for h in [0.1, 1.5, -1.5] {
        for k in [2.0, 21.0, 41.0] {
            let bent = Bent::up_to(h, k);
            for (what, d, area) in [("square", &square, 4.0), ("disc", &disc, 0.25 * PI)] {
                let what = format!("{what}, bent {h}, 1 to {k}");
                let b = bent.sweep(d).unwrap();
                full(&b, &what);
                near(volume_of(&b), bent.volume(area), 1e-6, &what);
            }
            let what = format!("chain, bent {h}, 1 to {k}");
            let b = bent.sweep(&Drawn::Chain(&corners)).unwrap();
            full(&b, &what);
            let got = area(
                &b,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            near(got.value, bent.area(&corners), 1e-6, &what);
        }
    }
}

/// A ring round the path is sized as fast as asked too: each wall is clear of itself, and the hole is
/// cut from the solid of the outer one. Leaning 30 degrees and sized by `1 + g s`, the outer wall's
/// `(0, 1)` at `s = 1/4 - 1/g` and the hole's `(0, 1/2)` at `s + 1/4` are one place from `g = 4` on: past it
/// the hole breaks out there, and the solid is larger than the difference of the two closed forms by what
/// of the hole lies outside.
#[test]
fn a_leaning_ring_round_the_path_is_sized_as_fast_as_asked() {
    let ring = Drawn::Ring(1.0, vec![circle(0.0, 0.5, Sense::Reversed)]);
    for path in [straight(), in_two()] {
        for g in [0.5, 3.0, 4.5] {
            let k = 1.0 + g * L;
            let what = format!("ring, {g}");
            let b = sized(&ring, &path, k).unwrap();
            full(&b, &what);
            let law = 0.75 * PI * fmath::cos(PI / 6.0) * L * (1.0 + k + k * k) / 3.0;
            let got = volume_of(&b);
            if g < 4.0 {
                near(got, law, 1e-8, &what);
            } else {
                assert!(
                    got > law && got < law * (1.0 + 1e-6),
                    "{what}: {got}, {law}"
                );
            }
        }
    }
}

/// A small hole ahead of the path in a disc round it: the disc's wall runs back through its own section
/// at the start, the hole's never does, so the hole's sections stack, though it neither goes round the
/// path nor is nested (review 1264N). Leaning 30 degrees and sized by `m = 1 + 3 s`, the point `(x, y)`
/// goes to `(m x, m y cos 30, s + y / 2)`, a volume element of `cos 30 m (m - 3 y / 2)`: with the area `A`
/// and the mean height `y` of the hole its volume is `A cos 30 (3310 - 160 * 3 y / 2)`, and the disc's
/// `pi cos 30 3310`. The hole is a circle, and a cubic over its chord
/// `2 a` with its controls `a` apart and `h` deep, `1.05 a h` in area and `15 h / 49` deep on average.
#[test]
fn a_hole_that_goes_on_is_kept_where_the_outer_wall_runs_back() {
    let q = Point2::new;
    let (a, h, top) = (0.1, 0.2, -0.3);
    let (from, to) = (q(-a, top), q(a, top));
    let bowl = [
        Segment::cubic(from, q(-0.5 * a, top - h), q(0.5 * a, top - h), to),
        Segment::line(to, from),
    ];
    // the bowl is drawn counterclockwise, a hole goes the other way
    let bowl: Vec<Segment> = bowl.iter().rev().map(Segment::reversed).collect();
    let round = vec![circle(-0.4, 0.1, Sense::Reversed)];
    for (what, hole, area, y) in [
        ("circle", round, 0.01 * PI, -0.4),
        ("bowl", bowl, 1.05 * a * h, top - 15.0 * h / 49.0),
    ] {
        let b = sized(&Drawn::Ring(1.0, hole), &straight(), 31.0).unwrap();
        full(&b, what);
        let want = fmath::cos(PI / 6.0) * (PI * 3310.0 - area * (3310.0 - 240.0 * y));
        near(volume_of(&b), want, 1e-8, what);
    }
}

/// The same sized up fast and then held, or let down again: where it grows each section holds the one
/// before it, and where it does not the sections stack.
///
/// The skin is a cubic through 16 stations, spaced by how far the sections move, and here the size is no
/// line in that. Along a straight path such a cubic strays from the law's volume by up to 1.1e-4 (1, 25,
/// 25, 5) and 5e-6 (1, 15, 21, 21), 16 times less at twice the stations: the volumes are held to 1e-4.
#[test]
fn a_leaning_profile_round_a_bent_path_is_sized_up_and_then_held_or_down() {
    let at = pts(&[(1., -1.), (1., 1.), (-1., 1.), (-1., -1.)]);
    let square = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let square = Drawn::Region(square);
    let disc = Drawn::Region(vec![circle(0.0, 0.5, Sense::Forward)]);
    for h in [0.1, 1.5, -1.5] {
        for m in [[1.0, 15.0, 21.0, 21.0], [1.0, 25.0, 25.0, 5.0]] {
            for (what, d, area) in [("square", &square, 4.0), ("disc", &disc, 0.25 * PI)] {
                let what = format!("{what}, bent {h}, {m:?}");
                let bent = Bent { h, m };
                let b = bent.sweep(d).unwrap();
                full(&b, &what);
                near(volume_of(&b), bent.volume(area), 1e-4, &what);
            }
        }
    }
}
