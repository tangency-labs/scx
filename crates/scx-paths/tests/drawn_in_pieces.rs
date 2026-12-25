// Written for solidcorex. Apache-2.0.
//! PF7381: a smooth profile drawn in several pieces sweeps to one wall where a law shapes its
//! sections or a free-form path carries them, as a circle drawn whole does. A joint goes only
//! where the tangent and the curvature surely run on (`scx_planar::surely_one_curve`: a turn of
//! at most 1e-9); every other joint keeps its edge.
//!
//! Judged by the counts the shapes have and by closed forms: with `A` the profile's area and
//! `h` the rise, a stretch from 1 to 2 across makes `3 A h / 2`, an end scale 2 `7 A h / 3`
//! and a twist `A h`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Rail, RailFit, Rails, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    PathPiece, PathSeg, PointPath, SpaceBezier, sweep_point_path, sweep_point_path_open,
};
use scx_planar::{Polycurve, Region, Segment};

/// The sweep's rise.
const RISE: f64 = 10.0;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn up(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn cubic(c: [Point2; 4]) -> Segment {
    Segment::cubic(c[0], c[1], c[2], c[3])
}

/// The point of the unit circle at `degrees`.
fn on(degrees: f64) -> Point2 {
    let (sin, cos) = fmath::sin_cos(degrees.rem_euclid(360.0).to_radians());
    p(cos, sin)
}

fn arc(from: f64, to: f64) -> Segment {
    Segment::arc(p(0.0, 0.0), on(from), on(to), Sense::Forward)
}

/// The area a loop holds: a line's and a cubic's share of `(x dy - y dx) / 2` exactly, a unit
/// arc's about the origin half its angle.
fn area(segments: &[Segment]) -> f64 {
    let cross = |a: Point2, b: Point2| a.x * b.y - a.y * b.x;
    segments
        .iter()
        .map(|s| match *s {
            Segment::Line { start, end } => cross(start, end) / 2.0,
            Segment::Cubic { start, c1, c2, end } => {
                let q = [start, c1, c2, end];
                (6.0 * cross(q[0], q[1])
                    + 3.0 * cross(q[0], q[2])
                    + cross(q[0], q[3])
                    + 3.0 * cross(q[1], q[2])
                    + 3.0 * cross(q[1], q[3])
                    + 6.0 * cross(q[2], q[3]))
                    / 20.0
            }
            _ => {
                let (a, b) = (s.start(), s.end());
                let turn = fmath::atan2(b.y, b.x) - fmath::atan2(a.y, a.x);
                (if turn > 1e-9 { turn } else { turn + 2.0 * PI }) / 2.0
            }
        })
        .sum()
}

/// The cubic of `c` in its two halves (exact here: every control is a sum of few halves), as a
/// segment turns less than a half turn.
fn halves(c: [Point2; 4]) -> [Segment; 2] {
    let mid = |a: Point2, b: Point2| p(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
    let [a, b, d] = [0, 1, 2].map(|i| mid(c[i], c[i + 1]));
    let (e, f) = (mid(a, b), mid(b, d));
    let m = mid(e, f);
    [cubic([c[0], a, e, m]), cubic([m, f, d, c[3]])]
}

/// The upper half of [`blob`] and [`egg`], from `(1, 0)` over to `(-1, 0)`.
fn over() -> [Segment; 2] {
    halves([p(1.0, 0.0), p(1.0, 1.2), p(-1.0, 1.2), p(-1.0, 0.0)])
}

/// Two cubics, mirror images in the x axis, each in its halves, but the second leaves the joint
/// at `(-1, 0)` turned by `turn` radians (to first order). Its last handle is as long as keeps
/// the curvature running on at `(1, 0)`, `(2 / 3) (2 - 1.2 turn) / handle^2 = (2 / 3) 2 / 1.2^2`:
/// that joint stays smooth, and the profile has the one corner.
fn blob(turn: f64) -> Vec<Segment> {
    let handle = 1.2 * (1.0 - 0.6 * turn).sqrt();
    let under = halves([
        p(-1.0, 0.0),
        p(-1.0 + 1.2 * turn, -1.2),
        p(1.0, -handle),
        p(1.0, 0.0),
    ]);
    [over(), under].concat()
}

/// Three cubics, the upper in its halves: tangents meet at every joint; the curvature runs on
/// but at the sides, `(-1, 0)` and `(1, 0)`. `lower` is the handle there of the two lower
/// pieces, mirror images in the y axis.
fn egg(lower: f64) -> Vec<Segment> {
    let [a, b] = over();
    vec![
        a,
        b,
        cubic([p(-1.0, 0.0), p(-1.0, -lower), p(-0.75, -1.3), p(0.0, -1.3)]),
        cubic([p(0.0, -1.3), p(0.75, -1.3), p(1.0, -lower), p(1.0, 0.0)]),
    ]
}

fn lines(at: &[(f64, f64)]) -> Vec<Segment> {
    (0..at.len())
        .map(|i| {
            let (a, b) = (at[i], at[(i + 1) % at.len()]);
            Segment::line(p(a.0, a.1), p(b.0, b.1))
        })
        .collect()
}

/// A box's side drawn in two lines, and a round end met by tangent lines, a joint of tangents
/// alone.
fn split_box() -> Vec<Segment> {
    lines(&[
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 1.0),
        (-1.0, 1.0),
    ])
}

fn slot() -> Vec<Segment> {
    let at = |x: f64, a: f64, b: f64| Segment::arc(p(x, 0.0), p(x, a), p(x, b), Sense::Forward);
    vec![
        Segment::line(p(-1.0, -1.0), p(1.0, -1.0)),
        at(1.0, -1.0, 1.0),
        Segment::line(p(1.0, 1.0), p(-1.0, 1.0)),
        at(-1.0, 1.0, -1.0),
    ]
}

/// A profile and what it must sweep to: its name, its pieces, its area and its walls.
type Case = (&'static str, Vec<Segment>, f64, usize);

fn cases() -> Vec<Case> {
    let chord = || Segment::line(on(90.0), on(-90.0));
    let of = |what, segments: Vec<Segment>, walls| {
        let held = area(&segments);
        (what, segments, held, walls)
    };
    vec![
        of(
            "circle in two arcs",
            vec![arc(0.0, 180.0), arc(180.0, 360.0)],
            1,
        ),
        of(
            "circle in three uneven arcs",
            vec![arc(20.0, 75.0), arc(75.0, 230.0), arc(230.0, 380.0)],
            1,
        ),
        of("two smooth cubics", blob(0.0), 1),
        of("a side in two lines", split_box(), 4),
        of(
            "half disc from its corner",
            vec![arc(-90.0, 0.0), arc(0.0, 90.0), chord()],
            2,
        ),
        of(
            "half disc from mid arc",
            vec![arc(0.0, 90.0), chord(), arc(-90.0, 0.0)],
            2,
        ),
        // tangents alone: the edges stay, however long the handles are
        of("egg, equal handles", egg(1.2), 2),
        of("egg, other handles", egg(0.7), 2),
        ("slot", slot(), 4.0 + PI, 4),
        // with one joint turned the wall still goes all the way round, its seam moved there
        // (`a_wall_of_pieces_has_its_seam_at_its_corner_or_its_drawn_start`)
        of("turned 1e-10", blob(1e-10), 1),
        of("turned 1e-8", blob(1e-8), 1),
        of("turned 1e-3", blob(1e-3), 1),
        of("turned 0.02", blob(0.02), 1),
    ]
}

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn line() -> PointPath {
    PointPath::polyline(vec![up(0.0, 0.0, 0.0), up(0.0, 0.0, RISE)])
}

/// A cubic span from the origin up to `(0, y, RISE)`, upright at its start.
fn span(y: f64) -> PointPath {
    let at = [(0.0, 0.0), (0.0, 3.0), (0.0, 7.0), (y, RISE)];
    let span = SpaceBezier::cubic(at.map(|(y, z)| up(0.0, y, z))).unwrap();
    PointPath {
        pieces: vec![PathPiece::Segs(vec![PathSeg::Bezier(span)])],
    }
}

fn rail(fit: RailFit) -> PathFrame {
    let points = vec![[1.0, 0.0, 0.0], [2.0, 0.0, RISE]];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    PathFrame::Railed {
        rails: Rails::One(Rail::Nurbs(Arc::new(
            NurbsCurve::new(knots, points, None).unwrap(),
        ))),
        fit,
    }
}

/// Each law with the factor it makes of the prism's volume.
fn laws() -> [(&'static str, PathFrame, f64); 4] {
    let shaped = |twist, end_scale| {
        PathFrame::Shaped(Shape {
            twist,
            end_scale,
            ..Shape::PLAIN
        })
    };
    [
        ("stretch", rail(RailFit::Stretch), 1.5),
        ("scale rail", rail(RailFit::Scale), 7.0 / 3.0),
        ("end scale", shaped(0.0, 2.0), 7.0 / 3.0),
        ("twist", shaped(1.0, 1.0), 1.0),
    ]
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume
}

/// Nothing wrong with `body` by the full check, which leaves nothing undecided but, where
/// `far` says so, whether two procedural walls meet.
fn clean(body: &Brep, class: scx_check::Class, far: bool, what: &str) {
    let d = doc();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&d), scx_check::Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    let open = report
        .undecided
        .iter()
        .filter(|u| !(far && matches!(u, scx_check::Undecided::SsiRefused { .. })))
        .count();
    assert_eq!(open, 0, "{what}: {:?}", report.undecided);
    assert_eq!(report.class, class, "{what}");
}

/// Sweeps `segments` and holds the solid to `walls` walls and two caps: an edge a wall round
/// each cap and one along each (its seam where it is alone).
fn swept(segments: &[Segment], walls: usize, path: &PointPath, by: &PathFrame, what: &str) -> f64 {
    let region = Region::new(segments.to_vec(), Vec::new(), doc().resolution()).unwrap();
    let body = run(|cx| {
        let mut budget = Budget::unlimited();
        sweep_point_path(&region, &Frame::WORLD, path, by, cx, &mut budget).map(|m| m.body)
    })
    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    // the check does not intersect a slot's twisted walls, none of them joined
    clean(
        &body,
        scx_check::Class::Solid,
        what.starts_with("slot, twist"),
        what,
    );
    let counts = (body.faces().count(), body.edges().count());
    assert_eq!(counts, (walls + 2, 3 * walls), "{what}: faces, edges");
    volume(&body)
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want,
        "{what}: {got}, not {want}"
    );
}

#[test]
fn a_law_sweeps_smooth_pieces_to_one_wall() {
    for (what, segments, held, walls) in cases() {
        for (law, frame, factor) in laws() {
            let what = format!("{what}, {law}");
            let got = swept(&segments, walls, &line(), &frame, &what);
            near(got, factor * held * RISE, 1e-7, &what);
        }
    }
}

/// Along a free-form span: a straight one with a law, whose volume is the line's, and a bent
/// one with none, where the counts alone are held.
#[test]
fn a_free_form_path_sweeps_smooth_pieces_to_one_wall() {
    for (what, segments, held, walls) in cases() {
        for (law, frame, factor) in laws() {
            let what = format!("{what}, {law}, span");
            let got = swept(&segments, walls, &span(0.0), &frame, &what);
            near(got, factor * held * RISE, 1e-6, &what);
        }
        let plain = PathFrame::Shaped(Shape::PLAIN);
        let what = format!("{what}, bent span");
        swept(&segments, walls, &span(2.0), &plain, &what);
    }
}

/// A wall that goes all the way round has its one edge along it where the profile has a corner,
/// so no corner is inside the face, and at the drawn start where it has none. A joint turned by
/// more than 1e-9 is a corner; by a solver's rounding, not.
#[test]
fn a_wall_of_pieces_has_its_seam_at_its_corner_or_its_drawn_start() {
    let round = |start: f64| {
        [(0.0, 100.0), (100.0, 360.0)]
            .map(|(a, b): (f64, f64)| arc(start + a, start + b))
            .to_vec()
    };
    let (right, left) = (p(1.0, 0.0), p(-1.0, 0.0));
    for (what, segments, at) in [
        ("circle from 0", round(0.0), on(0.0)),
        ("circle from 50", round(50.0), on(50.0)),
        ("smooth", blob(0.0), right),
        ("turned 1e-10", blob(1e-10), right),
        ("turned 1e-8", blob(1e-8), left),
        ("turned -1e-8", blob(-1e-8), left),
        ("turned 0.02", blob(0.02), left),
    ] {
        for (law, by, sx, sy) in [
            ("stretch", rail(RailFit::Stretch), 2.0, 1.0),
            ("scale rail", rail(RailFit::Scale), 2.0, 2.0),
        ] {
            let what = format!("{what}, {law}");
            let region = Region::new(segments.clone(), Vec::new(), doc().resolution()).unwrap();
            let body = run(|cx| {
                let mut budget = Budget::unlimited();
                sweep_point_path(&region, &Frame::WORLD, &line(), &by, cx, &mut budget)
                    .map(|m| m.body)
            })
            .unwrap();
            let ends: Vec<Point3> = body.vertices().map(scx_brep::Vertex::point).collect();
            assert_eq!(ends.len(), 2, "{what}");
            for want in [up(at.x, at.y, 0.0), up(sx * at.x, sy * at.y, RISE)] {
                let far = ends.iter().map(|q| q.distance(want));
                let far = far.fold(f64::MAX, f64::min);
                assert!(far < 1e-9, "{what}: {want:?} off by {far}");
            }
        }
    }
}

/// An open sweep's half circle in two arcs is one wall of four edges; its two free ends are
/// never joined.
#[test]
fn an_open_run_of_smooth_pieces_is_one_wall() {
    let chain = Polycurve::new(vec![arc(0.0, 90.0), arc(90.0, 180.0)], doc().resolution()).unwrap();
    let bent = ("bent span", span(2.0), PathFrame::Shaped(Shape::PLAIN));
    let by_law = laws().map(|(law, frame, _)| (law, line(), frame));
    for (what, path, by) in by_law.into_iter().chain([bent]) {
        let body = run(|cx| {
            let mut budget = Budget::unlimited();
            sweep_point_path_open(&chain, &Frame::WORLD, &path, &by, cx, &mut budget)
                .map(|m| m.body)
        })
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        clean(&body, scx_check::Class::Sheet, false, what);
        let counts = (body.faces().count(), body.edges().count());
        assert_eq!(counts, (1, 4), "{what}: faces, edges");
    }
}
