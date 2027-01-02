// Written for solidcorex. Apache-2.0.
// After SolidCraft's `crates/kernel/src/surfaces.rs` tests `sweep_sheet_areas`,
// `sweep_sheet_refuses_bad_input` and the open hexagon of `thicken_closed_bodies` (#2693), as
// the pin at 303f928276 carries them.
// Changes: the areas the application measured on meshes (within 2e-3) are held to their exact
// values here, the walls being exact; the open hexagon's frame stands on the path's start.
//! The open plain sweep of a chain (`KC-18`, SolidCraft's `sweep_sheet`): the walls alone as one
//! sheet, mitred in closed form at corners between lines.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, SQRT_2, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{
    MakeError, Needed, Path, PathFrame, Piece, Rail, RailFit, Rails, Refusal, Shape, SweepFaces,
    Unsupported, Wall, sweep_open,
};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};
use scx_testkit::bodies::{past_trims, past_trims_over};

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The XY plane at the origin: the start of a path going up `+z`.
fn xy() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The chain through `points`, closed when the last is the first.
fn chain(points: &[[f64; 2]]) -> Polycurve {
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let segments = points
        .windows(2)
        .map(|w| Segment::line(at(w[0]), at(w[1])))
        .collect();
    Polycurve::new(segments, doc().resolution()).unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn polyline(points: &[Point3]) -> Vec<Piece> {
    points.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

#[track_caller]
fn swept(profile: &Polycurve, frame: &Frame, pieces: &[Piece]) -> (Brep, SweepFaces) {
    let m = sweep_open(
        profile,
        frame,
        &path(pieces),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
    assert!(m.faces.start.is_empty() && m.faces.end.is_empty());
    (m.body, m.faces)
}

/// [`swept`] on the procedural walls (module `sweep::along`): the check finds nothing wrong,
/// but leaves the procedural faces' pairs undecided (it does not intersect procedural
/// surfaces yet), as it does for a region's procedural walls.
#[track_caller]
fn swept_procedural(profile: &Polycurve, frame: &Frame, pieces: &[Piece]) -> (Brep, SweepFaces) {
    let m = sweep_open(
        profile,
        frame,
        &path(pieces),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
    assert!(m.faces.start.is_empty() && m.faces.end.is_empty());
    (m.body, m.faces)
}

fn refused(profile: &Polycurve, frame: &Frame, pieces: &[Piece]) -> MakeError {
    sweep_open(
        profile,
        frame,
        &path(pieces),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err()
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want, "{got} vs {want}");
}

/// Edges that bound something, and the free ones.
fn edges(b: &Brep) -> (usize, usize) {
    let edges = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed));
    let free = edges.clone().filter(|e| e.uses().len() == 1).count();
    (edges.count(), free)
}

/// Edges on a fitted curve: a NURBS of more knots than any exact form here has (an exact
/// cubic has 8, an ellipse arc or circle of up to four quarter pieces 12).
fn fitted(b: &Brep) -> usize {
    b.edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: scx_curve::Curve::Nurbs(n), .. }
                if n.knots().len() > 12)
        })
        .count()
}

/// The application's `sweep_sheet_areas`: a line along x swept up z, straight (length times
/// height), round a quarter turn (a quarter cylinder of radius 5 about an axis along x), along a
/// path with a corner (mitred walls, 10 times both legs), a closed square's four walls, a
/// polyline along z, and the polylines through a quarter circle.
#[test]
fn open_sweep_areas() {
    let line10 = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let (straight, f) = swept(&line10, &xy(), &[up]);
    near(area_of(&straight), 50.0, 1e-12);
    assert_eq!(f.walls.len(), 1);
    assert_eq!(edges(&straight), (4, 4));

    let bend = Piece::Arc {
        centre: p3(0.0, 5.0, 5.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: p3(0.0, 0.0, 5.0),
        angle: FRAC_PI_2,
    };
    let (smooth, _) = swept(&line10, &xy(), &[up, bend]);
    near(area_of(&smooth), 50.0 + 10.0 * 5.0 * FRAC_PI_2, 1e-12);

    let over = line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0));
    let (cornered, f) = swept(&line10, &xy(), &[up, over]);
    near(area_of(&cornered), 100.0, 1e-12);
    assert_eq!(cornered.faces().len(), 2);
    assert_eq!(f.walls.len(), 2);
    // the two walls share the mitre's edge, the line at the corner
    assert_eq!(edges(&cornered), (7, 6));

    let square = chain(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]]);
    let (walls, f) = swept(&square, &xy(), &[up]);
    assert_eq!(walls.faces().len(), 4);
    assert_eq!(f.walls[0][0].len(), 4);
    near(area_of(&walls), 80.0, 1e-12);

    // Ten collinear lines are one line: one wall.
    let pts: Vec<Point3> = (0..=10).map(|i| p3(0.0, 0.0, f64::from(i))).collect();
    let (tall, f) = swept(&line10, &xy(), &polyline(&pts));
    near(area_of(&tall), 100.0, 1e-12);
    assert_eq!(tall.faces().len(), 1);
    assert_eq!(f.walls.len(), 10);

    // A polyline through a quarter circle of radius 30 in the yz plane: a wall along each of
    // the 40 lines, mitred at each joint about the profile's line, so 10 times its length
    // exactly (the application held 10 x 15 pi within 2e-3).
    let arc: Vec<Point3> = (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0 * FRAC_PI_2;
            p3(0.0, 30.0 * (1.0 - fmath::cos(t)), 30.0 * fmath::sin(t))
        })
        .collect();
    // The profile stands square to the first line (the application tilted it by half a step).
    let first = Frame::new(Point3::ORIGIN, arc[1] - arc[0], Vec3::X).unwrap();
    let (curved, _) = swept(&line10, &first, &polyline(&arc));
    assert_eq!(curved.faces().len(), 40, "a wall along each line");
    let length = 40.0 * 2.0 * 30.0 * fmath::sin(FRAC_PI_2 / 80.0);
    near(area_of(&curved), 10.0 * length, 1e-11);
    near(10.0 * length, 10.0 * 30.0 * FRAC_PI_2, 2e-3);

    // A bent chain along the same path: two walls along each line, sharing every seam: the
    // profile's two segments at each of the 41 points and its three vertices along each of
    // the 40 lines.
    let bent = chain(&[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0]]);
    let (two, _) = swept(&bent, &first, &polyline(&arc));
    assert_eq!(two.faces().len(), 2 * 40);
    assert_eq!(
        edges(&two).0,
        2 * 41 + 3 * 40,
        "the walls share their seams"
    );
}

/// The open hexagon of the application's `thicken_closed_bodies` (#2693): five sides of a regular
/// hexagon of circumradius 10 centred 40 from the z axis, swept round the circle of radius 40: a
/// wall per side, closed round the path, each by Pappus its length times the turn of its middle.
#[test]
fn an_open_hexagon_round_a_circle_is_five_rings() {
    let r0 = 5.0 * 3.0_f64.sqrt();
    // In the frame at the path's start (40, 0, 0), its z along the path (+y), x out (+x).
    let start = p3(40.0, 0.0, 0.0);
    let frame = Frame::new(start, Vec3::Y, Vec3::X).unwrap();
    let hex = [
        [10.0, 0.0],
        [5.0, -r0],
        [-5.0, -r0],
        [-10.0, 0.0],
        [-5.0, r0],
        [5.0, r0],
    ];
    let open: Vec<[f64; 2]> = hex.to_vec();
    let round = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start,
        angle: TAU,
    };
    let (b, f) = swept(&chain(&open), &frame, &[round]);
    assert_eq!(b.faces().len(), 5);
    assert_eq!(f.walls[0][0].len(), 5);
    // every middle's distance from the axis: 40 plus the side's middle x
    let middles: f64 = open
        .windows(2)
        .map(|w| 40.0 + 0.5 * (w[0][0] + w[1][0]))
        .sum();
    near(area_of(&b), 10.0 * TAU * middles, 1e-11);
    // the chain's two ends each sweep a circle: the sheet's free boundary
    assert_eq!(edges(&b).1, 2);
}

/// The application's `sweep_sheet_refuses_bad_input`, as scx names each refusal.
#[test]
fn bad_open_sweeps_are_refused() {
    let line10 = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    // (A frame off the path's start or tilted from its tangent along this straight path now
    // builds: a_chain_part_way_along_is_carried_back_and_a_tilted_one_at_a_corner_refused and
    // a_chain_not_square_to_a_smooth_path_is_carried_from_where_it_lies.)
    // An arc piece whose axis the chain crosses.
    let tight = Piece::Arc {
        centre: p3(5.0, 0.0, 5.0),
        axis: Vec3::Y.normalized().unwrap(),
        start: p3(0.0, 0.0, 5.0),
        angle: PI / 3.0,
    };
    assert!(matches!(
        refused(&line10, &xy(), &[up, tight]),
        MakeError::Refused(Refusal::TightArc { piece: 1, .. })
    ));
}

/// The arc piece `r` 5 about `-x` through `(0, 5, 0)`: from the origin going up `+z`, a
/// quarter turn on to `(0, 5, 5)` going `+y`.
fn quarter() -> Piece {
    Piece::Arc {
        centre: p3(0.0, 5.0, 0.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    }
}

/// A corner next to an arc piece where the runs meet on one curve (module `sweep::cornered`,
/// "Sheets"): each run cut back to the mitre plane and the runs stitched into one sheet,
/// with no edge left open on the mitre.
///
/// - A chain along the corner's axis lies in the mitre plane: the quarter turn's wall
///   (Pappus: 2 times 5 pi / 2) and the line's (2 times 10), as in the application's
///   probe (which built 3 faces, 10 of 11 edges free, area 37.91: docs/12
///   `sheet-arc-corner-sewn-over`).
/// - Line, corner, then an arc piece, the chain again along the corner's axis (the corner
///   `bad_open_sweeps_are_refused` refused before KC-18 item 1): 50 + 50 + 10 times 5 pi / 2.
/// - A chain wholly behind the mitre plane of a corner after the arc (radii 6 to 7, the
///   leaving line skew, a right-angle turn): it reaches the plane on the leads alone, mitred
///   as lines are: the arc's wall (1 times 6.5 pi / 2), the line's (1 times 10) and both
///   leads' stretches to the plane, a point `r` out reaching it `r / sqrt 2` past the joint
///   on each side (`2 r / sqrt 2` over `r` from 1 to 2: `1.5 sqrt 2`).
#[test]
fn corners_next_to_arcs_where_the_runs_meet() {
    let skew = Vec3::new(1.0, 0.0, -1.0).normalized().unwrap().as_vec() * 10.0;
    let j = p3(0.0, 5.0, 5.0);
    let cases: [(Polycurve, Vec<Piece>, f64); 3] = [
        (
            chain(&[[-1.0, 0.0], [1.0, 0.0]]),
            vec![quarter(), line(j, p3(0.0, 5.0, 15.0))],
            2.0 * 5.0 * FRAC_PI_2 + 20.0,
        ),
        (
            chain(&[[0.0, 0.0], [10.0, 0.0]]),
            vec![
                line(Point3::ORIGIN, p3(0.0, 0.0, 5.0)),
                line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0)),
                Piece::Arc {
                    centre: p3(0.0, 10.0, 5.0),
                    axis: (-Vec3::X).normalized().unwrap(),
                    start: p3(0.0, 5.0, 5.0),
                    angle: FRAC_PI_2,
                },
            ],
            100.0 + 10.0 * 5.0 * FRAC_PI_2,
        ),
        (
            chain(&[[0.0, -1.0], [0.0, -2.0]]),
            vec![quarter(), line(j, j + skew)],
            6.5 * FRAC_PI_2 + 10.0 + 1.5 * SQRT_2,
        ),
    ];
    for (k, (profile, pieces, want)) in cases.iter().enumerate() {
        let (body, faces) = swept(profile, &xy(), pieces);
        near(area_of(&body), *want, 1e-9);
        // one sheet, each face sharing its edges with its neighbours: the free edges are the
        // chain's two ends' paths and the chain at the path's two ends
        let (all, free) = edges(&body);
        let faces_n = body.faces().len();
        assert_eq!(
            all - free,
            faces_n - 1,
            "case {k}: {all} edges, {free} free, {faces_n} faces"
        );
        assert_eq!(faces.walls.len(), pieces.len(), "case {k}");
    }
}

/// Simpson's rule over `[a, b]` in 4000 steps: to rounding for the smooth integrands below.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 4000;
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f64::from(if i % 2 == 1 { 4 } else { 2 }) * f(a + f64::from(i) * h);
    }
    s * h / 3.0
}

/// Up `+z` to `(0, 0, 5)`, over `+y` to the joint `(0, 5, 5)`, and a quarter turn about `-x`
/// through `(0, 10, 5)` on up: a right-angle corner onto an arc piece, its axis along `x`.
fn onto_a_bend() -> Vec<Piece> {
    vec![
        line(Point3::ORIGIN, p3(0.0, 0.0, 5.0)),
        line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0)),
        Piece::Arc {
            centre: p3(0.0, 10.0, 5.0),
            axis: (-Vec3::X).normalized().unwrap(),
            start: p3(0.0, 5.0, 5.0),
            angle: FRAC_PI_2,
        },
    ]
}

/// A corner next to an arc piece where an arc carries part of the section to the mitre plane
/// (PF1536, module `sweep::cornered` "Sheets" and `sweep::gap`): the runs' cuts part there,
/// and the gap between them is filled with a face of the mitre plane, the sheet exact and clean.
/// Each area is the closed form, point by point of the chain (a chain point `v` across the
/// path's plane, the mitre plane `y + z = 10`):
///
/// - Onto a bend ([`onto_a_bend`]), the chain from `(-1, -1)` to `(1, 1)`, so `v` runs over
///   `[-1, 1]` with `sqrt 2` of chain per unit. The lines' walls reach the plane after
///   `10 - v` (the first mitre `y + z = 5`). A point `v > 0` reaches it on the bend's lead,
///   `v` back, then turns the whole quarter at radius `5 - v`; a point `v < 0` on the bend
///   itself, at the turn `phi = pi / 4 - asin(5 / ((5 - v) sqrt 2))`, so it turns
///   `pi / 2 - phi`. The gap lies over `v < 0` between the over line's foot `sqrt 2 v` and
///   the bend's `sqrt 2 (5 - (5 - v) cos phi)` along the plane, at `x = v` both.
/// - The same along `y` only (`(0, -1)` to `(0, 1)`): section and path in one plane, so both
///   cuts lie on one line of the mitre plane. The gap has no area and is no face; the stitch
///   cuts the longer cut at the shorter's end.
/// - A quarter turn arriving (radius `5 - s` at chain point `s`) then a line, the chain from
///   `(-1, -1)` to `(1, 1)`: a point `s > 0` reaches the plane on the quarter's lead (`s`
///   on, past the whole quarter), a point `s < 0` on the quarter at the turn
///   `alpha = pi / 4 + asin(5 / ((5 - s) sqrt 2))`; the line's walls reach it after `10 + s`.
///   The gap lies over `s < 0` between `-sqrt 2 (5 - s) cos alpha` and `sqrt 2 s`.
#[test]
fn corners_next_to_arcs_where_the_runs_part_are_filled() {
    let r2 = SQRT_2;
    let phi = |v: f64| PI / 4.0 - fmath::asin(5.0 / ((5.0 - v) * r2));
    let lines = |w: f64| simpson(|v| 10.0 - v, -1.0, 1.0) * w;
    let bend = |w: f64| {
        w * (simpson(|v| (5.0 - v) * (FRAC_PI_2 - phi(v)), -1.0, 0.0)
            + simpson(|v| v + (5.0 - v) * FRAC_PI_2, 0.0, 1.0))
    };
    let gap = simpson(
        |v| r2 * (5.0 - (5.0 - v) * fmath::cos(phi(v)) - v).abs(),
        -1.0,
        0.0,
    );
    let alpha = |s: f64| PI / 4.0 + fmath::asin(5.0 / ((5.0 - s) * r2));
    let arriving = r2
        * (simpson(|s| (5.0 - s) * alpha(s), -1.0, 0.0)
            + simpson(|s| (5.0 - s) * FRAC_PI_2 + s, 0.0, 1.0)
            + simpson(|s| 10.0 + s, -1.0, 1.0))
        + simpson(
            |s| r2 * ((5.0 - s) * fmath::cos(alpha(s)) + s).abs(),
            -1.0,
            0.0,
        );
    let j = p3(0.0, 5.0, 5.0);
    let cases: [(Polycurve, Vec<Piece>, f64, usize); 3] = [
        (
            chain(&[[-1.0, -1.0], [1.0, 1.0]]),
            onto_a_bend(),
            lines(r2) + bend(r2) + gap,
            1,
        ),
        (
            chain(&[[0.0, -1.0], [0.0, 1.0]]),
            onto_a_bend(),
            lines(1.0) + bend(1.0),
            0,
        ),
        (
            chain(&[[-1.0, -1.0], [1.0, 1.0]]),
            vec![quarter(), line(j, p3(0.0, 5.0, 15.0))],
            arriving,
            1,
        ),
    ];
    for (k, (profile, pieces, want, gaps)) in cases.iter().enumerate() {
        let (body, faces) = swept(profile, &xy(), pieces);
        near(area_of(&body), *want, 1e-9);
        assert_eq!(faces.walls.len(), pieces.len(), "case {k}");
        // the gap faces: the planes of the mitre at the bend, none of them walls
        let mitre = body
            .faces()
            .filter(|f| match f.surface() {
                scx_surface::Surface::Plane(p) => {
                    let n = p.frame().z().as_vec();
                    (n.dot(Vec3::new(0.0, 1.0, 1.0)).abs() - r2).abs() < 1e-12
                }
                _ => false,
            })
            .count();
        assert_eq!(mitre, *gaps, "case {k}");
    }
    // docs/12 `sheet-arc-corner-sewn-over`'s skew corner (the application sews its runs 0.056
    // apart, area 35.718443): one sheet, clean, the gap a face. No closed form is held here:
    // the walls past the plane are not ruled by one formula per point.
    let skew = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap().as_vec() * 10.0;
    let (body, _) = swept(
        &chain(&[[-1.0, 0.0], [1.0, 0.0]]),
        &xy(),
        &[quarter(), line(j, j + skew)],
    );
    // the arc's wall, the line's, the lead's stretch to the plane and the gap face, each sharing
    // an edge with the gap and with its neighbour
    let (all, free) = edges(&body);
    assert_eq!((body.faces().len(), all - free), (4, 4));
    near(area_of(&body), 35.740_460_126_926, 1e-9);
}

/// A chain that reaches farther to a corner's inner side than half a run is long: the same sheet
/// whichever end the chain is drawn from and whichever way the path is walked. Up `+z` to
/// `(0, 0, 4)`, a right-angle corner and a bend of radius 10 heading `+x`, the mitre plane
/// `x + z = 4`. Halfway up the line only the chain's points before `x = 2` have not passed it, and
/// halfway round the shorter bend only those before `x = 1.9` have.
///
/// By the chain's point at `x = u`, for the steps the chain takes along `x` and along `y`: the
/// line's walls reach the plane after `4 - u`. The bend's leave it at the turn `phi`, where `(10 +
/// u) (cos phi - sin phi) = 10`, for `u > 0`, and on its lead, `-u` before it, elsewhere. Along a
/// step across `y` the two cuts lie `sqrt 2 (u - (10 + u) sin phi)` apart, which the gap fills.
#[test]
fn a_chain_past_the_mitre_halfway_along_its_run_builds_from_either_end() {
    let phi = |u: f64| fmath::acos(10.0 / ((10.0 + u) * SQRT_2)) - PI / 4.0;
    let up = |u: f64| 4.0 - u;
    let gap = |u: f64| {
        if u > 0.0 {
            SQRT_2 * (u - (10.0 + u) * fmath::sin(phi(u)))
        } else {
            0.0
        }
    };
    let want = |points: &[[f64; 2]], turn: f64| -> f64 {
        let bend = |u: f64| (10.0 + u) * turn - if u > 0.0 { (10.0 + u) * phi(u) } else { u };
        let step = |w: &[[f64; 2]]| {
            let ([a, c], [b, d]) = (w[0], w[1]);
            let (a, b) = (a.min(b), a.max(b));
            // a step across `y`, else one along `x`
            if a == b {
                return (d - c).abs() * (up(a) + bend(a) + gap(a));
            }
            // the bend's length changes its form at the path
            let walls = |u: f64| up(u) + bend(u);
            simpson(walls, a, b.min(a.max(0.0))) + simpson(walls, a.max(0.0), b)
        };
        points.windows(2).map(step).sum()
    };
    let one_step = vec![[-1.0, 0.0], [3.0, 0.0], [3.0, 1.0]];
    near(want(&one_step, FRAC_PI_2), 96.505_551_442_69, 1e-12);
    // drawn from its far end, neither its first segment nor its first corner is left halfway up
    let two_steps = vec![[-1.0, 0.0], [2.5, 0.0], [2.5, 1.0], [3.0, 1.0], [3.0, 2.0]];
    // one no point of which is left there
    let beyond = vec![[2.5, 0.0], [3.0, 0.0], [3.0, 1.0]];
    let centre = p3(0.0, 0.0, 14.0);
    let joint = p3(0.0, 0.0, 4.0);
    for turn in [FRAC_PI_2, 0.3] {
        let (s, c) = fmath::sin_cos(turn);
        let far = p3(10.0 * s, 0.0, 14.0 - 10.0 * c);
        let bend = |axis: Vec3, start: Point3| Piece::Arc {
            centre,
            axis: axis.normalized().unwrap(),
            start,
            angle: turn,
        };
        let there = [line(Point3::ORIGIN, joint), bend(-Vec3::Y, joint)];
        let home = [bend(Vec3::Y, far), line(joint, Point3::ORIGIN)];
        let at_home = Frame::new(far, Vec3::new(-c, 0.0, -s), Vec3::new(s, 0.0, -c)).unwrap();
        for points in [&one_step, &two_steps, &beyond] {
            for back in [false, true] {
                let mut drawn = points.clone();
                if back {
                    drawn.reverse();
                }
                let mirrored: Vec<[f64; 2]> = drawn.iter().map(|&[x, y]| [x, -y]).collect();
                for (drawn, frame, pieces) in [(&drawn, xy(), &there), (&mirrored, at_home, &home)]
                {
                    println!("turn {turn}, {drawn:?}");
                    let (body, faces) = swept(&chain(drawn), &frame, pieces);
                    near(area_of(&body), want(points, turn), 1e-9);
                    assert_eq!(faces.walls.len(), 2);
                }
            }
        }
    }
}

/// A frame at the origin tilted from the path's tangent by `0.1` about `x`, its normal along
/// the path's way (`back`: against it). Its `y` axis is `(0, 1, -0.1) / m` (or its negative),
/// `m = sqrt 1.01`.
fn tilted(back: bool) -> Frame {
    let z = Vec3::new(0.0, 0.1, 1.0);
    Frame::new(Point3::ORIGIN, if back { -z } else { z }, Vec3::X).unwrap()
}

/// KC-18 item 2: a chain not square to the path at its start, along a smooth open path, is
/// carried rigidly from where it lies on the walls by kind (module `sweep::walls`, each arc's
/// wall the exact revolution; SD55), as SolidCraft's `sweep_sheet` sweeps it where it lies; its
/// walls alone, as one sheet with no caps. The chain runs `4` along the frame's `y` then `3`
/// along `x`, in a frame tilted from the tangent by `0.1` (the application's own polyline test
/// starts `0.0196` off its tangent), facing the path's way and against it.
///
/// - Up `z` by 5: the first wall a parallelogram, `4 . 5` times the `y` axis's part across
///   `z` (`1 / m`); the second a rectangle `3 . 5`.
/// - Round the quarter turn about `-x` through `(0, 5, 0)`: the first segment lies in the
///   plane square to the axis, so its wall is a quarter annulus between the radii of its two
///   ends (`r^2 = s^2 -+ 10 s / m + 25` at `s` along it); the second runs along the axis, a
///   quarter cylinder of its far end's radius, `3` long.
///
/// One sheet: two walls sharing the middle vertex's path, the chain's two end vertices'
/// paths and the chain at the path's two ends free.
#[test]
fn a_chain_not_square_to_a_smooth_path_is_carried_from_where_it_lies() {
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    let m = 1.01_f64.sqrt();
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    for back in [false, true] {
        let frame = tilted(back);
        let (straight, f) = swept_procedural(&bent, &frame, &[up]);
        near(area_of(&straight), 20.0 / m + 15.0, 1e-11);
        assert_eq!(f.walls.len(), 1);
        assert_eq!(f.walls[0][0].len(), 2);
        assert_eq!(edges(&straight), (7, 6), "back {back}");
        // the far end of the chain toward the axis (the frame facing the way) or away
        let sign: f64 = if back { -1.0 } else { 1.0 };
        let r4 = (41.0 - sign * 40.0 / m).sqrt();
        let annulus = FRAC_PI_2 / 2.0 * (25.0 - r4 * r4).abs();
        let (bend, f) = swept_procedural(&bent, &frame, &[quarter()]);
        near(area_of(&bend), annulus + 3.0 * r4 * FRAC_PI_2, 1e-9);
        assert_eq!(f.walls[0][0].len(), 2);
        assert_eq!(edges(&bend), (7, 6), "back {back}");
    }
}

/// PF1620 (check-walls-2): the tilted chain's two walls up `z` are procedural path sweeps
/// whose nets lie within about `3e-13` of their definitions. The full check asks their pair as
/// those nets, every strip and band carrying the bound, and decides it: no pair is refused
/// (before, the walls' pair was refused `SsiRefused`, `Procedural`).
#[test]
fn a_tilted_chains_sweep_walls_are_asked_as_their_nets() {
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    for back in [false, true] {
        let (body, _) = swept_procedural(&bent, &tilted(back), &[up]);
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{found:?}");
        assert!(
            !found
                .undecided
                .iter()
                .any(|u| matches!(u, scx_check::Undecided::SsiRefused { .. })),
            "back {back}: {:?}",
            found.undecided
        );
    }
}

/// SD55: round the quarter turn the tilted chain's walls are the exact revolutions of its
/// segments (module `walls`, kc-make7), as the pin builds them, no longer path sweeps'
/// certified fits. Those were fitted within a few `1e-6` of their definitions, so the
/// nets' pads alone left no band along the crease the walls share and the check read the
/// definitions there (PF2461, PF2477; scx-check `band` module doc, "Procedural
/// definitions"; now driven by `sweep_along`'s tilted square). Now each wall is a revolution,
/// not a path sweep, and the check finds nothing, both ways.
#[test]
fn a_tilted_chains_walls_round_the_quarter_turn_are_exact_revolutions() {
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    for back in [false, true] {
        let body = sweep_open(
            &bent,
            &tilted(back),
            &path(&[quarter()]),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body;
        assert_eq!(body.faces().len(), 2, "back {back}");
        // each wall the revolution of its segment's form about the quarter's axis
        assert!(
            body.faces().all(|f| matches!(
                f.surface(),
                scx_surface::Surface::Procedural(p)
                    if matches!(p.definition(), scx_surface::Definition::Revolution(_))
            )),
            "back {back}"
        );
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{found:?}");
        assert!(
            found.undecided.is_empty(),
            "back {back}: {:?}",
            found.undecided
        );
    }
}

/// KC-18 item 2 with KC-2: a chain drawn part way along the path, its plane crossing it, is
/// carried back to the path's start as a region's profile is: the line `10` along `x` drawn at
/// height 1 over a path up `z` by 5 sweeps the whole path (area 50, from the start's height to
/// the end's). A chain whose plane holds the path's direction at the start of a path with a
/// corner is refused by name where a line piece moves a segment along itself (a chain merely
/// tilted there is built, `a_tilted_chain_along_lines_meets_on_the_mitre_planes`); the line
/// `10` along `x` there lies square to the path, so it is built as drawn square (kc-make8,
/// `a_chain_whose_plane_holds_the_path_direction`).
#[test]
fn a_chain_part_way_along_is_carried_back_and_one_along_the_path_at_a_corner_refused() {
    let line10 = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let at_one = Frame::new(p3(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
    let (body, _) = swept(&line10, &at_one, &[up]);
    near(area_of(&body), 50.0, 1e-12);
    let has = |q: Point3| body.vertices().any(|v| v.point().distance(q) <= 1e-9);
    assert!(has(Point3::ORIGIN) && has(p3(10.0, 0.0, 5.0)));
    let over = line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0));
    let hold = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    assert!(matches!(
        refused(
            &chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]),
            &hold,
            &[up, over]
        ),
        MakeError::Refused(Refusal::Law(_))
    ));
    let (body, _) = swept(&line10, &hold, &[up, over]);
    near(area_of(&body), 100.0, 1e-12);
}

/// `sweep_open` of `profile` by `by`, unwrapped, its check finding nothing (the procedural
/// faces' pairs left undecided, as [`swept_procedural`]) and reading one sheet.
#[track_caller]
fn swept_by(
    profile: &Polycurve,
    frame: &Frame,
    pieces: &[Piece],
    by: &PathFrame,
) -> (Brep, SweepFaces) {
    let m = sweep_open(
        profile,
        frame,
        &path(pieces),
        by,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
    assert!(m.faces.start.is_empty() && m.faces.end.is_empty());
    (m.body, m.faces)
}

/// KC-18 item 4 (SolidCraft's `sweep_sheet_with` by a `SweepControl`): a chain by shape laws
/// along a smooth open path takes the procedural walls (exact), by rails the skin (Sampled,
/// `Owed::PathSkin`); no caps. A line 2 long across a path 10 up `z`: scaled to 2 at the end
/// it sweeps a trapezoid of area 30; twisted a quarter turn, the helicoid
/// `L (sqrt(1 + k^2) + asinh(k) / k)` with `k` the twist per length. A line 4 out from a path
/// 20 along `x`, its end on a rail from 4 out to 9 out, sweeps the trapezoid 130.
#[test]
fn a_chain_by_laws_or_rails_along_a_smooth_path() {
    let across = chain(&[[-1.0, 0.0], [1.0, 0.0]]);
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ten = [line(Point3::ORIGIN, p3(0.0, 0.0, 10.0))];
    let scaled = PathFrame::Shaped(Shape {
        end_scale: 2.0,
        ..Shape::PLAIN
    });
    let (body, faces) = swept_by(&across, &up, &ten, &scaled);
    near(area_of(&body), 30.0, 1e-9);
    assert_eq!(faces.basis, None);
    let quarter = PathFrame::Shaped(Shape {
        twist: FRAC_PI_2,
        ..Shape::PLAIN
    });
    let (body, _) = swept_by(&across, &up, &ten, &quarter);
    let k = FRAC_PI_2 / 10.0;
    let root = (1.0 + k * k).sqrt();
    let helicoid = 10.0 * (root + fmath::ln(k + root) / k);
    // The area runs up to the edges as stored, and the rims are helices fitted as splines: the
    // closed form and what lies between them and the exact ones (row PF7143).
    let between = past_trims(&body);
    assert!(between.abs() < 1e-6, "{between:e}");
    let finer = past_trims_over(&body, 16_000) - between;
    assert!(finer.abs() < 1e-10 * helicoid, "not settled: {finer:e}");
    near(area_of(&body), helicoid + between, 1e-9);

    let out = chain(&[[0.0, 0.0], [4.0, 0.0]]);
    let square = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let railed = PathFrame::Railed {
        rails: Rails::One(Rail::Line {
            from: p3(0.0, 4.0, 0.0),
            to: p3(20.0, 9.0, 0.0),
        }),
        fit: RailFit::Scale,
    };
    let along = [line(Point3::ORIGIN, p3(20.0, 0.0, 0.0))];
    let (body, faces) = swept_by(&out, &square, &along, &railed);
    near(area_of(&body), 130.0, 1e-6);
    assert_eq!(
        faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
}

/// A chain by a controlled frame (a twist, an end scale, rails or a direction) runs along one
/// smooth run only: through a corner it is `OpenFrameAtCorner`, as SolidCraft refuses it.
/// Round a closed path the frame is `NeedsKind` (`scx_paths::sweep_point_path_open` skins it).
#[test]
fn a_chain_by_a_controlled_frame_is_refused_through_a_corner() {
    let across = chain(&[[-1.0, 0.0], [1.0, 0.0]]);
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let bent = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        line(p3(0.0, 0.0, 10.0), p3(0.0, 10.0, 10.0)),
    ];
    let twisted = PathFrame::Shaped(Shape {
        twist: 1.0,
        ..Shape::PLAIN
    });
    let e = sweep_open(
        &across,
        &up,
        &path(&bent),
        &twisted,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(e, MakeError::Unsupported(Unsupported::OpenFrameAtCorner));
    let ring = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 10.0)),
        line(p3(0.0, 0.0, 10.0), p3(0.0, 10.0, 10.0)),
        line(p3(0.0, 10.0, 10.0), p3(0.0, 10.0, 0.0)),
        line(p3(0.0, 10.0, 0.0), Point3::ORIGIN),
    ];
    let e = sweep_open(
        &across,
        &up,
        &path(&ring),
        &twisted,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Unsupported(Unsupported::NeedsKind {
            kind: Needed::ProceduralSweep
        })
    );
}

/// PF1536 remainder (kc-make5): a closed chain at a corner next to an arc. Its runs' cuts on
/// the mitre plane are loops; the gap is filled between them as for an open chain, also where
/// it runs through the chain's start. The square `[-1, 1]^2` onto a bend ([`onto_a_bend`]):
/// its points at `y < 0` reach the plane on the bend and part from the over line's (module
/// `sweep::gap`). Along the sides `x = +-1` the two runs carry their points to one line of the
/// plane, so they part with no area; the one gap face lies between the two cuts of the bottom
/// side. Each segment's walls and its share of the gap are what that segment alone sweeps
/// (an open chain, whose gaps meet the neighbours' on the same straight edges between the
/// runs' images of the shared corner), so the sheet's area is the four sides' sum. Started at
/// `(-1, -1)` the gap runs through the chain's start; started at `(1, -1)` it does not. That
/// sum is held to the closed form too.
#[test]
fn a_closed_chain_at_a_corner_next_to_an_arc_is_filled() {
    let sides = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let open: f64 = (0..4)
        .map(|i| {
            let side = chain(&[sides[i], sides[(i + 1) % 4]]);
            area_of(&swept(&side, &xy(), &onto_a_bend()).0)
        })
        .sum();
    // the closed form, point by point as in `corners_next_to_arcs_where_the_runs_part_are_filled`
    // (`v` the chain's `y`): each point's walls, the sides along `y` integrated, the bottom
    // and top at `v = -1, 1`, and the gap over the bottom, 2 long
    let r2 = SQRT_2;
    let phi = |v: f64| PI / 4.0 - fmath::asin(5.0 / ((5.0 - v) * r2));
    let wall = |v: f64| {
        10.0 - v
            + if v < 0.0 {
                (5.0 - v) * (FRAC_PI_2 - phi(v))
            } else {
                v + (5.0 - v) * FRAC_PI_2
            }
    };
    let walls =
        2.0 * (wall(-1.0) + wall(1.0)) + 2.0 * (simpson(wall, -1.0, 0.0) + simpson(wall, 0.0, 1.0));
    let gap = 2.0 * r2 * (5.0 - 6.0 * fmath::cos(phi(-1.0)) + 1.0).abs();
    near(open, walls + gap, 1e-9);
    for k in [0, 1] {
        let mut points: Vec<[f64; 2]> = (0..4).map(|i| sides[(i + k) % 4]).collect();
        points.push(sides[k]);
        let (body, faces) = swept(&chain(&points), &xy(), &onto_a_bend());
        near(area_of(&body), open, 1e-9);
        assert_eq!(faces.walls.len(), 3, "start {k}");
        let mitre = body
            .faces()
            .filter(|f| match f.surface() {
                scx_surface::Surface::Plane(p) => {
                    let n = p.frame().z().as_vec();
                    (n.dot(Vec3::new(0.0, 1.0, 1.0)).abs() - SQRT_2).abs() < 1e-12
                }
                _ => false,
            })
            .count();
        assert_eq!(mitre, 1, "start {k}");
        // a tube open at both ends: only the two end squares' edges are free
        let free = edges(&body).1;
        assert_eq!(free, 8, "start {k}");
    }
}

/// The chain of cubic segments by their control points.
fn cubics(segs: &[[[f64; 2]; 4]]) -> Polycurve {
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let segments = segs
        .iter()
        .map(|c| Segment::cubic(at(c[0]), at(c[1]), at(c[2]), at(c[3])))
        .collect();
    Polycurve::new(segments, doc().resolution()).unwrap()
}

/// kc-make6 (PF1536 rest): a cubic chain crossing the mitre plane at a corner next to an arc
/// (module `sweep::gap`): its crossings are certified (`scx_planar::crossings` against the
/// plane's trace), and where the leaving run's walls carry on across the plane in one face
/// (its lead and its line piece), the crossing lies inside that run's cut edge, which is split
/// there so the gap face meets it edge for edge. The application sews over the gap.
///
/// The area in closed form, point by point as in
/// [`corners_next_to_arcs_where_the_runs_part_are_filled`] (a quarter turn arriving, then a
/// line up): a chain point `(x, y)` sweeps `(5 - y) alpha(y)` on the quarter for `y < 0`
/// (`alpha = pi / 4 + asin(5 / ((5 - y) sqrt 2))`), else the whole quarter and `y` of lead,
/// then `10 + y` on the line, each times the chain's speed `|p'(s)|` (Pappus: the profile's
/// plane holds the arc's axis). The gap over `y < 0` is `sqrt 2 |(5 - y) cos alpha + y|` wide
/// along the plane, times `x'(s)`. Each S below crosses `y = 0` at `s = 1/2`.
#[test]
fn cubic_chains_crossing_the_mitre_next_to_an_arc_are_filled() {
    let r2 = SQRT_2;
    let alpha = |y: f64| PI / 4.0 + fmath::asin(5.0 / ((5.0 - y) * r2));
    // one segment's share, by its point and derivative at `s` in [0, 1]; the gap's signed
    // (a loop's area by its `x` alone: the chain-end edge runs at one `x`)
    let share = |b: &dyn Fn(f64) -> [f64; 2], d: &dyn Fn(f64) -> [f64; 2]| {
        let walls = |s: f64| {
            let y = b(s)[1];
            let arriving = if y < 0.0 {
                (5.0 - y) * alpha(y)
            } else {
                (5.0 - y) * FRAC_PI_2 + y
            };
            fmath::hypot(d(s)[0], d(s)[1]) * (arriving + 10.0 + y)
        };
        let gap = |s: f64| {
            let y = b(s)[1];
            if y < 0.0 {
                r2 * ((5.0 - y) * fmath::cos(alpha(y)) + y).abs() * d(s)[0]
            } else {
                0.0
            }
        };
        simpson(walls, 0.0, 1.0) + simpson(gap, 0.0, 1.0).abs()
    };
    let want = |segs: &[[[f64; 2]; 4]]| {
        let mut total = 0.0;
        for c in segs {
            let b = |s: f64| {
                let u = 1.0 - s;
                [0, 1].map(|k| {
                    u * u * u * c[0][k]
                        + 3.0 * u * u * s * c[1][k]
                        + 3.0 * u * s * s * c[2][k]
                        + s * s * s * c[3][k]
                })
            };
            let d = |s: f64| {
                let u = 1.0 - s;
                [0, 1].map(|k| {
                    3.0 * (u * u * (c[1][k] - c[0][k])
                        + 2.0 * u * s * (c[2][k] - c[1][k])
                        + s * s * (c[3][k] - c[2][k]))
                })
            };
            total += share(&b, &d);
        }
        total
    };
    let j = p3(0.0, 5.0, 5.0);
    let pieces = [quarter(), line(j, p3(0.0, 5.0, 15.0))];
    let s_bend = [[[-1.0, -1.0], [-0.3, -1.0], [0.3, 1.0], [1.0, 1.0]]];
    let two = [
        [[-1.0, -1.0], [-0.6, -1.0], [-0.4, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [0.4, 1.0], [0.6, -1.0], [1.0, -1.0]],
    ];
    let mitre = |body: &Brep| {
        body.faces()
            .filter(|f| match f.surface() {
                scx_surface::Surface::Plane(p) => {
                    let n = p.frame().z().as_vec();
                    (n.dot(Vec3::new(0.0, 1.0, 1.0)).abs() - r2).abs() < 1e-12
                }
                _ => false,
            })
            .count()
    };
    // (faces, free edges): the walls, a gap face per stretch past the plane; free, the
    // start and end sections, the chain ends' side edges and each gap's edge at a chain end
    for (k, (segs, shape)) in [(&s_bend[..], (4, 8)), (&two[..], (8, 10))]
        .into_iter()
        .enumerate()
    {
        let (body, faces) = swept_procedural(&cubics(segs), &xy(), &pieces);
        near(area_of(&body), want(segs), 1e-8);
        assert_eq!(faces.walls.len(), pieces.len(), "case {k}");
        // one gap face per segment's stretch past the plane
        assert_eq!(mitre(&body), segs.len(), "case {k}");
        let (_, free) = edges(&body);
        assert_eq!((body.faces().len(), free), shape, "case {k}");
        // where the runs meet the cuts share the lead's exact image; only the arc run's cut
        // over each gap (its revolution's section) is fitted
        assert_eq!(fitted(&body), segs.len(), "case {k}");
    }
    // onto a bend (the arc leaving): the same S, one gap face
    let (body, _) = swept_procedural(&cubics(&s_bend), &xy(), &onto_a_bend());
    assert_eq!(mitre(&body), 1);
    assert_eq!(fitted(&body), 1);
    // an ellipse arc, `(cos phi, 1.5 sin phi)` for `phi` from -1 to 1: its crossing in closed
    // form (`conic_crossings`), at `phi = 0`
    let e = |phi: f64| Point2::new(fmath::cos(phi), 1.5 * fmath::sin(phi));
    let arc = Segment::ellipse(
        Point2::ORIGIN,
        scx_num::vector2d::Vec2::new(1.0, 0.0),
        1.5,
        [e(-1.0), e(1.0)],
        scx_num::frame::Sense::Forward,
    );
    let profile = Polycurve::new(vec![arc], doc().resolution()).unwrap();
    let (body, _) = swept_procedural(&profile, &xy(), &pieces);
    let phi = |s: f64| -1.0 + 2.0 * s;
    let want = share(&|s| [fmath::cos(phi(s)), 1.5 * fmath::sin(phi(s))], &|s| {
        [-2.0 * fmath::sin(phi(s)), 3.0 * fmath::cos(phi(s))]
    });
    near(area_of(&body), want, 1e-8);
    assert_eq!(mitre(&body), 1);
    assert_eq!(fitted(&body), 1);
}

/// kc-make6 (KC-18): a chain tilted from a path of lines at its start is swept where it lies,
/// as SolidCraft's `sweep_sheet` sweeps it: each line's walls the section moved along it, cut
/// on each corner's mitre plane, where the runs meet exactly (the turn and the mitre's
/// reflection differ by `-2 c t2` on a point `c` along the arriving tangent). [`tilted`]'s
/// frame, up 5 then 5 along `-y`:
///
/// - The bent chain `(0,0)-(0,4)-(3,4)`, facing the path's way and against it: four plane
///   walls, the truth each planar quadrilateral's area from its corners. A point `p` of the
///   start section reaches the mitre plane (normal `(0,-1,1)/sqrt 2` through the corner `c`)
///   at `p + s z`, `s = (c - p).n / z.n`; the leaving run carries the turned section
///   `c + R p` (`R` the quarter turn about `x` taking `z` to `-y`) back to the same point, and
///   on to `c + R p - 5 y`. The application's areas `109.523964332` and `30.079010885`.
/// - A line then a half circle over the top: the arc's walls are elliptic cylinders (the
///   oblique extrusion of a circle), ruled between its exact forms in the sections. The
///   application's area `149.009629446`, its faces and edges as ours. The check leaves the
///   pair of the two ruled walls undecided, as it does procedural faces.
#[test]
fn a_tilted_chain_along_lines_meets_on_the_mitre_planes() {
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let over = line(p3(0.0, 0.0, 5.0), p3(0.0, -5.0, 5.0));
    let c = p3(0.0, 0.0, 5.0);
    let turn = |v: Vec3| Vec3::new(v.x, -v.z, v.y);
    let n = Vec3::new(0.0, -1.0, 1.0) * (0.5_f64.sqrt());
    let quad = |a: Point3, b: Point3, cc: Point3, d: Point3| 0.5 * (cc - a).cross(d - b).length();
    for (back, app) in [(false, 109.523964332), (true, 30.079010885)] {
        let frame = tilted(back);
        let (body, _) = swept(&bent, &frame, &[up, over]);
        assert_eq!(body.faces().len(), 4);
        assert_eq!(edges(&body), (12, 8), "back {back}");
        let start: Vec<Point3> = [[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]
            .iter()
            .map(|q| Point3::ORIGIN + (*frame.x() * q[0] + *frame.y() * q[1]))
            .collect();
        let mitre: Vec<Point3> = start
            .iter()
            .map(|&p| p + Vec3::Z * ((c - p).dot(n) / Vec3::Z.dot(n)))
            .collect();
        let leaving: Vec<Point3> = start
            .iter()
            .map(|&p| c + turn(p - Point3::ORIGIN))
            .collect();
        for (m, l) in mitre.iter().zip(&leaving) {
            // the leaving run's line through the turned point passes the arriving one's meet
            let off = (*m - *l).cross(Vec3::Y).length();
            assert!(off <= 1e-12, "off {off}");
        }
        let end: Vec<Point3> = leaving.iter().map(|&p| p - Vec3::Y * 5.0).collect();
        let want: f64 = (0..2)
            .map(|j| {
                quad(start[j], start[j + 1], mitre[j + 1], mitre[j])
                    + quad(mitre[j], mitre[j + 1], end[j + 1], end[j])
            })
            .sum();
        near(area_of(&body), want, 1e-12);
        near(want, app, 1e-10);
    }
    let arched = Polycurve::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(0.0, 4.0)),
            Segment::arc(
                Point2::new(1.5, 4.0),
                Point2::new(0.0, 4.0),
                Point2::new(3.0, 4.0),
                scx_num::frame::Sense::Reversed,
            ),
        ],
        doc().resolution(),
    )
    .unwrap();
    // the check finds nothing wrong but leaves the two NURBS walls' pair undecided
    let (body, _) = swept_procedural(&arched, &tilted(false), &[up, over]);
    assert_eq!(body.faces().len(), 4);
    assert_eq!(edges(&body), (12, 8));
    near(area_of(&body), 149.009629446, 1e-10);
}

/// `v` turned by `phi` about `+x`.
fn rx(v: Vec3, phi: f64) -> Vec3 {
    let (s, c) = (fmath::sin(phi), fmath::cos(phi));
    Vec3::new(v.x, v.y * c - v.z * s, v.y * s + v.z * c)
}

/// A path piece in the `y, z` plane for [`tilted_truth`]: a line, or an arc about `+x` through
/// `centre` turning `angle` (right-handed) from the piece's start.
#[derive(Clone, Copy)]
enum Yz {
    Line(Point3, Point3),
    Arc(Point3, Point3, f64),
}

impl Yz {
    fn piece(self) -> Piece {
        match self {
            Self::Line(a, b) => line(a, b),
            Self::Arc(start, centre, angle) => Piece::Arc {
                centre,
                axis: Vec3::X.normalized().unwrap(),
                start,
                angle,
            },
        }
    }

    /// The unit tangents at the start and the end.
    fn tangents(self) -> (Vec3, Vec3) {
        match self {
            Self::Line(a, b) => {
                let t = (b - a) * (1.0 / (b - a).length());
                (t, t)
            }
            Self::Arc(start, centre, angle) => {
                let r = start - centre;
                let t = Vec3::X.cross(r) * (1.0 / r.length());
                (t, rx(t, angle))
            }
        }
    }
}

/// A tilted sweep's case: its pieces, whether closed, the application's areas facing the way
/// and back (`None`: refused) and the faces.
type TiltCase<'a> = (&'a [Yz], bool, [Option<f64>; 2], usize);

/// The truth of the sheet a tilted chain sweeps along `pieces` (in the `y, z` plane, so every
/// turn of the section is about `x`): the chain `points` in `frame` at the path's start,
/// carried rigidly (each piece turning it by the angle between its tangents, an arc piece by
/// its own turn). A line piece's walls are the planar quadrilaterals between the chain's
/// points at its two ends: each point moved along the line from the carried section onto the
/// mitre plane of a corner there (the plane through the joint halving it), else the carried
/// section itself. An arc piece's wall is the revolution of the section carried to its start,
/// whose area is the turn times the integral over the segment of `|(x (q - c)) x q'|` (every
/// point of the generator turns about the axis at that speed). `closed`: the path ends where
/// it starts, its closing corner a mitre too.
fn tilted_truth(points: &[[f64; 2]], frame: &Frame, pieces: &[Yz], closed: bool) -> f64 {
    let q: Vec<Vec3> = points
        .iter()
        .map(|p| *frame.x() * p[0] + *frame.y() * p[1])
        .collect();
    let n = pieces.len();
    let joint = |k: usize| match pieces[k % n] {
        Yz::Line(a, _) | Yz::Arc(a, ..) => a,
    };
    let signed = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).x, a.dot(b));
    // the corner's mitre normal before piece k, if one
    let mitre = |k: usize| -> Option<Vec3> {
        if k == 0 && !closed {
            return None;
        }
        let (t1, t2) = (
            pieces[(k + n - 1) % n].tangents().1,
            pieces[k % n].tangents().0,
        );
        ((t1 - t2).length() > 1e-9).then(|| (t1 + t2) * (1.0 / (t1 + t2).length()))
    };
    let quad = |a: Point3, b: Point3, c: Point3, d: Point3| 0.5 * (c - a).cross(d - b).length();
    let mut phi = 0.0;
    let mut total = 0.0;
    for (k, &p) in pieces.iter().enumerate() {
        if k > 0 {
            phi += signed(pieces[k - 1].tangents().1, p.tangents().0);
        }
        let at = joint(k);
        let placed: Vec<Point3> = q.iter().map(|&v| at + rx(v, phi)).collect();
        match p {
            Yz::Line(a, b) => {
                let t = p.tangents().0;
                let onto = |m: Option<Vec3>, c: Point3, x: Point3, far: f64| match m {
                    Some(m) => x + t * ((c - x).dot(m) / t.dot(m)),
                    None => x + t * far,
                };
                let len = (b - a).length();
                let from: Vec<Point3> = placed.iter().map(|&x| onto(mitre(k), a, x, 0.0)).collect();
                let to: Vec<Point3> = placed
                    .iter()
                    .map(|&x| onto(mitre(k + 1).filter(|_| closed || k + 1 < n), b, x, len))
                    .collect();
                for j in 0..q.len() - 1 {
                    total += quad(from[j], from[j + 1], to[j + 1], to[j]);
                }
            }
            Yz::Arc(_, centre, angle) => {
                for j in 0..q.len() - 1 {
                    let d = placed[j + 1] - placed[j];
                    let speed =
                        |s: f64| Vec3::X.cross(placed[j] + d * s - centre).cross(d).length();
                    total += angle.abs() * simpson(speed, 0.0, 1.0);
                }
                phi += angle;
            }
        }
    }
    total
}

/// kc-make7 (KC-18): a chain tilted from the path at its start, along paths with arc pieces
/// and round closed paths, is swept where it lies, as SolidCraft's `sweep_sheet` sweeps it:
/// each arc piece turns the carried section about its axis, its walls the exact revolutions of
/// the segments' forms there (a line skew to the axis sweeps a hyperboloid); round a closed
/// path the section closes on itself, at the closing corner on the mitre. [`tilted`]'s frame
/// facing the path's way and against it, the bent chain `(0,0)-(0,4)-(3,4)`, each area held to
/// [`tilted_truth`] and to the application's (its probe, the pin at 303f928276):
///
/// - Up 5, over 5 along `-y`, then a quarter on about `x` through `(0, -5, 0)`: `195.709848734`
///   and `53.931618336`.
/// - The closed square up 5, along `-y`, down and back: `298.492882111`; facing back the second
///   corner's mitres meet inside the line (the application finds no faces either).
/// - The closed stadium up 5, a half turn over, down, a half turn back: `414.545025218` and
///   `165.211917413`.
/// - A whole turn about `x` through `(0, -5, 0)`: `344.743537610` and `95.410429804`.
/// - The chain with a half circle over its top, up, over and a quarter on: the application's
///   `266.385455358`; facing back its arc carries the chain both ways across its plane, but
///   no two of its points share a circle about the quarter's axis, so the walls do not fold
///   (kc-make9, decided exactly), and the corner's mitre passes the line's far end inside the
///   section (the line's walls `5 - y / m` long at `y` along the chain, negative past
///   `5.025`), as the bent chain's mitres meet on the square path. The application builds an
///   unsewn sheet of seven faces there (docs/12 `sheet-sweep-mitre-past-line-end`).
#[test]
fn a_tilted_chain_along_arcs_and_round_closed_paths_is_revolved() {
    let points = [[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]];
    let bent = chain(&points);
    let up = Yz::Line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let over = Yz::Line(p3(0.0, 0.0, 5.0), p3(0.0, -5.0, 5.0));
    let on = Yz::Arc(p3(0.0, -5.0, 5.0), p3(0.0, -5.0, 0.0), FRAC_PI_2);
    let down = Yz::Line(p3(0.0, -5.0, 5.0), p3(0.0, -5.0, 0.0));
    let back = Yz::Line(p3(0.0, -5.0, 0.0), Point3::ORIGIN);
    let top = Yz::Arc(p3(0.0, 0.0, 5.0), p3(0.0, -5.0, 5.0), PI);
    let low = Yz::Line(p3(0.0, -10.0, 5.0), p3(0.0, -10.0, 0.0));
    let bottom = Yz::Arc(p3(0.0, -10.0, 0.0), p3(0.0, -5.0, 0.0), PI);
    let ring = Yz::Arc(Point3::ORIGIN, p3(0.0, -5.0, 0.0), TAU);
    let cases: [TiltCase<'_>; 4] = [
        (
            &[up, over, on],
            false,
            [Some(195.709848734), Some(53.931618336)],
            6,
        ),
        (
            &[up, over, down, back],
            true,
            [Some(298.492882111), None],
            8,
        ),
        (
            &[up, top, low, bottom],
            true,
            [Some(414.545025218), Some(165.211917413)],
            8,
        ),
        (&[ring], true, [Some(344.743537610), Some(95.410429804)], 2),
    ];
    for (k, (yz, closed, apps, faces)) in cases.iter().enumerate() {
        let pieces: Vec<Piece> = yz.iter().map(|p| p.piece()).collect();
        for (facing_back, app) in [false, true].into_iter().zip(apps) {
            let frame = tilted(facing_back);
            let Some(app) = *app else {
                assert!(matches!(
                    refused(&bent, &frame, &pieces),
                    MakeError::Refused(Refusal::MitresMeet { .. })
                ));
                continue;
            };
            let (body, f) = swept_procedural(&bent, &frame, &pieces);
            let want = tilted_truth(&points, &frame, yz, *closed);
            near(area_of(&body), want, 1e-10);
            near(want, app, 1e-10);
            assert_eq!(body.faces().len(), *faces, "case {k} back {facing_back}");
            assert_eq!(f.walls.len(), pieces.len());
            // the chain's two end vertices' paths are the sheet's free edges, and its rims
            // at an open path's two ends
            let free = 2 * pieces.len() + if *closed { 0 } else { 4 };
            let (_, open) = edges(&body);
            assert_eq!(open, free, "case {k}");
        }
    }
    let arched = Polycurve::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(0.0, 4.0)),
            Segment::arc(
                Point2::new(1.5, 4.0),
                Point2::new(0.0, 4.0),
                Point2::new(3.0, 4.0),
                scx_num::frame::Sense::Reversed,
            ),
        ],
        doc().resolution(),
    )
    .unwrap();
    let pieces: Vec<Piece> = [up, over, on].iter().map(|p| p.piece()).collect();
    let (body, _) = swept_procedural(&arched, &tilted(false), &pieces);
    near(area_of(&body), 266.385455358, 1e-10);
    assert!(matches!(
        refused(&arched, &tilted(true), &pieces),
        MakeError::Refused(Refusal::MitresMeet { .. })
    ));
}

/// kc-make7 slice 2 (KC-18): a tilted chain at a corner next to an arc piece. Each run is swept
/// tilted, cut on the mitre plane, and the gap where its runs part filled on the arc's side:
/// the tilted section is turned through the corner, so the arriving and leaving sections cross
/// the plane in different points, and the gap is the one between the arc side's section's
/// crossings (module `sweep::gap`). [`tilted`]'s frame, the bent chain `(0,0)-(0,4)-(3,4)`:
///
/// - Up 5 then a quarter about `-x` through `(0, 0, 10)` (a corner, the arc leaving), facing
///   the way, and its mirror, a quarter about `x` through `(0, -5, 0)` then up 5 (the arc
///   arriving), facing back: the application's `98.475827979` both, six faces.
/// - The same two the other way round: the gap filled as a face of its own (five faces,
///   `86.609526...` both); the application sews over the gap (four faces, `83.909998032`),
///   as at the square corner next to an arc (docs/12 `sheet-arc-corner-sewn-over`).
/// - The chain `(0,0)-(10,0)` along the corner's axis is in the mitre plane whatever the tilt:
///   `10 (5 + 5 pi / 2)` (the application adds `110.1` of sheet past the corner, tilted or
///   square).
/// - The chain with a half circle over its top: tilted along the first (and its mirror facing
///   back) the quarter carries the chain both ways across its plane, which the one-sign rule
///   refuses, but no two of its points share a circle about the quarter's axis and none comes
///   near it, so the walls do not fold (kc-make9, decided exactly on the chain folded across
///   the line where the turn carries points along the plane): six faces, `128.405434093`,
///   the truth `128.4054338191` (each wall's area in closed form along the chain, the arc
///   run's the turn from its start to the mitre plane) to `2.1e-9` relative, the
///   application's `128.405433815`. Square, the chain reaches past the quarter's axis
///   (refused [`Refusal::TightArc`]). In the other two (facing back up the line then the quarter, and
///   its mirror) the plane cuts the line run's arc wall out to the path's start and back in:
///   that run keeps the island between its rim and the plane near the chain's end, and the
///   gap face closes across the rim with a straight edge on the line the rim's plane and the
///   mitre plane share (kc-make9). Six faces: the runs `105.247779830`, the application's
///   `105.247780361` (it keeps the island and sews over the gap, docs/12
///   `sheet-arc-corner-sewn-over`), and the gap face `1.242699029`. The runs' truth, each
///   wall's area integrated along the chain in closed form (a line run's generator from the
///   rim to the plane, an arc run's turn from the plane to the arc's end), is
///   `105.2477803068`: the application is `5.4e-8` from it, scx `4.8e-7` (`4.6e-9`
///   relative), all on the arc run's wall of the chain's line, whose cut edges on the mitre
///   plane carry their recorded accuracy (`1.0e-6` and `5.3e-7`, the Boolean's curve on the
///   procedural revolution) and cover it; the line run is exact to the printed digits.
#[test]
fn a_tilted_chain_at_a_corner_next_to_an_arc_fills_the_gap_on_the_arc_side() {
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    let up = Yz::Line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let back_up = Piece::Arc {
        centre: p3(0.0, 0.0, 10.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: p3(0.0, 0.0, 5.0),
        angle: FRAC_PI_2,
    };
    let quarter = Yz::Arc(Point3::ORIGIN, p3(0.0, -5.0, 0.0), FRAC_PI_2);
    let rise = Yz::Line(p3(0.0, -5.0, 5.0), p3(0.0, -5.0, 10.0));
    let lca = vec![up.piece(), back_up];
    let acl: Vec<Piece> = [quarter, rise].iter().map(|p| p.piece()).collect();
    for (pieces, facing_back, want, rel, faces) in [
        (&lca, false, 98.475827979, 1e-10, 6),
        (&acl, true, 98.475827979, 1e-10, 6),
        (&lca, true, 86.609526305, 1e-8, 5),
        (&acl, false, 86.609526305, 1e-8, 5),
    ] {
        let (body, f) = swept_procedural(&bent, &tilted(facing_back), pieces);
        near(area_of(&body), want, rel);
        assert_eq!(body.faces().len(), faces, "back {facing_back}");
        assert_eq!(f.walls.len(), 2);
        // the chain's end vertices' paths and the two rims
        assert_eq!(edges(&body).1, 9);
        // the arc run's cuts are its walls' rulings, exact
        assert_eq!(fitted(&body), 0, "back {facing_back}");
    }
    let line = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    for pieces in [&lca, &acl] {
        for facing_back in [false, true] {
            let (body, _) = swept_procedural(&line, &tilted(facing_back), pieces);
            near(area_of(&body), 10.0 * (5.0 + 2.5 * PI), 1e-10);
            assert_eq!(body.faces().len(), 2);
        }
    }
    let arched = Polycurve::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(0.0, 4.0)),
            Segment::arc(
                Point2::new(1.5, 4.0),
                Point2::new(0.0, 4.0),
                Point2::new(3.0, 4.0),
                scx_num::frame::Sense::Reversed,
            ),
        ],
        doc().resolution(),
    )
    .unwrap();
    for (pieces, facing_back) in [(&lca, false), (&acl, true)] {
        let (body, f) = swept_procedural(&arched, &tilted(facing_back), pieces);
        near(area_of(&body), 128.4054338191, 1e-8);
        assert_eq!(body.faces().len(), 6, "back {facing_back}");
        assert_eq!(f.walls.len(), 2);
        assert_eq!(edges(&body), (16, 9));
        assert_eq!(fitted(&body), 0, "back {facing_back}");
    }
    assert!(matches!(
        refused(&arched, &xy(), &lca),
        MakeError::Refused(Refusal::TightArc { piece: 1, .. })
    ));
    for (pieces, facing_back) in [(&lca, true), (&acl, false)] {
        let (body, f) = swept_procedural(&arched, &tilted(facing_back), pieces);
        assert_eq!(body.faces().len(), 6, "back {facing_back}");
        assert_eq!(f.walls.len(), 2);
        // the chain's end vertices' paths, the two rims (one cut in two by the plane) and the
        // gap face's edge across the rim
        assert_eq!(edges(&body), (18, 11));
        // only the arc run's cut over the arch (its torus's section) is fitted
        assert_eq!(fitted(&body), 1, "back {facing_back}");
        let faces: Vec<f64> = body
            .faces()
            .map(|f| {
                scx_mass::face_area(
                    f,
                    RelAccuracy::new(1e-11).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value
            })
            .collect();
        let gap = faces
            .iter()
            .copied()
            .find(|a| (a - 1.242699029).abs() <= 1e-8)
            .unwrap();
        near(faces.iter().sum::<f64>() - gap, 105.247780361, 1e-8);
        near(area_of(&body), 105.247779830 + 1.242699029, 1e-8);
    }
}

/// KC-18 (kc-make8): a chain whose plane holds the path's direction at its start (the plane
/// through `x` and `z` at the origin, the path leaving up `z`), as SolidCraft's `sweep_sheet`
/// sweeps it (its areas to the bit).
///
/// - The line `(0, 0)-(10, 0)` lies on the line where that plane meets the plane square to
///   the path: the same points as drawn square, so the same sheet along every path (the
///   application adds `110.1` past a corner next to an arc both ways, docs/12
///   `sheet-arc-corner-sewn-over`'s class).
/// - Round the quarter turn about `x` through `(0, -5, 0)` (and the whole ring) every point
///   turns about the axis: the chain's first point, on the path, moves along the plane, and
///   every other point crosses it one way, so the walls are revolutions. The bent chain's
///   first segment lies square to the axis, a quarter annulus between radii `5` and
///   `sqrt 41`, `4 pi`; its second runs along the axis at radius `sqrt 41`, `3 sqrt 41 pi / 2`.
/// - Along a line piece the plane moves along itself: the bent chain's first segment would
///   sweep nothing, and the application refuses (SMLib status 1001); refused `Law` crossing.
///   Through a corner next to an arc piece, `Placement`.
#[test]
fn a_chain_whose_plane_holds_the_path_direction() {
    let hold = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let over = line(p3(0.0, 0.0, 5.0), p3(0.0, -5.0, 5.0));
    let quarter = Yz::Arc(Point3::ORIGIN, p3(0.0, -5.0, 0.0), FRAC_PI_2).piece();
    let ring = Yz::Arc(Point3::ORIGIN, p3(0.0, -5.0, 0.0), TAU).piece();
    let back_up = Piece::Arc {
        centre: p3(0.0, 0.0, 10.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: p3(0.0, 0.0, 5.0),
        angle: FRAC_PI_2,
    };
    let rise = line(p3(0.0, -5.0, 5.0), p3(0.0, -5.0, 10.0));
    let line10 = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    let paths: [&[Piece]; 7] = [
        &[quarter],
        &[ring],
        &[up],
        &[up, over],
        &[up, back_up],
        &[quarter, rise],
        &[
            up,
            over,
            line(p3(0.0, -5.0, 5.0), p3(0.0, -5.0, 0.0)),
            line(p3(0.0, -5.0, 0.0), Point3::ORIGIN),
        ],
    ];
    for pieces in paths {
        let (square, _) = swept_procedural(&line10, &xy(), pieces);
        let (held, _) = swept_procedural(&line10, &hold, pieces);
        near(area_of(&held), area_of(&square), 1e-12);
        assert_eq!(held.faces().len(), square.faces().len());
        assert_eq!(edges(&held), edges(&square));
    }
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    let down = chain(&[[0.0, 0.0], [0.0, -4.0], [3.0, -4.0]]);
    let slant = chain(&[[0.0, 0.0], [4.0, 3.0]]);
    let arched = Polycurve::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(0.0, 4.0)),
            Segment::arc(
                Point2::new(1.5, 4.0),
                Point2::new(0.0, 4.0),
                Point2::new(3.0, 4.0),
                scx_num::frame::Sense::Reversed,
            ),
        ],
        doc().resolution(),
    )
    .unwrap();
    let bent_quarter = 4.0 * PI + 1.5 * PI * 41f64.sqrt();
    for (profile, pieces, want, faces, (bound, free)) in [
        (&bent, quarter, bent_quarter, 2, (7, 6)),
        (&down, quarter, bent_quarter, 2, (7, 6)),
        (&arched, quarter, 56.967290557, 2, (7, 6)),
        (&slant, quarter, 34.152194687, 1, (4, 4)),
        (&bent, ring, 4.0 * bent_quarter, 2, (5, 2)),
        (&down, ring, 4.0 * bent_quarter, 2, (5, 2)),
        (&arched, ring, 227.869162230, 2, (5, 2)),
        (&slant, ring, 136.608778748, 1, (3, 2)),
    ] {
        let (body, _) = swept_procedural(profile, &hold, &[pieces]);
        near(area_of(&body), want, 1e-10);
        assert_eq!(body.faces().len(), faces);
        assert_eq!(edges(&body), (bound, free));
    }
    for pieces in [&[up][..], &[up, over]] {
        for profile in [&bent, &arched, &slant] {
            assert!(matches!(
                refused(profile, &hold, pieces),
                MakeError::Refused(Refusal::Law(_))
            ));
        }
    }
    for pieces in [&[up, back_up][..], &[quarter, rise]] {
        assert!(matches!(
            refused(&bent, &hold, pieces),
            MakeError::Refused(Refusal::Placement { .. })
        ));
    }
}

/// A stretch of a chain for [`between_arcs_truth`]: a line between two points, or an arc
/// about a centre of a radius from one angle to another.
#[derive(Clone, Copy)]
enum Stretch {
    Line([f64; 2], [f64; 2]),
    Arc([f64; 2], f64, f64, f64),
}

impl Stretch {
    /// The point at `s` in `[0, 1]` and its derivative.
    fn at(self, s: f64) -> ([f64; 2], [f64; 2]) {
        match self {
            Self::Line(a, b) => (
                [a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s],
                [b[0] - a[0], b[1] - a[1]],
            ),
            Self::Arc(c, r, from, to) => {
                let t = from + (to - from) * s;
                let (sn, cs) = (fmath::sin(t), fmath::cos(t));
                (
                    [c[0] + r * cs, c[1] + r * sn],
                    [-r * sn * (to - from), r * cs * (to - from)],
                )
            }
        }
    }
}

/// The truth of the sheet a tilted chain sweeps at a corner between two arcs `first` and
/// `second` (about `+x`, each turning a positive angle), the chain's `stretches` in `frame` at
/// the first's start, carried rigidly (module `sweep::gap`, built from its description, not
/// its code). Each run's walls are trimmed on the corner's mitre plane (through the joint,
/// its normal along the sum of the tangents, pointing on). A point of the arriving section at
/// the joint standing `h` past the plane (`h > 0`) reaches it along the first arc, its turn
/// to the plane in closed form (`k + P cos t + Q sin t = 0`, the first root in the turn);
/// otherwise the whole arc carries it and its lead the rest. A point of the leaving section
/// standing short of the plane (`h < 0`) is carried from it along the second arc, otherwise
/// the whole arc and its lead back. An arc wall's area is the integral over the generator of
/// its turn times `|(x (q - c)) x q'|`, a lead's of its length times `|q' x t|`.
///
/// The gap faces add no area at this corner, which this checks: the two sections stand on
/// opposite sides of the plane at every point, so the two leads carry a point to one trace
/// or both arcs carry it, and both arcs' images coincide (the second quarter is the first's
/// mirror in the plane). Each stretch stays on one side throughout (checked), so Simpson's
/// rule sees a smooth integrand. Checked apart (kc-make10, a sampled scan): no wall crosses
/// the plane inside its kept turn, by `0.040` at least.
fn between_arcs_truth(stretches: &[Stretch], frame: &Frame, first: Yz, second: Yz) -> f64 {
    let (Yz::Arc(start, c1, a1), Yz::Arc(joint, c2, a2)) = (first, second) else {
        unreachable!("a corner between two arcs")
    };
    let (t1, t2) = (first.tangents().1, second.tangents().0);
    let n = (t1 + t2) * (1.0 / (t1 + t2).length());
    let corner = fmath::atan2(t1.cross(t2).x, t1.dot(t2));
    // the first turn in `[0, angle]` taking `p` about `c` onto the plane
    let to_plane = |p: Point3, c: Point3, angle: f64| {
        let w = p - c;
        let (k, cos, sin) = ((c - joint).dot(n), w.dot(n), w.y * n.z - w.z * n.y);
        let (r, at) = (fmath::hypot(cos, sin), fmath::atan2(sin, cos));
        let b = fmath::acos((-k / r).clamp(-1.0, 1.0));
        let t = [-TAU, 0.0, TAU]
            .into_iter()
            .flat_map(|k| [at + b + k, at - b + k])
            .filter(|t| (-1e-12..=angle + 1e-12).contains(t))
            .fold(f64::INFINITY, f64::min);
        assert!(t.is_finite(), "the arc carries its point to the plane");
        t
    };
    let revolved = |p: Point3, dp: Vec3, c: Point3| Vec3::X.cross(p - c).cross(dp).length();
    // the section's point at `s` along `g`, at the first arc's start, and its derivative
    let at = |g: Stretch, s: f64| {
        let (v, dv) = g.at(s);
        (
            *frame.x() * v[0] + *frame.y() * v[1],
            *frame.x() * dv[0] + *frame.y() * dv[1],
        )
    };
    let standing = |q: Vec3| {
        (
            (joint + rx(q, a1) - joint).dot(n),
            (joint + rx(q, a1 + corner) - joint).dot(n),
        )
    };
    let mut total = 0.0;
    for &g in stretches {
        let side = standing(at(g, 0.5).0).0.signum();
        total += simpson(
            |s| {
                let (q, dq) = at(g, s);
                let (p0, p2) = (start + q, joint + rx(q, a1 + corner));
                let (dp1, dp2) = (rx(dq, a1), rx(dq, a1 + corner));
                let (h1, h2) = standing(q);
                assert!(h1 * side >= -1e-12 && h1 * h2 <= 1e-12, "a gap face at {s}");
                let arriving = if h1 > 0.0 {
                    let t = to_plane(p0, c1, a1);
                    let there = c2 + rx(p2 - c2, to_plane(p2, c2, a2));
                    assert!(
                        (c1 + rx(p0 - c1, t) - there).length() < 1e-9,
                        "a gap at {s}"
                    );
                    t * revolved(p0, dq, c1)
                } else {
                    a1 * revolved(p0, dq, c1) - h1 / t1.dot(n) * dp1.cross(t1).length()
                };
                let leaving = if h2 < 0.0 {
                    (a2 - to_plane(p2, c2, a2)) * revolved(p2, dp2, c2)
                } else {
                    a2 * revolved(p2, dp2, c2) + h2 / t2.dot(n) * dp2.cross(t2).length()
                };
                arriving + leaving
            },
            0.0,
            1.0,
        );
    }
    total
}

/// KC-18 item 3 (kc-make9): a tilted chain at a corner between two arcs, a quarter about `x`
/// through `(0, -5, 0)` then a corner onto a quarter about `x` through `(0, -10, 5)` turning on
/// up ([`tilted`]'s frame facing the way). Each side carries a point to the mitre plane along
/// its arc only where its own section at the joint stands past the plane on its own side
/// (the arriving section beyond it, the leaving one behind it), else along its lead, and the
/// two leads carry every point to one trace (module `sweep::gap`). Each area is held to
/// [`between_arcs_truth`] (kc-make10) and to the application's (its probe, the pin at
/// 303f928276):
///
/// - The bent chain `(0,0)-(0,4)-(3,4)` and the arched chain stand beyond the plane arriving
///   and behind it leaving: both arcs carry every point, and their images coincide (the second
///   quarter mirrors the first), so the runs meet with no gap face: four faces, the truth
///   `137.735525165` and `181.173291900` (the application's `137.735525165` and
///   `181.173292034`; scx `137.735524964` and `181.173291562`, within the Boolean's recorded
///   accuracy of the cuts on the procedural revolutions, as at the corner next to one arc).
/// - The bent chain drawn downwards `(0,0)-(0,-4)-(3,-4)` stands the other way: both leads
///   carry every point to one trace, eight faces (each run's arc wall and lead per segment),
///   the truth and the application's `87.427691626`. Facing back it is the bent chain facing
///   the way, mirrored (four faces).
/// - The arched chain facing back: leads on both sides, as the downward chain; the second
///   quarter carries it both ways across its own plane, embedded all the same (kc-make9,
///   decided exactly); eight faces, the truth `107.801238188` (the application's
///   `107.801238184`; scx `107.801238462`, as close as the cases facing the way).
#[test]
fn a_tilted_chain_at_a_corner_between_two_arcs_reaches_the_plane_on_each_side_its_own_way() {
    let first = Piece::Arc {
        centre: p3(0.0, -5.0, 0.0),
        axis: Vec3::X.normalized().unwrap(),
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    };
    let second = Piece::Arc {
        centre: p3(0.0, -10.0, 5.0),
        axis: Vec3::X.normalized().unwrap(),
        start: p3(0.0, -5.0, 5.0),
        angle: FRAC_PI_2,
    };
    let aca = [first, second];
    let arched = Polycurve::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(0.0, 4.0)),
            Segment::arc(
                Point2::new(1.5, 4.0),
                Point2::new(0.0, 4.0),
                Point2::new(3.0, 4.0),
                scx_num::frame::Sense::Reversed,
            ),
        ],
        doc().resolution(),
    )
    .unwrap();
    let bent = chain(&[[0.0, 0.0], [0.0, 4.0], [3.0, 4.0]]);
    let down = chain(&[[0.0, 0.0], [0.0, -4.0], [3.0, -4.0]]);
    let seg = |a: [f64; 2], b: [f64; 2]| Stretch::Line(a, b);
    let bent_by = [seg([0.0, 0.0], [0.0, 4.0]), seg([0.0, 4.0], [3.0, 4.0])];
    let arched_by = [
        seg([0.0, 0.0], [0.0, 4.0]),
        Stretch::Arc([1.5, 4.0], 1.5, PI, 0.0),
    ];
    let down_by = [seg([0.0, 0.0], [0.0, -4.0]), seg([0.0, -4.0], [3.0, -4.0])];
    let yz = |p: Piece| match p {
        Piece::Arc {
            centre,
            start,
            angle,
            ..
        } => Yz::Arc(start, centre, angle),
        _ => unreachable!("arcs"),
    };
    for (profile, by, back, app, faces, fits) in [
        (&bent, &bent_by[..], false, 137.735525165, 4, 0),
        (&arched, &arched_by, false, 181.173292034, 4, 1),
        (&down, &down_by, false, 87.427691626, 8, 0),
        (&down, &down_by, true, 137.735525165, 4, 0),
        (&arched, &arched_by, true, 107.801238184, 8, 0),
    ] {
        let truth = between_arcs_truth(by, &tilted(back), yz(first), yz(second));
        near(truth, app, 1e-9);
        let (body, f) = swept_procedural(profile, &tilted(back), &aca);
        near(area_of(&body), truth, 1e-8);
        assert_eq!(body.faces().len(), faces);
        assert_eq!(f.walls.len(), 2);
        // the arched chain facing the path's way cuts both tori through their mirror plane:
        // the runs' cuts share the arriving run's fit, one edge
        assert_eq!(fitted(&body), fits);
    }
}

/// PF1626 (kc-make9 slice 4): the arched chain tilted along smooth paths whose quarter carries
/// it both ways across its carried plane, which the one-sign rule refuses, revolved embedded
/// all the same (decided exactly, as at a corner: no two of its points share a circle about
/// the quarter's axis). Its walls are the procedural sweep's (module `sweep::along`):
///
/// - A quarter about `x` through `(0, -5, 0)` facing back: the truth `22.80006270976` (each
///   wall's area in closed form, the generator's speed about the axis along the chain times
///   the turn), the application's `22.800062710`.
/// - The quarter then a quarter back about `-x` through `(0, -5, 10)` facing back: the
///   application's `140.175888621` (facing the way too).
///
/// (Up 5, a quarter about `x` through `(0, -5, 5)`, then along `-y`, facing back builds the
/// application's `109.608579391` too, left out for its cost: SD93.)
#[test]
fn a_tilted_chain_along_a_smooth_path_carried_both_ways_by_an_arc_is_revolved() {
    let arched = Polycurve::new(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(0.0, 4.0)),
            Segment::arc(
                Point2::new(1.5, 4.0),
                Point2::new(0.0, 4.0),
                Point2::new(3.0, 4.0),
                scx_num::frame::Sense::Reversed,
            ),
        ],
        doc().resolution(),
    )
    .unwrap();
    let about = |start: Point3, centre: Point3, axis: Vec3| Piece::Arc {
        centre,
        axis: axis.normalized().unwrap(),
        start,
        angle: FRAC_PI_2,
    };
    let quarter = about(Point3::ORIGIN, p3(0.0, -5.0, 0.0), Vec3::X);
    let acb = [
        quarter,
        about(p3(0.0, -5.0, 5.0), p3(0.0, -5.0, 10.0), -Vec3::X),
    ];
    for (pieces, facing_back, want) in [
        (&[quarter][..], true, 22.80006270976),
        (&acb, true, 140.175888621),
    ] {
        let (body, _) = swept_procedural(&arched, &tilted(facing_back), pieces);
        near(area_of(&body), want, 1e-9);
    }
}

/// The area of the bent chain's walls (`(0, 0)`, `(0, 2)`, `(1.5, 2)` on [`xy`]) round
/// [`quarter`] by `frame`, from the frame law written out here, not the kernel's: the arc's
/// point `c + R(phi) (P0 - c)`, `R` the turn by `phi` about the arc's axis, and the profile
/// point `q` placed by `law(phi, q)` about it; `|S_phi x S_v|` by central differences
/// (`h = 1e-5`, error about `1e-10`), integrated by composite five-point Gauss-Legendre.
fn framed_walls_area(law: impl Fn(f64, [f64; 3]) -> [f64; 3]) -> f64 {
    let turn = |phi: f64, x: [f64; 3]| {
        // about -X: (y, z) turned by -phi seen from +X
        let (s, c) = fmath::sin_cos(phi);
        [x[0], c * x[1] + s * x[2], -s * x[1] + c * x[2]]
    };
    let surface = |phi: f64, q: [f64; 3]| {
        let p = turn(phi, [0.0, -5.0, 0.0]);
        let w = law(phi, q);
        [p[0] + w[0], 5.0 + p[1] + w[1], p[2] + w[2]]
    };
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let gl = [
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let h = 1e-5;
    let mut total = 0.0;
    for (a, b) in [([0.0, 0.0], [0.0, 2.0]), ([0.0, 2.0], [1.5, 2.0])] {
        let at = |v: f64| [a[0] + (b[0] - a[0]) * v, a[1] + (b[1] - a[1]) * v, 0.0];
        let (np, nv) = (64, 8);
        for i in 0..np {
            for j in 0..nv {
                for &(x, wx) in &gl {
                    for &(y, wy) in &gl {
                        let dp = FRAC_PI_2 / f64::from(np);
                        let phi = dp * (f64::from(i) + 0.5 + 0.5 * x);
                        let v = (f64::from(j) + 0.5 + 0.5 * y) / f64::from(nv);
                        let d = |f: &dyn Fn(f64) -> [f64; 3]| {
                            let (p, m) = (f(h), f(-h));
                            [0, 1, 2].map(|k| (p[k] - m[k]) / (2.0 * h))
                        };
                        let su = d(&|e| surface(phi + e, at(v)));
                        let sv = d(&|e| surface(phi, at(v + e)));
                        let n = cross(su, sv);
                        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                        total += len * wx * wy * 0.25 * dp / f64::from(nv);
                    }
                }
            }
        }
    }
    total
}

/// A frame law: the profile point `q` placed at the arc angle `phi`.
type Law = dyn Fn(f64, [f64; 3]) -> [f64; 3];

/// PF2580 (framed-sweep-band-1): the bent chain round the quarter turn by a twist, an end
/// scale or an upright direction off the arc's axis is swept on procedural path-sweep walls
/// fitted within about `5e-6` of their definitions, the walls' recorded accuracies the same.
/// For the twist and the upright direction each face's accuracy on its net then reaches the
/// allowance (the end scale's walls are now certified within about `2.6e-6` and `4.5e-6`, SD25,
/// so their pads decide the crease), which refused the pair at
/// once (`SsiRefused`, `Procedural`). The bands along their crease read the definitions
/// (scx-check `band` module doc, "Procedural definitions"), where the two walls' images are
/// both the motion of the chain's corner and so are linked directly, and the Full check
/// decides the pair, finding nothing. The areas match the frame law's, integrated here.
#[test]
fn a_framed_chain_s_walls_round_the_quarter_turn_are_banded_on_their_definitions() {
    use scx_make::Orientation;
    let bent = chain(&[[0.0, 0.0], [0.0, 2.0], [1.5, 2.0]]);
    let rot_z = |a: f64, q: [f64; 3]| {
        let (s, c) = fmath::sin_cos(a);
        [c * q[0] - s * q[1], s * q[0] + c * q[1], q[2]]
    };
    // the arc turns its minimising frame rigidly about its axis, as `turn` does the point
    let turn = |phi: f64, x: [f64; 3]| {
        let (s, c) = fmath::sin_cos(phi);
        [x[0], c * x[1] + s * x[2], -s * x[1] + c * x[2]]
    };
    let upright = Vec3::new(1.0, 1.0, 0.0).normalized().unwrap();
    let d = [FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0];
    let cases: [(&str, Shape, Box<Law>); 3] = [
        (
            "twist",
            Shape {
                twist: 0.3,
                ..Shape::PLAIN
            },
            Box::new(move |phi, q| turn(phi, rot_z(0.3 * phi / FRAC_PI_2, q))),
        ),
        (
            "end scale",
            Shape {
                end_scale: 0.95,
                ..Shape::PLAIN
            },
            Box::new(move |phi, q| {
                let k = 1.0 - 0.05 * phi / FRAC_PI_2;
                turn(phi, q.map(|x| k * x))
            }),
        ),
        (
            "upright",
            Shape {
                orientation: Orientation::Direction {
                    along: upright,
                    least_sine: 0.0,
                },
                ..Shape::PLAIN
            },
            // [t, r, t x r], `r` the unit part of `d` square to the tangent `t`, from the
            // start's [Z, d, Z x d]
            Box::new(move |phi, q| {
                let t = turn(phi, [0.0, 0.0, 1.0]);
                let td = t[0] * d[0] + t[1] * d[1] + t[2] * d[2];
                let a = [0, 1, 2].map(|k| d[k] - t[k] * td);
                let la = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                let r = a.map(|x| x / la);
                let b = [
                    t[1] * r[2] - t[2] * r[1],
                    t[2] * r[0] - t[0] * r[2],
                    t[0] * r[1] - t[1] * r[0],
                ];
                // F0^T q with F0 = [Z, d, Z x d], Z x d = (-d.y, d.x, 0)
                let (c0, c1, c2) = (q[2], q[0] * d[0] + q[1] * d[1], -q[0] * d[1] + q[1] * d[0]);
                [0, 1, 2].map(|k| t[k] * c0 + r[k] * c1 + b[k] * c2)
            }),
        ),
    ];
    for (name, shape, law) in cases {
        let made = sweep_open(
            &bent,
            &xy(),
            &path(&[quarter()]),
            &PathFrame::Shaped(shape),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        // two procedural walls whose accuracy on their nets, their own and twice the pad,
        // stays under the allowance `1e-5`: the fit's aim is the net goal, a third of the
        // zone (row PF3083; at half the zone the twist's and the upright direction's reached
        // it). The end scale's walls are certified closer still since their path jets run to
        // order 4 (SD25), and their pads alone decide the crease
        let pads: Vec<f64> = made
            .body
            .faces()
            .map(|f| match f.surface() {
                scx_surface::Surface::Procedural(p) => p.bound(),
                _ => panic!("{name}: a wall not procedural"),
            })
            .collect();
        assert_eq!(pads.len(), 2, "{name}");
        assert!(pads.iter().all(|&p| 3.0 * p < 1e-5), "{name}: {pads:?}");
        let found =
            scx_check::check(&made.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{name}: {found:?}");
        assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
        assert_eq!(found.class, Class::Sheet, "{name}");
        let truth = framed_walls_area(law);
        let got = area_of(&made.body);
        near(got, truth, 1e-6);
    }
}

/// Row PF6377: two walls read on their definitions (a twisted sweep's, each net said to be
/// within more than half the allowance, so that nothing read on the nets settles their crease)
/// are decided by the band along it alone. Where the check's budget ends while that band is being
/// proved the pair is out of budget, not refused by the intersector as a pair with no band is:
/// with the band's work paid for there is nothing to report. Where the check's own limit on one
/// pair ends it instead, the caller's share being that or more, the pair is at a ceiling of the
/// search, and only what it was granted is charged.
#[test]
fn a_band_lost_to_the_budget_leaves_the_pair_out_of_budget_not_refused() {
    use scx_check::{Undecided, Why};
    use scx_num::math::Affine;
    use scx_surface::{Definition, Procedural, Surface};
    use std::{collections::BTreeSet, sync::Arc};
    let shape = Shape {
        twist: 0.3,
        ..Shape::PLAIN
    };
    let made = sweep_open(
        &chain(&[[0.0, 0.0], [0.0, 2.0], [1.5, 2.0]]),
        &xy(),
        &path(&[quarter()]),
        &PathFrame::Shaped(shape),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let walls: Vec<_> = made.body.faces().map(scx_brep::Face::id).collect();
    let &[a, b] = walls.as_slice() else {
        panic!("{walls:?}")
    };
    let mut draft = made.body.clone().into_draft();
    let mut bounds = Vec::new();
    for f in [a, b] {
        let Surface::Procedural(p) = made.body.face(f).unwrap().surface() else {
            panic!("a wall not procedural")
        };
        let Definition::Sweep(s) = p.definition() else {
            panic!("a wall not a sweep")
        };
        // The same net, its bound stated with slack.
        let loose =
            Procedural::placed_path(s.clone(), Affine::IDENTITY, p.net().clone(), 8e-6).unwrap();
        bounds.push(loose.bound());
        draft.face_mut(f).unwrap().surface = Surface::Procedural(Arc::new(loose));
    }
    let body = draft.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    // The allowance is 1e-5, and a net is read a pad off at each end.
    assert!(bounds.iter().all(|&p| 2.0 * p >= 1e-5), "{bounds:?}");
    let pair = BTreeSet::from([(a.min(b), a.max(b))]);
    let capped = |cap, limit| {
        let doc = doc();
        let mut cx = PlainCx::with_budget(limit);
        scx_check::faces_cross_of_capped(&body, &pair, cap, &mut cx.cx(&doc)).unwrap()
    };
    let whole = {
        let doc = doc();
        scx_check::faces_cross_of(&body, &pair, &mut PlainCx::with_budget(1 << 32).cx(&doc))
            .unwrap()
    };
    assert!(
        whole.list.is_empty() && whole.undecided.is_empty(),
        "{whole:?}"
    );
    let work = whole.spent.work;
    assert_eq!(capped(work, work), whole);
    for least in [0, work / 4, work / 2, work - 1] {
        for (cap, limit, limited_by) in [
            (work, least, Why::Exhausted),
            (least + 1, least, Why::Exhausted),
            (least, least, Why::Ceiling),
            (least, least + 1, Why::Ceiling),
            (least, u64::MAX, Why::Ceiling),
        ] {
            let cut = capped(cap, limit);
            let what = format!("cap {cap}, budget {limit} of {work}: {cut:?}");
            assert!(cut.list.is_empty(), "{what}");
            assert!(cut.spent.work <= least, "{what}");
            let [Undecided::FacesCross { why, .. }] = cut.undecided[..] else {
                panic!("{what}")
            };
            assert_eq!(why, limited_by, "{what}");
        }
    }
}

/// PF2674 (SolidCraft's `planar_surface_sweep_rail_in_moved_component_recomputes_and_matches_fresh`):
/// a whole circle of radius 10 swept 40 along `z` (up or down), its seam on a rail running in
/// from 10 out to 5 out. By [`RailFit::Scale`] each section is the circle scaled about the
/// path, so the sheet is the cone frustum's side, `pi (10 + 5) sqrt(5^2 + 40^2)`, one wall
/// with a seam as the pin's one curve sweeps (1 face, area 1899.6247285051581 both ways, as
/// here). It was `Unsupported::Segment`.
#[test]
fn a_whole_circle_by_a_scaling_rail_is_a_frustum_side() {
    let circle = Polycurve::new(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            10.0,
            scx_num::frame::Sense::Forward,
        )],
        doc().resolution(),
    )
    .unwrap();
    let side = PI * 15.0 * 1625.0_f64.sqrt();
    for z in [40.0, -40.0] {
        let along = [line(Point3::ORIGIN, p3(0.0, 0.0, z))];
        let railed = PathFrame::Railed {
            rails: Rails::One(Rail::Line {
                from: p3(10.0, 0.0, 0.0),
                to: p3(5.0, 0.0, z),
            }),
            fit: RailFit::Scale,
        };
        let start = Frame::new(Point3::ORIGIN, Vec3::Z * z.signum(), Vec3::X).unwrap();
        let (body, faces) = swept_by(&circle, &start, &along, &railed);
        near(area_of(&body), side, 1e-9);
        assert_eq!(body.faces().count(), 1);
        let [Wall::Face(_)] = faces.walls[0][0][..] else {
            panic!("{:?}", faces.walls);
        };
        assert_eq!(
            faces.basis,
            Some(Basis::Sampled {
                owed: Owed::PathSkin
            })
        );
    }
}

/// PF3579 (tilt-review-1 F2): a chain leaning along the path's first line further than that
/// line is long folds its walls: the first mitre plane meets the chain's own plane inside it.
/// A point `w` of the chain reaches the mitre plane (normal `m`) at `5 - w . m / (z . m)` up
/// the first line, which must stay past `0`, where it starts.
///
/// - The chain's plane holds `y` and `d = (0.2, 0, 1) / sqrt 1.04` (so it crosses the path,
///   whose first line runs up `z` by 5, then along `x` by 5: the mitre `x + z = 5`). The
///   chain `(0,0)-(1,3)` (`w = y + 3 d`) builds two planar trapezoids, the lines through its
///   ends `|w - (w . z) z|` apart: up the line, sides `5` and `5 - (w_x + w_z)`; along the
///   next, `5` and that plus the far point's run along `x` past the corner (the quarter turn
///   about `y` takes `w` to `(w_z, 1, -w_x)`). The chain `(0,0)-(1,6)` reaches the mitre
///   before its start: refused `MitresMeet` at the first piece, plain and kept upright to `y`
///   alike.
/// - The reviewer's case: the chain `(0,0)-(0,5)` in the plane `x = 0` up a 30-line polyline
///   of a quarter circle of radius 20 in the `xz` plane (its first line `1.05` long, `0.026`
///   off `z`), refused the same way.
#[test]
fn a_tilted_chain_leaning_past_its_first_mitre_is_refused() {
    let d = Vec3::new(0.2, 0.0, 1.0).normalized().unwrap().as_vec();
    let leaning = Frame::new(Point3::ORIGIN, Vec3::Y.cross(d), Vec3::Y).unwrap();
    let turn = [
        line(Point3::ORIGIN, p3(0.0, 0.0, 5.0)),
        line(p3(0.0, 0.0, 5.0), p3(5.0, 0.0, 5.0)),
    ];
    let (body, _) = swept(&chain(&[[0.0, 0.0], [1.0, 3.0]]), &leaning, &turn);
    assert_eq!(body.faces().len(), 2);
    let w = Vec3::Y + d * 3.0;
    let apart = Vec3::new(w.x, w.y, 0.0).length();
    let short = 5.0 - (w.x + w.z);
    let want = apart * (5.0 + short) / 2.0 + apart * (5.0 + (5.0 + w.z - w.x)) / 2.0;
    near(area_of(&body), want, 1e-12);
    let upright = PathFrame::Shaped(Shape {
        orientation: scx_make::Orientation::Direction {
            along: Vec3::Y.normalized().unwrap(),
            least_sine: 1e-3,
        },
        ..Shape::PLAIN
    });
    for how in [PathFrame::Shaped(Shape::PLAIN), upright.clone()] {
        let e = sweep_open(
            &chain(&[[0.0, 0.0], [1.0, 6.0]]),
            &leaning,
            &path(&turn),
            &how,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_err();
        assert!(
            matches!(e, MakeError::Refused(Refusal::MitresMeet { piece: 0 })),
            "{how:?}: {e:?}"
        );
    }
    let yz = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let quarter: Vec<Point3> = (0..=30)
        .map(|i| {
            let t = f64::from(i) / 30.0 * FRAC_PI_2;
            let (s, c) = fmath::sin_cos(t);
            p3(20.0 * (1.0 - c), 0.0, 20.0 * s)
        })
        .collect();
    for how in [PathFrame::Shaped(Shape::PLAIN), upright] {
        let e = sweep_open(
            &chain(&[[0.0, 0.0], [0.0, 5.0]]),
            &yz,
            &path(&polyline(&quarter)),
            &how,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_err();
        assert!(
            matches!(e, MakeError::Refused(Refusal::MitresMeet { piece: 0 })),
            "{how:?}: {e:?}"
        );
    }
}

/// A bend about Z from (10, 0, 0), and a section in a plane through that place that leans by
/// `lean` about the way to the axis and by `aside` off it: the plane, and where the axis meets it
/// with the ways across the axis and along it there, in the plane's coordinates.
fn leaning_plane(lean: f64, aside: f64) -> (Frame, Point2, [[f64; 2]; 2]) {
    let n = Vec3::new(aside, fmath::cos(lean), fmath::sin(lean))
        .normalized()
        .unwrap();
    let frame = Frame::new(p3(10.0, 0.0, 0.0), n.as_vec(), Vec3::X).unwrap();
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let n = x.cross(y);
    let meets = Vec3::new(-10.0, 0.0, 10.0 * n.x / n.z);
    // on the side the bend carries along the plane's normal
    let l = n.cross(Vec3::Z).normalized().unwrap().as_vec();
    let l = if l.x < 0.0 { -l } else { l };
    let m = n.cross(l);
    (
        frame,
        Point2::new(meets.dot(x), meets.dot(y)),
        [[l.dot(x), l.dot(y)], [m.dot(x), m.dot(y)]],
    )
}

/// A leaning section whose nearest point to a bend's axis is no vertex: a circle with its seam at
/// several places, drawn either way, or the middle of a straight side. It is refused where the
/// length or the width of its rail there is not proved above the resolution (at 5e-6 a whole
/// ring's width is the resolution itself, and a tie is refused too); a little farther it builds.
/// A whole ring is asked only where the section leans about the way to the axis: any other is
/// swept as if it stood upright, before the walls see it.
#[test]
fn a_leaning_section_nearer_a_bends_axis_than_the_resolution_is_refused() {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Vec2;
    use scx_num::vector3d::UnitVec3;
    let arc = |angle| Piece::Arc {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Z,
        start: p3(10.0, 0.0, 0.0),
        angle,
    };
    let shaped = PathFrame::Shaped(Shape::PLAIN);
    for (lean, aside) in [(0.1, 0.0), (1.2, 0.0), (0.8, -0.4)] {
        let (frame, axis, [l, m]) = leaning_plane(lean, aside);
        let at = |h: f64, w: f64| {
            Point2::new(axis.x + h * l[0] + w * m[0], axis.y + h * l[1] + w * m[1])
        };
        for (gap, builds) in [(1e-12, false), (5e-6, false), (2e-5, true)] {
            let mut closed = Vec::new();
            for (seam, sense) in [
                (0.0, Sense::Forward),
                (FRAC_PI_2, Sense::Forward),
                (PI, Sense::Reversed),
                (0.6131, Sense::Forward),
            ] {
                let seam = seam + fmath::atan2(l[1], l[0]);
                closed.push(vec![Segment::Circle {
                    centre: at(2.0 + gap, 0.0),
                    radius: 2.0,
                    seam: Vec2::new(fmath::cos(seam), fmath::sin(seam))
                        .normalized()
                        .unwrap(),
                    sense,
                }]);
            }
            let corners = [at(gap, -1.0), at(2.0, -1.0), at(2.0, 1.5), at(gap, 1.5)];
            let sides: Vec<_> = (0..4)
                .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
                .collect();
            closed.push(sides);
            for (i, segments) in closed.into_iter().enumerate() {
                let on = format!("lean {lean} {aside}, {gap:e} off, section {i}");
                let doc = doc();
                let mut plain = PlainCx::new();
                let mut cx = plain.cx(&doc);
                let chain = Polycurve::new(segments.clone(), doc.resolution()).unwrap();
                let sheet = sweep_open(&chain, &frame, &path(&[arc(0.8)]), &shaped, &mut cx);
                let region =
                    scx_planar::Region::new(segments, Vec::new(), doc.resolution()).unwrap();
                let solid = scx_make::sweep(&region, &frame, &path(&[arc(TAU)]), &shaped, &mut cx);
                for (of, made) in [("sheet", sheet), ("ring", solid)] {
                    let made = made.map(|m| m.body);
                    let on = format!("{on}, {of}");
                    // a seam askew to the axis: the section's hull reaches past it
                    if of == "ring" && aside != 0.0 || builds && i == 3 {
                        continue;
                    }
                    if builds {
                        let body = made.unwrap_or_else(|e| panic!("{on}: {e:?}"));
                        if of == "sheet" && i == 0 {
                            let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                            assert!(found.list.is_empty(), "{on}: {:?}", found.list);
                        }
                    } else {
                        let refused = made.err();
                        assert!(
                            matches!(
                                refused,
                                Some(MakeError::Refused(Refusal::ShortPiece { piece: 0, .. }))
                            ) || (i == 3 && refused.is_some()),
                            "{on}: {refused:?}"
                        );
                    }
                }
            }
        }
    }
}
