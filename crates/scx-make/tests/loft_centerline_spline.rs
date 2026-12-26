// Written for solidcorex. Apache-2.0.
//! Lofts that follow a centerline with NURBS pieces (`scx_make::loft::Centerline`), after
//! solidcore's spline centerlines (its `tests/loft_centerline.rs` and SolidCraft's `loft_centerline_tests.rs`): equal
//! circles square to the curve sweep the circle's area times the curve's length (Pappus: their
//! centres are on it), whatever curve in space it is, where it bends less sharply than they reach.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::op::{Outcome, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document, Face};
use scx_check::{Class, Scope, Undecided};
use scx_make::loft::{
    Centerline, CenterlinePiece, LoftError, LoftRefusal, Section, loft_centerline,
    loft_centerline_sheet,
};
use scx_make::{FrameError, Made, MakeError, Path, Piece, Refusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath::asinh;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

type Lofted = Result<Made<scx_make::loft::LoftFaces>, MakeError>;

fn nurbs(
    degree: usize,
    knots: &[f64],
    points: &[[f64; 3]],
    weights: Option<Vec<f64>>,
) -> Arc<NurbsCurve<3>> {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    Arc::new(NurbsCurve::new(knots, points.to_vec(), weights).unwrap())
}

/// A curve of one span with these control points.
fn bezier(points: &[[f64; 3]]) -> Arc<NurbsCurve<3>> {
    let degree = points.len() - 1;
    let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
    nurbs(degree, &knots, points, None)
}

/// The quarter circle of radius 10 about z from (10, 0, 0), exact.
fn quarter() -> Arc<NurbsCurve<3>> {
    nurbs(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
}

fn centerline(pieces: &[CenterlinePiece]) -> Result<Centerline, MakeError> {
    let res = Document::default().resolution();
    Centerline::new(pieces, res, &mut Budget::unlimited(), &Stop::new())
}

fn along(curve: &Arc<NurbsCurve<3>>) -> Centerline {
    centerline(&[CenterlinePiece::Nurbs(Arc::clone(curve))]).unwrap()
}

/// The circle of radius `r` about `at`, square to `along`.
fn circle(at: [f64; 3], along: Vec3, r: f64) -> Section {
    let z = along.normalized().unwrap().as_vec();
    circle_from(at, z, if z.x.abs() < 0.6 { Vec3::X } else { Vec3::Y }, r)
}

/// [`circle`], its two edges' ends to the side `side` of its middle and across from there.
fn circle_from(at: [f64; 3], z: Vec3, side: Vec3, r: f64) -> Section {
    let x = (side - z * z.dot(side)).normalized().unwrap().as_vec();
    let frame = Frame::new(Point3::from_array(at), z, x).unwrap();
    let p = |x: f64| Point2::new(x, 0.0);
    let half = |a: f64| Segment::arc(p(0.0), p(a), p(-a), Sense::Forward);
    Section::new(frame, vec![half(r), half(-r)])
}

/// Circles of radius `r` square to `curve` at its ends.
fn at_ends(curve: &NurbsCurve<3>, r: f64) -> [Section; 2] {
    let d = curve.domain();
    [(d.min(), Approach::Above), (d.max(), Approach::Below)].map(|(t, side)| {
        let [p, v] = curve.derivs::<2>(t, side).unwrap();
        circle(p, Vec3::from_array(v), r)
    })
}

/// The length of `curve`, one span: Simpson's rule on its speed, 4000 steps.
fn length(curve: &NurbsCurve<3>) -> f64 {
    let speed = |i: u32| {
        let [_, v] = curve
            .derivs::<2>(
                f64::from(i) / 4000.0,
                if i < 4000 {
                    Approach::Above
                } else {
                    Approach::Below
                },
            )
            .unwrap();
        Vec3::from_array(v).length()
    };
    let inner: f64 = (1..4000)
        .map(|i| f64::from(2 + 2 * (i % 2)) * speed(i))
        .sum();
    (speed(0) + inner + speed(4000)) / 12000.0
}

fn solid(sections: &[Section], centerline: impl Into<Centerline>) -> Lofted {
    loft_centerline(
        sections,
        centerline,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// The volume of a solid the full check finds nothing wrong with.
fn volume(what: &str, b: &Brep) -> f64 {
    let full =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(
        full.is_clean() && full.class == Class::Solid,
        "{what}: {full:?}"
    );
    measured(b)
}

fn measured(b: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        b,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn refusal(e: MakeError) -> LoftRefusal {
    match e {
        MakeError::Loft(LoftError::Refused(r)) => r,
        other => panic!("not a loft refusal: {other:?}"),
    }
}

/// The parabola `(20 t, 4 t (1 - t), 0)`, slope `0.2 - x / 50`, is
/// `50 (s sqrt(1 + s^2) + asinh s)` long, `s = 0.2`; a cubic whose curvature is zero at its middle
/// and turns over there; a cubic that leaves along z and arrives along x, 5 to the side.
#[test]
fn circles_square_to_a_spline_hold_their_area_times_its_length() {
    let parabola = bezier(&[[0.0; 3], [10.0, 2.0, 0.0], [20.0, 0.0, 0.0]]);
    let exact = 50.0 * (0.2 * 1.04f64.sqrt() + asinh(0.2));
    assert!((length(&parabola) - exact).abs() < 1e-10);
    let over = bezier(&[
        [0.0; 3],
        [10.0, 10.0, 0.0],
        [20.0, -10.0, 0.0],
        [30.0, 0.0, 0.0],
    ]);
    let space = bezier(&[
        [0.0; 3],
        [0.0, 0.0, 15.0],
        [5.0, 5.0, 20.0],
        [20.0, 5.0, 20.0],
    ]);
    for (what, curve, r) in [
        ("parabola", parabola, 1.0),
        ("over", over, 1.0),
        ("space", space, 0.75),
    ] {
        let sections = at_ends(&curve, r);
        let made = solid(&sections, along(&curve)).unwrap_or_else(|e| panic!("{what}: {e}"));
        let want = PI * r * r * length(&curve);
        let got = volume(what, &made.body);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{what}: {got}, want {want}"
        );
    }
}

/// A quarter circle of radius 10 given as a NURBS curve is followed as the arc is, a quarter of a
/// ring of radius 2: `pi 2^2 x 5 pi`. Between two lines 6 long, 12 more.
#[test]
fn an_arc_written_as_a_spline_is_followed_as_the_arc() {
    let arc = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start: Point3::new(10.0, 0.0, 0.0),
        angle: FRAC_PI_2,
    };
    let line = |from: [f64; 3], to: [f64; 3]| Piece::Line {
        from: Point3::from_array(from),
        to: Point3::from_array(to),
    };
    let before = line([10.0, -6.0, 0.0], [10.0, 0.0, 0.0]);
    let after = line([0.0, 10.0, 0.0], [-6.0, 10.0, 0.0]);
    let res = Document::default().resolution();
    let spline = CenterlinePiece::Nurbs(quarter());
    for (run, spline, path) in [
        (0.0, vec![spline.clone()], vec![arc]),
        (
            6.0,
            vec![before.into(), spline, after.into()],
            vec![before, arc, after],
        ),
    ] {
        let sections = [
            circle([10.0, -run, 0.0], Vec3::Y, 2.0),
            circle([-run, 10.0, 0.0], -Vec3::X, 2.0),
        ];
        let want = PI * 4.0 * (5.0 * PI + 2.0 * run);
        let by_spline = solid(&sections, centerline(&spline).unwrap()).unwrap();
        let by_arc = solid(&sections, Path::new(&path, res).unwrap()).unwrap();
        for (what, made) in [("spline", by_spline), ("arc", by_arc)] {
            let got = volume(what, &made.body);
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{what} {run}: {got}, want {want}"
            );
        }
    }
}

/// The natural cubic spline through `points` in the plane z = 0, by chord length: a knot span of its
/// own per piece, the pieces' lengths found one by one.
fn natural(points: &[[f64; 2]]) -> (Arc<NurbsCurve<3>>, f64) {
    let n = points.len() - 1;
    let of = |i: usize| Vec3::new(points[i][0], points[i][1], 0.0);
    let h: Vec<f64> = (0..n).map(|i| (of(i + 1) - of(i)).length()).collect();
    // The second derivatives, 0 at the ends: the tridiagonal system, eliminated down and back.
    let (mut upper, mut right) = (vec![0.0; n + 1], vec![Vec3::ZERO; n + 1]);
    for i in 1..n {
        let slope = |j: usize| (of(j + 1) - of(j)) * (1.0 / h[j]);
        let pivot = 2.0 * (h[i - 1] + h[i]) - h[i - 1] * upper[i - 1];
        upper[i] = h[i] / pivot;
        right[i] = ((slope(i) - slope(i - 1)) * 6.0 - right[i - 1] * h[i - 1]) * (1.0 / pivot);
    }
    let mut second = vec![Vec3::ZERO; n + 1];
    for i in (1..n).rev() {
        second[i] = right[i] - second[i + 1] * upper[i];
    }
    let (mut knots, mut net, mut total, mut t) = (vec![0.0; 4], vec![[0.0; 3]; 0], 0.0, 0.0);
    net.push([points[0][0], points[0][1], 0.0]);
    for i in 0..n {
        let (a, b, k) = (of(i), of(i + 1), h[i]);
        let chord = (b - a) * (1.0 / k);
        let leaves = chord - (second[i] * 2.0 + second[i + 1]) * (k / 6.0);
        let arrives = chord + (second[i] + second[i + 1] * 2.0) * (k / 6.0);
        let own = [a, a + leaves * (k / 3.0), b - arrives * (k / 3.0), b].map(|p| [p.x, p.y, p.z]);
        total += length(&bezier(&own));
        net.extend(&own[1..]);
        t += k;
        knots.extend([t; 3]);
    }
    knots.push(t);
    (nurbs(3, &knots, &net, None), total)
}

/// Solidcore's `circles_loft_along_a_spline_with_five_sharp_turns_back` and
/// `circles_lofted_round_a_hairpin_turn_with_it` (#37374): natural cubics that turn back sharply,
/// the last two in hairpins of radius 0.0067 and 0.0079 mm, far shorter than an even step. A tube
/// that fits in them holds its area times the spline's length; one that does not crosses itself,
/// which the full check finds. The tubes' edges run above and below the bends: one along the inside
/// of the 0.0067 bend has a radius of 0.0017 there, less than a ten-thousandth of its own size, which
/// the check's radius test (solidcore's) takes for a kink. In the tubes of radius 0.005 the full
/// check finds nothing wrong, and may leave open whether their two walls meet again beside their
/// common edge.
#[test]
fn a_tube_turns_round_with_a_spline_s_sharp_bends() {
    let turns = [
        [0.0, 0.0],
        [31.1728, -13.025],
        [47.8445, 20.8353],
        [80.8704, -21.7718],
        [102.7454, 16.9063],
        [119.3102, -7.326],
        [142.7284, 14.8866],
        [170.8974, -17.6658],
    ];
    let there_and_back = [
        [0.0, 0.0],
        [34.8661, 3.3404],
        [0.0, 2.2175],
        [37.7619, 5.4543],
    ];
    let above = |curve: &NurbsCurve<3>, r: f64| {
        let d = curve.domain();
        [(d.min(), Approach::Above), (d.max(), Approach::Below)].map(|(t, side)| {
            let [p, v] = curve.derivs::<2>(t, side).unwrap();
            let z = Vec3::from_array(v).normalized().unwrap().as_vec();
            circle_from(p, z, Vec3::Z, r)
        })
    };
    let once = [[2.6716, 0.0], [26.481, 1.0182], [0.5225, 1.5043]];
    for (what, points, r, exact) in [
        ("turns", turns.as_slice(), 0.5922, 287.175_277_837),
        ("there and back", &there_and_back, 0.005, 110.194_703_096),
        ("once", &once, 0.005, 49.836_707_163),
    ] {
        let (curve, long) = natural(points);
        assert!((long - exact).abs() < 1e-8, "{what}: {long} long");
        let sections = above(&curve, r);
        let made = solid(&sections, along(&curve)).unwrap_or_else(|e| panic!("{what}: {e}"));
        let want = PI * r * r * exact;
        let got = if r > 0.01 {
            volume(what, &made.body)
        } else {
            let doc = Document::default();
            let mut held = PlainCx::new();
            let full = scx_check::check(&made.body, &mut held.cx(&doc), Scope::Full).unwrap();
            let walls: Vec<_> = made
                .body
                .faces()
                .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
                .map(Face::id)
                .collect();
            assert_eq!(walls.len(), 2, "{what}");
            let walls = |u: &Undecided| match u {
                Undecided::SsiRefused { a, b, .. } => {
                    a != b && walls.contains(a) && walls.contains(b)
                }
                _ => false,
            };
            let sound = full.list.is_empty() && full.class == Class::Solid;
            assert!(
                sound && full.undecided.iter().all(walls),
                "{what}: {full:?}"
            );
            measured(&made.body)
        };
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{what}: {got}, want {want}"
        );
    }
    let (curve, _) = natural(&once);
    if let Ok(made) = solid(&above(&curve, 2.5), along(&curve)) {
        let doc = Document::default();
        let full = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(!full.is_clean(), "a tube thicker than its bend");
    }
}

/// Lines and arcs whose bends are far shorter than an even step: five straights of 66.217 joined by
/// four half turns of radius 0.12864, all in one plane (the tube of solidcore's `loft-hairpins`
/// fixture, #37374), and a corner rounded by a quarter turn of 0.1 between straights of 50, which
/// a station each side of it would cut off. The area times the length, each.
#[test]
fn a_tube_turns_round_with_bends_shorter_than_a_step() {
    let res = Document::default().resolution();
    let line = |from: Point3, to: Point3| Piece::Line { from, to };
    let arc = |centre: Point3, start: Point3, axis: Vec3, angle: f64| Piece::Arc {
        centre,
        axis: axis.normalized().unwrap(),
        start,
        angle,
    };
    let (long, r) = (66.217, 0.12864);
    let mut hairpins = Vec::new();
    for i in 0..5u32 {
        let y = 2.0 * r * f64::from(i);
        let (from, to) = if i % 2 == 0 { (0.0, long) } else { (long, 0.0) };
        hairpins.push(line(Point3::new(from, y, 0.0), Point3::new(to, y, 0.0)));
        if i < 4 {
            let axis = if i % 2 == 0 { Vec3::Z } else { -Vec3::Z };
            let centre = Point3::new(to, y + r, 0.0);
            hairpins.push(arc(centre, Point3::new(to, y, 0.0), axis, PI));
        }
    }
    let corner = vec![
        line(Point3::new(-50.0, 0.0, 0.0), Point3::ORIGIN),
        arc(
            Point3::new(0.0, 0.1, 0.0),
            Point3::ORIGIN,
            Vec3::Z,
            FRAC_PI_2,
        ),
        line(Point3::new(0.1, 0.1, 0.0), Point3::new(0.1, 50.1, 0.0)),
    ];
    // Bends an even step already follows, 90 of them over 90 degrees: no station is added or moved,
    // and the two joints are in the count they always were.
    let gentle = [
        line(Point3::new(-10.0, 0.0, 0.0), Point3::ORIGIN),
        arc(
            Point3::new(0.0, 10.0, 0.0),
            Point3::ORIGIN,
            Vec3::Z,
            FRAC_PI_2,
        ),
        line(Point3::new(10.0, 10.0, 0.0), Point3::new(10.0, 20.0, 0.0)),
    ];
    let ends = [
        circle([-10.0, 0.0, 0.0], Vec3::X, 1.0),
        circle([10.0, 20.0, 0.0], Vec3::Y, 1.0),
    ];
    let made = solid(&ends, Path::new(&gentle, res).unwrap()).unwrap();
    assert_eq!(made.faces.certificate.wires, 93);
    let quarters = 4.0 * PI * r;
    for (what, pieces, thick, length, end, leaves) in [
        (
            "hairpins",
            hairpins,
            0.038_592,
            5.0 * long + quarters,
            [long, 8.0 * r, 0.0],
            Vec3::X,
        ),
        (
            "corner",
            corner,
            0.03,
            100.0 + 0.05 * PI,
            [0.1, 50.1, 0.0],
            Vec3::Y,
        ),
    ] {
        let from = if what == "corner" { -50.0 } else { 0.0 };
        let sections = [
            circle([from, 0.0, 0.0], Vec3::X, thick),
            circle(end, leaves, thick),
        ];
        let made = solid(&sections, Path::new(&pieces, res).unwrap())
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let want = PI * thick * thick * length;
        let got = volume(what, &made.body);
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{what}: {got}, want {want}"
        );
    }
}

/// The open sheet's walls alone: the circle's length times the curve's. What it rests on is
/// said: the frame along a spline is sampled.
#[test]
fn a_sheet_along_a_spline_is_its_walls_and_owes_the_frame() {
    let curve = bezier(&[
        [0.0; 3],
        [0.0, 0.0, 15.0],
        [5.0, 5.0, 20.0],
        [20.0, 5.0, 20.0],
    ]);
    let mut held = PlainCx::new();
    let empty = Document::default();
    let mut cx = held.cx(&empty);
    let made = loft_centerline_sheet(&at_ends(&curve, 0.75), along(&curve), &mut cx).unwrap();
    let owes = WarningKind::Sampled {
        owed: Owed::SpineFrame,
    };
    assert!(made.warnings().iter().any(|w| w.kind == owes));
    let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let got = scx_mass::area(
        &made.body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 1.5 * PI * length(&curve);
    assert!((got - want).abs() < 1e-6 * want, "{got}, want {want}");
}

/// Solidcore's `a_non_g1_spline_centerline_names_its_knot_tangents` and
/// `a_degenerate_spline_centerline_names_its_stationary_span`, with a curve that stops for an
/// instant, one that ends short of the last section, one lying in a section's plane and pieces
/// that do not meet.
#[test]
fn a_spline_the_loft_cannot_follow_is_refused() {
    let square = |c: &Arc<NurbsCurve<3>>| solid(&at_ends(c, 1.0), along(c)).unwrap_err();
    let bent = nurbs(
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]],
        None,
    );
    let LoftRefusal::CenterlineCorner { fraction } = refusal(square(&bent)) else {
        panic!("a corner");
    };
    assert!((fraction - 0.5).abs() < 1e-12, "{fraction}");
    // (t^3, t^2) from t = -1 to 1: a cusp at 0.
    let cusp = bezier(&[
        [-1.0, 1.0, 0.0],
        [1.0, -1.0 / 3.0, 0.0],
        [-1.0, -1.0 / 3.0, 0.0],
        [1.0, 1.0, 0.0],
    ]);
    let still = nurbs(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0; 3]; 2], None);
    for curve in [cusp, still] {
        let e = centerline(&[CenterlinePiece::Nurbs(curve)]).unwrap_err();
        assert_eq!(refusal(e), LoftRefusal::CenterlineStops { piece: 0 });
    }
    let level = |z: f64| circle([0.0, 0.0, z], Vec3::Z, 1.0);
    let rising = bezier(&[[0.0; 3], [0.0, 1.0, 3.0], [0.0, 0.0, 6.0]]);
    let e = solid(&[level(0.0), level(9.0)], along(&rising)).unwrap_err();
    assert_eq!(
        refusal(e),
        LoftRefusal::CenterlineMissesPlane { section: 1 }
    );
    let flat = bezier(&[[0.0; 3], [5.0, 5.0, 0.0], [10.0, 0.0, 0.0]]);
    let e = solid(&[level(0.0), level(9.0)], along(&flat)).unwrap_err();
    assert_eq!(
        e,
        MakeError::Refused(Refusal::Path(FrameError::InPlane { index: 0 }))
    );
    let e =
        centerline(&[CenterlinePiece::Nurbs(flat), CenterlinePiece::Nurbs(rising)]).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Path(FrameError::Gap { index: 1, .. }))
        ),
        "{e:?}"
    );
}
