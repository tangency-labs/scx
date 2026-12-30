// Written for solidcorex. Apache-2.0.
//! PF5077: a DXF's points in space, against closed forms: the reference's arbitrary axis
//! algorithm, circles read as three-point arcs, a bulge's sagitta (`bulge` half chords), and a
//! drawing turned, scaled and moved. The tests of SolidCraft's `cad_geom::placement3`, and the
//! inputs it gets wrong (docs/12 `dxf-arc-angles-not-modulo-a-turn`, `dxf-short-extrusion-ignored`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use scx_dxf::{
    ArcPieces, NoArc, Turn, WirePlacement, arc_pieces, bulge_middle, circle_pieces, object_frame,
};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::{MEET, arc_from_3_points};

const UP: Frame = Frame::WORLD;
/// `f64::MAX` modulo 360.
const MAX_PAST_TURNS: f64 = 128.0;

#[test]
fn a_turn_keeps_the_sweep_and_the_gap_between_the_written_angles() {
    for angles in [[0.0, 360.0], [360.0, 0.0], [0.0, 720.0]] {
        let turn = Turn::of(angles).unwrap();
        assert!(turn.is_whole());
        assert_eq!((turn.from, turn.sweep, turn.left_out), (0.0, 360.0, 0.0));
    }

    let across_zero = Turn::of([350.0, 10.0]).unwrap();
    assert!(!across_zero.is_whole());
    assert_eq!(
        (across_zero.from, across_zero.sweep, across_zero.left_out),
        (350.0, 20.0, 340.0)
    );
    assert_eq!(Turn::of([10.0, 10.0]), None);
}

#[test]
fn a_gap_too_small_to_change_the_sweep_still_rules_out_a_whole_turn() {
    let gap = 1.0e-14;
    let short = Turn::of([360.0, gap]).unwrap();
    let long = Turn::of([gap, 360.0]).unwrap();
    assert_eq!(short.sweep, gap);
    assert_eq!(long.sweep, 360.0);
    assert_eq!(long.left_out, gap);
    assert!(!long.is_whole());
}

#[test]
fn an_angle_that_is_no_finite_number_makes_no_turn() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for angles in [[bad, 0.0], [0.0, bad], [bad, bad]] {
            assert_eq!(Turn::of(angles), None, "{angles:?}");
        }
    }
    // each is asked by itself: the difference of these two is past the largest number
    let far = Turn::of([f64::MAX, -f64::MAX]).unwrap();
    assert_eq!(
        (far.from, far.sweep, far.left_out),
        (MAX_PAST_TURNS, 104.0, 256.0)
    );
    // the smallest difference that is an arc, and the number before it
    assert!(Turn::of([0.0, 1.0e-9]).is_some());
    assert_eq!(Turn::of([0.0, 1.0e-9_f64.next_down()]), None);
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn near3(a: Point3, b: Point3, tol: f64) {
    assert!(a.distance(b) <= tol, "{a:?} against {b:?}");
}

/// An arc held by one triple, in a drawing in millimetres.
fn one(centre: Point3, radius: f64, degrees: [f64; 2], frame: &Frame) -> [Point3; 3] {
    match arc_pieces(centre, radius, degrees, frame, 1.0) {
        Ok(ArcPieces::One(points)) => points,
        other => panic!("{degrees:?} on {radius}: {other:?}"),
    }
}

fn is_arc([a, m, b]: [Point3; 3]) -> bool {
    arc_from_3_points(a, m, b).is_some()
}

#[test]
fn the_default_extrusion_leaves_a_point_and_a_flipped_one_mirrors_it() {
    let p = p3(1.0, 2.0, 5.0);
    for up in [Vec3::Z, Vec3::Z * 7.0, Vec3::Z * 1e-300, Vec3::Z * 1e300] {
        assert_eq!(object_frame(up), Some(Frame::WORLD), "{up:?}");
    }
    assert_eq!(Frame::WORLD.to_world(p), p);
    let down = object_frame(-Vec3::Z).unwrap();
    assert_eq!(down.to_world(p), p3(-1.0, 2.0, -5.0));
    for none in [
        Vec3::ZERO,
        Vec3::new(f64::NAN, 0.0, 1.0),
        Vec3::new(0.0, f64::INFINITY, 1.0),
    ] {
        assert_eq!(object_frame(none), None, "{none:?}");
    }
}

#[test]
fn a_sideways_extrusion_uses_world_z_for_the_x_axis() {
    // Normal along +X: Ax = Z x N = (0, 1, 0), Ay = N x Ax = (0, 0, 1), whatever its length.
    for length in [1.0, 1e-13, 1e-200, 1e200] {
        let f = object_frame(Vec3::X * length).unwrap();
        near3(f.to_world(p3(1.0, 2.0, 3.0)), p3(3.0, 1.0, 2.0), 1e-15);
    }
}

#[test]
fn the_x_axis_changes_its_reference_at_a_64th() {
    // Just inside 1/64 x is along Y x N, close to world X. Past it, x is along Z x N, level.
    let lean = |s: f64| object_frame(Vec3::new(s, 0.0, (1.0 - s * s).sqrt())).unwrap();
    let inside = lean(1.0 / 64.0 - 1e-9);
    assert!(inside.x().x > 0.999 && inside.x().y == 0.0, "{inside:?}");
    let past = lean(1.0 / 64.0 + 1e-9);
    near3(past.x().to_point(), p3(0.0, 1.0, 0.0), 1e-15);
}

#[test]
fn an_arc_is_bounded_by_its_extent_not_by_its_three_points() {
    let centre = p3(0.0, 0.0, 5.0);
    let [a, m, b] = one(centre, 10.0, [0.0, 270.0], &UP);
    let e = arc_from_3_points(a, m, b).unwrap().extent().unwrap();
    near3(e.min(), p3(-10.0, -10.0, 5.0), 1e-9);
    near3(e.max(), p3(10.0, 10.0, 5.0), 1e-9);
    // The three points alone give a narrower box.
    let points = Extent3d::hull([a, m, b]).unwrap();
    assert!(points.size().x < 19.0);
}

#[test]
fn an_arc_and_a_bulge_give_their_middle_points() {
    // Quarter circle of radius 2 about (1, 1, 5), from 0 to 90 degrees: its ends are exact.
    let quarter = one(p3(1.0, 1.0, 5.0), 2.0, [0.0, 90.0], &UP);
    let r2 = 2.0_f64.sqrt();
    assert_eq!(quarter[0], p3(3.0, 1.0, 5.0));
    near3(quarter[1], p3(1.0 + r2, 1.0 + r2, 5.0), 1e-15);
    assert_eq!(quarter[2], p3(1.0, 3.0, 5.0));
    // An end angle below the start runs through 0.
    let through_0 = one(Point3::ORIGIN, 1.0, [270.0, 90.0], &UP);
    assert_eq!(
        through_0,
        [p3(0.0, -1.0, 0.0), p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)]
    );

    // A half circle (bulge 1) counter-clockwise from (0, 0) to (2, 0) passes below the chord;
    // clockwise (bulge -1), above it.
    let (a, b) = (Point3::ORIGIN, p3(2.0, 0.0, 0.0));
    assert_eq!(bulge_middle(a, b, 1.0, &UP), Some(p3(1.0, -1.0, 0.0)));
    assert_eq!(bulge_middle(a, b, -1.0, &UP), Some(p3(1.0, 1.0, 0.0)));
    // A bulge of tan(sweep / 4): the middle lies on the circle, at any length of chord.
    for length in [1e-200, 1e-13, 3.0, 1e8] {
        let (a, b) = (p3(0.0, 0.0, 4.0), p3(0.0, length, 4.0));
        let m = bulge_middle(a, b, 0.5, &UP).unwrap();
        assert_eq!(m, p3(length * 0.25, length * 0.5, 4.0), "{length}");
    }
    // Seen from below: x mirrored, the height reversed.
    let down = object_frame(-Vec3::Z).unwrap();
    let (a, b) = (p3(0.0, 0.0, 4.0), p3(2.0, 0.0, 4.0));
    assert_eq!(bulge_middle(a, b, 1.0, &down), Some(p3(-1.0, -1.0, -4.0)));
}

#[test]
fn a_segment_of_no_length_or_a_bad_number_has_no_middle() {
    let (a, b) = (p3(1.0, 1.0, 0.0), p3(2.0, 1.0, 0.0));
    assert_eq!(bulge_middle(a, a, 1.0, &UP), None);
    // One point of the plane, whatever the heights say.
    assert_eq!(bulge_middle(a, p3(1.0, 1.0, 9.0), 1.0, &UP), None);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(bulge_middle(a, b, bad, &UP), None);
        for axis in 0..3 {
            let mut at = b.to_array();
            at[axis] = bad;
            assert_eq!(bulge_middle(a, Point3::from_array(at), 1.0, &UP), None);
            assert_eq!(bulge_middle(Point3::from_array(at), b, 1.0, &UP), None);
        }
    }
    assert_eq!(
        bulge_middle(a, b, f64::MAX, &UP).map(|p| p.is_finite()),
        Some(true)
    );
    assert_eq!(bulge_middle(a, p3(9.0, 1.0, 0.0), f64::MAX, &UP), None);
}

#[test]
fn a_nearly_straight_run_is_not_an_arc() {
    // 100 mm with a bulge of 1e-8: a radius of about 2.5e9, outside what a sketch holds.
    let (a, b) = (Point3::ORIGIN, p3(100.0, 0.0, 0.0));
    let of = |bulge| [a, bulge_middle(a, b, bulge, &UP).unwrap(), b];
    assert!(!is_arc(of(1e-8)));
    assert!(is_arc(of(0.5)));
}

/// Angles written a turn or more apart in one direction are the entity's circle, as a `CIRCLE` is.
#[test]
fn an_arc_of_a_whole_turn_is_its_circle() {
    let c = p3(1.0, 2.0, 3.0);
    let halves = circle_pieces(c, 5.0, &UP).unwrap();
    for turn in [
        [0.0, 360.0],
        [30.0, 390.0],
        [-90.0, 270.0],
        [360.0, 0.0],
        [0.0, 720.0],
        [30.0, 750.0],
        [0.0, 360_000_000_000_000.0],
    ] {
        let got = arc_pieces(c, 5.0, turn, &UP, 1.0);
        let closed = None;
        assert_eq!(got, Ok(ArcPieces::Whole { halves, closed }), "{turn:?}");
    }
    one(c, 5.0, [0.0, 359.0], &UP);
}

/// A diameter too large to store can still leave a small, measurable gap in the sketch.
#[test]
fn a_scaled_arc_closes_by_its_gap_in_millimetres() {
    for (radius, scale) in [(10.0, 1.0), (1e308, 1e-307)] {
        let got = arc_pieces(Point3::ORIGIN, radius, [0.0, 359.999], &UP, scale).unwrap();
        let ArcPieces::Whole {
            closed: Some(c), ..
        } = got
        else {
            panic!("{radius} at {scale}: {got:?}")
        };
        assert!((c.gap - 0.000_174_532_925_2).abs() < 1e-13, "{c:?}");
        assert_eq!(c.limit, 1e-3);
    }
}

/// Squaring a tiny distance before applying the scale would lose the ends.
#[test]
fn a_scaled_arc_keeps_its_distinct_ends() {
    for (radius, scale) in [(10.0, 1.0), (1e-230, 1e231), (1e308, 1e-307)] {
        let got = arc_pieces(Point3::ORIGIN, radius, [0.0, 270.0], &UP, scale).unwrap();
        assert!(matches!(got, ArcPieces::One(_)), "{got:?}");
    }
}

/// Both sides of the centre-error comparison used to overflow and compare equal.
#[test]
fn a_scaled_arc_too_large_for_three_points_is_split() {
    for (radius, scale) in [(1e18, 1.0), (1e308, 1e-290), (1e-230, 1e248)] {
        let got = arc_pieces(Point3::ORIGIN, radius, [0.0, 270.0], &UP, scale).unwrap();
        assert!(
            matches!(
                got,
                ArcPieces::Halves {
                    ends_lost: false,
                    ..
                }
            ),
            "{got:?}"
        );
    }
}

/// 2e-11 degrees across 0, one way round and the other: a short arc, never a circle, and one nearly
/// whole, a circle where the gap is under 0.001 mm, with the gap told. The f64 nearest to
/// 359.99999999998 is 2.0009e-11 short of 360.
#[test]
fn a_hair_across_zero_keeps_its_direction() {
    let (o, hair) = (Point3::ORIGIN, 359.999_999_999_98_f64);
    for (radius, scale, closes) in [
        (1e5, 1.0, true),
        (1e10, 1.0, false),
        (1e10, 0.25, true),
        (1e7, 1000.0, false),
    ] {
        let at = format!("{radius} at {scale}");
        let gap = radius * (360.0 - hair).to_radians();
        let short = arc_pieces(o, radius, [hair, 0.0], &UP, scale);
        let Ok(ArcPieces::One([a, m, b])) = short else {
            panic!("{at}: {short:?}")
        };
        for (p, q, want) in [(a, b, gap), (a, m, 0.5 * gap), (m, b, 0.5 * gap)] {
            assert!((p.distance(q) - want).abs() < 1e-6 * gap, "{at}: {short:?}");
        }
        let long = arc_pieces(o, radius, [0.0, hair], &UP, scale).unwrap();
        match long {
            ArcPieces::Whole {
                closed: Some(c), ..
            } if closes => {
                assert!(
                    (c.gap - gap * scale).abs() < 1e-9 * gap * scale,
                    "{at}: {c:?}"
                );
                assert_eq!(c.limit, 1e-3);
            }
            ArcPieces::Whole { .. } => panic!("{at}: {long:?}"),
            _ => assert!(!closes, "{at}: {long:?}"),
        }
    }
    // A step short of 360 is closed too, and told.
    for turn in [[0.0, 359.999_999_999_999_94], [360.000_000_000_000_06, 0.0]] {
        let got = arc_pieces(o, 5.0, turn, &UP, 1.0);
        let Ok(ArcPieces::Whole {
            closed: Some(c), ..
        }) = got
        else {
            panic!("{turn:?}: {got:?}")
        };
        assert!(c.gap > 0.0 && c.gap < 1e-14, "{turn:?}: {c:?}");
    }
}

/// The two angles next to a whole turn apart, `[from, to]` a hair past it and `[to, from]` as much
/// short of it, with the hair in degrees: the difference of the two numbers as they are.
const STEPS: [([f64; 2], f64); 2] = [
    ([0.0, 360.000_000_000_000_06], 256.0 * f64::EPSILON),
    ([-90.000_000_000_000_01, 270.0], 64.0 * f64::EPSILON),
];

/// An end a step past its turn is a short arc as long as its radius makes it, its middle halfway;
/// a step short is open or closed with its gap told. Neither is a circle without a word.
#[test]
fn a_step_past_a_turn_or_short_of_it_is_measured() {
    for ([from, to], hair) in STEPS {
        for (radius, scale) in [(1e7, 1.0), (1e13, 1.0), (1e13, 0.25), (1e13, 0.05)] {
            let at = format!("{from} to {to}, {radius} at {scale}");
            let gap = radius * hair.to_radians();
            let got = arc_pieces(Point3::ORIGIN, radius, [from, to], &UP, scale);
            let Ok(ArcPieces::One([a, m, b])) = got else {
                panic!("{at}: {got:?}")
            };
            for (p, q, want) in [(a, b, gap), (a, m, 0.5 * gap), (m, b, 0.5 * gap)] {
                assert!((p.distance(q) - want).abs() < 1e-9 * gap, "{at}: {got:?}");
            }
            let back = arc_pieces(Point3::ORIGIN, radius, [to, from], &UP, scale);
            match back {
                Ok(ArcPieces::Whole {
                    closed: Some(c), ..
                }) if gap * scale < 1e-3 => {
                    assert!((c.gap - gap * scale).abs() < 1e-9 * gap, "{at}: {c:?}");
                    assert_eq!(c.ends, [b, a], "{at}");
                }
                Ok(ArcPieces::Halves { halves, ends_lost }) if gap * scale >= 1e-3 => {
                    assert!(!ends_lost, "{at}");
                    assert_eq!([halves[0][0], halves[1][2]], [b, a], "{at}");
                }
                _ => panic!("{at}: {back:?}"),
            }
        }
    }
}

/// Three points hold a short arc while its place can tell them apart; else it is named, never a
/// middle point that is one of the ends.
#[test]
fn a_short_arc_is_held_by_three_points_or_named() {
    let step = [0.0, 360.000_000_000_000_06];
    // 5e-15 long on a radius of 5. At a height of 2 a number steps by 4.4e-16.
    let [a, m, b] = one(p3(1.0, 2.0, 3.0), 5.0, step, &UP);
    assert!(a.y < m.y && m.y < b.y, "{a:?} {m:?} {b:?}");
    one(p3(1.0, 2.0, 3.0), 5.0, [200.0, 560.000_000_000_000_1], &UP);
    // At 40 it steps by 7.1e-15: the ends are apart, the middle is one of them. At 1000 all are one.
    for y in [40.0, 1000.0] {
        let got = arc_pieces(p3(1.0, y, 3.0), 5.0, step, &UP, 1.0);
        assert_eq!(got, Err(NoArc::Degenerate), "{y}");
    }
}

/// Angles are the same as written, not as directions. 45.00000000000001 is one step of an f64 past
/// 45: from 405 the arc is that step, 7.1e-15 degrees, and three points on a unit circle do not hold
/// it. Its angles are 360 apart, so it is too short, not one angle. From 405 to 45 is a circle.
#[test]
fn angles_a_turn_apart_are_not_one_angle() {
    let unit = |degrees| arc_pieces(Point3::ORIGIN, 1.0, degrees, &UP, 1.0);
    assert_eq!(unit([405.0, 45.000_000_000_000_01]), Err(NoArc::Degenerate));
    assert_eq!(unit([45.0, 45.000_000_000_000_01]), Err(NoArc::SameAngle));
    let whole = unit([405.0, 45.0]);
    assert!(
        matches!(whole, Ok(ArcPieces::Whole { closed: None, .. })),
        "{whole:?}"
    );
}

/// A `CIRCLE` says it is one: it asks nothing of angles.
#[test]
fn a_circle_is_two_halves_that_close() {
    let c = p3(1.0, 2.0, 3.0);
    let halves = circle_pieces(c, 5.0, &UP).unwrap();
    assert_eq!(
        halves,
        [
            [p3(6.0, 2.0, 3.0), p3(1.0, 7.0, 3.0), p3(-4.0, 2.0, 3.0)],
            [p3(-4.0, 2.0, 3.0), p3(1.0, -3.0, 3.0), p3(6.0, 2.0, 3.0)],
        ]
    );
    let boxes = halves.map(|[a, m, b]| arc_from_3_points(a, m, b).unwrap().extent().unwrap());
    let whole = boxes[0].union(boxes[1]);
    near3(whole.min(), p3(-4.0, -3.0, 3.0), 1e-12);
    near3(whole.max(), p3(6.0, 7.0, 3.0), 1e-12);
    for (centre, radius) in [
        (p3(f64::NAN, 2.0, 3.0), 5.0),
        (c, f64::NAN),
        (c, f64::INFINITY),
        (c, 0.0),
        (c, -5.0),
        (p3(f64::MAX, 0.0, 0.0), f64::MAX),
    ] {
        assert_eq!(
            circle_pieces(centre, radius, &UP),
            None,
            "{centre:?} {radius}"
        );
    }
}

/// Two angles written as one, to a writer's rounding, are no arc: nothing is drawn, and the caller
/// can name the entity.
#[test]
fn an_arc_of_equal_angles_has_no_length() {
    let c = p3(1.0, 2.0, 3.0);
    for (from, to) in [
        (0.0, 0.0),
        (0.0, -0.0),
        (30.0, 30.0),
        (390.0, 390.0),
        (f64::MAX, f64::MAX),
        (0.0, 1e-11),
        (0.1, 0.1 - 1e-12),
        (720.0, 720.000_000_000_5),
        (0.0, 9.999e-10),
        (9.999e-10, 0.0),
    ] {
        let got = arc_pieces(c, 5.0, [from, to], &UP, 1.0);
        assert_eq!(got, Err(NoArc::SameAngle), "{from} to {to}");
    }
    // At the rounding and past it, it is a short arc, as is one across 0.
    one(Point3::ORIGIN, 5.0, [0.0, 1e-9], &UP);
    let [a, _, b] = one(Point3::ORIGIN, 5.0, [0.0, 2e-9], &UP);
    assert!((a.distance(b) - 5.0 * 2e-9_f64.to_radians()).abs() < 1e-15);
    one(
        Point3::ORIGIN,
        5.0,
        [359.999_999_999_9, 0.000_000_000_1],
        &UP,
    );
    // Too short for its place: 1.7e-10 of arc where an f64 steps by 1.2e-7.
    let far = p3(1e9, 1e9, 0.0);
    let got = arc_pieces(far, 1.0, [30.0, 30.000_000_01], &UP, 1.0);
    assert_eq!(got, Err(NoArc::Degenerate));
}

/// The degrees an arc on `radius` leaves out of its turn when its ends are `chord` apart.
fn left_out(chord: f64, radius: f64) -> f64 {
    2.0 * (chord / (2.0 * radius)).asin().to_degrees()
}

/// Ends under 0.001 mm apart on a nearly whole arc are a circle its writer did not close: it is
/// the `CIRCLE` of the file's own centre and radius, and the gap is told. The same drawing moved,
/// tilted or in inches gives the same answer.
#[test]
fn a_nearly_whole_arc_is_closed_under_a_thousandth_and_open_at_it() {
    let tilted = object_frame(Vec3::new(0.3, 0.4, 0.8)).unwrap();
    for (mm, frame) in [(1.0, UP), (1.0, tilted), (25.4, UP), (25.4, tilted)] {
        for centre in [Point3::ORIGIN, p3(987.3, 912.7, 951.1)] {
            for radius_mm in [1.0, 100.0, 1000.0] {
                let radius = radius_mm / mm;
                for gap in [2e-9, 1e-6, 0.000_99, 0.001_01] {
                    let from = 17.3;
                    let turn = [from, from + 360.0 - left_out(gap / mm, radius)];
                    let got = arc_pieces(centre, radius, turn, &frame, mm).unwrap();
                    let at = format!("{gap} on {radius_mm}, {mm} mm: {got:?}");
                    if gap > 1e-3 {
                        assert!(!matches!(got, ArcPieces::Whole { .. }), "{at}");
                        continue;
                    }
                    let ArcPieces::Whole {
                        halves,
                        closed: Some(closed),
                    } = got
                    else {
                        panic!("{at}")
                    };
                    assert_eq!(Some(halves), circle_pieces(centre, radius, &frame), "{at}");
                    // An angle near 377 steps by 5.7e-14 degrees.
                    let step = 1e-13_f64.to_radians() * radius_mm;
                    assert!((closed.gap - gap).abs() < 2.0 * step + 1e-15, "{at}");
                    assert_eq!(closed.limit, 1e-3);
                    let apart = closed.ends[0].distance(closed.ends[1]) * mm;
                    assert!((apart - gap).abs() < 1e-11, "{at}: {apart}");
                }
            }
        }
    }
}

/// On a radius of 0.0005 the ends of three quarters of a circle are 0.0007 apart, and are meant; a
/// short arc's are as near on any radius. Ends a sketch takes as one point close either way.
#[test]
fn a_small_gap_closes_only_a_nearly_whole_arc() {
    let (o, radius) = (Point3::ORIGIN, 0.000_5);
    let [a, _, b] = one(o, radius, [0.0, 270.0], &UP);
    near3(a, p3(radius, 0.0, 0.0), 0.0);
    near3(b, p3(0.0, -radius, 0.0), 0.0);
    one(o, 100.0, [0.0, left_out(0.000_707, 100.0)], &UP);
    // In metres that arc is half a metre across.
    let metres = arc_pieces(o, radius, [0.0, 270.0], &UP, 1000.0).unwrap();
    assert_eq!(metres, ArcPieces::One(one(o, radius, [0.0, 270.0], &UP)));
    let tiny = arc_pieces(o, 5e-10, [0.0, 270.0], &UP, 1.0).unwrap();
    let ArcPieces::Whole {
        closed: Some(closed),
        ..
    } = tiny
    else {
        panic!("{tiny:?}")
    };
    assert_eq!(closed.limit, MEET);
    assert!((closed.gap - 5e-10 * 2.0_f64.sqrt()).abs() < 1e-22);
}

/// Every arc keeps its centre, radius and plane to 1e-6 mm: by one triple of points, or by two halves
/// where the rounding of its ends would move the circle.
#[test]
fn an_open_arc_keeps_its_centre_and_plane() {
    let tilted = object_frame(Vec3::new(0.3, 0.4, 0.8)).unwrap();
    let (mut ones, mut twos) = (0, 0);
    for frame in [UP, tilted] {
        for far in [0.0, 1e3, 1e6] {
            let c = p3(far, far * 0.93, far * 0.95);
            let centre = frame.to_world(c);
            for radius in [1.0, 100.0, 1000.0] {
                for gap in [1.01e-3, 1e-2, 1.0] {
                    for k in 0..40 {
                        let from = 0.0137 + 9.0 * f64::from(k);
                        let turn = [from, from + 360.0 - left_out(gap, radius)];
                        let got = arc_pieces(c, radius, turn, &frame, 1.0).unwrap();
                        let at = format!("gap {gap} on {radius} at {far}, from {from}: {got:?}");
                        let pieces = match got {
                            ArcPieces::One(points) => {
                                ones += 1;
                                vec![points]
                            }
                            ArcPieces::Halves { halves, ends_lost } => {
                                twos += 1;
                                assert!(!ends_lost, "{at}");
                                assert_eq!(halves[0][2], halves[1][0], "{at}");
                                halves.to_vec()
                            }
                            ArcPieces::Whole { .. } => panic!("{at}"),
                        };
                        let apart = pieces[0][0].distance(pieces[pieces.len() - 1][2]);
                        assert!((apart - gap).abs() < 2e-9, "{at}: {apart}");
                        for [a, m, b] in pieces {
                            let arc = arc_from_3_points(a, m, b).unwrap();
                            assert!(arc.centre.distance(centre) < 1e-6, "{at}: {arc:?}");
                            assert!((arc.radius - radius).abs() < 1e-6, "{at}: {arc:?}");
                        }
                    }
                }
            }
        }
    }
    assert!(ones > 0 && twos > 0, "{ones} by one triple, {twos} by two");
    // Beside the origin one triple always does, at the smallest gap that stays open.
    let turn = [0.0, 360.0 - left_out(1.01e-3, 1000.0)];
    one(Point3::ORIGIN, 1000.0, turn, &UP);
    // At 1e14 an f64 steps by 0.016: the ends are one point, and that is told.
    let lost = arc_pieces(p3(1e14, 1e14, 0.0), 1000.0, turn, &UP, 1.0).unwrap();
    assert!(
        matches!(
            lost,
            ArcPieces::Halves {
                ends_lost: true,
                ..
            }
        ),
        "{lost:?}"
    );
}

/// The frame's origin places an arc as its centre does: at 1e14 the ends of a unit arc 0.0017 mm
/// short of its circle are one point, which three points would hold as no circle at all.
#[test]
fn an_arc_s_ends_lost_to_the_frame_s_origin_are_told() {
    let frame = Frame::new(p3(1e14, 1e14, 0.0), Vec3::Z, Vec3::X).unwrap();
    let got = arc_pieces(Point3::ORIGIN, 1.0, [0.0, 359.9], &frame, 1.0).unwrap();
    let ArcPieces::Halves {
        halves: [[start, _, middle], [again, _, end]],
        ends_lost: true,
    } = got
    else {
        panic!("{got:?}")
    };
    assert_eq!((start, middle), (end, again));
    // Closing is told from the radius and the angles alone: the same gap under 0.001 mm closes there.
    let turn = [0.0, 360.0 - left_out(0.000_99, 1.0)];
    let near = arc_pieces(Point3::ORIGIN, 1.0, turn, &UP, 1.0).unwrap();
    let far = arc_pieces(Point3::ORIGIN, 1.0, turn, &frame, 1.0).unwrap();
    let gap = |pieces| match pieces {
        ArcPieces::Whole { closed, .. } => closed.map(|c| c.gap),
        _ => None,
    };
    assert!(gap(near).is_some(), "{near:?}");
    assert_eq!(gap(near), gap(far));
}

/// At 1e8 an f64 steps by 1.5e-8: ends 0.0017 mm apart stay two points, but the chord between them
/// is turned, and one triple's circle with it. The two halves keep the centre.
#[test]
fn an_arc_s_chord_turned_by_the_frame_s_origin_is_not_trusted() {
    let origin = p3(1e8, 0.93e8, 0.95e8);
    for z in [Vec3::Z, Vec3::new(0.3, 0.4, 0.8)] {
        let frame = Frame::new(origin, z, Vec3::X).unwrap();
        let mut worst = 0.0_f64;
        for k in 0..40 {
            let from = 0.0137 + 9.0 * f64::from(k);
            let got = arc_pieces(Point3::ORIGIN, 1.0, [from, from + 359.9], &frame, 1.0);
            let Ok(ArcPieces::Halves {
                halves,
                ends_lost: false,
            }) = got
            else {
                panic!("from {from}: {got:?}")
            };
            let [[start, _, middle], [_, _, end]] = halves;
            assert_ne!(start, end);
            for [a, m, b] in halves {
                let arc = arc_from_3_points(a, m, b).unwrap();
                assert!(arc.centre.distance(origin) < 1e-6, "from {from}: {arc:?}");
            }
            if let Some(arc) = arc_from_3_points(start, middle, end) {
                worst = worst.max(arc.centre.distance(origin));
            }
        }
        assert!(worst > 1e-6, "one triple would have done: {worst}");
    }
}

/// A gap of 0.001 mm exactly stays open, and so does the next `f64` above; the next below closes.
#[test]
fn a_gap_of_a_thousandth_is_open_and_the_next_number_below_is_closed() {
    let (from, to) = (0.0, 359.9);
    let half = scx_num::fmath::sincosd((360.0 - to) * 0.5).0;
    let limit = 1e-3_f64;
    for (want, closes) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        // A radius and a scale whose gap is `want` to the last bit.
        let (radius, scale) = (1..1000)
            .find_map(|k| {
                let radius = 1.0 + f64::from(k) / 1024.0;
                let chord = 2.0 * radius * half;
                let near = want / chord;
                [near.next_down(), near, near.next_up()]
                    .into_iter()
                    .find(|scale| chord * scale == want)
                    .map(|scale| (radius, scale))
            })
            .unwrap();
        let got = arc_pieces(Point3::ORIGIN, radius, [from, to], &UP, scale).unwrap();
        match got {
            ArcPieces::Whole {
                closed: Some(closed),
                ..
            } => assert!(
                closes && closed.gap == want && closed.limit == limit,
                "{got:?}"
            ),
            _ => assert!(!closes && matches!(got, ArcPieces::One(_)), "{got:?}"),
        }
    }
}

/// Angles are directions: any whole number of turns more or less is the same arc. SolidCraft's
/// turns 0 to 810 into a circle, and runs 0 to -450 the short way round, clockwise.
#[test]
fn an_arc_s_angles_are_read_modulo_a_turn() {
    let c = p3(1.0, 2.0, 3.0);
    for (turns, want) in [([0.0, 810.0], [0.0, 90.0]), ([0.0, -450.0], [0.0, 270.0])] {
        let got = one(c, 5.0, turns, &UP);
        assert_eq!(got, one(c, 5.0, want, &UP), "{turns:?}");
    }
    let got = one(c, 5.0, [-270.0, 540.0], &UP);
    near3(got[0], p3(1.0, 7.0, 3.0), 0.0);
    near3(got[2], p3(-4.0, 2.0, 3.0), 0.0);
}

/// However many turns the angles hold, each is a direction by itself: 360000000000030 is 30
/// exactly. The largest f64 is 128 past a whole number of turns.
#[test]
fn an_arc_s_far_angles_keep_their_ends_and_sweep() {
    let (c, radius, max) = (p3(1.0, 2.0, 3.0), 5.0, f64::MAX);
    assert_eq!(max % 360.0, MAX_PAST_TURNS);
    for (turns, start, sweep) in [
        ([0.0, 360_000_000_000_030.0], 0.0, 30.0),
        ([360_000_000_000_030.0, 0.0], 30.0, 330.0),
        ([0.0, 360_000_000_000.015_625], 0.0, 0.015_625),
        ([360_000_000_000.015_625, 0.0], 0.015_625, 359.984_375),
        ([-max, max], -MAX_PAST_TURNS, 2.0 * MAX_PAST_TURNS),
        ([max, -max], MAX_PAST_TURNS, 360.0 - 2.0 * MAX_PAST_TURNS),
        ([0.0, max], 0.0, MAX_PAST_TURNS),
    ] {
        let at = |deg: f64| {
            let (sin, cos) = deg.to_radians().sin_cos();
            p3(c.x + radius * cos, c.y + radius * sin, c.z)
        };
        let [a, m, b] = one(c, radius, turns, &UP);
        near3(a, at(start), 1e-13);
        near3(b, at(start + sweep), 1e-13);
        // The middle tells the arc from the rest of its circle.
        near3(m, at(start + sweep * 0.5), 1e-13);
    }
}

#[test]
fn an_arc_of_a_bad_number_is_refused() {
    let bad_value = Err(NoArc::BadValue);
    let c = p3(1.0, 2.0, 3.0);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(arc_pieces(c, bad, [0.0, 90.0], &UP, 1.0), bad_value);
        assert_eq!(arc_pieces(c, 1.0, [bad, 90.0], &UP, 1.0), bad_value);
        assert_eq!(arc_pieces(c, 1.0, [0.0, bad], &UP, 1.0), bad_value);
        assert_eq!(
            arc_pieces(p3(1.0, 2.0, bad), 1.0, [0.0, 90.0], &UP, 1.0),
            bad_value
        );
    }
    for scale in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(arc_pieces(c, 1.0, [0.0, 90.0], &UP, scale), bad_value);
    }
    for radius in [0.0, -0.0, -1.0] {
        assert_eq!(arc_pieces(c, radius, [0.0, 90.0], &UP, 1.0), bad_value);
    }
    // A point past an f64: the start, or a point only the middle of the arc reaches.
    let far = p3(f64::MAX, 0.0, 0.0);
    assert_eq!(arc_pieces(far, f64::MAX, [0.0, 90.0], &UP, 1.0), bad_value);
    assert_eq!(
        arc_pieces(far, f64::MAX, [270.0, 90.0], &UP, 1.0),
        bad_value
    );
}

#[test]
fn three_collinear_or_equal_points_are_not_an_arc() {
    let (a, b) = (Point3::ORIGIN, p3(2.0, 0.0, 0.0));
    assert!(!is_arc([a, p3(1.0, 0.0, 0.0), b]));
    assert!(!is_arc([a, a, b]));
    assert!(is_arc([a, p3(1.0, 1.0, 0.0), b]));
}

#[test]
fn points_are_scaled_and_placed_about_a_pivot() {
    let points = [p3(100.0, 0.0, 1.0), p3(110.0, 4.0, 3.0)];
    let place = |pivot, degrees, scale, shift| WirePlacement::new(pivot, degrees, scale, shift);
    let centred = place(Point2::new(105.0, 2.0), 0.0, 2.0, Vec2::ZERO).unwrap();
    assert_eq!(
        points.map(|p| centred.point(p)),
        [p3(-10.0, -4.0, 2.0), p3(10.0, 4.0, 6.0)]
    );
    // A quarter turn is exact, a survey's distance from its origin and all.
    let far = Point2::new(4.0e8, -7.0e8);
    let turned = place(far, 90.0, 0.5, Vec2::new(1.0, 2.0)).unwrap();
    let corner = p3(far.x + 8.25, far.y + 3.0, 6.0);
    assert_eq!(turned.point(corner), p3(-0.5, 6.125, 3.0));
    assert_eq!(turned.point(p3(far.x, far.y, 0.0)), p3(1.0, 2.0, 0.0));
}

#[test]
fn a_placement_of_a_bad_number_is_none() {
    let (o, s) = (Point2::new(0.0, 0.0), Vec2::ZERO);
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(WirePlacement::new(Point2::new(0.0, bad), 0.0, 1.0, s), None);
        assert_eq!(WirePlacement::new(o, bad, 1.0, s), None);
        assert_eq!(WirePlacement::new(o, 0.0, bad, s), None);
        assert_eq!(WirePlacement::new(o, 0.0, 1.0, Vec2::new(bad, 0.0)), None);
    }
    for flat in [0.0, -2.0] {
        assert_eq!(WirePlacement::new(o, 0.0, flat, s), None);
    }
}
