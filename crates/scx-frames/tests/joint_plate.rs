// Written for solidcorex. Apache-2.0.
//! Plates over a joint of members (PF5076), judged against closed forms: SolidCraft's tests of
//! `cad_geom::plate_layout` and of the joint plate that calls it, as geometry checks, and the
//! places where scx differs (docs/12 `pin-overhang-stops-at-reach`,
//! `pin-hole-beside-an-arc-refused`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_frames::gusset::MAX_SIZE;
use scx_frames::joint_lines::{AtJoint, MemberLine, joint_point};
use scx_frames::joint_plate::{
    Arm, CornerCut, HoleLine, HoleRoom, Number, OutlineLimits, OutlineShape, Plate, PlateError,
    PlateOutline, Strip, plate_outline,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, SegmentKind, Sense};

const STRAIGHT: OutlineShape = OutlineShape {
    arc: false,
    setback: 0.0,
    cut: None,
};
const ARC: OutlineShape = OutlineShape {
    arc: true,
    ..STRAIGHT
};
/// SolidCraft's joint plate's.
const LIMITS: OutlineLimits = OutlineLimits {
    max_reach: 1500.0,
    arc_tolerance: 0.5,
    open: PI - 1e-6,
    min_gap: PI / 180.0,
};

fn cut(cutback: f64) -> CornerCut {
    CornerCut {
        cutback,
        max_angle: 170.0 * PI / 180.0,
        share: 0.45,
    }
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn dir(deg: f64) -> UnitVec2 {
    UnitVec2::from_angle(deg.to_radians()).unwrap()
}

fn strip(deg: f64, side: f64, width: f64, start: Option<f64>) -> Strip {
    Strip::new(dir(deg), side, width, start).unwrap()
}

/// A member 100 wide.
fn arm(deg: f64, start: Option<f64>, reach: f64) -> Arm {
    Arm {
        strip: strip(deg, 0.0, 100.0, start),
        reach,
    }
}

fn outline(arms: &[Arm], shape: &OutlineShape) -> Result<PlateOutline, PlateError> {
    plate_outline(arms, shape, &LIMITS, Resolution::default())
}

fn polygon(corners: &[Point2]) -> Plate {
    let sides = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Plate::new(Region::new(sides, Vec::new(), Resolution::default()).unwrap()).unwrap()
}

fn square(half: f64) -> Plate {
    polygon(&[
        p(-half, -half),
        p(half, -half),
        p(half, half),
        p(-half, half),
    ])
}

fn disc(radius: f64) -> Plate {
    let edge = vec![Segment::circle(p(0.0, 0.0), radius, Sense::Forward)];
    Plate::new(Region::new(edge, Vec::new(), Resolution::default()).unwrap()).unwrap()
}

fn corners(plate: &Plate) -> Vec<Point2> {
    let edge = plate.region().outer().segments();
    edge.iter().map(Segment::start).collect()
}

fn kinds(plate: &Plate) -> Vec<SegmentKind> {
    let edge = plate.region().outer().segments();
    edge.iter().map(Segment::kind).collect()
}

/// The corners are `want` round the same way, from any of them on.
#[track_caller]
fn assert_corners(plate: &Plate, want: &[(f64, f64)]) {
    let got = corners(plate);
    assert_eq!(got.len(), want.len(), "{got:?}");
    let matches = (0..got.len()).any(|k| {
        want.iter()
            .enumerate()
            .all(|(i, &(x, y))| got[(i + k) % got.len()].distance(p(x, y)) < 1e-3)
    });
    assert!(matches, "{got:?} vs {want:?}");
}

#[track_caller]
fn assert_near(got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol, "{got} vs {want}");
}

fn area(parts: &[Region]) -> f64 {
    parts.iter().map(Region::area).sum()
}

fn contact(plate: &Plate, s: &Strip) -> Vec<Region> {
    plate.contact(s).unwrap()
}

/// Of a member that runs past the plate both ways, each part one region.
fn packers(plate: &Plate, own: &Strip, nearer: &[Strip]) -> Vec<Region> {
    let parts = plate
        .packers(own, FAR, nearer, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!(parts.iter().all(|p| p.len() == 1), "{parts:?}");
    parts.into_iter().flatten().collect()
}

const FAR: [f64; 2] = [-5000.0, 5000.0];

/// A chord with a square branch.
fn t(reach: f64) -> [Arm; 2] {
    [arm(0.0, None, reach), arm(90.0, Some(0.0), reach)]
}

/// Two square members ending in a corner.
fn l() -> [Arm; 2] {
    [arm(0.0, Some(-50.0), 260.0), arm(90.0, Some(-50.0), 260.0)]
}

/// A chord with two branches at 45 degrees.
fn k() -> [Arm; 3] {
    [
        arm(0.0, None, 260.0),
        arm(45.0, Some(0.0), 260.0),
        arm(135.0, Some(0.0), 260.0),
    ]
}

/// Arms, their plate's corners and its area.
type Case<'a> = (&'a [Arm], &'a [(f64, f64)], f64);

#[test]
fn straight_outlines_go_through_the_members_corners() {
    let a = 260.0 / 2f64.sqrt();
    let cross = [arm(0.0, None, 260.0), arm(90.0, None, 260.0)];
    let cases: [Case<'_>; 4] = [
        (
            &t(260.0),
            &[(260.0, -50.0), (0.0, 260.0), (-260.0, -50.0)],
            80600.0,
        ),
        (
            &l(),
            &[(260.0, -50.0), (-50.0, 260.0), (-50.0, -50.0)],
            48050.0,
        ),
        (
            &k(),
            &[(260.0, -50.0), (a, a), (-a, a), (-260.0, -50.0)],
            (260.0 + a) * (a + 50.0),
        ),
        (
            &cross,
            &[(260.0, 0.0), (0.0, 260.0), (-260.0, 0.0), (0.0, -260.0)],
            2.0 * 260.0 * 260.0,
        ),
    ];
    for (arms, want, size) in cases {
        let o = outline(arms, &STRAIGHT).unwrap();
        assert_corners(&o.plate, want);
        assert_near(o.plate.region().area(), size, 1e-6);
        assert!(!o.arc_refused && !o.cutback_limited);
    }
    // A chord 10 to its left takes its corners along.
    let mut arms = t(100.0);
    arms[0].strip = strip(0.0, 10.0, 100.0, None);
    let o = outline(&arms, &STRAIGHT).unwrap();
    assert_corners(&o.plate, &[(100.0, -40.0), (0.0, 100.0), (-100.0, -40.0)]);
}

/// Members whose lines miss one point by up to 0.3 are laid out about their joint: each runs
/// through it or ends there within SolidCraft's 0.5, and the plate is the one of members that
/// meet, its reaches from the joint.
#[test]
fn a_plate_over_members_that_miss_each_other_is_laid_from_their_joint() {
    let member = |deg: f64, off: f64, from: f64| {
        let u = dir(deg).as_vec();
        let at = |t: f64| (u * t + u.perp() * off).to_point();
        [at(from), at(900.0)]
    };
    let members = [
        member(0.0, 0.3, -900.0),
        member(45.0, -0.2, 0.0),
        member(135.0, 0.0, 0.0),
    ];
    let lines = |o: Point2| {
        let frame = Frame::new(Point3::new(o.x, o.y, 0.0), Vec3::Z, Vec3::X).unwrap();
        members.map(|ends| {
            let [a, b] = ends.map(|q| Point3::new(q.x, q.y, 0.0));
            MemberLine::in_plane(&frame, a, b, 1e-6).unwrap()
        })
    };
    let joint = joint_point(&lines(p(0.0, 0.0)), 0.5).unwrap();
    let arms = lines(joint).map(|l| {
        assert!(l.passes_within(0.5, p(0.0, 0.0)));
        let (u, start) = match l.at_joint(0.5).unwrap() {
            AtJoint::Through(u) => (u, None),
            AtJoint::Ends(u) => (u, Some(0.0)),
        };
        Arm {
            strip: Strip::new(u, 0.0, 100.0, start).unwrap(),
            reach: 260.0,
        }
    });
    let (got, want) = (outline(&arms, &STRAIGHT), outline(&k(), &STRAIGHT));
    let (got, want) = (got.unwrap().plate, want.unwrap().plate);
    let want: Vec<_> = corners(&want).iter().map(|c| (c.x, c.y)).collect();
    assert_corners(&got, &want);
    for arm in &arms {
        assert_eq!(contact(&got, &arm.strip).len(), 1);
    }
}

#[test]
fn edges_that_meet_far_out_run_straight_across_the_gap() {
    // The outside edges of the 0 and 179.9 degree members meet near (11459, -50).
    let mut arms = [
        arm(0.0, Some(0.0), 260.0),
        arm(90.0, Some(0.0), 260.0),
        arm(179.9, Some(0.0), 260.0),
    ];
    arms[2].strip = strip(179.9, 0.0, 60.0, Some(0.0));
    let o = outline(&arms, &STRAIGHT).unwrap();
    let b = arms[2].strip.point(260.0, 30.0);
    assert_corners(&o.plate, &[(260.0, -50.0), (0.0, 260.0), (b.x, b.y)]);
}

#[test]
fn arc_edges_are_one_circle_through_the_corners() {
    // Two members: a quarter disc about the outer corner.
    let o = outline(&l(), &ARC).unwrap();
    assert!(!o.arc_refused);
    assert_near(o.plate.region().area(), PI * 310.0 * 310.0 / 4.0, 1e-6);
    // Three corners: the circle through (260, -50), (0, 260), (-260, -50).
    let o = outline(&t(260.0), &ARC).unwrap();
    let r = 8185.0 / 31.0;
    let turn = 2.0 * PI - 2.0 * fmath::asin(260.0 / r);
    assert_eq!(
        kinds(&o.plate),
        [SegmentKind::Arc, SegmentKind::Arc, SegmentKind::Line]
    );
    assert_near(
        o.plate.region().area(),
        r * r / 2.0 * (turn - fmath::sin(turn)),
        1e-6,
    );
    // Four round: the whole disc.
    let cross = [arm(0.0, None, 260.0), arm(90.0, None, 260.0)];
    let o = outline(&cross, &ARC).unwrap();
    assert_near(o.plate.region().area(), PI * 260.0 * 260.0, 1e-6);
    // The K's four corners are on one circle about (0, y0).
    let a = 260.0 / 2f64.sqrt();
    let y0 = -2500.0 / (100.0 + 2.0 * a);
    let r = fmath::hypot(260.0, 50.0 + y0);
    let o = outline(&k(), &ARC).unwrap();
    assert!(!o.arc_refused);
    for c in corners(&o.plate) {
        assert_near(c.distance(p(0.0, y0)), r, 1e-9);
    }
}

#[test]
fn an_outside_corner_slides_along_its_edge_onto_the_arc() {
    // Kasa's circle stands 0.33 off these corners: the chord's keep to its bottom edge.
    let mut arms = k();
    arms[1].reach = 261.0;
    let o = outline(&arms, &ARC).unwrap();
    assert!(!o.arc_refused);
    let below: Vec<Point2> = corners(&o.plate)
        .into_iter()
        .filter(|c| c.y < 0.0)
        .collect();
    assert_eq!(below.len(), 2);
    for c in below {
        assert_near(c.y, -50.0, 1e-9);
    }
}

#[test]
fn corners_off_one_circle_keep_straight_edges() {
    let mut arms = k();
    arms[1].reach = 200.0;
    let o = outline(&arms, &ARC).unwrap();
    assert!(o.arc_refused);
    assert_eq!(o.plate, outline(&arms, &STRAIGHT).unwrap().plate);
    // Corners on one line have no circle: the chord's moved up to the branch's own.
    let mut arms = t(260.0);
    arms[0].strip = strip(0.0, 310.0 + 1e-3, 100.0, None);
    assert!(outline(&arms, &ARC).is_err());
}

#[test]
fn a_set_back_and_cut_corners() {
    let shape = OutlineShape {
        setback: 8.0,
        cut: Some(cut(15.0)),
        ..STRAIGHT
    };
    let o = outline(&k(), &shape).unwrap();
    assert_corners(
        &o.plate,
        &[
            (238.8582, -42.0),
            (251.6551, -24.3744),
            (191.7533, 159.5714),
            (158.3167, 183.8478),
            (-158.3167, 183.8478),
            (-191.7533, 159.5714),
            (-251.6551, -24.3744),
            (-238.8582, -42.0),
        ],
    );
    assert_near(o.plate.region().area(), 98_707.129_1, 1e-3);
    assert!(!o.cutback_limited);

    // Corners cut as far as the shortest side lets them.
    let shape = OutlineShape {
        cut: Some(cut(400.0)),
        ..STRAIGHT
    };
    let o = outline(&l(), &shape).unwrap();
    assert!(o.cutback_limited);
    assert_corners(
        &o.plate,
        &[
            (120.5, -50.0),
            (161.3586, 48.6414),
            (48.6414, 161.3586),
            (-50.0, 120.5),
            (-50.0, 89.5),
            (89.5, -50.0),
        ],
    );

    // The set-back trims the arc where the moved edges cross it.
    let shape = OutlineShape {
        setback: 8.0,
        ..ARC
    };
    let o = outline(&l(), &shape).unwrap();
    let x = -50.0 + (310.0f64 * 310.0 - 64.0).sqrt();
    assert_corners(&o.plate, &[(x, -42.0), (-42.0, x), (-42.0, -42.0)]);

    // A cut runs along an arc as far as along a line.
    let shape = OutlineShape {
        cut: Some(cut(15.0)),
        ..ARC
    };
    let o = outline(&l(), &shape).unwrap();
    let d = 15.0 * 2f64.sqrt();
    let on_arc = p(-50.0, -50.0) + dir((d / 310.0).to_degrees()).as_vec() * 310.0;
    for want in [p(260.0 - d, -50.0), on_arc] {
        let got = corners(&o.plate);
        assert!(got.iter().any(|c| c.distance(want) < 1e-9), "{got:?}");
    }
}

/// A chord whose halves bend by a degree over a gap: their upper edges meet past the shorter
/// half's corner, so the outline crosses itself there. A set-back past the crossing takes it off:
/// what is left is the triangle under the narrower half's edge, moved in.
#[test]
fn a_set_back_may_take_off_where_the_outline_crosses_itself() {
    let arms = [
        arm(0.0, Some(0.0), 300.0),
        Arm {
            strip: strip(181.0, 0.0, 60.0, Some(0.0)),
            reach: 300.0,
        },
        arm(270.0, Some(0.0), 300.0),
    ];
    let crossed = outline(&arms, &STRAIGHT);
    assert!(matches!(crossed, Err(PlateError::Outline(_))));

    let shape = OutlineShape {
        setback: 20.0,
        ..STRAIGHT
    };
    let got = outline(&arms, &shape).unwrap().plate;
    let (foot, right) = (p(0.0, -300.0), p(300.0, 50.0));
    let left = p(0.0, 0.0) + dir(181.0).as_vec() * 300.0 + dir(91.0).as_vec() * 30.0;
    // where the edge through `on` at 1 degree crosses the side from the foot to `q`
    let on = p(0.0, 0.0) + dir(91.0).as_vec() * 10.0;
    let cut = |q: Point2| {
        let (side, u) = (q - foot, dir(1.0).as_vec());
        foot + side * ((on - foot).cross(u) / side.cross(u))
    };
    let (a, b) = (cut(right), cut(left));
    assert_corners(&got, &[(foot.x, foot.y), (a.x, a.y), (b.x, b.y)]);
    assert_near(got.region().area(), 0.5 * (a - foot).cross(b - foot), 1e-6);
}

#[test]
fn members_no_plate_goes_round_are_refused() {
    let one = [arm(0.0, Some(0.0), 260.0)];
    assert_eq!(
        outline(&[], &STRAIGHT).unwrap_err(),
        PlateError::TooFewEnds { ends: 0 }
    );
    assert_eq!(
        outline(&one, &STRAIGHT).unwrap_err(),
        PlateError::TooFewEnds { ends: 1 }
    );
    let close = [arm(0.0, None, 260.0), arm(0.5, Some(0.0), 260.0)];
    assert_eq!(
        outline(&close, &STRAIGHT).unwrap_err(),
        PlateError::TooClose { arms: [0, 1] }
    );
    // Two in line, and a chord alone: no gap is covered.
    let in_line = [arm(0.0, Some(0.0), 260.0), arm(180.0, Some(0.0), 260.0)];
    for arms in [&in_line[..], &[arm(0.0, None, 260.0)]] {
        assert!(matches!(
            outline(arms, &STRAIGHT),
            Err(PlateError::OpenBothSides { arm: 0 })
        ));
    }
    // The chord's corners 1 above the branch's: the outline runs clockwise.
    let mut arms = [arm(0.0, None, 260.0), arm(90.0, Some(0.0), 100.0)];
    arms[0].strip = strip(0.0, 151.0, 100.0, None);
    assert_eq!(outline(&arms, &STRAIGHT).unwrap_err(), PlateError::NoPlate);
    // A set-back past the whole plate, and one that leaves 1 of it.
    let set = |setback| OutlineShape {
        setback,
        ..STRAIGHT
    };
    assert_eq!(
        outline(&t(100.0), &set(150.0)).unwrap_err(),
        PlateError::NoPlate
    );
    let o = outline(&t(100.0), &set(149.0)).unwrap();
    assert_near(o.plate.region().area(), 0.5 * 200.0 / 150.0, 1e-6);
}

#[test]
fn every_number_out_of_range_is_refused_where_it_is_given() {
    let bad = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 2.0 * MAX_SIZE];
    for x in bad {
        let u = UnitVec2::X;
        assert!(Strip::new(u, x, 10.0, None).is_err(), "{x}");
        assert!(Strip::new(u, 0.0, x, None).is_err(), "{x}");
        assert!(Strip::new(u, 0.0, 10.0, Some(x)).is_err(), "{x}");
    }
    assert!(Strip::new(UnitVec2::X, 0.0, 0.0, None).is_err());

    let refused = |arms: &[Arm], shape: &OutlineShape, limits: &OutlineLimits| {
        let res = Resolution::default();
        let got = plate_outline(arms, shape, limits, res);
        match got {
            Err(PlateError::Number { which, .. }) => which,
            other => panic!("{other:?}"),
        }
    };
    let good = t(260.0);
    for x in [f64::NAN, f64::INFINITY, -1.0] {
        let mut arms = good;
        // the last arm, so the first cannot answer for it
        arms[1].reach = x;
        assert_eq!(refused(&arms, &STRAIGHT, &LIMITS), Number::Reach);
        let shape = OutlineShape {
            setback: x,
            ..STRAIGHT
        };
        assert_eq!(refused(&good, &shape, &LIMITS), Number::Setback);
        let cuts = [
            (
                CornerCut {
                    cutback: x,
                    ..cut(1.0)
                },
                Number::Cutback,
            ),
            (
                CornerCut {
                    max_angle: x,
                    ..cut(1.0)
                },
                Number::CutAngle,
            ),
            (
                CornerCut {
                    share: x,
                    ..cut(1.0)
                },
                Number::CutShare,
            ),
        ];
        for (c, which) in cuts {
            let shape = OutlineShape {
                cut: Some(c),
                ..STRAIGHT
            };
            assert_eq!(refused(&good, &shape, &LIMITS), which);
        }
        let limits = [
            (
                OutlineLimits {
                    max_reach: x,
                    ..LIMITS
                },
                Number::MaxReach,
            ),
            (
                OutlineLimits {
                    arc_tolerance: x,
                    ..LIMITS
                },
                Number::ArcTolerance,
            ),
            (OutlineLimits { open: x, ..LIMITS }, Number::OpenGap),
            (
                OutlineLimits {
                    min_gap: x,
                    ..LIMITS
                },
                Number::LeastGap,
            ),
        ];
        for (l, which) in limits {
            assert_eq!(refused(&good, &STRAIGHT, &l), which);
        }
    }
    // Cuts that would meet, and one the resolution hides.
    for c in [
        CornerCut {
            share: 0.5,
            ..cut(1.0)
        },
        cut(1e-7),
    ] {
        let shape = OutlineShape {
            cut: Some(c),
            ..STRAIGHT
        };
        assert!(outline(&good, &shape).is_err(), "{c:?}");
    }
}

#[test]
fn a_plate_is_one_loop_of_lines_and_arcs() {
    let res = Resolution::default();
    let edge = square(10.0).region().outer().segments().to_vec();
    let hole = vec![Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed)];
    let holed = Region::new(edge.clone(), vec![hole], res).unwrap();
    assert_eq!(Plate::new(holed).unwrap_err(), PlateError::Holes);
    let mut curved = edge;
    curved[1] = Segment::cubic(p(10.0, -10.0), p(14.0, -4.0), p(14.0, 4.0), p(10.0, 10.0));
    let curved = Region::new(curved, Vec::new(), res).unwrap();
    assert_eq!(
        Plate::new(curved).unwrap_err(),
        PlateError::Curve { segment: 1 }
    );
}

#[test]
fn a_strip_s_points_and_distances() {
    let s = strip(0.0, 0.0, 10.0, Some(0.0));
    assert_eq!(s.distance(p(0.0, 20.0)), 15.0);
    assert_eq!(s.distance(p(-3.0, 9.0)), 5.0);
    assert_eq!(s.distance(p(5.0, 2.0)), 0.0);
    assert_eq!(strip(0.0, 0.0, 10.0, None).distance(p(-30.0, 2.0)), 0.0);
    let up = Strip::new(UnitVec2::Y, 2.0, 10.0, None).unwrap();
    assert_eq!(up.point(3.0, 1.0), p(-3.0, 3.0));
}

#[test]
fn the_edge_is_cut_where_it_leaves_a_member() {
    let edge = |pieces: &[scx_frames::joint_plate::EdgePiece], on: Option<usize>| -> f64 {
        let of = pieces.iter().filter(|e| e.on == on);
        of.map(|e| e.segment.length(1e-9).unwrap().mid()).sum()
    };
    let got = square(10.0).runs(&[strip(0.0, 0.0, 10.0, None)]);
    assert_eq!(got.len(), 8);
    assert_near(edge(&got, Some(0)), 20.0, 1e-12);
    assert_near(edge(&got, None), 60.0, 1e-12);

    // The T's whole edge is on its members: the bottom edge along the chord's own.
    let arms = t(100.0);
    let o = outline(&arms, &STRAIGHT).unwrap();
    let got = o.plate.runs(&arms.map(|a| a.strip));
    let r = 32500f64.sqrt();
    assert_near(edge(&got, Some(0)), 200.0 + 4.0 / 3.0 * r, 1e-9);
    assert_near(edge(&got, Some(1)), 2.0 / 3.0 * r, 1e-9);
    assert_near(edge(&got, None), 0.0, 0.0);

    // A disc under a chord: two arcs of 2 asin(50 / 260).
    let got = disc(260.0).runs(&[strip(0.0, 0.0, 100.0, None)]);
    assert_near(
        edge(&got, Some(0)),
        4.0 * 260.0 * fmath::asin(50.0 / 260.0),
        1e-9,
    );
}

#[test]
fn side_edges_under_the_plate() {
    let arms = t(260.0);
    let o = outline(&arms, &STRAIGHT).unwrap();
    let got = o.plate.overhangs(&arms.map(|a| a.strip), 0.5).unwrap();
    let chord = 260.0 * 210.0 / 310.0 - 50.0;
    let branch = 260.0 - 310.0 * 50.0 / 260.0 - 50.0;
    let lengths: Vec<(usize, f64)> = got
        .iter()
        .map(|o| (o.strip, o.segment.start().distance(o.segment.end())))
        .collect();
    // The chord's bottom side lies on the plate's edge.
    assert_eq!(lengths.len(), 4, "{got:?}");
    for ((i, l), (j, want)) in
        lengths
            .into_iter()
            .zip([(0, chord), (0, chord), (1, branch), (1, branch)])
    {
        assert_eq!(i, j);
        assert_near(l, want, 1e-9);
    }
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(o.plate.overhangs(&[], bad).is_err(), "{bad}");
    }
}

/// A short chord under a long plate: its side edge lies under the plate as far as the plate
/// goes, not to 1.5 times its own reach and width (300), where the pin stops.
#[test]
fn a_side_edge_runs_as_far_as_the_plate() {
    let arms = [arm(0.0, None, 100.0), arm(20.0, Some(0.0), 1500.0)];
    let o = outline(&arms, &STRAIGHT).unwrap();
    let got = o.plate.overhangs(&arms.map(|a| a.strip), 0.5).unwrap();
    let (sin, cos) = fmath::sin_cos(20f64.to_radians());
    // From the branch's lower side to the plate's edge from (100, -50) to the branch's corner.
    let from = (50.0 * cos + 50.0) / sin;
    let to = 100.0 + (1500.0 * cos - 100.0) * 100.0 / (1500.0 * sin + 50.0);
    assert!(from < 300.0 && to > 330.0, "{from} {to}");
    let top: Vec<_> = got.iter().filter(|o| o.strip == 0).collect();
    assert_eq!(top.len(), 1, "{got:?}");
    assert!(top[0].segment.start().distance(p(from, 50.0)) < 1e-9);
    assert!(top[0].segment.end().distance(p(to, 50.0)) < 1e-9);
}

fn runs(plate: &Plate, line: HoleLine, room: &HoleRoom<'_>) -> Result<Vec<[f64; 2]>, PlateError> {
    let s = strip(0.0, 0.0, 10.0, None);
    plate.hole_runs(&s, &line, room, &mut Budget::unlimited(), &Stop::new())
}

#[test]
fn hole_centres_keep_their_distance() {
    let line = HoleLine {
        across: 0.0,
        from: -100.0,
        step: 0.5,
        samples: 401,
    };
    let up = [strip(90.0, 0.0, 20.0, None)];
    let room = HoleRoom {
        edge: 10.0,
        clear: 10.0,
        others: &up,
    };
    let plate = square(100.0);
    assert_eq!(
        runs(&plate, line, &room).unwrap(),
        [[-90.0, -20.0], [20.0, 90.0]]
    );
    let none = HoleLine { samples: 0, ..line };
    assert!(runs(&plate, none, &room).unwrap().is_empty());
    assert!(plate.hole_fits(p(90.0, 0.0), &room).unwrap());
    assert!(!plate.hole_fits(p(90.1, 0.0), &room).unwrap());
    // The distance itself has no slack, and is one on the plate and off it.
    assert!(plate.hole_fits(p(90.0 + 5e-10, 0.0), &room).unwrap());
    assert!(plate.edge_distance(p(90.0 + 5e-10, 0.0)).unwrap() < 10.0);
    assert_eq!(plate.edge_distance(p(90.0, 0.0)), Some(10.0));
    assert_eq!(plate.edge_distance(p(110.0, 0.0)), Some(10.0));
    assert_eq!(plate.edge_distance(p(f64::NAN, 0.0)), None);
    // Outside, but far enough from the edge.
    assert!(!plate.hole_fits(p(150.0, 0.0), &room).unwrap());
    assert!(!plate.hole_fits(p(f64::NAN, 0.0), &room).unwrap());

    for bad in [f64::NAN, f64::INFINITY, -1.0] {
        let edge = HoleRoom { edge: bad, ..room };
        let clear = HoleRoom { clear: bad, ..room };
        for room in [edge, clear] {
            assert!(plate.hole_fits(p(50.0, 0.0), &room).is_err());
            // refused with no place to ask about, too
            assert!(runs(&plate, none, &room).is_err());
        }
        assert!(runs(&plate, HoleLine { step: bad, ..none }, &room).is_err());
    }
    for bad in [f64::NAN, f64::INFINITY] {
        assert!(runs(&plate, HoleLine { from: bad, ..none }, &room).is_err());
        let across = HoleLine {
            across: bad,
            ..none
        };
        assert!(runs(&plate, across, &room).is_err());
    }
    // More places than anyone waits for.
    let endless = HoleLine {
        samples: usize::MAX,
        ..line
    };
    let got = plate.hole_runs(
        &up[0],
        &endless,
        &room,
        &mut Budget::new(1000),
        &Stop::new(),
    );
    assert!(matches!(got, Err(PlateError::Exhausted(_))));
}

/// A centre just inside an arc is on the plate: the pin reads the arc as chords 1e-3 off it.
#[test]
fn a_centre_just_inside_an_arc_is_on_the_plate() {
    let plate = disc(260.0);
    let room = HoleRoom {
        edge: 0.0,
        clear: 0.0,
        others: &[],
    };
    for i in 0..360 {
        let u = dir(f64::from(i) + 0.37).as_vec();
        for (r, on) in [(260.0 - 1e-6, true), (260.0, true), (260.0 + 1e-6, false)] {
            let at = p(0.0, 0.0) + u * r;
            assert_eq!(plate.hole_fits(at, &room).unwrap(), on, "{i} {r}");
        }
    }
}

#[test]
fn the_plate_on_a_member() {
    // The T of reach 100 is 200 (100 - y) / 150 wide at height y.
    let arms = t(100.0);
    let o = outline(&arms, &STRAIGHT).unwrap();
    let on = |i: usize| area(&contact(&o.plate, &arms[i].strip));
    assert_near(on(0), 200.0 / 150.0 * 10_000.0, 1e-6);
    assert_near(on(1), 6250.0, 1e-6);
    // A chord across a disc.
    let r: f64 = 260.0;
    let want = 2.0 * (50.0 * (r * r - 2500.0).sqrt() + r * r * fmath::asin(50.0 / r));
    let chord = strip(0.0, 0.0, 100.0, None);
    assert_near(area(&contact(&disc(r), &chord)), want, 1e-6);
    // Off the plate, either way and past its end.
    for s in [
        strip(0.0, 500.0, 100.0, None),
        strip(0.0, -500.0, 100.0, None),
        strip(0.0, 0.0, 100.0, Some(300.0)),
        strip(0.0, 310.0, 100.0, None),
    ] {
        assert!(contact(&disc(r), &s).is_empty(), "{s:?}");
    }
    // The whole plate.
    let wide = strip(0.0, 0.0, 1e6, None);
    assert_near(area(&contact(&disc(r), &wide)), PI * r * r, 1e-6);
}

/// A member's side that only grazes an arc edge cuts nothing there: the part under the member is
/// the disc's cap above its other side, whole, and a member past the arc has none.
#[test]
fn a_member_s_side_that_grazes_an_arc_edge() {
    let plate = disc(100.0);
    let cap = 1e4 * fmath::acos(0.8) - 80.0 * 60.0;
    let under = contact(&plate, &strip(0.0, 90.0, 20.0, None));
    assert_eq!(under.len(), 1);
    assert_near(area(&under), cap, 1e-6);
    let past = contact(&plate, &strip(0.0, 110.0, 20.0, None));
    assert_near(area(&past), 0.0, 1e-6);
}

/// The part of a plate up to one line, SolidCraft's tests of `clip_half_plane`: a member's left
/// side is the line, square to `deg` at `at`, and its other side is far past the plate.
#[test]
fn a_plate_is_cut_at_a_line() {
    let up_to = |plate: &Plate, deg: f64, at: f64| {
        let parts = contact(plate, &strip(deg, at - 500.0, 1000.0, None));
        assert!(parts.len() <= 1, "{parts:?}");
        area(&parts)
    };
    let past = |plate: &Plate, deg: f64, at: f64| {
        contact(plate, &strip(deg, at + 500.0, 1000.0, None)).is_empty()
    };
    // A circle in one piece and in quarters. The line stands off it each way in turn, so that it
    // touches it where the piece starts, at its middle and between.
    let r: f64 = 260.0;
    let on = [(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)].map(|(x, y)| p(x, y));
    let quarters = (0..4)
        .map(|i| Segment::arc(p(0.0, 0.0), on[i], on[(i + 1) % 4], Sense::Forward))
        .collect();
    let quarters =
        Plate::new(Region::new(quarters, Vec::new(), Resolution::default()).unwrap()).unwrap();
    let whole = PI * r * r;
    // The cap past the line at 100: its chord subtends 2 acos(100 / r) at the centre.
    let turn = 2.0 * fmath::acos(100.0 / r);
    let cap = r * r / 2.0 * (turn - fmath::sin(turn));
    for plate in [&disc(r), &quarters] {
        for deg in [0.0, 90.0, 180.0, 270.0] {
            assert_near(up_to(plate, deg, 100.0), whole - cap, 1e-6);
            // A line that touches the circle keeps all of it on one side, nothing on the other.
            assert_near(up_to(plate, deg, r), whole, 1e-6);
            assert!(past(plate, deg, r), "{deg}");
        }
    }
    // A square from 0 to 10, cut across x: a member along -y has +x on its left.
    let ten = polygon(&[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)]);
    for (x, want) in [(4.0, 40.0), (5.0, 50.0), (10.0, 100.0), (20.0, 100.0)] {
        assert_near(up_to(&ten, 270.0, x), want, 1e-9);
    }
    // The other way round, from x = 4 on.
    assert_near(up_to(&ten, 90.0, -4.0), 60.0, 1e-9);
    // Short of the square, or with only its side on the line, nothing is left.
    for x in [-1.0, 0.0] {
        assert_near(up_to(&ten, 270.0, x), 0.0, 0.0);
    }
}

/// A member across the two legs of a U: two parts, where the pin joins them along the member's
/// side into one loop that is not simple.
#[test]
fn a_member_across_a_notch_has_two_parts() {
    let u = polygon(&[
        p(-60.0, -60.0),
        p(60.0, -60.0),
        p(60.0, 60.0),
        p(20.0, 60.0),
        p(20.0, 0.0),
        p(-20.0, 0.0),
        p(-20.0, 60.0),
        p(-60.0, 60.0),
    ]);
    let parts = contact(&u, &strip(0.0, 30.0, 20.0, None));
    assert_eq!(parts.len(), 2);
    for part in &parts {
        assert_near(part.area(), 40.0 * 20.0, 1e-6);
    }
    // A side along the notch's floor: whole under it, two parts over it.
    let under = contact(&u, &strip(0.0, -10.0, 20.0, None));
    assert_eq!(under.len(), 1);
    assert_near(under[0].area(), 120.0 * 20.0, 1e-6);
    assert_eq!(under[0].outer().segments().len(), 4);
    let over = contact(&u, &strip(0.0, 10.0, 20.0, None));
    assert_eq!(over.len(), 2);
    assert_near(area(&over), 2.0 * 40.0 * 20.0, 1e-6);
    // Along a leg, its sides on the leg's own.
    let leg = contact(&u, &strip(90.0, -40.0, 40.0, None));
    assert_eq!(leg.len(), 1);
    assert_near(area(&leg), 120.0 * 40.0, 1e-6);
}

#[test]
fn packers_go_round_the_nearer_members() {
    let arms = t(260.0);
    let plate = outline(&arms, &STRAIGHT).unwrap().plate;
    let [chord, branch] = arms.map(|a| a.strip);
    // The branch's stops at the chord's top.
    let y50 = -50.0 + 310.0 * 210.0 / 260.0;
    let got = packers(&plate, &branch, &[chord]);
    assert_eq!(got.len(), 1);
    assert_near(
        area(&got),
        100.0 * (y50 - 50.0) + 50.0 * (260.0 - y50),
        1e-6,
    );
    // The chord's goes round the branch: left of it, right of it and behind its start.
    let got = packers(&plate, &chord, &[branch]);
    let band = 52_000.0 - 2.0 * (260.0 / 310.0) * 5000.0;
    assert_eq!(got.len(), 3);
    assert_near(area(&got), band - 5000.0, 1e-6);
    assert_near(got[0].area(), got[1].area(), 1e-6);
    assert_near(got[2].area(), 5000.0, 1e-6);
    // Two chords crossing: the diamond is 2 (260 - |y|) wide.
    let cross = [arm(0.0, None, 260.0), arm(90.0, None, 260.0)];
    let plate = outline(&cross, &STRAIGHT).unwrap().plate;
    let [a, b] = cross.map(|a| a.strip);
    let got = packers(&plate, &a, &[b]);
    assert_eq!(got.len(), 2);
    let want = 4.0 * (260.0 * 50.0 - 0.5 * 2500.0) - 10_000.0;
    assert_near(area(&got), want, 1e-6);
    // None nearer: the whole band. Itself nearer: nothing.
    assert_near(area(&packers(&plate, &a, &[])), want + 10_000.0, 1e-6);
    assert!(packers(&plate, &a, &[a]).is_empty());
    // The work is bounded and can be stopped.
    let (mut little, stop) = (Budget::new(3), Stop::new());
    let got = plate.packers(&a, FAR, &[b], &mut little, &stop);
    assert!(matches!(got, Err(PlateError::Exhausted(_))));
    stop.set();
    let got = plate.packers(&a, FAR, &[b], &mut Budget::unlimited(), &stop);
    assert_eq!(got, Err(PlateError::Stopped));
    // With none nearer too: the plate's four sides are cut by the band's two and its two ends.
    let got = plate.packers(&a, FAR, &[], &mut Budget::unlimited(), &stop);
    assert_eq!(got, Err(PlateError::Stopped));
    let whole = |n| plate.packers(&a, FAR, &[], &mut Budget::new(n), &Stop::new());
    assert!(matches!(whole(15), Err(PlateError::Exhausted(_))));
    assert_eq!(whole(16).unwrap().len(), 1);
    // A strip off the plate takes nothing from it.
    let off = strip(0.0, 5000.0, 100.0, Some(4000.0));
    assert_near(area(&packers(&plate, &a, &[off])), want + 10_000.0, 1e-6);
}

/// A plate 600 by 200 with a notch from its top, x 100 to 200 and down to y = -60, over a chord of
/// width 100 along x, and a nearer member of width 40 across it. The chord's packer is two parts, one
/// either side of the nearer member; the notch cuts the right one in two, unless the chord ends
/// before the notch's far side.
#[test]
fn a_packer_in_two_parts_is_told_from_one_the_plates_notch_splits() {
    let corners = [
        (-300.0, -100.0),
        (300.0, -100.0),
        (300.0, 100.0),
        (200.0, 100.0),
        (200.0, -60.0),
        (100.0, -60.0),
        (100.0, 100.0),
        (-300.0, 100.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let next = corners.iter().cycle().skip(1);
    let outer = corners.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
    let region = Region::new(outer.collect(), Vec::new(), Resolution::DEFAULT).unwrap();
    let plate = Plate::new(region).unwrap();
    let chord = strip(0.0, 0.0, 100.0, None);
    let over = strip(90.0, 0.0, 40.0, None);
    let areas = |along: [f64; 2], nearer: &[Strip]| -> Vec<Vec<f64>> {
        plate
            .packers(
                &chord,
                along,
                nearer,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .iter()
            .map(|part| part.iter().map(Region::area).collect())
            .collect()
    };
    let same = |got: Vec<Vec<f64>>, want: &[&[f64]]| {
        assert_eq!(got.len(), want.len(), "{got:?}");
        for (got, want) in got.iter().zip(want) {
            let mut got = got.clone();
            got.sort_by(f64::total_cmp);
            assert_eq!(got.len(), want.len(), "{got:?}");
            got.iter()
                .zip(*want)
                .for_each(|(g, w)| assert_near(*g, *w, 1e-6));
        }
    };
    // Left of the nearer member, then right of it.
    same(areas(FAR, &[over]), &[&[28_000.0], &[8_000.0, 10_000.0]]);
    // The chord's body ends in the notch, or before it; on the left, 100 from the joint.
    same(areas([-100.0, 150.0], &[over]), &[&[8_000.0], &[8_000.0]]);
    same(areas([-100.0, 90.0], &[over]), &[&[8_000.0], &[7_000.0]]);
    // It ends past the notch: a sliver of a real part is a part still.
    same(
        areas([-100.0, 201.0], &[over]),
        &[&[8_000.0], &[100.0, 8_000.0]],
    );
    // With none nearer it is one part of two regions; off the plate, no part.
    same(areas(FAR, &[]), &[&[10_000.0, 40_000.0]]);
    same(areas([400.0, 500.0], &[over]), &[]);
    let nan = plate.packers(
        &chord,
        [0.0, f64::NAN],
        &[],
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(
            nan,
            Err(PlateError::Number {
                which: Number::To,
                ..
            })
        ),
        "{nan:?}"
    );
}
