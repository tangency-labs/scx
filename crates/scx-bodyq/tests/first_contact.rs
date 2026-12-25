// Written for solidcorex. Apache-2.0.
//! The first contact of two bodies along a motion, proved for the whole way (issue 524).
//!
//! The first tests are the issue's table, each row in four frames. Then seeded random pairs and
//! motions are compared with a dense sampling of proved gaps, small budgets with the promise that
//! they never call a way clear, and ways with their way back.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_bodyq::{
    BodyqError, BodyqRefusal, FirstContact, Passing, Travel, closest_to_point, contact,
    first_contact,
};
use scx_brep::{Brep, Document, Draft, EdgeId, Entity, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short, Surface};
use scx_testkit::bodies::made::{
    Region, Segment, Span, block, bowl, cone, countersink, cylinder, extrude, sphere, torus,
};

/// The aim of the table's rows, mm.
const AIM: f64 = 1e-6;

/// The work a row of the table may take at most.
const MOST: u64 = 20_000;

/// The world frame and three turned and moved ones.
fn frames() -> [Frame; 4] {
    let f = |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::from(o), z, x).unwrap();
    [
        Frame::WORLD,
        f([13.0, -7.0, 21.0], Vec3::X, Vec3::Y),
        f(
            [-40.0, 25.0, 8.0],
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        ),
        f(
            [250.0, 130.0, -90.0],
            Vec3::new(-0.3, 0.8, 0.45),
            Vec3::new(0.9, 0.2, 0.1),
        ),
    ]
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The point `x`, `y`, `z` of the frame.
fn at(f: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    f.to_world(Point3::new(x, y, z))
}

/// The direction `x`, `y`, `z` of the frame.
fn way(f: &Frame, x: f64, y: f64, z: f64) -> Vec3 {
    f.dir_to_world(Vec3::new(x, y, z))
}

/// The frame with the same axes and its origin at `x`, `y`, `z`.
fn off(f: &Frame, x: f64, y: f64, z: f64) -> Frame {
    Frame::new(at(f, x, y, z), f.z().as_vec(), f.x().as_vec()).unwrap()
}

/// The block between two corners given in the frame.
fn between(f: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    let base = off(f, lo[0], lo[1], lo[2]);
    block(&base, size, &Document::default()).unwrap().body
}

fn ball(f: &Frame, x: f64, y: f64, z: f64, r: f64) -> Brep {
    sphere(&off(f, x, y, z), mm(r), &Document::default())
        .unwrap()
        .body
}

/// The outline through `corners` drawn up from `f`'s plane by `high`, with a round hole of `hole`
/// at the origin.
fn drawn(f: &Frame, corners: &[[f64; 2]], hole: Option<f64>, high: f64) -> Brep {
    let doc = Document::default();
    let p = |i: usize| {
        let [x, y] = corners[i % corners.len()];
        Point2::new(x, y)
    };
    let outline = (0..corners.len())
        .map(|i| Segment::line(p(i), p(i + 1)))
        .collect();
    let holes = hole
        .map(|r| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)])
        .into_iter()
        .collect();
    let region = Region::new(outline, holes, doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(high));
    extrude(&region, f, span, &doc).unwrap().body
}

/// The answer and the work it took.
fn ask(a: &Brep, b: &Brep, way: &Travel, clearance: f64) -> FirstContact {
    ask_with(MOST, a, b, way, clearance)
}

/// The same with a budget of `most`.
fn ask_with(most: u64, a: &Brep, b: &Brep, way: &Travel, clearance: f64) -> FirstContact {
    let mut budget = Budget::new(most);
    let got = first_contact(
        a,
        b,
        way,
        mm(clearance),
        &[],
        mm(AIM),
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    println!("{} units: {got:?}", budget.used());
    got
}

/// Checks that the first place is `want`, on a way whose whole length is `long` in the same unit
/// and whose farthest point goes `path` mm for each of them.
fn meets_at(a: &Brep, b: &Brep, way: &Travel, clearance: f64, long: f64, path: f64, want: f64) {
    brackets(&ask(a, b, way, clearance), clearance, long, path, want);
}

/// That `got` brackets the way `want` of `long` to the aim, where the bodies move by up to `path`
/// for each unit of it, and names two points within the clearance.
fn brackets(got: &FirstContact, clearance: f64, long: f64, path: f64, want: f64) {
    let &FirstContact::At { from, to, nearest } = got else {
        panic!("{got:?}");
    };
    let slack = 1e-11 * (1.0 + 1.0 / long);
    assert!(
        from * long <= want + slack && want <= to * long + slack,
        "{want} not in {} to {}",
        from * long,
        to * long
    );
    assert!(
        (to - from) * long * path <= AIM * (1.0 + 1e-9),
        "{from} {to}"
    );
    assert_eq!(nearest.at, to);
    assert!(nearest.gap <= clearance.max(1e-9), "{nearest:?}");
    let d = nearest.points.a.point.distance(nearest.points.b.point);
    assert!(d <= nearest.gap, "{nearest:?}");
}

/// Rows 1 to 3: a block 3 before a stop, and with the stop 0.2 closer.
#[test]
fn a_block_meets_a_stop() {
    for f in frames() {
        let b = between(&f, [0.0, 0.0, 0.0], [4.0, 5.0, 6.0]);
        let shift = Travel::shift(way(&f, 1.0, 0.0, 0.0), mm(5.0)).unwrap();
        for (ahead, clearance, want) in [
            (3.0, 1.0, 2.0),
            (3.0, 0.0, 3.0),
            (2.8, 1.0, 1.8),
            (2.8, 0.0, 2.8),
        ] {
            let a = between(&f, [4.0 + ahead, -3.0, -2.0], [10.0, 8.0, 9.0]);
            meets_at(&a, &b, &shift, clearance, 5.0, 1.0, want);
        }
    }
}

/// Row 4: a cube of 2 and a wall 0.4 thick that starts 10.3 ahead of it, which steps of 5 jump.
#[test]
fn a_cube_does_not_jump_a_thin_wall() {
    for f in frames() {
        let b = between(&f, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let a = between(&f, [12.3, -5.0, -5.0], [12.7, 7.0, 7.0]);
        let shift = Travel::shift(way(&f, 1.0, 0.0, 0.0), mm(20.0)).unwrap();
        meets_at(&a, &b, &shift, 0.0, 20.0, 1.0, 10.3);
    }
}

/// Rows 5 and 6: a pin of radius 1 on an arm of 100 turned towards a wall 50 from the arm's axis.
#[test]
fn a_pin_on_an_arm_meets_a_wall() {
    for f in frames() {
        let (r, arm, wall) = (1.0, 100.0, 50.0);
        let b = cylinder(
            &off(&f, arm, 0.0, -3.0),
            mm(r),
            mm(6.0),
            &Document::default(),
        )
        .unwrap()
        .body;
        let a = between(&f, [-150.0, wall, -20.0], [150.0, wall + 10.0, 20.0]);
        let turn = Travel::turn(
            at(&f, 0.0, 0.0, 0.0),
            way(&f, 0.0, 0.0, 1.0),
            60.0_f64.to_radians(),
        )
        .unwrap();
        for (clearance, want) in [(0.0, 29.340_582), (0.5, 29.012_472)] {
            let exact = fmath::asin((wall - r - clearance) / arm).to_degrees();
            assert!((exact - want).abs() < 1e-6, "{exact}");
            meets_at(
                &a,
                &b,
                &turn,
                clearance,
                60.0,
                101.0_f64.to_radians(),
                exact,
            );
        }
    }
}

/// Ways of more than a turn. The arm meets the wall in its first turn however long the way is, and
/// whichever way round it goes. A ball that climbs as it goes round passes under a post and meets it
/// a turn later. And past a wall just out of its reach the arm goes round as often as it is asked.
#[test]
fn a_way_of_more_than_a_turn() {
    let about = |f: &Frame, by: f64| {
        let (o, z) = (at(f, 0.0, 0.0, 0.0), way(f, 0.0, 0.0, 1.0));
        Travel::turn(o, z, by.to_radians()).unwrap()
    };
    for f in frames() {
        let doc = Document::default();
        let pin = |x: f64, y: f64| {
            let made = cylinder(&off(&f, x, y, -3.0), mm(1.0), mm(6.0), &doc);
            made.unwrap().body
        };
        let wall = |y: f64| between(&f, [-150.0, y, -20.0], [150.0, y + 10.0, 20.0]);
        let first = fmath::asin(0.49).to_degrees();
        let path = 101.0_f64.to_radians();
        let near = wall(50.0);
        for long in [400.0, 1000.0] {
            meets_at(
                &near,
                &pin(100.0, 0.0),
                &about(&f, long),
                0.0,
                long,
                path,
                first,
            );
        }
        // from the lowest point of the circle the wall is as far one way round as the other
        let back = 90.0 + first;
        let from_below = pin(0.0, -100.0);
        meets_at(
            &near,
            &from_below,
            &about(&f, 700.0),
            0.0,
            700.0,
            path,
            back,
        );
        meets_at(
            &near,
            &from_below,
            &about(&f, -700.0),
            0.0,
            700.0,
            path,
            back,
        );

        // the ball on a radius of 10 climbs 6 each turn; its centre is 2 from the middle of the
        // post, whose side is 1 from that, when it touches it
        let post = between(&f, [-12.0, -1.0, 7.0], [-8.0, 1.0, 12.0]);
        let climbs = ball(&f, 10.0, 0.0, 0.0, 1.0);
        let turns = 2.5;
        let (o, z) = (at(&f, 0.0, 0.0, 0.0), way(&f, 0.0, 0.0, 1.0));
        let screw = Travel::screw(o, z, turns * TAU, mm(6.0 * turns)).unwrap();
        let want = 1.5 - fmath::asin(0.2) / TAU;
        let path = fmath::hypot(11.0 * TAU, 6.0);
        meets_at(&post, &climbs, &screw, 0.0, turns, path, want);

        // out of reach by 0.5
        for long in [360.0, 1000.0] {
            match ask(&wall(101.5), &pin(100.0, 0.0), &about(&f, long), 0.25) {
                FirstContact::Clear { gap, .. } => {
                    assert!(gap.lower() <= 0.5 + 1e-9 && 0.5 - 1e-9 <= gap.upper());
                    // the bracket is cut down for a few times the work of the proof
                    assert!(gap.width() <= 1e-3, "{gap:?}");
                }
                got => panic!("{got:?}"),
            }
        }
    }
}

/// A rod turned about a point of its own axis, and a small ball beside it that is 10 from that point.
/// Seen from the ball the axis stands still where the ball's foot on it is half way, and comes nearer
/// only as the foot runs on along it: with the foot at `phi` from the ball's own direction the axis is
/// `10 cos(phi)` away. Either body may be the one that moves.
#[test]
fn a_rod_that_turns_about_its_middle_meets_a_ball_beside_it() {
    let (rod, r, out) = (8.0, 0.05, 10.0);
    for f in frames() {
        let along = Frame::new(
            at(&f, -20.0, 0.0, 0.0),
            way(&f, 1.0, 0.0, 0.0),
            way(&f, 0.0, 1.0, 0.0),
        )
        .unwrap();
        let bar = cylinder(&along, mm(rod), mm(40.0), &Document::default())
            .unwrap()
            .body;
        let (o, z) = (at(&f, 0.0, 0.0, 0.0), way(&f, 0.0, 0.0, 1.0));
        for clearance in [0.0, 0.03] {
            let phi = fmath::acos((rod + r + clearance) / out).to_degrees();
            for (from, long) in [(34.0, 72.0), (30.0, 70.0), (10.0, 400.0)] {
                let (sin, cos) = fmath::sin_cos((90.0_f64 + from).to_radians());
                let small = ball(&f, out * cos, out * sin, 0.0, r);
                // (it starts `from` short of square to the ball's direction and turns past it)
                let want = from + phi;
                let turn = |by: f64| Travel::turn(o, z, f64::to_radians(by)).unwrap();
                let path = 10.0_f64.to_radians();
                meets_at(&small, &bar, &turn(long), clearance, long, path, want);
                meets_at(&bar, &small, &turn(-long), clearance, long, path, want);
            }
        }
    }
}

/// A small ball inside a countersunk hole, shifted across it at several heights and out of its middle
/// and off it. The wall is a cone whose face has the material outside, so its `v` runs against the
/// frame's axis. At the height `h` the wall is `r(h)` from the axis and leans by `a`: the ball of
/// radius `r` meets it where its middle is `r(h) - (r + clearance) / cos(a)` out.
///
/// A leaning wall takes some fifty times the work of a straight bore, hence the budget.
#[test]
fn a_ball_meets_the_wall_of_a_countersink() {
    let (low, top, high, r) = (1.0, 2.5, 3.0, 0.1);
    for f in frames() {
        let hole = countersink(
            &f,
            [mm(low), mm(top)],
            mm(high),
            mm(3.5),
            &Document::default(),
        )
        .unwrap()
        .body;
        let lean: f64 = (top - low) / high;
        let slant = fmath::hypot(1.0, lean);
        for h in [0.4, 1.7] {
            for clearance in [0.0, 0.05] {
                let out = low + lean * h - (r + clearance) * slant;
                for (cos, sin) in [(1.0, 0.0), (-0.6, 0.8)] {
                    // from 0.5 beside the axis, along a chord
                    let from = [-0.5 * sin, 0.5 * cos];
                    let want = (out * out - 0.25).sqrt();
                    let small = ball(&f, from[0], from[1], h, r);
                    let shift = Travel::shift(way(&f, cos, sin, 0.0), mm(4.0)).unwrap();
                    let back = Travel::shift(way(&f, -cos, -sin, 0.0), mm(4.0)).unwrap();
                    let got = ask_with(20 * MOST, &hole, &small, &shift, clearance);
                    brackets(&got, clearance, 4.0, 1.0, want);
                    let got = ask_with(20 * MOST, &small, &hole, &back, clearance);
                    brackets(&got, clearance, 4.0, 1.0, want);
                }
            }
        }
    }
}

/// A ball goes straight through a long rod, 0 to a millionth of a millimetre off the line on which
/// the middle of a span has it on the rod's axis but for rounding, 5000 along it. What is left
/// between the two then points anywhere, along the axis too.
#[test]
fn a_ball_through_a_long_rod_meets_it() {
    let (r, clearance) = (10.0, 0.01);
    for f in frames() {
        let rod = cylinder(&f, mm(r), mm(1e4), &Document::default())
            .unwrap()
            .body;
        for dx in [0.0, 1e-12, 1e-11, 1e-10, 1e-9, 1e-6] {
            for side in [1.0, -1.0] {
                let small = ball(&f, side * (20.0 + dx), 0.0, 5000.0, 1.0);
                let there = Travel::shift(way(&f, -side, 0.0, 0.0), mm(40.0)).unwrap();
                let back = Travel::shift(way(&f, side, 0.0, 0.0), mm(40.0)).unwrap();
                let want = 20.0 + dx - (r + 1.0 + clearance);
                meets_at(&rod, &small, &there, clearance, 40.0, 1.0, want);
                meets_at(&small, &rod, &back, clearance, 40.0, 1.0, want);
            }
        }
    }
}

/// Two blocks with less than rounding of the way between them: they never meet where they part, for
/// their faces would have met just before the start. Closing in they do.
#[test]
fn blocks_that_part_never_meet() {
    let f = Frame::WORLD;
    let still = between(&f, [-1.0; 3], [0.0, 1.0, 1.0]);
    for (gap, long, aim) in [
        (1e-12, 1e3, 1e-6),
        (1e-9, 1e3, 1e-6),
        (1e-7, 1e9, 0.01),
        (1e-6, 1e9, 0.01),
        (6e-6, 1e9, 0.01),
    ] {
        let block = between(&f, [gap, -0.5, -0.5], [1.0, 0.5, 0.5]);
        for (a, b, x) in [(&still, &block, 1.0), (&block, &still, -1.0)] {
            let goes = |x: f64| {
                let way = Travel::shift(Vec3::X * x, mm(long)).unwrap();
                let (mut budget, stop) = (Budget::new(MOST), Stop::new());
                first_contact(a, b, &way, mm(0.0), &[], mm(aim), &mut budget, &stop).unwrap()
            };
            match goes(x) {
                FirstContact::Clear { gap: least, .. } => assert!(least.lower() <= gap),
                FirstContact::Short { .. } => {}
                got => panic!("{gap} apart, parting by {long}: {got:?}"),
            }
            match goes(-x) {
                FirstContact::At { from, to, .. } => {
                    let s = gap / long;
                    assert!(from <= s * (1.0 + 1e-3) && s * (1.0 - 1e-3) <= to);
                }
                // (a gap that the way's rounding hides)
                FirstContact::Short { clear_to, .. } => {
                    assert!(gap < 1e-9 || long > 1e6);
                    assert!(clear_to * long <= gap);
                }
                got => panic!("{gap} apart, closing by {long}: {got:?}"),
            }
        }
    }
}

/// Rows 7 to 9: a ball of radius 1 along a wall.
#[test]
fn a_ball_along_a_wall() {
    for f in frames() {
        let a = between(&f, [-20.0, -10.0, -5.0], [120.0, 10.0, 0.0]);
        let shift = Travel::shift(way(&f, 1.0, 0.0, 0.0), mm(100.0)).unwrap();
        let b = ball(&f, 0.0, 0.0, 1.001, 1.0);
        let got = ask(&a, &b, &shift, 0.0);
        let FirstContact::Clear { gap, nearest } = got else {
            panic!("{got:?}");
        };
        assert!(gap.lower() <= 0.001 + 1e-12 && gap.upper() >= 0.001 - 1e-12);
        assert!(gap.width() <= AIM && nearest.is_some());
        let got = ask(&a, &b, &shift, 0.01);
        assert!(matches!(got, FirstContact::Already { .. }), "{got:?}");
        let b = ball(&f, 0.0, 0.0, 1.5, 1.0);
        let got = ask(&a, &b, &shift, 0.5);
        let FirstContact::Short { nearest, why, .. } = got else {
            panic!("{got:?}");
        };
        assert_eq!(why, Short::Precision);
        assert!((nearest.unwrap().gap - 0.5).abs() < 1e-9, "{got:?}");
    }
}

/// A way whose least gap is the clearance itself, half way: a ball on an arm that turns past a
/// wall, and one that is shifted past another ball. It is never called clear, whether the precision
/// ends or the budget, and the answer names the place.
#[test]
fn a_way_that_grazes_is_not_clear() {
    for f in frames() {
        for clearance in [0.0, 0.5] {
            let wall = between(&f, [-20.0, 11.0 + clearance, -5.0], [20.0, 15.0, 5.0]);
            let on_the_arm = ball(&f, 10.0, 0.0, 0.0, 1.0);
            let past = Travel::turn(at(&f, 0.0, 0.0, 0.0), way(&f, 0.0, 0.0, 1.0), PI).unwrap();
            let other = ball(&f, 5.0, 2.0 + clearance, 0.0, 1.0);
            let small = ball(&f, 0.0, 0.0, 0.0, 1.0);
            let by = Travel::shift(way(&f, 1.0, 0.0, 0.0), mm(10.0)).unwrap();
            for (a, b, way) in [(&wall, &on_the_arm, &past), (&other, &small, &by)] {
                let got = ask(a, b, way, clearance);
                let FirstContact::Short {
                    clear_to, nearest, ..
                } = got
                else {
                    panic!("{got:?}");
                };
                let n = nearest.unwrap();
                assert!(clear_to <= 0.5 && clear_to > 0.499, "{got:?}");
                assert!((n.at - 0.5).abs() < 1e-3, "{got:?}");
                assert!(n.gap >= clearance && n.gap < clearance + 1e-4, "{got:?}");
            }
        }
    }
}

/// Row 10: a pin of ⌀9.8 centred in a hole of ⌀10, shifted across.
#[test]
fn a_pin_shifts_across_its_hole() {
    for f in frames() {
        let c = 20.0;
        let a = drawn(&f, &[[-c, -c], [c, -c], [c, c], [-c, c]], Some(5.0), 10.0);
        let b = cylinder(
            &off(&f, 0.0, 0.0, -5.0),
            mm(4.9),
            mm(20.0),
            &Document::default(),
        )
        .unwrap()
        .body;
        for (x, y) in [(1.0, 0.0), (0.0, -1.0), (0.6, 0.8)] {
            let shift = Travel::shift(way(&f, x, y, 0.0), mm(0.2)).unwrap();
            meets_at(&a, &b, &shift, 0.0, 0.2, 1.0, 0.1);
        }
    }
}

/// Bodies that overlap at the start are `Already`, whichever way their boundaries cross: an edge
/// through a face, or two faces alone, as of a rod through a plate or a ring half sunk in one.
#[test]
fn bodies_that_cross_at_the_start_are_already() {
    let doc = Document::default();
    for f in frames() {
        let plate = between(&f, [-9.0, -8.0, 0.0], [7.0, 9.0, 1.0]);
        let rod = cylinder(&off(&f, 1.0, 0.5, -4.0), mm(1.5), mm(9.0), &doc)
            .unwrap()
            .body;
        let corner = between(&f, [6.0, 8.0, 0.3], [12.0, 12.0, 4.0]);
        let ring = torus(&off(&f, 0.0, 0.0, 0.4), mm(3.0), mm(1.0), &doc)
            .unwrap()
            .body;
        let away = Travel::shift(way(&f, 0.3, 0.2, 1.0), mm(5.0)).unwrap();
        for (a, b) in [
            (&plate, &rod),
            (&plate, &corner),
            (&plate, &ring),
            (&rod, &ring),
        ] {
            for (a, b) in [(a, b), (b, a)] {
                let got = ask(a, b, &away, 0.0);
                assert!(matches!(got, FirstContact::Already { .. }), "{got:?}");
            }
        }
    }
}

/// The case issue 526 shares among its parts: the pin tilts about the middle of its hole and meets
/// both rims at 1.134753°, from the middle on and from a lean of 0.5° on.
#[test]
fn a_pin_tilts_until_it_meets_the_rims() {
    // 5 cos θ - 5 sin θ = 4.9
    let exact = (fmath::acos(4.9 / (5.0 * 2.0_f64.sqrt())) - 0.25 * PI).to_degrees();
    assert!((exact - 1.134_753).abs() < 1e-6, "{exact}");
    for f in frames() {
        let c = 20.0;
        let a = drawn(&f, &[[-c, -c], [c, -c], [c, c], [-c, c]], Some(5.0), 10.0);
        for (lean, long) in [(0.0, 2.0), (0.5, 1.5)] {
            let turned = |deg: f64| {
                Travel::turn(
                    at(&f, 0.0, 0.0, 5.0),
                    way(&f, 0.0, 1.0, 0.0),
                    deg.to_radians(),
                )
                .unwrap()
            };
            let pin = cylinder(
                &off(&f, 0.0, 0.0, -5.0),
                mm(4.9),
                mm(20.0),
                &Document::default(),
            )
            .unwrap()
            .body;
            let b = moved(&pin, &turned(lean).at(1.0));
            let reach = 12.0_f64.to_radians();
            let got = ask_with(60_000, &a, &b, &turned(long), 0.0);
            brackets(&got, 0.0, long, reach, exact - lean);
        }
    }
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(Face::id).collect()
}

/// `b` moved by `m`.
fn moved(b: &Brep, m: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(m, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// A pin in a bore of its own size may slide along it once the two walls are left out, up to the
/// floor its end meets.
#[test]
fn faces_that_slide_are_left_out() {
    let doc = Document::default();
    let walls = |b: &Brep| -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(Face::id)
            .collect()
    };
    for f in frames() {
        // the bore is open below, a stop lies 4 under the pin's end
        let c = 20.0;
        let a = drawn(&f, &[[-c, -c], [c, -c], [c, c], [-c, c]], Some(5.0), 10.0);
        let b = cylinder(&off(&f, 0.0, 0.0, -5.0), mm(5.0), mm(20.0), &doc)
            .unwrap()
            .body;
        let down = Travel::shift(way(&f, 0.0, 0.0, -1.0), mm(1.0)).unwrap();
        let ask = |out: &[(FaceId, FaceId)]| {
            let mut budget = Budget::new(MOST);
            let stop = Stop::new();
            first_contact(&a, &b, &down, mm(0.0), out, mm(AIM), &mut budget, &stop).unwrap()
        };
        let got = ask(&[]);
        assert!(matches!(got, FirstContact::Short { .. }), "{got:?}");
        // (the wall of the bore meets the plate's top and bottom in the two rims)
        let out: Vec<_> = faces(&a)
            .into_iter()
            .flat_map(|x| walls(&b).into_iter().map(move |y| (x, y)))
            .collect();
        let got = ask(&out);
        let FirstContact::Clear { gap, .. } = got else {
            panic!("{got:?}");
        };
        // (the pin's upper end comes down to 4 above the plate; its lower end goes away)
        assert!(gap.lower() <= 4.0 && gap.upper() >= 4.0, "{gap:?}");
        assert!(gap.upper() - gap.lower() < 1e-4, "{gap:?}");
    }
}

/// What cannot be asked is refused by name.
#[test]
fn bad_requests_are_refused() {
    let f = Frame::WORLD;
    let a = between(&f, [0.0; 3], [1.0; 3]);
    let b = between(&f, [3.0; 3], [4.0; 3]);
    let refused = |r: Result<Travel, BodyqError>| match r {
        Err(BodyqError::Refused(r)) => r,
        other => panic!("{other:?}"),
    };
    let (o, x) = (Point3::ORIGIN, Vec3::X);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for got in [
            Travel::shift(x, mm(bad)),
            Travel::shift(Vec3::new(1.0, bad, 0.0), mm(1.0)),
            Travel::turn(o, x, bad),
            Travel::turn(Point3::new(bad, 0.0, 0.0), x, 1.0),
            Travel::turn(o, Vec3::new(0.0, 0.0, bad), 1.0),
            Travel::screw(o, x, 1.0, mm(bad)),
            Travel::turn(o, x, 1.0).unwrap().scaled(bad),
        ] {
            assert_eq!(refused(got), BodyqRefusal::NotFinite);
        }
    }
    assert_eq!(
        refused(Travel::shift(Vec3::ZERO, mm(1.0))),
        BodyqRefusal::NoDirection
    );
    assert_eq!(
        refused(Travel::turn(o, Vec3::ZERO, 1.0)),
        BodyqRefusal::NoDirection
    );
    for got in [
        Travel::turn(o, x, 1e300),
        Travel::turn(o, x, -7000.0),
        Travel::shift(x, mm(1e10)),
        Travel::turn(Point3::new(0.0, 1e12, 0.0), x, 1.0),
        Travel::turn(o, x, 1.0).unwrap().scaled(1e200),
    ] {
        assert_eq!(refused(got), BodyqRefusal::OutOfRange);
    }

    let on = Travel::shift(x, mm(1.0)).unwrap();
    let ask = |a: &Brep, b: &Brep, c: f64, out: &[(FaceId, FaceId)], aim: f64| {
        let mut budget = Budget::new(MOST);
        match first_contact(a, b, &on, mm(c), out, mm(aim), &mut budget, &Stop::new()) {
            Err(BodyqError::Refused(r)) => Some(r),
            Ok(_) => None,
            Err(e) => panic!("{e:?}"),
        }
    };
    for bad in [f64::NAN, f64::INFINITY, -1.0] {
        assert_eq!(ask(&a, &b, bad, &[], 1e-3), Some(BodyqRefusal::Tolerance));
        assert_eq!(ask(&a, &b, 0.0, &[], bad), Some(BodyqRefusal::Tolerance));
    }
    assert_eq!(ask(&a, &b, 0.0, &[], 0.0), Some(BodyqRefusal::Tolerance));
    let (fa, fb) = (faces(&a)[0], faces(&b)[0]);
    let foreign = drawn(
        &f,
        &[[0.0, 0.0], [9.0, 0.0], [9.0, 9.0], [5.0, 12.0], [0.0, 9.0]],
        None,
        1.0,
    );
    let far = *faces(&foreign).last().unwrap();
    let entity = Entity::Face(far);
    for out in [(far, fb), (fa, far)] {
        assert_eq!(
            ask(&a, &b, 0.0, &[out], 1e-3),
            Some(BodyqRefusal::NoEntity { entity })
        );
    }
    assert_eq!(ask(&a, &b, 0.0, &[(fa, fb)], 1e-3), None);
    let doc = Document::default();
    let empty = Draft::new().finish(&doc).unwrap().0;
    assert_eq!(
        ask(&a, &empty, 0.0, &[], 1e-3),
        Some(BodyqRefusal::EmptyBody)
    );
    assert_eq!(
        ask(&empty, &b, 0.0, &[], 1e-3),
        Some(BodyqRefusal::EmptyBody)
    );
}

/// A small generator with a fixed seed (splitmix64).
struct Dice(u64);

impl Dice {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    fn way(&mut self) -> Vec3 {
        loop {
            let v = Vec3::new(
                self.within(-1.0, 1.0),
                self.within(-1.0, 1.0),
                self.within(-1.0, 1.0),
            );
            if (0.1..1.0).contains(&v.length()) {
                return v / v.length();
            }
        }
    }

    fn frame(&mut self, o: Point3) -> Frame {
        loop {
            if let Some(f) = Frame::new(o, self.way(), self.way()) {
                return f;
            }
        }
    }
}

/// How many kinds [`some_body`] has.
const KINDS: usize = 9;

/// One of the kinds of body the random tests take, `f` its frame.
fn some_body(kind: usize, f: &Frame) -> Brep {
    let doc = Document::default();
    match kind % KINDS {
        0 => block(f, [mm(3.0), mm(4.0), mm(5.0)], &doc).unwrap().body,
        1 => cylinder(f, mm(1.5), mm(6.0), &doc).unwrap().body,
        2 => sphere(f, mm(2.0), &doc).unwrap().body,
        3 => cone(f, [mm(2.0), mm(0.0)], mm(4.0), &doc).unwrap().body,
        4 => torus(f, mm(3.0), mm(1.0), &doc).unwrap().body,
        5 => {
            countersink(f, [mm(1.0), mm(2.5)], mm(3.0), mm(3.5), &doc)
                .unwrap()
                .body
        }
        6 => bowl(f, mm(3.0), mm(3.5), &doc).unwrap().body,
        // a thin plate with a hole
        7 => drawn(
            f,
            &[[-3.0, -3.0], [3.0, -3.0], [3.0, 3.0], [-3.0, 3.0]],
            Some(2.0),
            0.3,
        ),
        // an angle, concave along one edge
        _ => drawn(
            f,
            &[
                [0.0, 0.0],
                [4.0, 0.0],
                [4.0, 1.0],
                [1.0, 1.0],
                [1.0, 4.0],
                [0.0, 4.0],
            ],
            None,
            3.0,
        ),
    }
}

/// A shift, a turn or a screw that takes something at `p` past the origin.
fn some_travel(dice: &mut Dice, p: Point3) -> Travel {
    let beside = Point3::ORIGIN + dice.way() * dice.within(0.0, 3.0);
    let kind = dice.within(0.0, 3.0);
    if kind < 1.0 {
        return Travel::shift(beside - p, mm(dice.within(8.0, 24.0))).unwrap();
    }
    // about an axis as far from `p` as from where it is to go
    let half = p + (beside - p) * 0.5;
    let axis = (beside - p).cross(dice.way());
    let about = half + axis.cross(beside - p) * (dice.within(-1.0, 1.0) / (p - beside).length());
    let sense = if dice.unit() < 0.5 { 1.0 } else { -1.0 };
    let angle = sense * dice.within(1.0, 5.0);
    if kind < 2.0 {
        Travel::turn(about, axis, angle).unwrap()
    } else {
        Travel::screw(about, axis, angle, mm(dice.within(-6.0, 6.0))).unwrap()
    }
}

/// A pair, its way and the clearance asked for.
struct Case {
    name: String,
    a: Brep,
    b: Brep,
    way: Travel,
    clearance: f64,
}

fn some_case(seed: u64, case: usize) -> Case {
    let mut dice = Dice(seed + case as u64);
    let (ka, kb) = (case % KINDS, case / KINDS % KINDS);
    let o = Point3::ORIGIN + dice.way() * dice.within(7.0, 12.0);
    let (a, b) = (some_body(ka, &Frame::WORLD), some_body(kb, &dice.frame(o)));
    let way = some_travel(&mut dice, o);
    let clearance = [0.0, 0.0, 0.05, 0.5][case / 7 % 4];
    Case {
        name: format!("{seed} {case} ({ka}, {kb}) {clearance}"),
        a,
        b,
        way,
        clearance,
    }
}

/// How near the two bodies are at the place `s`: 0 where they overlap.
fn gap_at(c: &Case, s: f64, aim: Aim) -> [f64; 2] {
    let b = moved(&c.b, &c.way.at(s));
    let mut budget = Budget::new(100_000);
    let got = contact(&c.a, &b, aim, &mut budget, &Stop::new());
    match got {
        Ok(k) if k.interiors == scx_bodyq::Interiors::Overlap => [0.0, 0.0],
        Ok(k) => [k.closest.gap.lower(), k.closest.gap.upper()],
        Err(scx_bodyq::ContactError::Short { reached, .. }) => {
            [reached.gap.lower(), reached.gap.upper()]
        }
        Err(e) => panic!("{}: {e}", c.name),
    }
}

/// The aim of the random ways, mm.
const COARSE: f64 = 1e-4;

/// What the answers to a series of random ways add up to.
#[derive(Default, Debug)]
struct Tally {
    clear: usize,
    met: usize,
    already: usize,
    short: Vec<String>,
    wrong: Vec<String>,
    most: u64,
    sum: u64,
}

impl Tally {
    /// Asks about the way of `c` and samples it.
    fn compare(&mut self, c: &Case, samples: usize) {
        let mut budget = Budget::new(200_000);
        let stop = Stop::new();
        let (l, aim) = (mm(c.clearance), mm(COARSE));
        let got = first_contact(&c.a, &c.b, &c.way, l, &[], aim, &mut budget, &stop);
        let got = got.unwrap_or_else(|e| panic!("{}: {e}", c.name));
        self.most = self.most.max(budget.used());
        self.sum += budget.used();
        let mut wrong = Vec::new();
        // the way before `to` is clear
        let mut sampled = |to: f64, least: f64| {
            for k in 0..=samples {
                let s = to * k as f64 / samples as f64;
                let [_, hi] = gap_at(c, s, Aim::Against(least));
                // (boundaries that cross are rounding apart, which a bound of 0 does not tell)
                if hi < least - 1e-9 || (hi <= CROSSED && (least > CROSSED || s < to)) {
                    wrong.push(format!("{}: {hi} at {s}: {got:?}", c.name));
                    break;
                }
            }
        };
        match &got {
            FirstContact::Clear { gap, nearest } => {
                self.clear += 1;
                sampled(1.0, gap.lower());
                let n = nearest.as_ref().unwrap();
                let [lo, _] = gap_at(c, n.at, Aim::Width(1e-5));
                if lo > gap.upper() + 1e-9 || gap.lower() <= c.clearance {
                    wrong.push(format!("{}: {lo}: {got:?}", c.name));
                }
            }
            FirstContact::At { from, to, nearest } => {
                self.met += 1;
                sampled(*from, c.clearance);
                for s in [*to, 0.5 * (from + to)] {
                    let [lo, _] = gap_at(c, s, Aim::Against(c.clearance + COARSE));
                    if lo > c.clearance + COARSE + 1e-9 {
                        wrong.push(format!("{}: {lo} at {s}: {got:?}", c.name));
                    }
                }
                self.check_points(c, nearest);
            }
            FirstContact::Already { .. } => {
                self.already += 1;
                let [lo, _] = gap_at(c, 0.0, Aim::Against(c.clearance));
                if lo > c.clearance {
                    wrong.push(format!("{}: {lo} at the start", c.name));
                }
            }
            FirstContact::Short { clear_to, .. } => {
                sampled(*clear_to, c.clearance);
                self.short
                    .push(format!("{}: {got:?} after {}", c.name, budget.used()));
            }
        }
        self.wrong.append(&mut wrong);
    }

    /// The two points lie on the faces, edges and vertices named.
    fn check_points(&mut self, c: &Case, n: &Passing) {
        let back = c.way.at(n.at).inverse().unwrap();
        for (body, on, p) in [
            (&c.a, n.points.a.entity, n.points.a.point),
            (&c.b, n.points.b.entity, back.apply(n.points.b.point)),
        ] {
            let foot = |faces: &[FaceId], edges: &[EdgeId]| {
                let mut budget = Budget::new(100_000);
                let near = closest_to_point(body, faces, edges, p, &mut budget, &Stop::new());
                near.unwrap().unwrap().point
            };
            let q = match on {
                Entity::Face(f) => foot(&[f], &[]),
                Entity::Edge(e) => foot(&[], &[e]),
                Entity::Vertex(v) => body.vertex(v).unwrap().point(),
                other => panic!("{other:?}"),
            };
            if q.distance(p) > 1e-6 {
                self.wrong
                    .push(format!("{}: {p:?} is not on {on:?}", c.name));
            }
        }
    }

    fn check(&self, clear: usize, met: usize, short: usize) {
        println!(
            "{} clear, {} met, {} already, {} short, {} units at most, {} in all",
            self.clear,
            self.met,
            self.already,
            self.short.len(),
            self.most,
            self.sum
        );
        assert!(self.wrong.is_empty(), "{}", self.wrong.join("\n"));
        assert!(
            self.clear >= clear && self.met >= met && self.short.len() <= short,
            "{self:?}"
        );
    }
}

/// The gap `contact` gives two boundaries that cross, mm, at most.
const CROSSED: f64 = 1e-11;

/// Of the random cases every fourth is asked, to keep the tests short: with 1 all are, which takes
/// about a minute more. (Prime to the number of kinds, so every kind is asked.)
const EVERY: usize = 4;

/// Dense samples of random ways never find the bodies within the clearance before the bracket, and
/// always find them nearer than the clearance and the aim inside it.
#[test]
fn no_sample_of_a_random_way_is_nearer() {
    let mut tally = Tally::default();
    for case in (0..KINDS * KINDS).step_by(EVERY) {
        tally.compare(&some_case(524, case), 16);
    }
    tally.check(2, 8, 0);
}

/// A budget too small proves a part of the way or none, and never calls it clear: neither a way
/// that is nor one that meets something. A larger one proves no less.
#[test]
fn a_small_budget_never_calls_a_way_clear() {
    let mut parts = 0;
    for case in [3, 22, 40, 67] {
        let c = some_case(1524, case);
        let ask = |most: u64| {
            let mut budget = Budget::new(most);
            let (l, aim) = (mm(c.clearance), mm(COARSE));
            let got = first_contact(&c.a, &c.b, &c.way, l, &[], aim, &mut budget, &Stop::new());
            (got.unwrap(), budget.used())
        };
        let (whole, units) = ask(200_000);
        let end = match whole {
            FirstContact::Clear { .. } => 1.0,
            FirstContact::At { to, .. } => to,
            _ => continue,
        };
        let mut before = 0.0;
        for k in 0..16 {
            let most = units * k / 16;
            match ask(most).0 {
                FirstContact::Short { clear_to, why, .. } => {
                    assert!(matches!(why, Short::Exhausted(_)), "{}: {why:?}", c.name);
                    assert!(
                        before <= clear_to && clear_to <= end,
                        "{}: {clear_to}",
                        c.name
                    );
                    before = clear_to;
                    parts += usize::from(clear_to > 0.0 && clear_to < end);
                }
                // (what is over may be the narrowing of the least gap alone)
                FirstContact::Clear { gap, .. } => {
                    assert!(matches!(whole, FirstContact::Clear { .. }), "{}", c.name);
                    assert!(gap.lower() > c.clearance, "{}", c.name);
                    break;
                }
                other => panic!("{} with {most} of {units}: {other:?}", c.name),
            }
        }
        // a stopped search says so
        let stop = Stop::new();
        stop.set();
        let (l, aim) = (mm(c.clearance), mm(COARSE));
        let mut budget = Budget::new(200_000);
        let got = first_contact(&c.a, &c.b, &c.way, l, &[], aim, &mut budget, &stop).unwrap();
        assert!(
            matches!(got, FirstContact::Short { clear_to, why: Short::Stopped, .. } if clear_to == 0.0),
            "{got:?}"
        );
    }
    assert!(parts > 5, "{parts}");
}

/// The way back from just before the contact is clear.
#[test]
fn the_way_back_is_clear() {
    let mut met = 0;
    for case in (0..KINDS * KINDS).step_by(EVERY) {
        let c = some_case(2524, case);
        let ask = |b: &Brep, way: &Travel, clearance: f64| {
            let mut budget = Budget::new(200_000);
            let (l, aim) = (mm(clearance), mm(COARSE));
            first_contact(&c.a, b, way, l, &[], aim, &mut budget, &Stop::new()).unwrap()
        };
        let FirstContact::At { from, .. } = ask(&c.b, &c.way, c.clearance) else {
            continue;
        };
        // (a hair before the bracket, as there the gap is the clearance to rounding)
        let s = from - 1e-4;
        if s <= 0.0 {
            continue;
        }
        met += 1;
        let there = moved(&c.b, &c.way.at(s));
        let got = ask(&there, &c.way.scaled(-s).unwrap(), c.clearance);
        assert!(
            matches!(got, FirstContact::Clear { .. }),
            "{}: {got:?}",
            c.name
        );
        // and forth again it meets the same place
        let rest = c.way.scaled(1.0 - s).unwrap();
        let FirstContact::At { from: f, to: t, .. } = ask(&there, &rest, c.clearance) else {
            panic!("{}", c.name);
        };
        let on = |x: f64| s + x * (1.0 - s);
        assert!(
            on(f) <= from + 1e-4 && from <= on(t) + 1e-4,
            "{}: {f} {t} {from}",
            c.name
        );
    }
    assert!(met > 5, "{met}");
}
