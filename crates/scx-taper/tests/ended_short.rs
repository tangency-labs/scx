// Written for solidcorex. Apache-2.0.
//! A tapered extrusion whose walls meet under the span's end says so (row `PF7500`, Brett's
//! D128): once for the end asked for where no cap reaches it, and once for each arm or opening
//! that ends while the rest goes on. Where they meet just at the end, that is used up instead (issue #1241).
//! Every height is half a width over the taper's tangent.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Ended, Mm, Outcome, PlainCx, Scratch, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Class, Scope, check};
use scx_make::Made;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper, TaperFaces, extrude, extrude_footed};

fn doc() -> Document {
    Document::default()
}

fn poly(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

fn frame() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn taper(outer: &[[f64; 2]], holes: &[&[[f64; 2]]], span: [f64; 2], deg: f64) -> Made<TaperFaces> {
    let holes = holes.iter().map(|h| poly(h)).collect();
    tapered(poly(outer), holes, span, deg)
}

fn tapered(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    span: [f64; 2],
    deg: f64,
) -> Made<TaperFaces> {
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    extrude(
        &region,
        &frame(),
        Span::new(Length::from_mm(span[0]), Length::from_mm(span[1])),
        Taper::new(deg.to_radians(), Corner::Extend),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

/// What `made` says of its ends: the place, the height reached, the height asked, what ends.
/// Each warning names a live vertex at the height it says.
fn said(made: &impl Outcome) -> Vec<([f64; 3], f64, f64, Ended)> {
    let body: &Brep = made.body();
    made.warnings()
        .iter()
        .map(|w| {
            let WarningKind::EndedShort {
                at,
                reached,
                asked,
                lost,
                what,
            } = w.kind
            else {
                panic!("{w:?}")
            };
            assert_eq!(lost, None);
            let Entity::Vertex(v) = w.entity else {
                panic!("{w:?}")
            };
            let at = at.map(Mm::mm);
            // where the walls meet, which is the place itself or level with it on its ridge
            let p = body.vertex(v).unwrap().point();
            assert!((p.z - at[2]).abs() < 1e-9);
            assert!(
                body.edges().any(|e| {
                    let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                    (a.z - at[2]).abs() < 1e-9 && (b.z - at[2]).abs() < 1e-9 && (a == p || b == p)
                }) || p.distance(Point3::new(at[0], at[1], at[2])) < 1e-9,
                "{p:?} is not on the place {at:?}"
            );
            (at, reached.unwrap().mm(), asked.mm(), what)
        })
        .collect()
}

fn one(got: &[([f64; 3], f64, f64, Ended)], at: [f64; 3], reached: f64, asked: f64, what: Ended) {
    let [(p, r, a, w)] = got else {
        panic!("one end: {got:?}")
    };
    for (x, y) in p.iter().zip(at) {
        assert!((x - y).abs() < 1e-9, "{p:?} != {at:?}");
    }
    assert!(
        (r - reached).abs() < 1e-9 && (a - asked).abs() < 1e-9,
        "{got:?}"
    );
    assert_eq!(*w, what);
}

const SQUARE: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];

fn tan20() -> f64 {
    fmath::tan(20f64.to_radians())
}

#[test]
fn a_part_that_closes_says_how_far_it_got() {
    let h = 5.0 / tan20();
    let made = taper(&SQUARE, &[], [0.0, 50.0], 20.0);
    one(&said(&made), [5.0, 5.0, h], h, 50.0, Ended::Part);
    let strip = [[0.0, 0.0], [30.0, 0.0], [30.0, 10.0], [0.0, 10.0]];
    let made = taper(&strip, &[], [0.0, 50.0], 20.0);
    one(&said(&made), [15.0, 5.0, h], h, 50.0, Ended::Part);
    // down from 3: heights run from the span's start, places are where they are
    let made = taper(&SQUARE, &[], [3.0, -47.0], 20.0);
    one(&said(&made), [5.0, 5.0, 3.0 - h], h, 50.0, Ended::Part);
}

#[test]
fn a_part_that_reaches_its_end_says_nothing() {
    let h = 5.0 / tan20();
    // a flat top; its point exactly at the end is said otherwise, below
    for end in [10.0, h - 0.01] {
        assert_eq!(said(&taper(&SQUARE, &[], [0.0, end], 20.0)), []);
    }
    assert_eq!(said(&taper(&SQUARE, &[], [0.0, h + 0.01], 20.0)).len(), 1);
}

/// Holds what `made` says to one end used up at `at`, `asked` from the span's start, and a vertex there.
fn used_up(made: &impl Outcome, at: [f64; 3], asked: f64) {
    let [w] = made.warnings()[..] else {
        panic!("{:?}", made.warnings())
    };
    let WarningKind::FaceUsedUp {
        at: p,
        after: Some(after),
        clear: Some(clear),
        others: 0,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    for (x, y) in p.iter().zip(at) {
        assert!((x.mm() - y).abs() < 1e-9, "{p:?} != {at:?}");
    }
    assert!(
        (after.mm() - asked).abs() < 1e-9 && clear.mm() < 1e-9,
        "{w:?}"
    );
    let body: &Brep = made.body();
    let Entity::Vertex(v) = w.entity else {
        panic!("{w:?}")
    };
    assert!((body.vertex(v).unwrap().point().z - at[2]).abs() < 1e-9);
}

/// Walls that meet just at the span's end leave it no face, and that is said once, with the place, the height and
/// the vertex there: in a point, along a ridge, down from 3, and over a foot, whose height counts too. An arm that
/// closes there beside a part that keeps its end says nothing.
#[test]
fn walls_that_meet_at_the_end_use_it_up() {
    let h = 5.0 / tan20();
    let strip = [[0.0, 0.0], [30.0, 0.0], [30.0, 10.0], [0.0, 10.0]];
    let region = Region::new(poly(&SQUARE), vec![], doc().resolution()).unwrap();
    // the slope over the foot runs 10 at half its width over 10: its walls meet at the end
    let footed = extrude_footed(
        &region,
        &frame(),
        Span::new(Length::ZERO, Length::from_mm(20.0)),
        Taper::new(fmath::atan(0.25), Corner::Extend),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    );
    used_up(&footed.unwrap(), [5.0, 5.0, 20.0], 20.0);
    used_up(&taper(&SQUARE, &[], [0.0, h], 20.0), [5.0, 5.0, h], h);
    used_up(&taper(&strip, &[], [0.0, h], 20.0), [15.0, 5.0, h], h);
    let down = taper(&SQUARE, &[], [3.0, 3.0 - h], 20.0);
    used_up(&down, [5.0, 5.0, 3.0 - h], h);
    let made = taper(&WITH_ARM, &[], [0.0, 3.0 / tan20()], 20.0);
    assert_eq!((made.faces.ends.len(), made.warnings().len()), (1, 0));
}

/// A frame 20 square round a hole 12 square, its walls 4 wide: outside and inside they meet all round at
/// 2 / tan 20, over the square 16 across, and no end is left. Asked just there that is used up, once; asked further
/// the frame ends short, once; under it the frame keeps its end. Its volume is the mean way round, 64, times the
/// wall's section.
#[test]
fn a_frame_whose_walls_meet_all_round_at_the_end_says_so_once() {
    let (outer, hole) = (
        [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]],
        [[4.0, 4.0], [16.0, 4.0], [16.0, 16.0], [4.0, 16.0]],
    );
    let h = 2.0 / tan20();
    for (end, ends) in [(h, 0), (h + 3.0, 0), (h - 0.01, 1)] {
        let made = taper(&outer, &[&hole], [0.0, end], 20.0);
        assert_eq!(made.faces.ends.len(), ends, "{end}");
        let said = made.warnings();
        assert_eq!(said.len(), 1 - ends, "{end}: {said:?}");
        for w in said.iter() {
            let (at, reached) = match w.kind {
                WarningKind::FaceUsedUp { at, after, .. } if end == h => (at, after),
                WarningKind::EndedShort { at, reached, .. } if end > h => (at, reached),
                _ => panic!("{end}: {w:?}"),
            };
            assert!((reached.unwrap().mm() - h).abs() < 1e-9, "{w:?}");
            let [x, y, z] = at.map(Mm::mm);
            let off = (x - 10.0).abs().max((y - 10.0).abs());
            assert!((off - 8.0).abs() < 1e-9 && (z - h).abs() < 1e-9, "{w:?}");
            assert!(matches!(w.entity, Entity::Vertex(_)), "{w:?}");
        }
        let v = volume(
            &made.body,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        // the wall is 4 wide at the foot and narrows to nothing at h
        let up = end.min(h);
        let want = 64.0 * (4.0 * up - 2.0 * up * up / h);
        assert!((v.unwrap().value - want).abs() < 1e-8, "{end}");
    }
}

/// Walls that end the resolution, 0.00001, under where they meet keep the cap they leave, twice that times the
/// tangent wide: as much as the resolution stays (ruling D190). At 20 degrees that cap is 0.0000073 wide and
/// goes, as a shorter one does at any angle.
#[test]
fn a_cap_the_resolution_under_the_meeting_stays() {
    let strip = [[0.0, 0.0], [30.0, 0.0], [30.0, 10.0], [0.0, 10.0]];
    for (floor, whole) in [(&SQUARE, 500.0 / 3.0), (&strip, 2000.0 / 3.0)] {
        for (deg, gap, caps) in [
            (45.0, 0.000_01, 1),
            (30.0, 0.000_01, 1),
            (20.0, 0.000_01, 0),
            (45.0, 0.000_009, 0),
            (30.0, 0.000_001, 0),
        ] {
            let t = fmath::tan(f64::to_radians(deg));
            let made = taper(floor, &[], [0.0, 5.0 / t - gap], deg);
            let what = format!("{floor:?} {deg} {gap}");
            assert_eq!(made.faces.ends.len(), caps, "{what}");
            let used = |w: &Warning| matches!(w.kind, WarningKind::FaceUsedUp { .. });
            assert_eq!(made.warnings().len(), 1 - caps, "{what}");
            assert!(made.warnings().iter().all(used), "{what}");
            let doc = doc();
            let check = check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(
                check.is_clean() && check.class == Class::Solid,
                "{what}: {check:?}"
            );
            let v = volume(
                &made.body,
                RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let v = v.unwrap().value;
            assert!((v - whole / t).abs() < 1e-8, "{what}: {v}");
        }
    }
}

const WITH_ARM: [[f64; 2]; 8] = [
    [0.0, 0.0],
    [30.0, 0.0],
    [30.0, 8.0],
    [44.0, 8.0],
    [44.0, 14.0],
    [30.0, 14.0],
    [30.0, 30.0],
    [0.0, 30.0],
];

/// A 30 x 30 square with an arm 14 long and 6 wide, 20 high: the arm's sides meet at
/// 3 / tan 20, over the line from its end moved in by 3 to the square's side moved in by 3.
#[test]
fn an_arm_that_ends_while_the_rest_goes_on() {
    let made = taper(&WITH_ARM, &[], [0.0, 20.0], 20.0);
    let h = 3.0 / tan20();
    assert_eq!(made.faces.ends.len(), 1);
    one(&said(&made), [34.0, 11.0, h], h, 20.0, Ended::Arm);
}

/// A 4 x 4 hole through a square drafted outward closes at 2 / tan 20 and is blind.
#[test]
fn a_hole_that_closes_is_an_opening() {
    let outer = [[0.0, 0.0], [30.0, 0.0], [30.0, 30.0], [0.0, 30.0]];
    let hole = [[13.0, 13.0], [17.0, 13.0], [17.0, 17.0], [13.0, 17.0]];
    let made = taper(&outer, &[&hole], [0.0, 20.0], -20.0);
    let h = 2.0 / tan20();
    one(&said(&made), [15.0, 15.0, h], h, 20.0, Ended::Opening);
}

/// Two 20 x 20 squares joined by a neck 4 wide. The neck closes at 2 / tan 20 and the end
/// splits in two caps: nothing ends at 10. Asked 50, both squares close at 10 / tan 20, and
/// the one end asked for is missed once.
#[test]
fn a_neck_that_splits_the_end_is_no_end() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 8.0],
        [30.0, 8.0],
        [30.0, 0.0],
        [50.0, 0.0],
        [50.0, 20.0],
        [30.0, 20.0],
        [30.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 10.0], 20.0);
    assert_eq!(made.faces.ends.len(), 2);
    assert_eq!(said(&made), []);
    let made = taper(&pts, &[], [0.0, 50.0], 20.0);
    let got = said(&made);
    let h = 10.0 / tan20();
    assert!(
        matches!(got[..], [(_, r, _, Ended::Part)] if (r - h).abs() < 1e-9),
        "{got:?}"
    );
}

/// A corner cut 1 x 1 off a square: its wall ends at a point where its neighbours meet, and
/// the cap still stands at the end asked for.
#[test]
fn a_wall_that_runs_out_is_no_end() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 19.0],
        [19.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 20.0], 20.0);
    assert_eq!(made.faces.ends.len(), 1);
    assert_eq!(said(&made), []);
}

/// A foot 10 high under the 10 x 10 square asked 50: the slope runs 40 at the tangent
/// 50 tan 20 / 40, so its point is 200 / (50 tan 20) over the knee.
#[test]
fn a_footed_taper_counts_from_its_start() {
    let region = Region::new(poly(&SQUARE), vec![], doc().resolution()).unwrap();
    let made = extrude_footed(
        &region,
        &frame(),
        Span::new(Length::ZERO, Length::from_mm(50.0)),
        Taper::new(20f64.to_radians(), Corner::Extend),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let h = 10.0 + 200.0 / (50.0 * tan20());
    one(&said(&made), [5.0, 5.0, h], h, 50.0, Ended::Part);
}

/// Two 20 x 20 pads joined by a neck 4 wide that turns a corner at (40, 10). It closes at
/// 2 / tan 20 along (18, 10) (40, 10) (40, 32): each end stands on a pad, the corner on
/// neither, and the end splits in two caps.
#[test]
fn a_bent_neck_is_no_end() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 8.0],
        [42.0, 8.0],
        [42.0, 30.0],
        [50.0, 30.0],
        [50.0, 50.0],
        [30.0, 50.0],
        [30.0, 30.0],
        [38.0, 30.0],
        [38.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 10.0], 20.0);
    assert_eq!(made.faces.ends.len(), 2);
    assert_eq!(said(&made), []);
}

/// The straight neck of `a_neck_that_splits_the_end_is_no_end` with a joint along each side,
/// at x = 24 and at x = 26: where a side is cut is no end of the neck.
#[test]
fn a_straight_neck_cut_at_a_joint_is_no_end() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 8.0],
        [24.0, 8.0],
        [30.0, 8.0],
        [30.0, 0.0],
        [50.0, 0.0],
        [50.0, 20.0],
        [30.0, 20.0],
        [30.0, 12.0],
        [26.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 10.0], 20.0);
    assert_eq!(made.faces.ends.len(), 2);
    assert_eq!(said(&made), []);
}

/// The bent neck without its second pad is one arm, shown on the longer of its two ridges,
/// (18, 10) to (40, 10), and not between them.
#[test]
fn a_bent_arm_is_one_end_on_its_ridge() {
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 8.0],
        [42.0, 8.0],
        [42.0, 24.0],
        [38.0, 24.0],
        [38.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let made = taper(&pts, &[], [0.0, 10.0], 20.0);
    let h = 2.0 / tan20();
    assert_eq!(made.faces.ends.len(), 1);
    one(&said(&made), [29.0, 10.0, h], h, 10.0, Ended::Arm);
}

/// A tray 40 x 40 with walls 4 thick on three sides and 20 on the fourth: the three close at
/// 2 / tan 20, along one ridge that leaves the thick wall and comes back to it. It splits
/// nothing: the one end left has lost them. Shown on the longest side, at (20, 2).
#[test]
fn walls_from_a_part_back_to_itself_are_an_end() {
    let outer = [[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]];
    let hole = [[4.0, 4.0], [36.0, 4.0], [36.0, 20.0], [4.0, 20.0]];
    let made = taper(&outer, &[&hole], [0.0, 10.0], 20.0);
    let h = 2.0 / tan20();
    assert_eq!(made.faces.ends.len(), 1);
    one(&said(&made), [20.0, 2.0, h], h, 10.0, Ended::Arm);
}

/// Two 20 x 20 pads, a neck 4 wide between them, and off its middle an arm 4 wide that
/// carries a closed frame of 4 wide bars, 24 x 24 outside. Neck, arm and frame close
/// together at 2 / tan 20. The neck splits the end; the arm and its frame end, once, shown on
/// the arm's ridge, (35, 10) to (35, 34).
#[test]
fn an_arm_that_carries_a_frame_is_one_end() {
    let outer = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 8.0],
        [50.0, 8.0],
        [50.0, 0.0],
        [70.0, 0.0],
        [70.0, 20.0],
        [50.0, 20.0],
        [50.0, 12.0],
        [37.0, 12.0],
        [37.0, 32.0],
        [47.0, 32.0],
        [47.0, 56.0],
        [23.0, 56.0],
        [23.0, 32.0],
        [33.0, 32.0],
        [33.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let hole = [[27.0, 36.0], [43.0, 36.0], [43.0, 52.0], [27.0, 52.0]];
    let made = taper(&outer, &[&hole], [0.0, 10.0], 20.0);
    let h = 2.0 / tan20();
    assert_eq!(made.faces.ends.len(), 2);
    one(&said(&made), [35.0, 22.0, h], h, 10.0, Ended::Arm);
}

/// Two bridges 4 wide between the pads, a hole between them: both close at 2 / tan 20 and
/// each leads from one pad to the other, so the end splits and nothing ends.
#[test]
fn two_bridges_are_no_end() {
    let outer = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 3.0],
        [50.0, 3.0],
        [50.0, 0.0],
        [70.0, 0.0],
        [70.0, 20.0],
        [50.0, 20.0],
        [50.0, 17.0],
        [20.0, 17.0],
        [20.0, 20.0],
        [0.0, 20.0],
    ];
    let hole = [[20.0, 7.0], [50.0, 7.0], [50.0, 13.0], [20.0, 13.0]];
    let made = taper(&outer, &[&hole], [0.0, 10.0], 20.0);
    assert_eq!(made.faces.ends.len(), 2);
    assert_eq!(said(&made), []);
}

/// A 4 x 4 hole through a disc of radius 20 drafted outward: the disc's ring has no joint,
/// and the vertex named is still the hole's point, x and y too.
#[test]
fn a_hole_that_closes_in_a_disc_names_its_own_point() {
    let disc = vec![Segment::circle(Point2::ORIGIN, 20.0, Sense::Forward)];
    let hole = poly(&[[5.0, -2.0], [9.0, -2.0], [9.0, 2.0], [5.0, 2.0]]);
    let made = tapered(disc, vec![hole], [0.0, 20.0], -20.0);
    let h = 2.0 / tan20();
    one(&said(&made), [7.0, 0.0, h], h, 20.0, Ended::Opening);
    let Entity::Vertex(v) = made.warnings()[0].entity else {
        panic!("{:?}", made.warnings())
    };
    let p = made.body().vertex(v).unwrap().point();
    assert!(p.distance(Point3::new(7.0, 0.0, h)) < 1e-9, "{p:?}");
}

/// A ring 4 thick between radii 18 and 22, through a 33 x 20 pad at its right: the ring
/// closes at 2 / tan 20 on the circle of radius 20, over 313 degrees from the pad's top round
/// to its bottom. Its middle is at (-20, 0), past a semicircle from either end.
#[test]
fn a_ring_past_a_semicircle_ends_on_its_arc() {
    let arc = |r: f64, sense: Sense| {
        let x = (r * r - 100.0).sqrt();
        let (top, bottom) = (Point2::new(x, 10.0), Point2::new(x, -10.0));
        let (from, to) = match sense {
            Sense::Forward => (top, bottom),
            Sense::Reversed => (bottom, top),
        };
        Segment::arc(Point2::ORIGIN, from, to, sense)
    };
    let line = |a: Point2, b: Point2| Segment::line(a, b);
    let at = Point2::new;
    let big = arc(22.0, Sense::Forward);
    let outer = vec![
        big,
        line(big.end(), at(45.0, -10.0)),
        line(at(45.0, -10.0), at(45.0, 10.0)),
        line(at(45.0, 10.0), big.start()),
    ];
    let small = arc(18.0, Sense::Reversed);
    let hole = vec![
        small,
        line(small.end(), at(12.0, 10.0)),
        line(at(12.0, 10.0), at(12.0, -10.0)),
        line(at(12.0, -10.0), small.start()),
    ];
    let made = tapered(outer, vec![hole], [0.0, 10.0], 20.0);
    let h = 2.0 / tan20();
    assert_eq!(made.faces.ends.len(), 1);
    one(&said(&made), [-20.0, 0.0, h], h, 10.0, Ended::Arm);
}

/// An ellipse 20 x 12 at 5 degrees, on the route that searches no event: it gets to the end
/// asked for and says nothing. Asked past where it would close, it is refused, not short.
#[test]
fn an_ellipse_reaches_its_end_or_is_refused() {
    let major = Vec2::new(10.0, 0.0);
    let (e, w) = (Point2::new(10.0, 0.0), Point2::new(-10.0, 0.0));
    let half = |a, b| Segment::ellipse(Point2::ORIGIN, major, 0.6, [a, b], Sense::Forward);
    let region = Region::new(vec![half(e, w), half(w, e)], vec![], doc().resolution()).unwrap();
    let made = |height: f64| {
        extrude(
            &region,
            &frame(),
            Span::new(Length::ZERO, Length::from_mm(height)),
            Taper::new(5f64.to_radians(), Corner::Extend),
            &mut PlainCx::new().cx(&doc()),
        )
    };
    let short = made(10.0).unwrap();
    assert_eq!(short.faces.ends.len(), 1);
    assert_eq!(said(&short), []);
    assert!(made(100.0).is_err());
}
