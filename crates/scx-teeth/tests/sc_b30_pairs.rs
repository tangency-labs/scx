// Written for solidcorex. Apache-2.0.
//! SolidCraft's shaft-spline pair tests of PF3018 batch B30
//! (`crates/feature-shaft-spline/src/tests/pairs.rs`), restated on scx's certified [`gap`]:
//! `a_shaft_turns_in_its_hub_by_half_the_play_and_no_further` and
//! `bodies_and_reach_are_checked`. SolidCraft measures chorded outlines within a reach and
//! gives a signed distance; here the gap is certified on the curves, has no reach (a part far
//! off is apart, not "none"), and names an overlap (one material wholly in the other) or a
//! meeting (the boundaries touch or cross) rather than a depth.
#![allow(clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_teeth::mesh::{Body, Gap, Material, gap};
use scx_teeth::{HubFit, InvoluteRack, TeethError, TeethRefusal, external, hub};

fn run(a: &Body, b: &Body, aim: f64) -> Gap {
    gap(a, b, aim, &mut Budget::unlimited(), &Stop::new()).unwrap_or_else(|e| panic!("{e}"))
}

fn loop_of(points: &[[f64; 2]]) -> Vec<Segment> {
    let p = |k: usize| Point2::new(points[k][0], points[k][1]);
    (0..points.len())
        .map(|k| Segment::line(p(k), p((k + 1) % points.len())))
        .collect()
}

fn outline(points: &[[f64; 2]], material: Material) -> Body {
    Body::from_segments(&loop_of(points), material).unwrap_or_else(|e| panic!("{e}"))
}

/// `low` to `high` holds `want` and is at most `2 aim` wide.
#[track_caller]
fn holds(low: f64, high: f64, want: f64, aim: f64) {
    assert!(
        low <= want + 1e-12 && want <= high + 1e-12 && high - low <= 2.0 * aim,
        "{low} {high} for {want}"
    );
}

/// SolidCraft's shaft (module 1.5, 20 teeth, 30 degrees, pitch radius 15) and its hub with
/// `side` play on the pitch circle, the shaft turned by `turned` in the hub.
fn shaft_in_hub(side: f64, turned: f64, aim: f64) -> Gap {
    let rack = InvoluteRack {
        module: 1.5,
        teeth: 20,
        pressure_angle: 30.0_f64.to_radians(),
        addendum: 0.5,
        dedendum: 0.85,
        shift: 0.0,
        tip_round: 0.4,
        thinning: 0.0,
    };
    let fit = HubFit {
        side_clearance: side,
        hub_addendum: 0.5,
        tip_clearance: 0.2,
        hub_fillet_radius: 0.3,
        form_clearance: 0.05,
    };
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let shaft = external(&rack, budget, stop).unwrap_or_else(|e| panic!("{e}"));
    let hub = hub(&rack, &fit, budget, stop).unwrap_or_else(|e| panic!("{e}"));
    let shaft = Body::of_outline(&shaft, Material::Inside)
        .placed(turned, Point2::new(0.0, 0.0))
        .unwrap_or_else(|e| panic!("{e}"));
    run(&shaft, &Body::of_outline(&hub, Material::Outside), aim)
}

/// SolidCraft's `a_shaft_turns_in_its_hub_by_half_the_play_and_no_further`: with 0.06 of play
/// on the pitch circle (radius 15) the shaft turns `0.03 / 15` before its flanks touch the
/// hub's (SolidCraft held 2e-6); half as far it is clear by half the flank gap, half again as
/// far its flanks cross the hub's (SolidCraft's signed distance below -0.005; here the
/// boundaries meet). Turned a whole pitch it is the same fit again, `0.06 cos 30 / 2` apart.
#[test]
fn a_shaft_turns_in_its_hub_by_half_the_play_and_no_further() {
    let (side, aim) = (0.06, 1e-6);
    let half_play = side / 2.0 / 15.0;
    let touching = shaft_in_hub(side, half_play, aim);
    assert!(
        !matches!(touching, Gap::Overlapping { .. }) && touching.high() < 2e-6,
        "{touching:?}"
    );
    let free = shaft_in_hub(side, 0.5 * half_play, aim);
    assert!(free.is_apart() && free.low() > 0.005, "{free:?}");
    let jammed = shaft_in_hub(side, 1.5 * half_play, aim);
    assert!(matches!(jammed, Gap::Meeting { .. }), "{jammed:?}");
    let Gap::Apart { low, high, .. } = shaft_in_hub(side, TAU / 20.0, aim) else {
        panic!("a pitch on")
    };
    let want = side * fmath::cosd(30.0) / 2.0;
    assert!(
        low <= want * (1.0 + 1e-9) && want <= high * (1.0 + 1e-9) && high - low <= 2e-6,
        "{low} {high} for {want}"
    );
}

/// SolidCraft's `bodies_and_reach_are_checked`, its measurements: a unit square and itself a
/// quarter apart (0.25), apart across a corner (`hypot(0.3, 0.4) = 0.5`), overlapping by 0.1
/// (the boundaries cross: a meeting), far off (SolidCraft's "none" past its reach; here apart
/// by 2); in a square hole 0.1 clear all round, and moved 0.15 in it (crossing the hole's
/// side). An aim that is not above 0 is refused, and so is a part placed where there is no
/// number.
#[test]
fn bodies_and_reach_are_checked() {
    let aim = 1e-9;
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let a = outline(&square, Material::Inside);
    for bad in [0.0, -1.0, f64::NAN] {
        assert!(
            matches!(
                gap(&a, &a, bad, &mut Budget::unlimited(), &Stop::new()),
                Err(TeethError::Refused(_))
            ),
            "{bad}"
        );
    }
    let at = |x: f64, y: f64| {
        a.placed(0.0, Point2::new(x, y))
            .unwrap_or_else(|e| panic!("{e}"))
    };
    let Gap::Apart { low, high, .. } = run(&a, &at(1.25, 0.0), aim) else {
        panic!("a quarter apart")
    };
    holds(low, high, 0.25, aim);
    let Gap::Apart { low, high, .. } = run(&a, &at(1.3, 1.4), aim) else {
        panic!("across a corner")
    };
    holds(low, high, 0.5, aim);
    assert!(matches!(run(&a, &at(0.9, 0.2), aim), Gap::Meeting { .. }));
    let Gap::Apart { low, high, .. } = run(&a, &at(3.0, 0.0), aim) else {
        panic!("far off")
    };
    holds(low, high, 2.0, aim);
    let hole = outline(
        &[[-0.1, -0.1], [1.1, -0.1], [1.1, 1.1], [-0.1, 1.1]],
        Material::Outside,
    );
    let Gap::Apart { low, high, .. } = run(&a, &hole, aim) else {
        panic!("in the hole")
    };
    holds(low, high, 0.1, aim);
    assert!(matches!(
        run(&at(0.15, 0.0), &hole, aim),
        Gap::Meeting { .. }
    ));
}

/// A part is not turned or placed by an angle or an axis point that is not finite (PF3235):
/// refused at the call, where `gap` used to refuse the built part later. The origin is a valid
/// axis point (it is a position, not a direction).
#[test]
fn a_part_turned_or_placed_by_what_is_not_a_number_is_refused() {
    let a = outline(
        &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        Material::Inside,
    );
    let origin = Point2::new(0.0, 0.0);
    let angle = TeethError::Refused(TeethRefusal::AngleNotFinite);
    let axis = TeethError::Refused(TeethRefusal::AxisNotFinite);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(a.turned(bad).err(), Some(angle), "turned {bad}");
        assert_eq!(a.placed(bad, origin).err(), Some(angle), "placed {bad}");
        for at in [Point2::new(bad, 0.0), Point2::new(0.0, bad)] {
            assert_eq!(a.placed(0.0, at).err(), Some(axis), "axis {at:?}");
        }
    }
    // an angle that is not finite is named before the axis
    assert_eq!(
        a.placed(f64::NAN, Point2::new(f64::NAN, 0.0)).err(),
        Some(angle)
    );
    assert!(a.turned(1.0).is_ok());
    assert!(a.placed(1.0, origin).is_ok());
}

/// A loop that does not close, or crosses or touches itself, is no part (PF3235).
#[test]
fn an_outline_that_is_open_or_not_simple_is_refused() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let refused = |segments: &[Segment]| Body::from_segments(segments, Material::Inside).err();
    let square = loop_of(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    // the last side stops short of the start by 0.01
    let mut open = square.clone();
    open[3] = Segment::line(p(0.0, 1.0), p(0.0, 0.01));
    // the same, with the joint between two sides missing instead
    let mut missed = square.clone();
    missed[1] = Segment::line(p(1.0, 0.0), p(1.0, 0.5));
    // a bow tie crosses itself at (1.5, 0.5); its area is not zero, so it is the crossing
    // that is named
    let bow = loop_of(&[[0.0, 0.0], [3.0, 1.0], [2.0, 0.0], [0.0, 2.0]]);
    // a loop with a spur doubled back along its own side touches itself
    let spur = loop_of(&[[0.0, 0.0], [2.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    for (what, segments, refusal) in [
        ("open at the end", open, TeethRefusal::OutlineOpen),
        ("open at a joint", missed, TeethRefusal::OutlineOpen),
        ("crossing", bow, TeethRefusal::OutlineNotSimple),
        ("touching", spur, TeethRefusal::OutlineNotSimple),
    ] {
        assert_eq!(
            refused(&segments),
            Some(TeethError::Refused(refusal)),
            "{what}"
        );
    }
    // within the resolution a loop closes, and a simple one is still a part
    let mut tight = square;
    tight[3] = Segment::line(p(0.0, 1.0), p(0.0, 1e-7));
    assert_eq!(refused(&tight), None);
}

/// SolidCraft's `bodies_and_reach_are_checked`, its refusals of the outline itself: a loop
/// that runs clockwise, one of two points (no area) and one with a point that is no number
/// are not parts.
#[test]
fn an_outline_that_is_no_part_is_refused() {
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let clockwise: Vec<[f64; 2]> = square.iter().rev().copied().collect();
    for (what, points, refusal) in [
        ("clockwise", clockwise, TeethRefusal::OutlineClockwise),
        (
            "two points",
            vec![[0.0, 0.0], [1.0, 0.0]],
            TeethRefusal::OutlineNoArea,
        ),
        (
            "no number",
            vec![[0.0, 0.0], [1.0, f64::NAN], [0.0, 1.0]],
            TeethRefusal::OutlineNotFinite,
        ),
        (
            "at infinity",
            vec![[0.0, 0.0], [f64::INFINITY, 0.0], [0.0, 1.0]],
            TeethRefusal::OutlineNotFinite,
        ),
    ] {
        assert_eq!(
            Body::from_segments(&loop_of(&points), Material::Inside).err(),
            Some(TeethError::Refused(refusal)),
            "{what}"
        );
    }
    // no loop at all encloses no area either
    assert_eq!(
        Body::from_segments(&[], Material::Inside).err(),
        Some(TeethError::Refused(TeethRefusal::OutlineNoArea))
    );
}
