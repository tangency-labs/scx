// Written for solidcorex. Apache-2.0.
//! SolidCraft's shaft-spline gap tests of PF3018 batch B25 (`crates/feature-shaft-spline/src/tests/`),
//! restated on scx's certified [`gap`]: `a_shaft_sits_in_its_hub_with_the_clearance_asked_for`
//! (`pairs.rs`), `a_corner_at_a_repeated_point_is_judged_by_the_chords_on_either_side`
//! (`measure.rs`) and `a_part_lying_in_the_material_of_the_other_overlaps`
//! (`measure_crossings.rs`). SolidCraft measures chorded outlines within a reach and gives a
//! signed distance (below zero for an overlap, none past the reach); here the gap is certified
//! on the curves, has no reach, and names an overlap or a meeting.
#![allow(clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_teeth::mesh::{Body, Gap, Material, gap};
use scx_teeth::pair::{Motion, Pair, Part};
use scx_teeth::{HubFit, InvoluteRack, external, hub};

fn run(a: &Body, b: &Body, aim: f64) -> Gap {
    gap(a, b, aim, &mut Budget::unlimited(), &Stop::new()).unwrap_or_else(|e| panic!("{e}"))
}

fn outline(points: &[[f64; 2]], material: Material) -> Body {
    let p = |k: usize| Point2::new(points[k][0], points[k][1]);
    let segments: Vec<Segment> = (0..points.len())
        .map(|k| Segment::line(p(k), p((k + 1) % points.len())))
        .collect();
    Body::from_segments(&segments, material).unwrap_or_else(|e| panic!("{e}"))
}

/// A bar with its sides along the axes, from (x0, y0) to (x1, y1), counter-clockwise.
fn bar(x0: f64, y0: f64, x1: f64, y1: f64, material: Material) -> Body {
    outline(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]], material)
}

/// SolidCraft's shaft (module 1.5, 20 teeth, 30 degrees) in its hub with `side` play on the
/// pitch circle.
fn shaft_in_hub(side: f64) -> Pair {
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
    Pair {
        first: Part::new(&shaft, Material::Inside),
        second: Part::new(&hub, Material::Outside),
        motion: Motion::Turning { ratio: 1.0 },
        second_start: 0.0,
        cycle: TAU / 20.0,
    }
}

/// SolidCraft's `a_shaft_sits_in_its_hub_with_the_clearance_asked_for`: between flanks the play
/// asked for on the pitch circle appears turned by the pressure angle, half on each side,
/// `side cos(30) / 2` (SolidCraft held 2e-6 from chords of 1e-7). With no play the flanks touch
/// and nothing overlaps.
#[test]
fn a_shaft_sits_in_its_hub_with_the_clearance_asked_for() {
    let aim = 1e-6;
    for side in [0.06, 0.02, 0.2] {
        let want = side * fmath::cosd(30.0) / 2.0;
        let found = shaft_in_hub(side)
            .gap_at(0.0, aim, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{e}"));
        let Gap::Apart { low, high, .. } = found else {
            panic!("{side}: {found:?}")
        };
        assert!(
            low <= want * (1.0 + 1e-9) && want <= high * (1.0 + 1e-9) && high - low <= 2e-6,
            "{side}: {low} {high} for {want}"
        );
    }
    let tight = shaft_in_hub(0.0)
        .gap_at(0.0, aim, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(
        matches!(tight, Gap::Meeting { within } if within <= 2e-6),
        "{tight:?}"
    );
}

/// SolidCraft's `a_corner_at_a_repeated_point_is_judged_by_the_chords_on_either_side`: a thin
/// counter-clockwise triangle whose tip is given twice (a side of no length between them), and
/// above the tip, apart from it, a small square. The parts do not overlap: the gap is from the
/// tip to the square's nearest corner, `hypot(0.009, 0.099)`, either way round.
#[test]
fn a_corner_at_a_repeated_point_is_judged_by_the_chords_on_either_side() {
    let triangle = outline(
        &[[-1.0, -0.01], [0.0, 0.0], [0.0, 0.0], [-1.0, 0.01]],
        Material::Inside,
    );
    let square = bar(0.009, 0.099, 0.011, 0.101, Material::Inside);
    let want = fmath::hypot(0.009, 0.099);
    let aim = 1e-12;
    for (a, b) in [(&triangle, &square), (&square, &triangle)] {
        let found = run(a, b, aim);
        let Gap::Apart { low, high, .. } = found else {
            panic!("{found:?}")
        };
        assert!(
            low > 0.0 && low <= want && want <= high && high - low <= 2.0 * aim,
            "{low} {high} for {want}"
        );
    }
}

/// SolidCraft's `a_part_lying_in_the_material_of_the_other_overlaps`: a 2 x 2 peg in its 2.2 x
/// 2.2 hole is 0.1 clear all round. Moved beside the hole it crosses the hole's edge (1.5) or
/// lies wholly in the plate (2.3, 2.5): not clear. A long thin strip across the plate, its near
/// side 0.4 from the hole's edge, overlaps at that distance; so does a bar far out in the plate
/// (SolidCraft's reach stops looking there; the certified gap has no reach and names it).
#[test]
fn a_part_lying_in_the_material_of_the_other_overlaps() {
    let aim = 1e-9;
    let peg = bar(-1.0, -1.0, 1.0, 1.0, Material::Inside);
    let hole = bar(-1.1, -1.1, 1.1, 1.1, Material::Outside);
    let Gap::Apart { low, high, .. } = run(&peg, &hole, aim) else {
        panic!("in place: {:?}", run(&peg, &hole, aim))
    };
    assert!(
        low <= 0.1 && 0.1 <= high && high - low <= 2.0 * aim,
        "{low} {high}"
    );
    let crossing = run(
        &peg.placed(0.0, Point2::new(1.5, 0.0))
            .unwrap_or_else(|e| panic!("{e}")),
        &hole,
        aim,
    );
    assert!(matches!(crossing, Gap::Meeting { .. }), "{crossing:?}");
    for offset in [2.3, 2.5] {
        let beside = run(
            &peg.placed(0.0, Point2::new(offset, 0.0)).unwrap(),
            &hole,
            aim,
        );
        let Gap::Overlapping { low, high, .. } = beside else {
            panic!("{offset}: {beside:?}")
        };
        let want = offset - 1.0 - 1.1;
        assert!(
            low <= want && want <= high + 1e-12,
            "{offset}: {low} {high}"
        );
    }
    let strip = bar(1.5, -60.0, 1.8, 60.0, Material::Inside);
    let Gap::Overlapping { low, high, .. } = run(&strip, &hole, aim) else {
        panic!("strip: {:?}", run(&strip, &hole, aim))
    };
    assert!(
        low <= 0.4 && 0.4 <= high + 1e-12 && high - low <= 2.0 * aim,
        "{low} {high}"
    );
    let far = bar(30.0, -1.0, 32.0, 1.0, Material::Inside);
    let Gap::Overlapping { low, high, .. } = run(&far, &hole, aim) else {
        panic!("far: {:?}", run(&far, &hole, aim))
    };
    assert!(low <= 28.9 && 28.9 <= high + 1e-12, "{low} {high}");
}
