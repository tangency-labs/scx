// Written for solidcorex. Apache-2.0.
//! The acceptance table of issue 522 and closed forms worked by hand; then random chains against
//! dense samples of their own placements, which `f64` products of `Affine` give and the search
//! never reads.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, SQRT_2};

use scx_base::hash::Rng;
use scx_num::fmath;

use super::*;

const X: Vec3 = Vec3::X;
const Y: Vec3 = Vec3::Y;
const Z: Vec3 = Vec3::Z;

/// The gap the tests ask for, in mm or radians.
const GAP: f64 = 1e-9;

fn shift(axis: Vec3, input: usize) -> Link {
    Link::Shift { axis, input }
}

fn turn(axis: Vec3, input: usize) -> Link {
    Link::Turn { axis, input }
}

fn chain(links: &[Link], inputs: usize) -> Chain {
    Chain::new(links.to_vec(), inputs).unwrap()
}

/// An arm along X, a turn in the plane, and a second arm along the turned X.
fn two_arms() -> Chain {
    chain(&[shift(X, 0), turn(Z, 1), shift(X, 2)], 3)
}

fn rad(degrees: f64) -> f64 {
    degrees * PI / 180.0
}

fn degrees(lo: f64, hi: f64) -> Ivl {
    Ivl::new(rad(lo), rad(hi))
}

fn line(origin: Point3, along: Vec3) -> Line {
    Line::new(origin, along).unwrap()
}

/// The range with work enough for every chain here, and the units it took.
fn range(chain: &Chain, measure: Measure, inputs: &[Ivl]) -> (Range, u64) {
    let mut budget = Budget::new(20_000_000);
    let range = chain
        .range(measure, inputs, GAP, &mut budget, &Stop::new())
        .unwrap();
    assert!(budget.used() <= budget.limit(), "the budget ran out");
    (range, budget.used())
}

fn verdict(chain: &Chain, measure: Measure, inputs: &[Ivl], limits: Ivl) -> Verdict {
    let mut budget = Budget::new(20_000_000);
    chain
        .verdict(measure, inputs, limits, GAP, &mut budget, &Stop::new())
        .unwrap()
}

#[track_caller]
fn assert_holds(range: Ivl, exact: f64, width: f64) {
    assert!(range.lo <= exact && exact <= range.hi, "{range:?}: {exact}");
    assert!(range.hi - range.lo <= width, "{range:?} is too wide");
}

/// `extreme` holds the closed form `exact` (known to `rounding`) and closed its gap.
#[track_caller]
fn assert_extreme(extreme: &Extreme, exact: f64, rounding: f64) {
    let value = extreme.reached.as_ref().unwrap().value;
    let (lo, hi) = (extreme.bound.min(value.lo), extreme.bound.max(value.hi));
    assert!(
        lo - rounding <= exact && exact <= hi + rounding,
        "{extreme:?}: {exact}"
    );
    assert!(extreme.gap() <= 2.0 * GAP, "{extreme:?}");
}

fn at(extreme: &Extreme) -> &[f64] {
    &extreme.reached.as_ref().unwrap().at
}

/// The measure read from the last placement in `f64`: `atan2` for the angle and the length of
/// the part square to the axis for the offset, as a caller would.
fn seen(chain: &Chain, measure: Measure, values: &[f64]) -> f64 {
    let frame = chain
        .placements(values)
        .unwrap()
        .last()
        .copied()
        .unwrap_or(Affine::IDENTITY);
    let unit = |v: Vec3| v.normalized().unwrap().as_vec();
    match measure {
        Measure::Along(v) => frame.translation_part().dot(unit(v)),
        Measure::Distance => frame.translation_part().length(),
        Measure::Angle { end, start } => {
            let (end, start) = (frame.apply_vec(unit(end)), unit(start));
            fmath::atan2(start.cross(end).length(), start.dot(end))
        }
        Measure::AxisOffset {
            end,
            station,
            start,
        } => {
            let point = frame.apply(end.origin + end.direction.as_vec() * station);
            let from = point - start.origin;
            let along = start.direction.as_vec();
            (from - along * from.dot(along)).length()
        }
    }
}

/// 3 mm, then 4 mm at a right angle: the end is (3, 4), 5 mm away. The unit vector to it is
/// (0.6, 0.8), which the arms move along by 0.6 and 0.8; the turn moves the end by 4 (-1, 0), so
/// by -2.4 mm per radian.
#[test]
fn two_arms_at_a_right_angle_end_at_three_and_four() {
    let arms = two_arms();
    let values = [3.0, FRAC_PI_2, 4.0];
    let frames = arms.placements(&values).unwrap();
    assert_eq!(frames.len(), 3);
    assert_eq!(frames[0].translation_part(), Vec3::new(3.0, 0.0, 0.0));
    let end = frames[2].translation_part();
    assert!((end - Vec3::new(3.0, 4.0, 0.0)).length() < 1e-14);
    // The right angle is rounded by 6e-17, which moves the results by less than a rounding.
    let distance = arms.effects(Measure::Distance, &values).unwrap();
    assert_holds(distance.value, 5.0, 1e-13);
    for (effect, exact) in distance.by_input.iter().zip([0.6, -2.4, 0.8]) {
        assert_holds(*effect, exact, 1e-13);
    }
    let along_x = arms.effects(Measure::Along(X), &values).unwrap();
    assert_holds(along_x.value, 3.0, 1e-13);
    for (effect, exact) in along_x.by_input.iter().zip([1.0, -4.0, 0.0]) {
        assert!((effect.mid() - exact).abs() < 1e-14, "{effect:?}: {exact}");
    }
}

/// The distance is `sqrt(a² + b² + 2 a b cos t)`, which grows with both arms and falls with the
/// angle here: the ends are at the corners the issue names.
#[test]
fn two_arms_with_tolerances_stay_in_the_range_of_their_corners() {
    let arms = two_arms();
    let inputs = [Ivl::new(2.9, 3.1), degrees(89.0, 91.0), Ivl::new(3.9, 4.1)];
    let distance = |a: f64, t: f64, b: f64| (a * a + b * b + 2.0 * a * b * fmath::cos(t)).sqrt();
    let (found, units) = range(&arms, Measure::Distance, &inputs);
    assert_extreme(&found.lowest, distance(2.9, rad(91.0), 3.9), 1e-14);
    assert_extreme(&found.highest, distance(3.1, rad(89.0), 4.1), 1e-14);
    assert_eq!(at(&found.lowest), [2.9, inputs[1].hi, 3.9]);
    assert_eq!(at(&found.highest), [3.1, inputs[1].lo, 4.1]);
    assert!((found.lowest.bound - 4.819256).abs() < 5e-7);
    assert!((found.highest.bound - 5.183015).abs() < 5e-7);
    // Readings of four units: one over all the tolerances, and as each effect keeps its sign, two
    // for each end.
    assert_eq!(units, 20);

    let no_low = f64::NEG_INFINITY;
    let within = verdict(&arms, Measure::Distance, &inputs, Ivl::new(no_low, 5.2));
    let Verdict::Within(proved) = &within else {
        panic!("{within:?}");
    };
    assert_eq!(proved.highest, found.highest);
    let outside = verdict(&arms, Measure::Distance, &inputs, Ivl::new(no_low, 5.18));
    let Verdict::Outside(shown) = &outside else {
        panic!("{outside:?}");
    };
    assert!(shown.value.lo > 5.18);
    for (value, input) in shown.at.iter().zip(&inputs) {
        assert!(input.lo <= *value && *value <= input.hi);
    }
    // Put back in, they give more than the limit, by the effects and by the placements.
    let again = arms.effects(Measure::Distance, &shown.at).unwrap();
    assert!(again.value.lo > 5.18);
    assert!(seen(&arms, Measure::Distance, &shown.at) > 5.18);
    // A limit below is broken as well.
    let low = verdict(&arms, Measure::Distance, &inputs, Ivl::new(4.82, 6.0));
    assert!(matches!(&low, Verdict::Outside(shown) if shown.value.hi < 4.82));
}

/// 100 along x, turned about +y by `t`: the end is (100 cos t, 0, -100 sin t).
#[test]
fn a_chain_leaves_the_plane() {
    let arm = chain(&[turn(Y, 0), shift(X, 1)], 2);
    let one = arm.effects(Measure::Along(Z), &[rad(1.0), 100.0]).unwrap();
    assert_holds(one.value, -100.0 * fmath::sin(rad(1.0)), 1e-12);
    assert!((one.value.mid() + 1.745241).abs() < 5e-7);
    assert_holds(one.by_input[0], -100.0 * fmath::cos(rad(1.0)), 1e-11);
    assert!((one.by_input[0].mid() + 99.984770).abs() < 5e-7);
    let none = arm.effects(Measure::Along(Z), &[0.0, 100.0]).unwrap();
    assert_holds(none.value, 0.0, 1e-290);
    assert_holds(none.by_input[0], -100.0, 1e-11);
}

/// 10 mm along X, a quarter turn about Y (X goes to -Z), 5 mm along the turned X, then a fixed
/// placement 2 mm along Y whose x axis is Y: the end is (10, 2, -5), its x axis Y.
#[test]
fn a_fixed_placement_is_read_in_the_frame_before_it() {
    let place = Affine::from_axes(Y, -X, Z, Point3::new(0.0, 2.0, 0.0));
    let links = [shift(X, 0), turn(Y, 1), shift(X, 2), Link::Fixed(place)];
    let bracket = chain(&links, 3);
    assert_eq!(bracket.links(), links);
    assert_eq!(bracket.inputs(), 3);
    let values = [10.0, FRAC_PI_2, 5.0];
    for (axis, exact, effects) in [
        (X, 10.0, [1.0, -5.0, 0.0]),
        (Y, 2.0, [0.0, 0.0, 0.0]),
        (Z, -5.0, [0.0, 0.0, -1.0]),
    ] {
        let read = bracket.effects(Measure::Along(axis), &values).unwrap();
        assert!((read.value.mid() - exact).abs() < 1e-14, "{read:?}");
        for (effect, exact) in read.by_input.iter().zip(effects) {
            assert!((effect.mid() - exact).abs() < 1e-14, "{read:?}");
        }
    }
    let last = bracket.placements(&values).unwrap()[3];
    assert!((last.translation_part() - Vec3::new(10.0, 2.0, -5.0)).length() < 1e-14);
    assert!((last.x_axis() - Y).length() < 1e-14);
    // The turn takes X to -Z and Z to X; the placement's x axis stays on Y, square to both.
    for (start, exact) in [(X, FRAC_PI_2), (Y, 0.0), (-Y, PI)] {
        let measure = Measure::Angle { end: X, start };
        assert!((seen(&bracket, measure, &values) - exact).abs() < 1e-14);
        let (found, _) = range(&bracket, measure, &values.map(Ivl::from));
        assert!((found.highest.bound - exact).abs() < 1e-14, "{found:?}");
    }
}

/// 100 cos t over ±1°: the highest is 100 at t = 0, inside; the lowest is 100 cos 1° at both ends.
/// The ends alone would claim a highest of 99.985.
#[test]
fn a_turned_point_reaches_farthest_inside_its_tolerance() {
    let arm = chain(&[turn(Y, 0), shift(X, 1)], 2);
    let along = Measure::Along(X);
    let inputs = [degrees(-1.0, 1.0), Ivl::from(100.0)];
    let (found, _) = range(&arm, along, &inputs);
    assert_extreme(&found.highest, 100.0, 0.0);
    assert_eq!(at(&found.highest), [0.0, 100.0]);
    let end = 100.0 * fmath::cos(rad(1.0));
    assert!((end - 99.984770).abs() < 5e-7);
    assert_extreme(&found.lowest, end, 1e-13);
    assert_eq!(at(&found.lowest)[0].abs(), inputs[0].hi);
    for value in [inputs[0].lo, inputs[0].hi] {
        let there = arm.effects(along, &[value, 100.0]).unwrap().value;
        assert!((there.mid() - end).abs() < 1e-12);
    }
    let broken = verdict(&arm, along, &inputs, Ivl::new(99.0, 99.99));
    assert!(matches!(&broken, Verdict::Outside(shown) if shown.value.lo > 99.99));

    // Off the middle the extreme is not the first point the search tries.
    let inputs = [degrees(-1.0, 2.5), Ivl::new(99.9, 100.1)];
    let (found, _) = range(&arm, along, &inputs);
    assert_extreme(&found.highest, 100.1, 0.0);
    assert!(at(&found.highest)[0].abs() < 1e-5 && at(&found.highest)[1] == 100.1);
    assert_extreme(&found.lowest, 99.9 * fmath::cos(rad(2.5)), 1e-13);
}

/// Turns by `a` about x, then by `b` about y: the end's z axis is z turned by `b` about y, then by
/// `a` about x, so its z component is cos a cos b. It leans by acos(cos² 1°) at the corners, and by
/// nothing at 0, where an angle has no derivative.
#[test]
fn two_turns_lean_an_axis_at_most_to_their_corners() {
    let lean = chain(&[turn(X, 0), turn(Y, 1)], 2);
    let angle = Measure::Angle { end: Z, start: Z };
    let (found, units) = range(&lean, angle, &[degrees(-1.0, 1.0); 2]);
    let c = fmath::cos(rad(1.0));
    let most = fmath::acos(c * c);
    assert!((found.highest.bound - rad(1.414178)).abs() < rad(5e-7));
    assert!(found.highest.bound <= rad(1.414178));
    // acos near 1 loses half the digits of its argument.
    assert_extreme(&found.highest, most, 1e-14);
    assert_eq!(found.lowest.bound, 0.0);
    assert!(found.lowest.gap() < 1e-14);
    assert!(units <= 150, "{units}");
    assert_eq!(lean.effects(angle, &[0.0, 0.0]), Err(ChainError::NoSlope));

    // Not at the middle, the least lean is still found, and the same from the other side.
    let inputs = [degrees(-1.0, 2.0), degrees(-0.7, 1.0)];
    let most = fmath::acos(fmath::cos(rad(2.0)) * c);
    let (near, _) = range(&lean, angle, &inputs);
    assert_extreme(&near.lowest, 0.0, 0.0);
    assert_extreme(&near.highest, most, 1e-14);
    let (far, _) = range(&lean, Measure::Angle { end: Z, start: -Z }, &inputs);
    assert_extreme(&far.lowest, PI - most, 1e-14);
    assert_extreme(&far.highest, PI, 1e-15);
    // Over whole turns an angle takes every value there is.
    let (all, _) = range(
        &lean,
        angle,
        &[degrees(-30.0, 60.0), degrees(-100.0, 200.0)],
    );
    assert_extreme(&all.lowest, 0.0, 0.0);
    assert_extreme(&all.highest, PI, 1e-15);
    // A shift moves no direction.
    let shifted = chain(&[turn(X, 0), shift(Y, 1)], 2);
    let read = shifted.effects(angle, &[-0.25, 7.0]).unwrap();
    assert_holds(read.value, 0.25, 1e-14);
    assert_holds(read.by_input[0], -1.0, 1e-13);
    assert_eq!(read.by_input[1], Ivl::from(0.0));
}

/// An axis turned about its start by `t` stands `s sin t` from where it was, at station `s`.
#[test]
fn an_axis_turned_about_its_start_is_offset_at_a_station() {
    let hinge = chain(&[turn(Z, 0)], 1);
    let axis = line(Point3::ORIGIN, X);
    let offset = |station: f64| Measure::AxisOffset {
        end: axis,
        station,
        start: axis,
    };
    let read = hinge.effects(offset(50.0), &[rad(0.1)]).unwrap();
    assert_holds(read.value, 50.0 * fmath::sin(rad(0.1)), 1e-14);
    assert!((read.value.mid() - 0.087266).abs() < 5e-7);
    assert_holds(read.by_input[0], 50.0 * fmath::cos(rad(0.1)), 1e-11);
    let back = hinge.effects(offset(-50.0), &[rad(0.1)]).unwrap();
    assert!((back.value.mid() - read.value.mid()).abs() < 1e-15);
    let (found, _) = range(&hinge, offset(50.0), &[degrees(-0.05, 0.1)]);
    assert_extreme(&found.highest, 50.0 * fmath::sin(rad(0.1)), 1e-15);
    assert_extreme(&found.lowest, 0.0, 0.0);
    // At its start the axis does not move.
    let none = hinge.effects(offset(0.0), &[rad(0.1)]);
    assert_eq!(none, Err(ChainError::NoSlope));
}

/// Two axes along z in the start frame, 3 by 4 apart, the end one shifted along both: the point of
/// the end frame's axis at any station stands `|(3 + a, 4 + b)|` from the other.
#[test]
fn an_offset_is_measured_square_to_the_start_axis() {
    let table = chain(&[shift(X, 0), shift(Y, 1), shift(Z, 2)], 3);
    let measure = Measure::AxisOffset {
        end: line(Point3::new(3.0, 4.0, -9.0), Z),
        station: 12.0,
        start: line(Point3::new(0.0, 0.0, 70.0), -Z),
    };
    let read = table.effects(measure, &[0.0, 0.0, 5.0]).unwrap();
    assert_holds(read.value, 5.0, 1e-13);
    for (effect, exact) in read.by_input.iter().zip([0.6, 0.8, 0.0]) {
        assert!((effect.mid() - exact).abs() < 1e-14, "{read:?}");
    }
    let inputs = [
        Ivl::new(-0.1, 0.1),
        Ivl::new(-0.2, 0.2),
        Ivl::new(-1.0, 1.0),
    ];
    let (found, _) = range(&table, measure, &inputs);
    assert_extreme(&found.highest, (3.1_f64 * 3.1 + 4.2 * 4.2).sqrt(), 1e-14);
    assert_extreme(&found.lowest, (2.9_f64 * 2.9 + 3.8 * 3.8).sqrt(), 1e-14);
}

/// Two 5 mm arms folded to within 10° of closed: 10 |cos(t / 2)| apart, 0 at 180°, where a distance
/// has no derivative, and 10 sin 5° at the ends.
#[test]
fn a_distance_that_closes_to_nothing_keeps_its_range() {
    let arms = two_arms();
    let inputs = [Ivl::from(5.0), degrees(170.0, 190.0), Ivl::from(5.0)];
    let (found, _) = range(&arms, Measure::Distance, &inputs);
    assert_extreme(&found.highest, 10.0 * fmath::sin(rad(5.0)), 1e-13);
    assert_extreme(&found.lowest, 0.0, 0.0);
    assert_eq!(
        arms.effects(Measure::Distance, &[0.0, 1.0, 0.0]),
        Err(ChainError::NoSlope)
    );
    // With arms that vary the closed place is a point of a curve of them.
    let inputs = [
        Ivl::new(4.8, 5.1),
        degrees(170.0, 195.0),
        Ivl::new(4.9, 5.3),
    ];
    let (found, _) = range(&arms, Measure::Distance, &inputs);
    assert_extreme(&found.lowest, 0.0, 0.0);
    let c = fmath::cos(rad(195.0));
    let most = (4.8_f64 * 4.8 + 5.3 * 5.3 + 2.0 * 4.8 * 5.3 * c).sqrt();
    assert_extreme(&found.highest, most, 1e-13);
}

/// A straight stack: 10 ± 0.1 and 20 ± 0.2 less 5 ± 0.05 is 25 ± 0.35.
#[test]
fn a_straight_stack_adds_its_tolerances() {
    let stack = chain(&[shift(X, 0), shift(X * 7.0, 1), shift(-X, 2)], 3);
    let inputs = [
        Ivl::new(9.9, 10.1),
        Ivl::new(19.8, 20.2),
        Ivl::new(4.95, 5.05),
    ];
    let along = Measure::Along(X);
    let (found, _) = range(&stack, along, &inputs);
    assert_extreme(&found.lowest, 24.65, 1e-14);
    assert_extreme(&found.highest, 25.35, 1e-14);
    assert_eq!(at(&found.highest), [10.1, 20.2, 4.95]);
    let kept = verdict(&stack, along, &inputs, Ivl::new(24.6, 25.4));
    assert!(matches!(kept, Verdict::Within(_)), "{kept:?}");
}

/// One input in two links counts twice: 2 a along X, and a distance of a √2 across a corner.
#[test]
fn links_that_share_an_input_add_their_effects() {
    let twice = chain(&[shift(X, 0), shift(X, 0)], 1);
    let effects = twice.effects(Measure::Along(X), &[7.0]).unwrap();
    assert_holds(effects.value, 14.0, 1e-13);
    assert_holds(effects.by_input[0], 2.0, 1e-14);
    let corner = chain(&[shift(X, 0), shift(Y, 0)], 1);
    let effects = corner.effects(Measure::Distance, &[7.0]).unwrap();
    assert!((effects.by_input[0].mid() - SQRT_2).abs() < 1e-14);
    // There and back: the input does nothing, though each link moves the end.
    let back = chain(&[shift(X, 0), shift(-X, 0)], 1);
    let (found, _) = range(&back, Measure::Along(X), &[Ivl::new(-5.0, 9.0)]);
    assert_extreme(&found.lowest, 0.0, 0.0);
    assert_extreme(&found.highest, 0.0, 0.0);
}

/// The most links and inputs there are, in a straight stack: every effect keeps its sign, so each
/// end takes three readings, and a reading a unit a link and one for the measure.
#[test]
fn the_largest_chain_takes_the_work_it_states() {
    let links: Vec<Link> = (0..MAX_LINKS).map(|i| shift(X, i % MAX_INPUTS)).collect();
    let stack = chain(&links, MAX_INPUTS);
    let inputs = [Ivl::new(0.75, 1.25); MAX_INPUTS];
    let (found, units) = range(&stack, Measure::Along(X), &inputs);
    assert_extreme(&found.lowest, 192.0, 1e-11);
    assert_extreme(&found.highest, 320.0, 1e-11);
    assert_eq!(units, 5 * 257);
}

/// 100 cos(t - 45°) over 45° ± 5°, a micrometre inside its limit: proved by dividing the tolerance,
/// left open by a budget that does not reach.
#[test]
fn a_budget_that_runs_out_leaves_the_range_reached() {
    let arm = chain(&[turn(Z, 0), shift(X, 1)], 2);
    let across = Measure::Along(X + Y);
    let inputs = [degrees(40.0, 50.0), Ivl::from(100.0)];
    let limits = Ivl::new(99.0, 100.001);
    let ask = |units: u64| {
        let mut budget = Budget::new(units);
        let found = arm.verdict(across, &inputs, limits, 0.0, &mut budget, &Stop::new());
        (found.unwrap(), budget.used())
    };
    let (whole, units) = ask(u64::MAX);
    assert!(matches!(whole, Verdict::Within(_)), "{whole:?}");
    assert_eq!(ask(units), (whole, units));
    assert!(units <= 200, "{units}");
    // One unit less leaves the last reading out. Every smaller budget is refused its next reading,
    // and what it has proved holds and never widens with more work.
    let exact = Ivl::new(100.0 * fmath::cos(rad(5.0)), 100.0);
    let mut before = Ivl::whole();
    for units in 0..units {
        let (open, used) = ask(units);
        let Verdict::Undecided(found) = &open else {
            panic!("{units}: {open:?}");
        };
        assert!(used > units);
        let proved = found.proved();
        assert!(proved.lo <= exact.lo && exact.hi <= proved.hi);
        assert!(before.lo <= proved.lo && proved.hi <= before.hi);
        before = proved;
    }
    let (Verdict::Undecided(none), used) = ask(0) else {
        panic!("a budget of nothing decides nothing");
    };
    assert_eq!(none.proved(), Ivl::whole());
    assert_eq!((none.lowest.reached, none.highest.reached), (None, None));
    // The first reading was refused: a unit a link and one for the measure.
    assert_eq!(used, 3);

    // The first reading, over all the tolerances, bounds both ends.
    let arms = two_arms();
    let inputs = [Ivl::new(2.9, 3.1), degrees(89.0, 91.0), Ivl::new(3.9, 4.1)];
    let first = |units: u64| {
        let mut budget = Budget::new(units);
        let stop = Stop::new();
        let found = arms.range(Measure::Distance, &inputs, GAP, &mut budget, &stop);
        found.unwrap()
    };
    assert_eq!(first(3).proved(), Ivl::whole());
    let four = first(4);
    assert!(4.81 < four.lowest.bound && four.lowest.bound < 4.819256);
    assert!(5.183014 < four.highest.bound && four.highest.bound < 5.19);
    assert_eq!((four.lowest.reached, four.highest.reached), (None, None));

    // A budget others have used from counts what is left.
    let mut budget = Budget::new(1000);
    budget.record(1000 - units + 1);
    let inputs = [degrees(40.0, 50.0), Ivl::from(100.0)];
    let short = arm.verdict(across, &inputs, limits, 0.0, &mut budget, &Stop::new());
    assert!(matches!(short, Ok(Verdict::Undecided(_))));
}

/// 100 mm turned twice about one axis reach 100 wherever the turns cancel, along a line of the two.
/// The search for that end divides all along it, and ends when it has as many parts as it may keep,
/// whatever the budget. [`MAX_PARTS`] are reached in the same way, after 750,000 units.
#[test]
fn a_search_with_too_many_parts_ends_with_its_gap_open() {
    let turns = chain(&[turn(Z, 0), turn(Z, 1), shift(X, 2)], 3);
    let inputs = [degrees(-5.0, 7.0), degrees(-6.0, 5.0), Ivl::from(100.0)];
    let ask = |most_parts: usize, limits: Option<Ivl>| {
        let mut budget = Budget::unlimited();
        let ask = search::Ask {
            chain: &turns,
            question: Measure::Along(X).question().unwrap(),
            limits,
            gap: GAP,
            most_parts,
        };
        let found = ask.run(&inputs, &mut budget, &Stop::new()).unwrap();
        match limits {
            None => (Verdict::Undecided(found.range()), budget.used()),
            Some(_) => (found.verdict(), budget.used()),
        }
    };
    let mut before = f64::INFINITY;
    for most_parts in [2, 16, 128, 1024] {
        let (Verdict::Undecided(found), units) = ask(most_parts, None) else {
            panic!("a range is no verdict");
        };
        // The other end is at the corner where both turns are farthest one way. It takes few parts.
        let corner = 100.0 * fmath::cos(rad(12.0));
        assert!(found.lowest.bound <= corner);
        if most_parts >= 128 {
            assert_extreme(&found.lowest, corner, 1e-12);
        }
        let gap = found.highest.gap();
        assert!(found.highest.bound >= 100.0 && GAP < gap && gap < before);
        // Three readings a part of four units each: the work ends with the parts, not a budget.
        assert!(units < 100 * most_parts as u64, "{units}");
        before = gap;
    }
    // A limit inside the gap left open is neither kept nor broken.
    let limits = Ivl::new(0.0, 100.0 + 0.5 * before);
    let (open, _) = ask(1024, Some(limits));
    assert!(matches!(open, Verdict::Undecided(_)), "{open:?}");
}

/// Of two zeros a platform may take either for the larger. The middle of a range between them has
/// one sign everywhere.
#[test]
fn the_middle_between_two_zeros_has_one_sign() {
    let arm = chain(&[shift(X, 0)], 1);
    for (lo, hi, middle) in [(-0.0, 0.0, 0.0f64), (0.0, -0.0, 0.0), (-0.0, -0.0, -0.0)] {
        let (found, _) = range(&arm, Measure::Distance, &[Ivl::new(lo, hi)]);
        assert_eq!(at(&found.highest)[0].to_bits(), middle.to_bits());
    }
}

#[test]
fn a_set_stop_ends_the_search() {
    let arms = two_arms();
    let inputs = [Ivl::new(2.9, 3.1), degrees(89.0, 91.0), Ivl::new(3.9, 4.1)];
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let found = arms.range(Measure::Distance, &inputs, GAP, &mut budget, &stop);
    assert_eq!(found, Err(ChainError::Stopped));
    assert_eq!(ChainError::Stopped.kind(), ErrorKind::Cancelled);
    assert_eq!(budget.used(), 4);
    let limits = Ivl::new(0.0, 5.2);
    let asked = arms.verdict(Measure::Distance, &inputs, limits, GAP, &mut budget, &stop);
    assert_eq!(asked, Err(ChainError::Stopped));
    assert_eq!(budget.used(), 8);
}

/// The highest is exactly the limit: no rounded proof can tell it from one just past it.
#[test]
fn a_result_on_its_limit_is_undecided() {
    let arm = chain(&[turn(Z, 0), shift(X, 1)], 2);
    let along = Measure::Along(X);
    let inputs = [degrees(-1.0, 1.0), Ivl::from(100.0)];
    let open = verdict(&arm, along, &inputs, Ivl::new(0.0, 100.0));
    let Verdict::Undecided(found) = &open else {
        panic!("the limit itself is not proved: {open:?}");
    };
    assert!(found.highest.bound > 100.0 && found.highest.gap() < 1e-9);
    let wider = verdict(&arm, along, &inputs, Ivl::new(0.0, 100.001));
    assert!(matches!(wider, Verdict::Within(_)), "{wider:?}");
    // A turn too large to reduce proves only that the end stays on its circle.
    let far = [Ivl::from(1e300), Ivl::from(100.0)];
    let open = verdict(&arm, along, &far, Ivl::new(-50.0, 50.0));
    assert!(matches!(open, Verdict::Undecided(_)), "{open:?}");
}

/// The point (1.1, 1.1, 1.1) 1e308 lies 1.1 √3 = 1.9 times 1e308 along the diagonal, past the
/// largest number, 1.8e308. That it is past it is proved, and so that it breaks any finite limit on
/// its side; how far past is not, so no gap is finite, and none is NaN.
#[test]
fn a_result_past_the_largest_number_is_proved_past_it_and_no_further() {
    let far = Affine::translation(Vec3::splat(1.1e308));
    let still = chain(&[Link::Fixed(far)], 0);
    let (inf, most) = (f64::INFINITY, f64::MAX);
    for (way, past, open) in [
        (1.0, Ivl::new(most, inf), Ivl::new(-1.0, inf)),
        (-1.0, Ivl::new(-inf, -most), Ivl::new(-inf, 1.0)),
    ] {
        let along = Measure::Along(Vec3::splat(way));
        let (found, _) = range(&still, along, &[]);
        assert_eq!(found.proved(), past);
        assert_eq!(found.highest.gap(), f64::INFINITY);
        assert_eq!(found.lowest.gap(), f64::INFINITY);
        assert_eq!(still.effects(along, &[]), Err(ChainError::TooLarge));
        let broken = verdict(&still, along, &[], Ivl::new(-1.0, 1.0));
        let Verdict::Outside(at) = &broken else {
            panic!("the limits are broken: {broken:?}");
        };
        assert_eq!(at.value, past);
        // With no limit on its side it is within, and a limit at the largest number is not decided.
        let within = verdict(&still, along, &[], open);
        assert!(matches!(within, Verdict::Within(_)), "{within:?}");
        let edge = verdict(&still, along, &[], Ivl::new(-most, most));
        assert!(matches!(edge, Verdict::Undecided(_)), "{edge:?}");
    }
    // At the largest number itself the enclosure reaches past it: the gap is infinite, not NaN.
    let last = chain(&[Link::Fixed(Affine::translation(X * -f64::MAX))], 0);
    let (found, _) = range(&last, Measure::Along(X), &[]);
    for extreme in [&found.lowest, &found.highest] {
        assert_eq!(extreme.gap(), f64::INFINITY, "{extreme:?}");
    }
    // The widest finite ranges prove nothing either, and end with the budget.
    let arms = two_arms();
    let widest = [Ivl::new(-f64::MAX, f64::MAX); 3];
    let mut budget = Budget::new(20_000);
    for measure in [Measure::Along(X), Measure::Distance] {
        let found = arms
            .range(measure, &widest, GAP, &mut budget, &Stop::new())
            .unwrap();
        assert_eq!(found.highest.bound, f64::INFINITY);
        assert_eq!(found.highest.gap(), f64::INFINITY);
        // The distance is at least 0, which these ranges reach.
        assert!(matches!(found.lowest.bound, f64::NEG_INFINITY | 0.0));
        if measure != Measure::Distance {
            assert_eq!(found.lowest.gap(), f64::INFINITY);
        }
    }
    let huge = [f64::MAX, 0.0, f64::MAX];
    let along = Measure::Along(X);
    assert_eq!(arms.effects(along, &huge), Err(ChainError::TooLarge));
    assert_eq!(arms.placements(&huge), Err(ChainError::TooLarge));
}

#[test]
fn a_chain_of_no_links_ends_where_it_starts() {
    let none = chain(&[], 0);
    assert_eq!(none.placements(&[]), Ok(Vec::new()));
    let (found, units) = range(&none, Measure::Distance, &[]);
    assert!(found.proved().lo == 0.0 && found.proved().hi < 1e-100);
    assert_eq!(units, 3);
}

/// A chain drawn from a seed, the ranges of its inputs and its measures.
struct Drawn {
    chain: Chain,
    inputs: Vec<Ivl>,
    measures: Vec<Measure>,
}

/// A chain of 2 to 7 links and 2 to 4 inputs, some shared: lengths of 5 to 55 mm to within up to
/// 1 mm, angles anywhere to within up to 0.35 rad. In the plane every shift is in it and every turn
/// about its normal; in space the axes, the fixed placements and the measures point anywhere.
fn drawn(r: &mut Rng, plane: bool) -> Drawn {
    let count = 2 + (r.next_u64() % 3) as usize;
    // Even inputs are lengths, odd ones angles.
    let inputs: Vec<Ivl> = (0..count)
        .map(|i| {
            let (mid, half) = if i % 2 == 0 {
                (
                    30.0 + 25.0 * r.next_signed_unit(),
                    r.next_signed_unit().abs(),
                )
            } else {
                (PI * r.next_signed_unit(), 0.35 * r.next_signed_unit().abs())
            };
            Ivl::new(mid - half, mid + half)
        })
        .collect();
    let flat = if plane { 0.0 } else { 1.0 };
    let any = |r: &mut Rng| {
        Vec3::new(
            r.next_signed_unit(),
            r.next_signed_unit(),
            r.next_signed_unit() * flat,
        ) * 3.0
            + X * 0.01
    };
    let normal = |r: &mut Rng| {
        if plane {
            Z * r.next_signed_unit()
        } else {
            any(r)
        }
    };
    let place = |r: &mut Rng| Point3::ORIGIN + any(r) * 10.0;
    let links: Vec<Link> = (0..2 + r.next_u64() % 6)
        .map(|_| match r.next_u64() % 5 {
            0 => Link::Fixed(
                Affine::rotation(place(r), normal(r), PI * r.next_signed_unit()).unwrap()
                    * Affine::translation(any(r)),
            ),
            1 | 2 => shift(any(r), 2 * (r.next_u64() as usize % count.div_ceil(2))),
            _ => turn(normal(r), 1 + 2 * (r.next_u64() as usize % (count / 2))),
        })
        .collect();
    let measures = vec![
        Measure::Along(any(r)),
        Measure::Distance,
        Measure::Angle {
            end: any(r),
            start: any(r),
        },
        Measure::AxisOffset {
            end: line(place(r), any(r)),
            station: 40.0 * r.next_signed_unit(),
            start: line(place(r), any(r)),
        },
    ];
    Drawn {
        chain: chain(&links, count),
        inputs,
        measures,
    }
}

/// Values of the inputs: every combination of `steps` even places in each range, then as many
/// drawn anywhere in them.
fn samples(r: &mut Rng, inputs: &[Ivl], steps: usize) -> Vec<Vec<f64>> {
    let place = |range: &Ivl, t: f64| (range.lo + (range.hi - range.lo) * t).min(range.hi);
    let count = steps.pow(inputs.len() as u32);
    let grid = (0..count).map(|corner| {
        let mut rest = corner;
        inputs
            .iter()
            .map(|range| {
                let step = rest % steps;
                rest /= steps;
                place(range, step as f64 / (steps - 1) as f64)
            })
            .collect()
    });
    let mut all: Vec<Vec<f64>> = grid.collect();
    all.extend((0..count).map(|_| {
        inputs
            .iter()
            .map(|range| place(range, 0.5 + 0.5 * r.next_signed_unit()))
            .collect::<Vec<f64>>()
    }));
    all
}

/// The rounding of [`seen`]: a chain here reaches at most some 500 mm, and an angle near 0 or a half
/// turn is `atan2`'s of a sine rounded at 1e-16.
const SEEN: f64 = 1e-11;

/// The units a question of the random chains gets: over 60 times what nine in ten of them take.
const ENOUGH: u64 = 100_000;

/// Every proved range holds a dense sample of its chain, with work enough and with too little, and
/// each end is reached by the inputs it names. Returns how many of the ranges stayed open.
fn ranges_hold_dense_samples(seed: u64, plane: bool) -> usize {
    let mut r = Rng::new(seed);
    let mut open = 0;
    for round in 0..60 {
        let Drawn {
            chain,
            inputs,
            measures,
        } = drawn(&mut r, plane);
        let steps = [33, 33, 9, 5][inputs.len() - 1];
        let samples = samples(&mut r, &inputs, steps);
        for measure in measures {
            let ask = |units: u64| {
                let mut budget = Budget::new(units);
                let found = chain.range(measure, &inputs, GAP, &mut budget, &Stop::new());
                (found.unwrap(), budget.used())
            };
            let (found, units) = ask(ENOUGH);
            let (short, _) = ask(units / 3);
            let (proved, loose) = (found.proved(), short.proved());
            assert!(loose.lo <= proved.lo && proved.hi <= loose.hi);
            for values in &samples {
                let value = seen(&chain, measure, values);
                assert!(
                    proved.lo - SEEN <= value && value <= proved.hi + SEEN,
                    "{round}: {measure:?} at {values:?} is {value}, not in {proved:?}"
                );
            }
            if units > ENOUGH {
                open += 1;
            }
            for extreme in [&found.lowest, &found.highest] {
                let most = if units > ENOUGH { 1e-4 } else { 2.0 * GAP };
                assert!(extreme.gap() <= most, "{round}: {measure:?} {extreme:?}");
                for (value, input) in at(extreme).iter().zip(&inputs) {
                    assert!(input.lo <= *value && *value <= input.hi);
                }
                let value = extreme.reached.as_ref().unwrap().value;
                assert!(value.hi - value.lo < SEEN);
                assert!((seen(&chain, measure, at(extreme)) - value.mid()).abs() < SEEN);
            }
        }
    }
    open
}

/// Five of the 240 ranges are left open by at most 1e-4 when the work runs out: two turns about one
/// axis with nothing between them undo each other, so the extreme is taken along a whole curve of
/// the two inputs (or, where they share one, at every value of it).
#[test]
fn ranges_in_the_plane_hold_dense_samples() {
    assert_eq!(ranges_hold_dense_samples(522, true), 5);
}

#[test]
fn ranges_in_space_hold_dense_samples() {
    assert_eq!(ranges_hold_dense_samples(523, false), 0);
}

/// The effects against central differences of the placements, on random chains.
#[test]
fn effects_are_the_slopes_of_the_placements() {
    let mut r = Rng::new(524);
    let mut kinks = 0;
    for round in 0..400 {
        let Drawn {
            chain,
            inputs,
            measures,
        } = drawn(&mut r, round % 2 == 0);
        let values: Vec<f64> = inputs.iter().map(|range| range.mid()).collect();
        for measure in measures {
            let effects = match chain.effects(measure, &values) {
                Ok(effects) => effects,
                Err(ChainError::NoSlope) => {
                    kinks += 1;
                    continue;
                }
                Err(e) => panic!("{round}: {e}"),
            };
            let value = seen(&chain, measure, &values);
            assert!((effects.value.mid() - value).abs() < SEEN);
            // Near a place without a slope a difference of 1e-5 leaves the straight part.
            let bent = match measure {
                Measure::Along(_) => false,
                Measure::Distance | Measure::AxisOffset { .. } => value < 1.0,
                Measure::Angle { .. } => value < 0.05 || value > PI - 0.05,
            };
            if bent {
                continue;
            }
            for (i, effect) in effects.by_input.iter().enumerate() {
                let near = |by: f64| {
                    let mut values = values.clone();
                    values[i] += by;
                    seen(&chain, measure, &values)
                };
                let slope = (near(1e-5) - near(-1e-5)) / 2e-5;
                assert!(
                    (effect.mid() - slope).abs() < 1e-5,
                    "{round}: {measure:?} by {i}: {effect:?}, not {slope}"
                );
                assert!(effect.hi - effect.lo < 1e-9);
            }
        }
    }
    // Two directions of the plane that a chain leaves alike, or a turn about the start alone.
    assert!(kinks < 40, "{kinks}");
}

#[test]
fn hostile_chains_are_refused_by_name() {
    let refused = |links: Vec<Link>, inputs: usize| Chain::new(links, inputs).unwrap_err();
    assert_eq!(
        refused(vec![shift(X, 0); MAX_LINKS + 1], 1),
        ChainError::TooManyLinks { links: 257 }
    );
    assert_eq!(
        refused(Vec::new(), usize::MAX),
        ChainError::TooManyInputs { inputs: usize::MAX }
    );
    assert_eq!(
        refused(vec![shift(X, 0), turn(Z, 1)], 1),
        ChainError::NoSuchInput { link: 1, input: 1 }
    );
    // A length of 1e-13 is under what a direction is taken from, and the square of 1e200 past the
    // largest number.
    for axis in [Vec3::ZERO, X * 1e-13, Vec3::new(1e200, 1e200, 0.0)] {
        for link in [shift(axis, 0), turn(axis, 0)] {
            assert_eq!(refused(vec![link], 1), ChainError::LinkNoAxis { link: 0 });
        }
    }
    for bad in [f64::NAN, f64::INFINITY] {
        for link in [
            shift(Vec3::new(0.0, bad, 0.0), 0),
            turn(Vec3::splat(bad), 0),
            Link::Fixed(Affine::translation(X * bad)),
            Link::Fixed(Affine::from_axes(X, Y, Z * bad, Point3::ORIGIN)),
        ] {
            let made = refused(vec![shift(X, 0), link], 1);
            assert_eq!(made, ChainError::LinkNotFinite { link: 1 }, "{link:?}");
        }
    }
    for (x, y, z) in [
        // Stretched, mirrored, skewed, flat.
        (X * (1.0 + 1e-8), Y, Z),
        (X, Y, -Z),
        (X, Y + X * 1e-8, Z),
        (X, Y, Vec3::ZERO),
    ] {
        let place = Link::Fixed(Affine::from_axes(x, y, z, Point3::ORIGIN));
        assert_eq!(refused(vec![place], 0), ChainError::NotRigid { link: 0 });
    }
}

#[test]
fn hostile_questions_are_refused_by_name() {
    let arms = two_arms();
    let along = Measure::Along(X);
    let one = Ivl::from(1.0);
    let ask = |measure: Measure, inputs: &[Ivl], limits: Ivl, gap: f64| {
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let judged = arms.verdict(measure, inputs, limits, gap, &mut budget, &stop);
        // A refused question does no work, and the range refuses it alike.
        assert_eq!(budget.used(), 0);
        let error = judged.unwrap_err();
        if error != ChainError::Limits {
            let ranged = arms.range(measure, inputs, gap, &mut budget, &stop);
            assert_eq!(ranged, Err(error));
        }
        error
    };
    let count = ChainError::InputCount {
        expected: 3,
        given: 1,
    };
    assert_eq!(ask(along, &[one], one, GAP), count);
    assert_eq!(arms.placements(&[1.0]), Err(count));
    assert_eq!(arms.effects(along, &[1.0]), Err(count));
    for bad in [Ivl::whole(), Ivl::from(f64::NAN), Ivl::new(1.0, f64::NAN)] {
        let error = ask(along, &[one, bad, one], one, GAP);
        assert_eq!(error, ChainError::InputNotFinite { input: 1 });
        let error = arms.effects(along, &[1.0, 1.0, bad.hi]).unwrap_err();
        assert_eq!(error, ChainError::InputNotFinite { input: 2 });
    }
    let error = ask(along, &[one, one, Ivl::new(1.0, 0.0)], one, GAP);
    assert_eq!(error, ChainError::RangeReversed { input: 2 });
    for gap in [-1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(ask(along, &[one; 3], one, gap), ChainError::Gap);
    }
    for limits in [Ivl::new(1.0, 0.0), Ivl::new(f64::NAN, 1.0)] {
        let error = ask(along, &[one; 3], limits, GAP);
        assert_eq!(error, ChainError::Limits);
    }
    let axis = line(Point3::ORIGIN, X);
    let away = Line {
        origin: Point3::new(0.0, f64::NEG_INFINITY, 0.0),
        ..axis
    };
    let offset = |end: Line, station: f64, start: Line| Measure::AxisOffset {
        end,
        station,
        start,
    };
    for measure in [
        Measure::Along(X * f64::NAN),
        Measure::Angle {
            end: X * f64::INFINITY,
            start: X,
        },
        offset(axis, f64::NAN, axis),
        offset(away, 0.0, axis),
        offset(axis, 0.0, away),
    ] {
        let error = ask(measure, &[one; 3], one, GAP);
        assert_eq!(error, ChainError::MeasureNotFinite);
        assert_eq!(arms.effects(measure, &[1.0; 3]), Err(error));
    }
    for measure in [
        Measure::Along(Vec3::ZERO),
        Measure::Angle {
            end: X,
            start: Vec3::ZERO,
        },
    ] {
        let error = ask(measure, &[one; 3], one, GAP);
        assert_eq!(error, ChainError::MeasureNoDirection);
    }
}

#[test]
fn every_refusal_has_its_own_name_and_sentence() {
    let all = [
        ChainError::TooManyLinks { links: 300 },
        ChainError::TooManyInputs { inputs: 65 },
        ChainError::NoSuchInput { link: 1, input: 2 },
        ChainError::LinkNotFinite { link: 1 },
        ChainError::LinkNoAxis { link: 1 },
        ChainError::NotRigid { link: 1 },
        ChainError::MeasureNotFinite,
        ChainError::MeasureNoDirection,
        ChainError::InputCount {
            expected: 3,
            given: 2,
        },
        ChainError::InputNotFinite { input: 1 },
        ChainError::RangeReversed { input: 1 },
        ChainError::Limits,
        ChainError::Gap,
        ChainError::NoSlope,
        ChainError::TooLarge,
        ChainError::Stopped,
    ];
    for (i, error) in all.iter().enumerate() {
        assert!(error.name().starts_with("placement_chain_"));
        let cancelled = *error == ChainError::Stopped;
        assert_eq!(error.kind() == ErrorKind::Cancelled, cancelled);
        for other in &all[..i] {
            assert_ne!(error.name(), other.name());
            assert_ne!(error.to_string(), other.to_string());
        }
    }
    let links = all[0].to_string();
    assert!(links.contains("300") && links.contains("256"), "{links}");
}

/// A turn about the start changes no distance, however wide it is: its effect is 0 but for the 1e-300
/// an [`Ivl`] rounds 0 out by, and the links after it are set to their ends at once, as if it were
/// not there.
#[test]
fn a_wide_turn_about_the_start_costs_a_distance_nothing() {
    let skew = Vec3::new(1.0, -2.0, 0.5);
    let place = Affine::from_axes(Y, -X, Z, Point3::new(5.0, 1.0, 2.0));
    let arm = [shift(X, 1), turn(Z, 2), Link::Fixed(place), shift(Y, 3)];
    let mut led = vec![turn(skew, 0), turn(Y, 0)];
    led.extend(arm);
    let inputs = [
        degrees(-170.0, 160.0),
        Ivl::new(9.8, 10.2),
        degrees(28.0, 31.0),
        Ivl::new(3.9, 4.1),
    ];
    let (alone, without) = range(&chain(&arm, 4), Measure::Distance, &inputs);
    let led = chain(&led, 4);
    let (found, with) = range(&led, Measure::Distance, &inputs);
    // As many readings, of 7 units and not 5.
    assert_eq!(with * 5, without * 7);
    assert!((found.lowest.bound - alone.lowest.bound).abs() < 1e-13);
    assert!((found.highest.bound - alone.highest.bound).abs() < 1e-13);
    let read = led.effects(Measure::Distance, &[0.3, 10.0, 0.5, 4.0]);
    assert!(read.unwrap().by_input[0].mag() < 1e-290);
}

/// A placement rounded in its last digits stands for the turn nearest to it, and one that is out by
/// as much as [`RIGID`] allows for all that may be: the results say so by their width.
#[test]
fn a_fixed_placement_stands_for_the_turn_nearest_to_it() {
    let far = Measure::Along(X + Y);
    let place = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let placed = |place: Affine| {
        let links = [Link::Fixed(place), shift(X, 0)];
        chain(&links, 1).effects(far, &[1000.0]).unwrap().value
    };
    let exact = placed(place);
    assert!(exact.hi - exact.lo < 1e-10, "{exact:?}");
    let off = Affine::from_axes(
        place.x_axis() * (1.0 + 9e-10),
        place.y_axis(),
        place.z_axis(),
        Point3::ORIGIN,
    );
    let wide = placed(off);
    assert!(wide.lo < exact.lo && exact.hi < wide.hi);
    assert!((1e-6..1e-5).contains(&(wide.hi - wide.lo)), "{wide:?}");
    // The axes of the frame, turned a quarter, are taken as written.
    let quarter = Affine::from_axes(Y, -X, Z, Point3::ORIGIN);
    let links = [Link::Fixed(quarter), shift(Y, 0)];
    let read = chain(&links, 1).effects(Measure::Along(X), &[1000.0]);
    assert_holds(read.unwrap().value, -1000.0, 1e-11);
}
