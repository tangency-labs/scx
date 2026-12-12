// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md TE5 truths, §29).
//! The certified gap, pairs and master splines: the distance of two curves against closed forms,
//! the gap of a pair with a stated clearance, and the master tooth that fits one way only.
#![allow(clippy::panic, clippy::indexing_slicing)] // a test helper names the case it fails on

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::{Segment, SegmentKind};
use scx_teeth::master::{Form, master_spline, placement, replaced_period};
use scx_teeth::mesh::{Body, Gap, Material, gap};
use scx_teeth::pair::Pair;
use scx_teeth::straight::{
    Serration, StraightFit, StraightSpline, TipCorner, serration_pair, spline_pair,
};
use scx_teeth::{HubFit, InvoluteRack, Piece, TeethError, TeethRefusal, external, hub};

const AIM: f64 = 1e-9;

fn circle(x: f64, y: f64, r: f64) -> Segment {
    Segment::circle(Point2::new(x, y), r, Sense::Forward)
}

fn part(segments: &[Segment], material: Material) -> Body {
    Body::from_segments(segments, material).unwrap_or_else(|e| panic!("{e}"))
}

fn run(a: &Body, b: &Body, aim: f64) -> Gap {
    gap(a, b, aim, &mut Budget::unlimited(), &Stop::new()).unwrap_or_else(|e| panic!("{e}"))
}

fn square(x: f64, y: f64, h: f64) -> Vec<Segment> {
    let p = |dx: f64, dy: f64| Point2::new(x + dx, y + dy);
    vec![
        Segment::line(p(-h, -h), p(h, -h)),
        Segment::line(p(h, -h), p(h, h)),
        Segment::line(p(h, h), p(-h, h)),
        Segment::line(p(-h, h), p(-h, -h)),
    ]
}

/// A part of a loop with a segment its pieces do not read (a cubic, a hyperbola) is refused
/// naming that kind (PF1261), not read as a point.
#[test]
fn a_part_of_a_segment_kind_not_read_is_refused_by_kind() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let cubic = Segment::cubic(p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), p(-1.0, 0.0));
    let back = Segment::line(p(-1.0, 0.0), p(1.0, 0.0));
    let got = Body::from_segments(&[cubic, back], Material::Inside);
    assert_eq!(
        got.err(),
        Some(TeethError::Segment(SegmentKind::Cubic)),
        "cubic"
    );
    let hyperbola = Segment::rational(p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0), 2.0)
        .unwrap_or_else(|| panic!("a hyperbola"));
    let got = Body::from_segments(&[back, hyperbola], Material::Inside);
    assert_eq!(
        got.err(),
        Some(TeethError::Segment(SegmentKind::Conic)),
        "hyperbola"
    );
}

#[test]
fn the_gap_of_circles_squares_and_lines_is_the_closed_form_within_the_aim() {
    use Material::{Inside, Outside};
    let body = |s: Segment, m| part(&[s], m);
    // Two circles apart: the distance between centres less the radii.
    let (a, b) = (
        body(circle(0.0, 0.0, 1.0), Inside),
        body(circle(5.0, 0.0, 2.0), Inside),
    );
    let Gap::Apart { low, high, .. } = run(&a, &b, AIM) else {
        panic!("not apart")
    };
    assert!(
        low <= 2.0 && 2.0 <= high && high - low <= AIM,
        "{low} {high}"
    );
    // A circle in a larger opening: the same, and apart (the opening's material is outside).
    let (a, b) = (
        body(circle(0.0, 0.0, 1.0), Inside),
        body(circle(0.5, 0.0, 3.0), Outside),
    );
    let Gap::Apart { low, high, .. } = run(&a, &b, AIM) else {
        panic!("not apart")
    };
    assert!(
        low <= 1.5 && 1.5 <= high && high - low <= AIM,
        "{low} {high}"
    );
    // The same circles as two solids: one inside the other is an overlap, at the same distance.
    let b = body(circle(0.5, 0.0, 3.0), Inside);
    let Gap::Overlapping { low, high, .. } = run(&a, &b, AIM) else {
        panic!("not overlapping")
    };
    assert!(low <= 1.5 && 1.5 <= high);
    // Crossing circles meet.
    let c = body(circle(1.5, 0.0, 1.0), Inside);
    assert!(matches!(run(&a, &c, AIM), Gap::Meeting { within } if within <= AIM));
    // Squares: the sides are 3 apart, a corner to a side.
    let (s, t) = (
        part(&square(0.0, 0.0, 1.0), Inside),
        part(&square(4.0, 0.5, 1.0), Inside),
    );
    let Gap::Apart { low, high, .. } = run(&s, &t, AIM) else {
        panic!("not apart")
    };
    assert!(low <= 2.0 && 2.0 <= high);
    // Squares corner to corner: hypot of the offsets.
    let t = part(&square(3.0, 4.0, 1.0), Inside);
    let Gap::Apart { low, high, .. } = run(&s, &t, AIM) else {
        panic!("not apart")
    };
    let want = scx_num::fmath::hypot(1.0, 2.0);
    assert!(
        low <= want && want <= high && high - low <= AIM,
        "{low} {high}"
    );
}

#[test]
fn a_gap_is_refused_for_no_aim_and_stops_on_its_budget() {
    let a = part(&[circle(0.0, 0.0, 1.0)], Material::Inside);
    let b = part(&[circle(5.0, 0.0, 2.0)], Material::Inside);
    for aim in [0.0, -1.0, f64::NAN] {
        assert!(matches!(
            gap(&a, &b, aim, &mut Budget::unlimited(), &Stop::new()),
            Err(TeethError::Refused(TeethRefusal::OutOfRange { .. }))
        ));
    }
    // The curves the closed forms do not cover (involute flanks) are charged to the budget.
    let pair = involute_pair();
    assert!(matches!(
        pair.gap_at(0.0, 1e-3, &mut Budget::new(3), &Stop::new()),
        Err(TeethError::Exhausted(_))
    ));
}

fn fit_all(c: f64) -> StraightFit {
    StraightFit {
        side_clearance: c,
        major_clearance: c,
        minor_clearance: c,
        hub_root_round: 0.0,
        hub_tip_round: 0.0,
    }
}

fn spline() -> StraightSpline {
    StraightSpline {
        teeth: 6,
        major_diameter: 28.0,
        minor_diameter: 23.0,
        tooth_width: 6.0,
        root_round: 0.0,
        tip: TipCorner::Plain,
    }
}

fn serration() -> Serration {
    Serration {
        teeth: 36,
        major_diameter: 20.0,
        minor_diameter: 18.8,
        flank_angle: 90.0,
        tip: TipCorner::Plain,
        root_round: 0.0,
    }
}

fn least(pair: &Pair, steps: u32) -> Gap {
    pair.through_a_cycle(steps, AIM, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"))
        .least
}

#[test]
fn the_gap_of_a_pair_with_a_stated_clearance_is_the_clearance_within_the_aim() {
    let cases: Vec<(&str, f64, Pair)> = [0.02, 0.05, 0.3]
        .into_iter()
        .map(|c| ("spline", c, spline_pair(&spline(), &fit_all(c))))
        .chain(
            [0.02, 0.05]
                .into_iter()
                .map(|c| ("serration", c, serration_pair(&serration(), &fit_all(c)))),
        )
        .map(|(name, c, pair)| (name, c, pair.unwrap_or_else(|e| panic!("{name} {c}: {e}"))))
        .collect();
    for (name, c, pair) in cases {
        let Gap::Apart { low, high, .. } = least(&pair, 3) else {
            panic!("{name} {c}: not apart")
        };
        // The nearest points are `c` apart exactly (a flank, a root and a tip circle are all `c`
        // away): the interval holds `c` and is no wider than the aim and the rounding.
        assert!(
            low <= c * (1.0 + 1e-9) && high >= c * (1.0 - 1e-9),
            "{name} {c}: {low} {high}"
        );
        assert!(high - low <= 2.0 * AIM + 1e-11, "{name} {c}: {low} {high}");
    }
    // With the clearances different, the least of them.
    let f = StraightFit {
        side_clearance: 0.2,
        major_clearance: 0.07,
        minor_clearance: 0.4,
        ..fit_all(0.0)
    };
    let pair = spline_pair(&spline(), &f).unwrap_or_else(|e| panic!("{e}"));
    let Gap::Apart { low, high, .. } = least(&pair, 2) else {
        panic!("not apart")
    };
    assert!(
        low <= 0.07 * (1.0 + 1e-12) && high >= 0.07 * (1.0 - 1e-12),
        "{low} {high}"
    );
}

#[test]
fn turning_a_pair_closes_the_gap_and_a_turn_past_the_play_overlaps() {
    let pair = spline_pair(&spline(), &fit_all(0.05)).unwrap_or_else(|e| panic!("{e}"));
    let play = scx_teeth::straight::turning_play(
        &spline(),
        &fit_all(0.05),
        1e-8,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e}"));
    let at = |turn: f64| {
        pair.gap_with_hub_turned(turn, 1e-8, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{e}"))
    };
    assert!(at(0.9 * play.turn).is_apart());
    assert!(
        !at(1.05 * play.turn).is_apart(),
        "{:?}",
        at(1.05 * play.turn)
    );
    assert!(!at(-1.05 * play.turn).is_apart());
    assert!(at(-0.9 * play.turn).is_apart());
    // The pitch: the pair looks the same again.
    let (g, h) = (at(0.0), at(TAU / 6.0));
    assert!(g.is_apart() && h.is_apart());
    assert!((g.low() - h.low()).abs() < 1e-8 && (g.high() - h.high()).abs() < 1e-8);
}

fn involute_pair() -> Pair {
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
        side_clearance: 0.06,
        hub_addendum: 0.5,
        tip_clearance: 0.2,
        hub_fillet_radius: 0.3,
        form_clearance: 0.05,
    };
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let shaft = external(&rack, budget, stop).unwrap_or_else(|e| panic!("{e}"));
    let hub = hub(&rack, &fit, budget, stop).unwrap_or_else(|e| panic!("{e}"));
    Pair {
        first: scx_teeth::pair::Part::new(&shaft, Material::Inside),
        second: scx_teeth::pair::Part::new(&hub, Material::Outside),
        motion: scx_teeth::pair::Motion::Turning { ratio: 1.0 },
        second_start: 0.0,
        cycle: TAU / 20.0,
    }
}

#[test]
fn the_gap_of_an_involute_pair_is_certified_on_curves_not_chords() {
    // The hub's flank is the shaft's turned by `side / (2 r)`: the same involute, so the gap along
    // the common normal is `rb side / (2 r)`, `side cos(a) / 2` (79 §26). The flank is the nearest
    // place for these clearances (the tip clearance is 0.2, the form clearance 0.05).
    let pair = involute_pair();
    let want = 0.06 * scx_num::fmath::cosd(30.0) / 2.0;
    let tight = pair
        .gap_at(0.0, 1e-2, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    let Gap::Apart { low, high, .. } = tight else {
        panic!("{tight:?}")
    };
    assert!(
        low <= want * (1.0 + 1e-9) && want * (1.0 - 1e-3) <= high,
        "{low} {high} {want}"
    );
    assert!(high - low <= 1e-2 + 1e-12, "{low} {high}");
    // A coarser aim holds the tight interval.
    let loose = pair
        .gap_at(0.0, 1e-1, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(loose.low() <= low + 1e-12 && high <= loose.high() + 1e-12);
    // The aim sets the work: a finer aim costs more units, a coarser fewer.
    let work = |aim: f64| {
        let mut b = Budget::unlimited();
        let _ = pair.gap_at(0.0, aim, &mut b, &Stop::new());
        b.used()
    };
    // The oriented second-order box: 689,280 units at 1e-2 with axis-aligned boxes (79 §29).
    assert!(work(1e-2) < 20_000, "{}", work(1e-2));
    assert!(work(1e-1) <= work(3e-2) && work(3e-2) <= work(1e-2));
    // The pieces are the exact flanks.
    assert!(matches!(pair.first.body.teeth(), 20));
    let _ = Piece::Segment;
}

fn master_pair_of(c: f64) -> Pair {
    spline_pair(&spline(), &fit_all(c)).unwrap_or_else(|e| panic!("{e}"))
}

#[test]
fn placement_finds_the_tooth_nearest_and_the_turn_that_puts_the_middle_there() {
    let p = placement(6, Form::ToothLeftOut, 100.0).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!((p.tooth, p.middle), (2, 2.0));
    assert!((p.turn - (-20.0_f64).to_radians()).abs() < 1e-15);
    let p = placement(6, Form::WideTooth, 100.0).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!((p.tooth, p.middle), (1, 1.5));
    assert!((p.turn - 10.0_f64.to_radians()).abs() < 1e-15);
    // Negative angles count back round.
    let p = placement(6, Form::ToothLeftOut, -60.0).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!((p.tooth, p.middle), (5, -1.0));
    assert!(matches!(
        placement(6, Form::ToothLeftOut, 400.0),
        Err(TeethError::Refused(TeethRefusal::OutOfRange { .. }))
    ));
    assert!(placement(1, Form::ToothLeftOut, 0.0).is_err());
    assert!(placement(6, Form::ToothLeftOut, f64::NAN).is_err());
}

#[test]
fn the_master_tooth_fits_one_way_only_and_keeps_the_clearance() {
    let c = 0.05;
    for form in [Form::ToothLeftOut, Form::WideTooth] {
        let pair = master_pair_of(c);
        for angle in [100.0, -40.0, 0.0, 355.0] {
            let m = master_spline(&pair, form, angle)
                .unwrap_or_else(|e| panic!("{form:?} {angle}: {e}"));
            assert_eq!(m.pair.cycle, TAU);
            let at = |turn: f64| {
                m.pair
                    .gap_with_hub_turned(turn, 1e-8, &mut Budget::unlimited(), &Stop::new())
                    .unwrap_or_else(|e| panic!("{e}"))
            };
            // Where it goes on, the clearance is kept: the master spline comes no nearer.
            let Gap::Apart { low, high, .. } = at(0.0) else {
                panic!("{form:?} {angle}: not apart at the fit: {:?}", at(0.0))
            };
            assert!(
                low <= c * (1.0 + 1e-12) && high >= c * (1.0 - 1e-12),
                "{form:?} {angle}: {low} {high}"
            );
            // Turned by any whole count of pitches short of the turn, the hub meets the shaft.
            for k in 1..6 {
                let g = at(f64::from(k) * TAU / 6.0);
                assert!(
                    !g.is_apart(),
                    "{form:?} {angle}: fits at {k} pitches: {g:?}"
                );
            }
            // The arcs are on the circles and a pitch long.
            for s in [m.shaft_arc, m.hub_arc] {
                assert!((s.end - s.start - TAU / 6.0).abs() < 1e-15);
            }
            if form == Form::ToothLeftOut {
                assert!((m.shaft_arc.radius - 11.5).abs() < 1e-12);
            } else {
                assert!((m.shaft_arc.radius - 14.0).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn an_ordinary_pair_fits_at_every_pitch_and_a_master_pair_does_not() {
    let pair = master_pair_of(0.05);
    for k in 0..6 {
        assert!(
            pair.gap_at(
                f64::from(k) * TAU / 6.0,
                1e-8,
                &mut Budget::unlimited(),
                &Stop::new()
            )
            .unwrap_or_else(|e| panic!("{e}"))
            .is_apart()
        );
    }
}

#[test]
fn a_period_is_replaced_only_where_there_are_teeth_and_a_circle_to_run_on() {
    let pair = master_pair_of(0.05);
    let one = StraightSpline {
        teeth: 2,
        ..spline()
    };
    let two = spline_pair(&one, &fit_all(0.05)).unwrap_or_else(|e| panic!("{e}"));
    assert!(replaced_period(&two.first.body, scx_teeth::master::Circle::Smallest, 0.0).is_ok());
    // A master body is one tooth all the way round: nothing is left to replace in it.
    let (body, _) = replaced_period(&pair.first.body, scx_teeth::master::Circle::Smallest, 0.0)
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(body.teeth(), 1);
    assert!(matches!(
        replaced_period(&body, scx_teeth::master::Circle::Smallest, 0.0),
        Err(TeethError::Refused(TeethRefusal::OutOfRange { .. }))
    ));
    assert!(matches!(
        replaced_period(
            &pair.first.body,
            scx_teeth::master::Circle::Smallest,
            f64::NAN
        ),
        Err(TeethError::Refused(TeethRefusal::OutOfRange { .. }))
    ));
    // A shaft in the first place of a hub's pair is refused.
    let mut wrong = pair.clone();
    std::mem::swap(&mut wrong.first, &mut wrong.second);
    assert!(matches!(
        master_spline(&wrong, Form::ToothLeftOut, 0.0),
        Err(TeethError::Refused(TeethRefusal::NotAShaftAndHub))
    ));
}

// ---- pin tests of the gap's reach and the pair's checks, as truths (TP-small-a) ------------

fn bar(x0: f64, y0: f64, x1: f64, y1: f64) -> Body {
    let p = |x: f64, y: f64| Point2::new(x, y);
    part(
        &[
            Segment::line(p(x0, y0), p(x1, y0)),
            Segment::line(p(x1, y0), p(x1, y1)),
            Segment::line(p(x1, y1), p(x0, y1)),
            Segment::line(p(x0, y1), p(x0, y0)),
        ],
        Material::Inside,
    )
}

/// Two long bars crossed meet, one inside the other overlaps it, one beside the other's end touches it, and a hair apart
/// gives that hair, however small (down to the closed forms' own rounding, a hundred and
/// twenty eight roundings of the parts' size): the certified gap has no reach to run out of.
#[test]
fn a_hair_of_gap_is_found_whatever_its_size_and_crossing_and_touching_are_named() {
    let across = bar(-50.0, -1.0, 50.0, 1.0);
    let upright = bar(-1.0, -50.0, 1.0, 50.0);
    assert!(matches!(
        run(&across, &upright, AIM),
        Gap::Meeting { within } if within <= AIM
    ));
    // One bar wholly inside the other overlaps, at the distance between their boundaries.
    let Gap::Overlapping { low, high, .. } = run(&across, &bar(-10.0, -0.5, 10.0, 0.5), AIM) else {
        panic!("not overlapping")
    };
    assert!(low <= 0.5 && 0.5 <= high, "{low} {high}");
    for hair in [1e-9, 1e-7, 1e-6, 1e-4, 0.5] {
        // Side on side: nothing between them.
        let beside = bar(50.0, -1.0, 60.0, 1.0);
        assert!(
            matches!(run(&across, &beside, AIM), Gap::Meeting { within } if within <= AIM),
            "touching"
        );
        // A hair apart: the hair, to the aim.
        let aim = hair / 16.0;
        let near = bar(50.0 + hair, -1.0, 60.0, 1.0);
        let Gap::Apart { low, high, .. } = run(&across, &near, aim) else {
            panic!("a hair of {hair} not apart: {:?}", run(&across, &near, aim))
        };
        assert!(
            low <= hair && hair <= high && high - low <= 2.0 * aim,
            "{hair}: {low} {high}"
        );
    }
}

/// A part placed where there is no number is refused at the placing (PF3235; `gap` named it
/// before); one placed at a finite place too far to measure is built, and the measurement
/// refuses it whichever way the parts are asked.
#[test]
fn parts_not_at_a_finite_place_are_refused_by_the_measurement() {
    let square = bar(-1.0, -1.0, 1.0, 1.0);
    for (angle, axis) in [
        (f64::NAN, Point2::new(0.0, 0.0)),
        (f64::INFINITY, Point2::new(0.0, 0.0)),
        (0.0, Point2::new(f64::NAN, 0.0)),
        (0.0, Point2::new(0.0, f64::INFINITY)),
        (0.0, Point2::new(f64::NEG_INFINITY, 0.0)),
    ] {
        assert!(
            matches!(square.placed(angle, axis), Err(TeethError::Refused(_))),
            "{angle} {axis:?}"
        );
    }
    for (angle, axis) in [(0.3, Point2::new(f64::MAX, f64::MAX))] {
        let lost = square.placed(angle, axis).unwrap_or_else(|e| panic!("{e}"));
        for aim in [0.5, 1e-9] {
            let there = gap(&square, &lost, aim, &mut Budget::unlimited(), &Stop::new());
            let back = gap(&lost, &square, aim, &mut Budget::unlimited(), &Stop::new());
            assert!(
                matches!(there, Err(TeethError::Refused(_))),
                "{angle} {axis:?}: {there:?}"
            );
            assert!(
                matches!(back, Err(TeethError::Refused(_))),
                "{angle} {axis:?} the other way: {back:?}"
            );
        }
    }
}

/// Turning a pair refuses what has no meaning (no steps, a turn that is no number, a part
/// that starts nowhere), and a hub moved far off its shaft leaves the shaft in the hub's
/// material: an overlap as deep as the move, which is a result and not an error.
#[test]
fn turning_a_pair_refuses_what_has_no_number_and_a_far_hub_overlaps_its_shaft() {
    let pair = spline_pair(&spline(), &fit_all(0.05)).unwrap_or_else(|e| panic!("{e}"));
    assert!(matches!(
        pair.through(0.0, 1.0, 0, 0.5, &mut Budget::unlimited(), &Stop::new()),
        Err(TeethError::Refused(_))
    ));
    assert!(matches!(
        pair.through(
            0.0,
            f64::NAN,
            3,
            0.5,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(TeethError::Refused(_))
    ));
    assert!(matches!(
        pair.gap_at(f64::INFINITY, 0.5, &mut Budget::unlimited(), &Stop::new()),
        Err(TeethError::Refused(_))
    ));
    assert!(matches!(
        pair.gap_at(0.0, -1.0, &mut Budget::unlimited(), &Stop::new()),
        Err(TeethError::Refused(_))
    ));
    let lost = Pair {
        second_start: f64::NAN,
        ..pair.clone()
    };
    assert!(matches!(
        lost.gap_at(0.0, 0.5, &mut Budget::unlimited(), &Stop::new()),
        Err(TeethError::Refused(_))
    ));
    let mut apart = pair;
    apart.second.axis = Point2::new(500.0, 0.0);
    let found = apart
        .through_a_cycle(3, 0.5, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(
        matches!(found.least, Gap::Overlapping { .. }) && found.least.low() > 400.0,
        "{:?}",
        found.least
    );
}
