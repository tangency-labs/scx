// Written for solidcorex. Apache-2.0.
//! A new loft that leaves an end at an angle, with a strength, square or drafted, through three or more
//! curved sections on parallel planes, is spaced by points on the sections' curves as one with free ends
//! is (#4009, `docs/17-loft-decisions.md`).
//!
//! The volumes are worked out by hand apart from the kernel: through circles on one axis the wall is a
//! profile `(r, z)` turned round it, the cubic (or, past a square end of order 2, the quartic) spline
//! through the sections at the distances between the circles, its end slopes as the ends ask.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_curve::{Circle, Curve};
use scx_make::loft::{
    End, Leave, LeaveRule, Loft, LoftEnd, LoftError, LoftRefusal, LoftRules, Section, loft,
    loft_sheet_by, loft_uncapped,
};
use scx_make::{MakeError, PatchSide};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_record::write_text;

const NEW: LoftRules = LoftRules::for_new_loft();
const SAVED: LoftRules = LoftRules::as_saved();
/// What a loft made by solidcore is made again by.
const PINS: LoftRules = SAVED
    .with_curve_spacing(true)
    .with_cubic_ends(true)
    .with_curve_spacing_at_ends(true);
/// What version 0.11.0 stored with a new loft, each rule by its name: `curve_spacing` was for free ends
/// alone there.
const STORED_BY_0_11: LoftRules = SAVED
    .with_steady_halves(true)
    .with_curve_spacing(true)
    .with_cubic_ends(true)
    .with_whole_curves(true)
    .with_own_walls(true);

type Ends = [LoftEnd; 2];

fn leave(degrees: f64, strength: f64) -> LoftEnd {
    LoftEnd::Leave(Leave {
        angle: degrees.to_radians(),
        strength,
    })
}

const fn square(weight: f64, order: usize) -> LoftEnd {
    LoftEnd::Square { weight, order }
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn on(r: f64, turn: f64) -> Point2 {
    Point2::new(r * fmath::cos(turn), r * fmath::sin(turn))
}

/// The circle of radius `r` in `arcs` arcs, the first from the angle `from`.
fn circle(frame: Frame, r: f64, arcs: u32, from: f64) -> Section {
    let at = |k: u32| on(r, from + TAU * f64::from(k % arcs) / f64::from(arcs));
    let sides = match arcs {
        1 => vec![Segment::circle_seamed_at(Point2::ORIGIN, r, at(0), Sense::Forward).unwrap()],
        n => (0..n)
            .map(|k| Segment::arc(Point2::ORIGIN, at(k), at(k + 1), Sense::Forward))
            .collect(),
    };
    Section::new(frame, sides)
}

fn stack(r: &[f64], z: &[f64], arcs: u32, from: f64) -> Vec<Section> {
    let each = r.iter().zip(z);
    each.map(|(&r, &z)| circle(level(z), r, arcs, from))
        .collect()
}

fn made(sections: &[Section], how: &Loft) -> Result<Brep, MakeError> {
    let doc = Document::default();
    Ok(loft(sections, how, &mut PlainCx::new().cx(&doc))?.body)
}

fn solid(sections: &[Section], [start, end]: Ends, rules: LoftRules) -> Result<Brep, MakeError> {
    made(sections, &Loft::new(rules).with_ends(start, end))
}

/// The volume of `body`, which the full check finds nothing in.
#[track_caller]
fn volume_of(body: &Brep) -> f64 {
    let doc = Document::default();
    let found = check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    let within = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    volume(body, within, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[track_caller]
fn area_of(body: &Brep) -> f64 {
    let (accuracy, budget) = (RelAccuracy::new(1e-9).unwrap(), &mut Budget::unlimited());
    area(body, accuracy, &mut Scratch::new(), budget, &Stop::new())
        .unwrap()
        .value
}

fn is(got: f64, expected: f64, what: &str) {
    assert!(
        (got / expected - 1.0).abs() < 1e-9,
        "{what}: {got}, expected {expected}"
    );
}

const FREE: LoftEnd = LoftEnd::Free;
const THREE: [&[f64]; 2] = [&[20.0, 10.0, 20.0], &[0.0, 5.0, 40.0]];
const FOUR: [&[f64]; 2] = [&[20.0, 10.0, 14.0, 20.0], &[0.0, 5.0, 25.0, 40.0]];
const FIVE: [&[f64]; 2] = [
    &[12.0, 16.0, 9.0, 14.0, 10.0],
    &[0.0, 10.0, 31.0, 40.0, 60.0],
];

/// Circles through which every kind of end is built, with the volume by hand. Solidcore gives the
/// first and the third.
fn by_hand() -> Vec<([&'static [f64]; 2], Ends, f64)> {
    let draft = LoftEnd::Drafted {
        angle: 10_f64.to_radians(),
        weight: 1.0,
        order: 1,
    };
    vec![
        (THREE, [leave(0.0, 1.2), FREE], 17_998.964_949),
        (THREE, [leave(0.0, 0.5), FREE], 14_008.253_263),
        (THREE, [leave(10.0, 1.0), FREE], 16_785.335_929),
        (THREE, [leave(-10.0, 1.0), FREE], 16_278.621_107),
        (THREE, [FREE, leave(20.0, 1.0)], 21_748.906_893),
        (THREE, [leave(10.0, 1.0); 2], 19_268.299_535),
        (FOUR, [leave(0.0, 1.2), FREE], 24_507.762_588),
        (FOUR, [square(1.0, 1); 2], 25_690.882_618),
        (FOUR, [draft, FREE], 26_797.354_359),
        (FIVE, [leave(10.0, 1.0); 2], 36_405.711_599),
        (FIVE, [square(1.0, 1), FREE], 36_913.492_692),
        (FIVE, [square(2.5, 1), FREE], 34_165.527_866),
        (FIVE, [square(1.0, 2); 2], 30_581.729_821),
        (FIVE, [square(1.0, 3); 2], 32_323.463_125),
        (FIVE, [draft, FREE], 36_595.381_161),
    ]
}

/// Each loft has the volume by hand, drawn whole and in parts, started at the places holes and bosses
/// have their seam, and the other way up.
#[test]
fn a_new_loft_with_conditioned_ends_is_spaced_by_its_circles() {
    for ([r, z], ends, expected) in by_hand() {
        for (arcs, from) in [(1, 0.0), (1, 0.6131), (2, 1.226), (3, 1.9), (4, TAU / 4.0)] {
            let got = volume_of(&solid(&stack(r, z, arcs, from), ends, NEW).unwrap());
            is(got, expected, &format!("{r:?} {ends:?} {arcs} {from}"));
        }
        let last = z[z.len() - 1];
        let back: Vec<f64> = r.iter().rev().copied().collect();
        let down: Vec<f64> = z.iter().rev().map(|z| last - z).collect();
        let [start, end] = ends;
        let got = volume_of(&solid(&stack(&back, &down, 1, 0.0), [end, start], NEW).unwrap());
        is(got, expected, &format!("{r:?} {ends:?} upside down"));
        // the sections given from the last to the first
        let mut turned = stack(r, z, 1, 0.0);
        turned.reverse();
        let got = volume_of(&solid(&turned, [end, start], NEW).unwrap());
        is(got, expected, &format!("{r:?} {ends:?} last first"));
    }
}

/// A loft made before keeps the spacing by the control points, also one that 0.11.0 stored with
/// `curve_spacing`; with free ends that one is spaced by its curves, as it was.
#[test]
fn a_saved_loft_with_conditioned_ends_keeps_its_spacing() {
    let sections = stack(THREE[0], THREE[1], 1, 0.0);
    for rules in [SAVED, STORED_BY_0_11] {
        for (end, expected) in [
            (leave(0.0, 1.2), 19_031.916_025),
            (leave(10.0, 1.0), 18_100.977_872),
        ] {
            let got = volume_of(&solid(&sections, [end, FREE], rules).unwrap());
            is(got, expected, "saved");
        }
    }
    let got = volume_of(&solid(&sections, [FREE; 2], STORED_BY_0_11).unwrap());
    is(got, 16_624.367_010, "free");
}

/// The middle circle 3 off the axis and both ends square of order 2: 0.11.0 built it, so its stored
/// rules build it again. By its curves the wall runs through itself, and a new loft is refused.
#[test]
fn a_loft_0_11_stored_is_not_refused_when_it_is_made_again() {
    let ends = [square(1.0, 2); 2];
    for arcs in [1, 2, 3] {
        let mut sections = stack(THREE[0], THREE[1], arcs, 0.0);
        let aside = Frame::new(Point3::new(3.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
        sections[1] = circle(aside, 10.0, arcs, 0.0);
        let got = volume_of(&solid(&sections, ends, STORED_BY_0_11).unwrap());
        is(got, 28_286.148_512, "stored by 0.11.0");
        let new = refusal(solid(&sections, ends, NEW));
        assert!(matches!(new, LoftRefusal::WallsCross { .. }), "{new:?}");
    }
}

/// Without `curve_spacing` the rule for conditioned ends says nothing.
#[test]
fn the_rule_for_conditioned_ends_needs_the_spacing_by_curves() {
    let text = |rules| {
        let sections = stack(THREE[0], THREE[1], 1, 0.0);
        write_text(&solid(&sections, [leave(0.0, 1.2), FREE], rules).unwrap()).unwrap()
    };
    assert_eq!(text(SAVED.with_curve_spacing_at_ends(true)), text(SAVED));
}

/// A square of side 20 whose sides bow in by arcs of radius 26, to circles of 5 and 8 in quarters, 15
/// and 30 degrees at the ends held at the control points: the loft solidcore saves, by hand with the
/// middle section at 0.577617825 (by the curves) and at 0.577618784 (by the control points, as 0.11.0
/// made it whatever it stored).
#[test]
fn a_bowed_square_to_circles_is_the_loft_solidcore_saves() {
    let corner = |r: f64, k: usize| {
        let (x, y) = (r, r);
        [(x, -y), (x, y), (-x, y), (-x, -y)][k % 4]
    };
    let ring = |half: f64, z: f64, side: &dyn Fn(usize, Point2, Point2) -> Segment| {
        let p = |k| Point2::new(corner(half, k).0, corner(half, k).1);
        Section::new(level(z), (0..4).map(|k| side(k, p(k), p(k + 1))).collect())
    };
    let far = 10.0 + (26.0_f64 * 26.0 - 100.0).sqrt();
    let bowed = |k: usize, a, b| {
        let centre = [(far, 0.0), (0.0, far), (-far, 0.0), (0.0, -far)][k];
        Segment::arc(Point2::new(centre.0, centre.1), a, b, Sense::Reversed)
    };
    let round = |_: usize, a, b| Segment::arc(Point2::ORIGIN, a, b, Sense::Forward);
    let sections = [
        ring(10.0, 0.0, &bowed),
        ring(5.0 * FRAC_1_SQRT_2, 20.0, &round),
        ring(8.0 * FRAC_1_SQRT_2, 35.0, &round),
    ];
    for (rules, expected) in [
        (PINS, 5_513.323_552),
        (NEW, 5_513.323_552),
        (SAVED, 5_513.317_887),
        (STORED_BY_0_11, 5_513.317_887),
    ] {
        let how = Loft::new(rules)
            .with_ends(leave(15.0, 1.0), leave(30.0, 1.0))
            .with_leave_rule(LeaveRule::ControlNormals);
        let got = volume_of(&made(&sections, &how).unwrap());
        // (the two are 1e-6 of each other apart)
        is(got, expected, "bowed");
    }
}

/// The walls alone are those of the solid.
#[test]
fn the_walls_alone_take_the_same_spacing() {
    let doc = Document::default();
    let sections = stack(THREE[0], THREE[1], 1, 0.0);
    let nets = |body: &Brep| -> Vec<_> {
        let nets = body.faces().filter_map(|f| match f.surface() {
            scx_surface::Surface::Nurbs(n) => Some(n.points().clone()),
            _ => None,
        });
        nets.collect()
    };
    for ends in [[leave(0.0, 1.2), FREE], [leave(10.0, 1.0); 2]] {
        let how = Loft::new(NEW).with_ends(ends[0], ends[1]);
        let walls = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
        let body = made(&sections, &how).unwrap();
        assert!(!nets(&body).is_empty());
        assert_eq!(nets(&body), nets(&walls.body));
    }
}

/// Planes that lean to each other, surface lofts and corners keep the spacing by the control points,
/// with end conditions as without.
#[test]
fn leaning_planes_sheets_and_corners_are_not_touched() {
    let doc = Document::default();
    let by_points = NEW.with_curve_spacing(false);
    let text = |body: &Brep| write_text(body).unwrap();
    let ends = [leave(0.0, 1.2), FREE];
    let lean = 3_f64.to_radians();
    let middle = Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean));
    let across = Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean));
    let mut leaning = stack(THREE[0], THREE[1], 1, 0.0);
    leaning[1] = circle(
        Frame::new(Point3::new(0.0, 0.0, 5.0), middle, across).unwrap(),
        10.0,
        1,
        0.0,
    );
    let [new, old] = [NEW, by_points].map(|rules| solid(&leaning, ends, rules).unwrap());
    assert_eq!(text(&new), text(&old));

    let sides = |r: f64, z: f64, upto: f64| {
        let round = Circle::new(level(z), Length::from_mm(r), Sense::Forward).unwrap();
        let half = |k: f64| {
            let of = Extent1d::new(k * upto / 2.0, (k + 1.0) * upto / 2.0).unwrap();
            PatchSide::new(Curve::Circle(round), of)
        };
        vec![half(0.0), half(1.0)]
    };
    let leaves = [
        Leave {
            angle: 0.0,
            strength: 1.2,
        },
        Leave::default(),
    ];
    for upto in [TAU, 2.0] {
        let rows = [[20.0, 0.0], [10.0, 5.0], [20.0, 40.0]].map(|[r, z]| sides(r, z, upto));
        let [new, old] = [NEW, by_points].map(|rules| {
            loft_sheet_by(&rows, 3, leaves, rules, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        });
        assert_eq!(text(&new), text(&old), "{upto}");
    }

    let (r, z) = (
        [12.0, 16.0, 9.0, 14.0, 10.0, 15.0, 11.0],
        [0.0, 10.0, 31.0, 40.0, 60.0, 75.0, 100.0],
    );
    let sections = stack(&r, &z, 1, 0.0);
    let [new, old] = [NEW, by_points]
        .map(|rules| made(&sections, &Loft::new(rules).with_corners(vec![3])).unwrap());
    assert_eq!(text(&new), text(&old));
}

fn refusal(r: Result<Brep, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("{other:?}"),
    }
}

/// Spaced by their curves the walls of these run through their own axis or back through the first circle.
/// They are made of cubics at the planes' heights instead, their ends still held, and have the volume
/// by hand: in parts, from other seams, upside down and last first. The walls alone are the same ones where
/// they are found to cross; where only the solid's first face is in their way they keep their own.
#[test]
fn a_square_or_drafted_wall_that_runs_through_itself_is_made_by_the_heights() {
    let doc = Document::default();
    let late: [&[f64]; 2] = [&[20.0, 6.0, 18.0], &[0.0, 144.0, 160.0]];
    let wide: [&[f64]; 2] = [&[10.0, 14.0, 20.0], &[0.0, 36.0, 40.0]];
    let back: [&[f64]; 2] = [&[20.0, 12.0, 20.0], &[0.0, 10.0, 40.0]];
    for ([r, z], [start, end], expected, alone) in [
        (late, [square(1.0, 1), FREE], 93_110.904_101, None),
        (wide, [square(1.0, 1); 2], 18_443.601_728, None),
        // (the area of the solid's wall, and that of the walls alone)
        (
            back,
            [square(2.5, 1), FREE],
            32_009.181_442,
            Some([4_520.504_87, 5_263.406_85]),
        ),
    ] {
        for (arcs, from) in [(1, 0.0), (1, 0.6131), (2, 1.226), (3, 1.9), (4, TAU / 4.0)] {
            let got = volume_of(&solid(&stack(r, z, arcs, from), [start, end], NEW).unwrap());
            is(got, expected, &format!("{r:?} {arcs} {from}"));
        }
        let back: Vec<f64> = r.iter().rev().copied().collect();
        let low: Vec<f64> = z.iter().rev().map(|h| z[2] - h).collect();
        let got = volume_of(&solid(&stack(&back, &low, 1, 0.0), [end, start], NEW).unwrap());
        is(got, expected, &format!("{r:?} upside down"));
        let mut turned = stack(r, z, 1, 0.0);
        turned.reverse();
        let got = volume_of(&solid(&turned, [end, start], NEW).unwrap());
        is(got, expected, &format!("{r:?} last first"));

        let sections = stack(r, z, 1, 0.0);
        let how = Loft::new(NEW).with_ends(start, end);
        let walls = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
        let body = made(&sections, &how).unwrap();
        let nets = |body: &Brep| -> Vec<_> {
            let net = |f: scx_brep::Face<'_>| match f.surface() {
                scx_surface::Surface::Nurbs(n) => Some(n.points().clone()),
                _ => None,
            };
            body.faces().filter_map(net).collect()
        };
        assert!(!nets(&body).is_empty());
        if let Some([of_solid, of_walls]) = alone {
            // no face closes the first circle, so their way back through its plane crosses nothing
            let caps = TAU / 2.0 * (r[0] * r[0] + r[2] * r[2]);
            let [got, own] = [&body, &walls.body].map(area_of);
            assert!((got - caps - of_solid).abs() < 1e-3, "{got}");
            assert!((own - of_walls).abs() < 1e-3, "{own}");
        } else {
            assert_eq!(nets(&body), nets(&walls.body));
        }
        // the solid's leave the first circle straight up
        for net in nets(&body) {
            // (a row of the net runs from the first section to the last)
            for row in net.rows() {
                let (p, q) = (row[0], row[1]);
                let aside = fmath::hypot(q[0] - p[0], q[1] - p[1]);
                assert!(aside < 1e-9 && q[2] > p[2], "{p:?} {q:?}");
            }
        }
    }
}

/// Spaced by their curves the walls of these fold, come back through an end, run through their axis or
/// turn on a radius too small for an edge: each is refused, says at which end or where, and what to
/// change. By the control points the first three are built.
#[test]
fn a_wall_that_does_not_hold_so_spaced_is_refused_by_name() {
    let slope = leave(10.0, 1.0);
    let narrow: [&[f64]; 2] = [&[12.0, 10.0, 3.0], &[0.0, 0.3, 30.0]];
    let twice: [&[f64]; 2] = [&[20.0, 6.0, 18.0], &[0.0, 1.0, 10.0]];
    let wide: [&[f64]; 2] = [&[20.0, 6.0, 18.0], &[0.0, 30.0, 40.0]];
    let out: [&[f64]; 2] = [&[5.0, 20.0, 8.0], &[0.0, 2.0, 40.0]];
    for arcs in [1, 3] {
        let of = |[r, z]: [&[f64]; 2], ends, rules| solid(&stack(r, z, arcs, 0.0), ends, rules);
        let built = |case, ends| assert!(volume_of(&of(case, ends, SAVED).unwrap()) > 0.0);
        built(narrow, [slope, FREE]);
        let folds = refusal(of(narrow, [slope, FREE], NEW));
        let (first, last) = (true, false);
        assert_eq!(folds, LoftRefusal::LeaveFolds { first, last });

        built(twice, [square(1.0, 1), FREE]);
        let back = refusal(of(twice, [square(1.0, 1), FREE], NEW));
        assert_eq!(back, LoftRefusal::BackThroughEnd { end: End::Start });

        built(wide, [square(1.0, 3); 2]);
        let crosses = refusal(of(wide, [square(1.0, 3); 2], NEW));
        let LoftRefusal::WallsCross { place, .. } = crosses else {
            panic!("{crosses:?}");
        };
        assert!((place.z - 27.95).abs() < 0.1, "{place:?}");

        let sharp = refusal(of(out, [square(2.5, 1), FREE], NEW));
        let LoftRefusal::HeldTooSharp { end, place } = sharp else {
            panic!("{sharp:?}");
        };
        // (by hand the tightest place, of radius 0.0062, is 46.2 from the axis and 37.3 below)
        assert_eq!(end, End::Start);
        let out = fmath::hypot(place.x, place.y);
        assert!(
            (out - 46.2).abs() < 0.1 && (place.z + 37.3).abs() < 0.1,
            "{place:?}"
        );

        for (r, at) in [
            (folds, "first"),
            (back, "start"),
            (crosses, "near"),
            (sharp, "start"),
        ] {
            let said = LoftError::Refused(r).to_string();
            assert!(said.contains(at) && said.contains("free"), "{said}");
        }
    }
    // Made by the heights these would run back too, by 0.15 and 0.19 before the middle circle, though no
    // end plane is passed: refused for what their own wall is.
    let steep: [&[f64]; 2] = [&[20.0, 6.0, 18.0], &[0.0, 4.0, 40.0]];
    let low: [&[f64]; 2] = [&[20.0, 12.0, 20.0], &[0.0, 2.0, 40.0]];
    for (case, ends) in [
        (steep, [square(1.0, 1), FREE]),
        (low, [square(1.0, 1), FREE]),
        (low, [square(1.0, 1); 2]),
    ] {
        for arcs in [1, 3] {
            let got = refusal(solid(&stack(case[0], case[1], arcs, 0.0), ends, NEW));
            let end = End::Start;
            assert_eq!(got, LoftRefusal::BackThroughEnd { end }, "{case:?} {arcs}");
        }
    }
    // upside down it is the other end
    let down = |[r, z]: [&[f64]; 2]| {
        let back: Vec<f64> = r.iter().rev().copied().collect();
        let low: Vec<f64> = z.iter().rev().map(|h| z[2] - h).collect();
        stack(&back, &low, 1, 0.0)
    };
    let back = refusal(solid(&down(twice), [FREE, square(1.0, 1)], NEW));
    assert_eq!(back, LoftRefusal::BackThroughEnd { end: End::End });
    let back = refusal(solid(&down(steep), [FREE, square(1.0, 1)], NEW));
    assert_eq!(back, LoftRefusal::BackThroughEnd { end: End::End });
    let sharp = refusal(solid(&down(out), [FREE, square(2.5, 1)], NEW));
    assert!(
        matches!(sharp, LoftRefusal::HeldTooSharp { end: End::End, .. }),
        "{sharp:?}"
    );
}
