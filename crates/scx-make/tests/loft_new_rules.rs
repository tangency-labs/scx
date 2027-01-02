// Written for solidcorex. Apache-2.0.
//! The two rules of a new loft (`docs/17-loft-decisions.md`): spaced by points on the curves of its
//! sections, and, capped curve by curve, its ends by a cubic; and that a loft made before is made
//! again as it was, against bodies written by earlier versions.
//!
//! Volumes marked solidcore's are its answers on the same input, at the pin ad0b97bd24.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    Loft, LoftError, LoftRefusal, LoftRules, Section, loft, loft_capped, loft_piecewise,
    loft_uncapped, open_connectors_by,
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
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_record::{Limits, read_text, write_text};

const NEW: LoftRules = LoftRules::for_new_loft();
const SAVED: LoftRules = LoftRules::as_saved();
/// What a loft made by solidcore at the pin is made again by.
const PINS: LoftRules = SAVED.with_curve_spacing(true).with_cubic_ends(true);

type Case = (&'static str, [f64; 3], [f64; 3], u32, f64, bool);

/// The lofts of the record: a name, the sections' widths and heights, how many arcs a circle is drawn in
/// (0: a square), where its first arc starts, and whether it is lofted curve by curve.
const CASES: [Case; 6] = [
    ("whole", [20.0, 10.0, 20.0], [0.0, 5.0, 40.0], 1, 0.0, false),
    (
        "thirds",
        [20.0, 10.0, 20.0],
        [0.0, 5.0, 40.0],
        3,
        0.613,
        false,
    ),
    (
        "squares",
        [15.0, 9.0, 12.0],
        [0.0, 12.0, 30.0],
        0,
        0.0,
        false,
    ),
    (
        "whole_curves",
        [20.0, 16.0, 20.0],
        [0.0, 8.0, 160.0],
        1,
        0.0,
        true,
    ),
    (
        "thirds_curves",
        [12.0, 16.0, 9.0],
        [0.0, 10.0, 31.0],
        3,
        1.226,
        true,
    ),
    (
        "squares_curves",
        [15.0, 9.0, 12.0],
        [0.0, 12.0, 30.0],
        0,
        0.0,
        true,
    ),
];

fn flat(w: f64, z: f64, arcs: u32, from: f64) -> Section {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let on = |k: u32| {
        let t = from + TAU * f64::from(k) / f64::from(arcs);
        Point2::new(w * fmath::cos(t), w * fmath::sin(t))
    };
    let p = [[w, w], [-w, w], [-w, -w], [w, -w]].map(|[x, y]| Point2::new(x, y));
    let sides = match arcs {
        0 => (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect(),
        1 => vec![Segment::circle_seamed_at(Point2::ORIGIN, w, on(0), Sense::Forward).unwrap()],
        n => (0..n)
            .map(|k| Segment::arc(Point2::ORIGIN, on(k), on((k + 1) % n), Sense::Forward))
            .collect(),
    };
    Section::new(frame, sides)
}

fn curves(w: f64, z: f64, arcs: u32, from: f64) -> Vec<PatchSide> {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let p = [[w, w], [-w, w], [-w, -w], [w, -w]].map(|[x, y]| Point3::new(x, y, z));
    let round = Circle::new(frame, Length::from_mm(w), Sense::Forward).unwrap();
    let on = |k: u32| from + TAU * f64::from(k) / f64::from(arcs);
    match arcs {
        0 => (0..4)
            .map(|i| {
                let line = Line::new(p[i], p[(i + 1) % 4] - p[i]).unwrap();
                PatchSide::new(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
            })
            .collect(),
        n => (0..n)
            .map(|k| {
                PatchSide::new(
                    Curve::Circle(round),
                    Extent1d::new(on(k), on(k + 1)).unwrap(),
                )
            })
            .collect(),
    }
}

fn stack(w: &[f64], z: &[f64], arcs: u32, from: f64) -> Vec<Section> {
    let each = w.iter().zip(z);
    each.map(|(&w, &z)| flat(w, z, arcs, from)).collect()
}

fn rings(w: &[f64], z: &[f64], arcs: u32, from: f64) -> Vec<Vec<PatchSide>> {
    let each = w.iter().zip(z);
    each.map(|(&w, &z)| curves(w, z, arcs, from)).collect()
}

fn solid(sections: &[Section], rules: LoftRules) -> Result<Brep, MakeError> {
    let doc = Document::default();
    Ok(loft(sections, &Loft::new(rules), &mut PlainCx::new().cx(&doc))?.body)
}

fn capped(sections: &[Vec<PatchSide>], degree: usize, rules: LoftRules) -> Result<Brep, MakeError> {
    let doc = Document::default();
    Ok(loft_capped(sections, degree, rules, &mut PlainCx::new().cx(&doc))?.body)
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
fn is(got: f64, expected: f64) {
    assert!(
        (got / expected - 1.0).abs() < 1e-9,
        "{got}, expected {expected}"
    );
}

/// The solid turned by the parabola through three circles' radii and heights, at parameters as far
/// apart as the points of the circles are.
fn turned(r: [f64; 3], z: [f64; 3]) -> f64 {
    let step = |i: usize| fmath::hypot(r[i + 1] - r[i], z[i + 1] - z[i]);
    let t = step(0) / (step(0) + step(1));
    let parabola = |y: [f64; 3]| {
        let square = (y[1] - y[0] - (y[2] - y[0]) * t) / (t * t - t);
        [y[0], y[2] - y[0] - square, square]
    };
    let ([a, b, c], [_, p, q]) = (parabola(r), parabola(z));
    // pi r^2 dz: r^2 by its powers, times p + 2 q v
    let square = [
        a * a,
        2.0 * a * b,
        b * b + 2.0 * a * c,
        2.0 * b * c,
        c * c,
        0.0,
    ];
    let sum: f64 = (0..6)
        .map(|k| {
            let before = if k == 0 { 0.0 } else { square[k - 1] };
            (square[k] * p + 2.0 * q * before) / (k as f64 + 1.0)
        })
        .sum();
    PI * sum
}

/// Two profiles whose parabola rises all the way: the volume worked out from it.
#[test]
fn a_new_loft_is_spaced_by_the_circles_and_not_by_their_control_points() {
    for (r, z, saved) in [
        ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0], 17_876.631),
        ([20.0, 16.0, 20.0], [0.0, 8.0, 160.0], 45_279.915),
    ] {
        is(
            volume_of(&solid(&stack(&r, &z, 1, 0.0), NEW).unwrap()),
            turned(r, z),
        );
        is(
            volume_of(&capped(&rings(&r, &z, 1, 0.0), 3, NEW).unwrap()),
            turned(r, z),
        );
        let old = volume_of(&solid(&stack(&r, &z, 1, 0.0), SAVED).unwrap());
        assert!((old - saved).abs() < 1e-3, "{old}");
    }
}

/// The narrow neck: 0.52 wide by the control points where 24 is drawn, and 24 by the curves. The
/// volume is solidcore's, also with the circles drawn in halves and in thirds.
#[test]
fn a_neck_stays_as_wide_as_drawn() {
    let drawn = |arcs| stack(&[20.0, 12.0, 20.0], &[0.0, 16.0, 160.0], arcs, 0.0);
    for arcs in [2, 3] {
        is(
            volume_of(&solid(&drawn(arcs), NEW).unwrap()),
            116_156.349_175_928,
        );
    }
    let sections = drawn(1);
    for rules in [NEW, PINS, SAVED.with_curve_spacing(true)] {
        is(
            volume_of(&solid(&sections, rules).unwrap()),
            116_156.349_175_928,
        );
    }
    let old = volume_of(&solid(&sections, SAVED).unwrap());
    assert!((old - 40_923.765).abs() < 1e-3, "{old}");
}

/// The same circles whole, in halves, thirds, quarters and sixths, and started elsewhere: one volume,
/// whichever way up, and walls alone built as the solid's.
#[test]
fn how_a_circle_is_drawn_does_not_change_a_new_loft() {
    let (r, z) = ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]);
    let (back, down) = ([20.0, 10.0, 20.0], [0.0, 35.0, 40.0]);
    for arcs in [1, 2, 3, 4, 6] {
        for from in [0.0, 0.613, 1.226, 1.9, FRAC_PI_2, PI] {
            is(
                volume_of(&solid(&stack(&r, &z, arcs, from), NEW).unwrap()),
                turned(r, z),
            );
        }
        is(
            volume_of(&capped(&rings(&r, &z, arcs, 0.613), 3, NEW).unwrap()),
            turned(r, z),
        );
        is(
            volume_of(&solid(&stack(&back, &down, arcs, 0.0), NEW).unwrap()),
            turned(r, z),
        );
    }
    let old = |arcs| volume_of(&solid(&stack(&r, &z, arcs, 0.0), SAVED).unwrap());
    assert!((old(1) / old(3) - 1.0).abs() > 0.01);
}

/// The walls alone and the loft piece by piece are spaced as the solid is. Piece by piece the thirds of
/// the circles are matched each by itself, so its nets are others than the solid's of whole circles.
#[test]
fn the_other_ways_to_make_a_loft_take_the_same_rule() {
    let sections = stack(&[20.0, 10.0, 20.0], &[0.0, 5.0, 40.0], 3, 0.0);
    let doc = Document::default();
    let walls = |rules| {
        let of = |b: &Brep| {
            let nets = b.faces().filter_map(|f| match f.surface() {
                scx_surface::Surface::Nurbs(n) => Some(n.points().clone()),
                _ => None,
            });
            nets.collect::<Vec<_>>()
        };
        let mut plain = PlainCx::new();
        let sheet = loft_uncapped(&sections, &Loft::new(rules), &mut plain.cx(&doc)).unwrap();
        let pieces = loft_piecewise(&sections, rules, &mut plain.cx(&doc)).unwrap();
        [
            of(&solid(&sections, rules).unwrap()),
            of(&sheet.body),
            of(&pieces.body),
        ]
    };
    let ([solid, sheet, pieces], [old, ..]) = (walls(NEW), walls(SAVED));
    assert!(solid.len() == 3 && solid != old);
    assert_eq!(solid, sheet);
    let as_drawn = NEW.with_whole_curves(false);
    assert_eq!(pieces, walls(as_drawn)[0]);
    let made = loft_piecewise(&sections, NEW, &mut PlainCx::new().cx(&doc)).unwrap();
    is(
        volume_of(&made.body),
        turned([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]),
    );
}

/// `side` as a spline: a line with its weights all `w`, a quarter turn of a circle at most by the
/// usual weights times `w`.
fn copy(side: &PatchSide, w: f64) -> PatchSide {
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let on = side.interval;
    let (knots, points, weights) = match &side.curve {
        Curve::Circle(c) => {
            let (r, half) = (c.radius().mm(), 0.5 * (on.max() - on.min()));
            let at = |t: f64, r: f64| {
                let o = c.frame().origin();
                [o.x + r * fmath::cos(t), o.y + r * fmath::sin(t), o.z]
            };
            let middle = at(on.min() + half, r / fmath::cos(half));
            (
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
                vec![at(on.min(), r), middle, at(on.max(), r)],
                vec![w, w * fmath::cos(half), w],
            )
        }
        Curve::Line(l) => {
            let ends = [on.min(), on.max()].map(|t| l.point(t).to_array());
            (
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]),
                ends.to_vec(),
                vec![w; 2],
            )
        }
        other => panic!("{other:?}"),
    };
    let curve = NurbsCurve::new(knots.unwrap(), points, Some(weights)).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(curve)), unit)
}

/// Spline copies of circles and of squares, with the weights scaled, are lofted as what they copy.
#[test]
fn a_spline_copy_gives_the_same_loft() {
    for (w, z, arcs) in [
        ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0], 4),
        ([15.0, 9.0, 12.0], [0.0, 12.0, 30.0], 0),
        ([20.0, 18.0, 10.0], [0.0, 9.5, 10.0], 0),
    ] {
        let drawn = rings(&w, &z, arcs, 0.0);
        let expected = volume_of(&capped(&drawn, 3, NEW).unwrap());
        for weight in [1.0, 2.5] {
            let copies: Vec<Vec<PatchSide>> = drawn
                .iter()
                .map(|s| s.iter().map(|side| copy(side, weight)).collect())
                .collect();
            is(volume_of(&capped(&copies, 3, NEW).unwrap()), expected);
        }
    }
}

/// `rings` as splines, the weights of section `i` times `by[i]`, and those of its curves times `each` on top.
fn weighted(rings: &[Vec<PatchSide>], by: [f64; 3], each: [f64; 4]) -> Vec<Vec<PatchSide>> {
    let section = |(s, by): (&Vec<PatchSide>, f64)| {
        let sides = s.iter().zip(each);
        sides.map(|(side, each)| copy(side, by * each)).collect()
    };
    rings.iter().zip(by).map(section).collect()
}

/// A number common to all the weights of a section, or of one of its curves, cancels from every point of it.
/// So the loft is the one of the circles, whether its wall is the first one, leaves an end by a chord or is
/// made again: by its volume, and the first by the parabola it is turned from. Solidcore has no loft
/// for five of the six here and 23,859.480 for 1, 2, 3 (`bug:loft-follows-a-factor-of-the-weights`).
#[test]
fn a_factor_common_to_the_weights_of_a_section_changes_nothing() {
    const PLAIN: [f64; 4] = [1.0; 4];
    let factors = [
        ([1.0, 0.62, 1.0], PLAIN),
        ([1.0, 2.0, 3.0], PLAIN),
        ([2.0, 0.5, 8.0], PLAIN),
        ([1.0, 1e-3, 1.0], PLAIN),
        ([1e3, 1.0, 0.37], PLAIN),
        ([1.0, 0.62, 3.0], [1.0, 2.0, 0.7, 5.0]),
    ];
    let (r, z) = ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]);
    let step = |i: usize| fmath::hypot(r[i + 1] - r[i], z[i + 1] - z[i]);
    let middle = step(0) / (step(0) + step(1));
    // the parabola through three values at 0, `middle` and 1
    let along = |y: [f64; 3], v: f64| {
        y[0] * (v - middle) * (v - 1.0) / middle
            + y[1] * v * (v - 1.0) / (middle * (middle - 1.0))
            + y[2] * v * (v - middle) / (1.0 - middle)
    };
    let is_turned = |body: &Brep| {
        let mut walls = 0;
        for f in body.faces() {
            let scx_surface::Surface::Nurbs(wall) = f.surface() else {
                continue;
            };
            walls += 1;
            let d = wall.domain();
            for (i, j) in (0..=6)
                .flat_map(|i| (0..=20).map(move |j| (f64::from(i) / 6.0, f64::from(j) / 20.0)))
            {
                let at = [
                    d.x_min() + i * (d.x_max() - d.x_min()),
                    d.y_min() + j * (d.y_max() - d.y_min()),
                ];
                let side = |t: f64| {
                    if t < 1.0 {
                        Approach::Above
                    } else {
                        Approach::Below
                    }
                };
                let [x, y, h] = wall.point(at, [side(i), side(j)]).unwrap();
                let v = at[1];
                assert!(
                    (fmath::hypot(x, y) - along(r, v)).abs() < 1e-9
                        && (h - along(z, v)).abs() < 1e-9,
                    "({x}, {y}, {h}) at {v}"
                );
            }
        }
        assert!(walls > 0);
    };
    for rules in [NEW, PINS, SAVED.with_curve_spacing(true)] {
        for (by, each) in factors {
            let body = capped(&weighted(&rings(&r, &z, 4, 0.0), by, each), 3, rules).unwrap();
            is(volume_of(&body), turned(r, z));
            is_turned(&body);
        }
    }
    // One made again, one whose end leaves by a chord.
    for (r, z) in [
        ([20.0, 12.0, 20.0], [0.0, 16.0, 160.0]),
        ([20.0, 18.0, 10.0], [0.0, 9.5, 10.0]),
    ] {
        let drawn = rings(&r, &z, 4, 0.0);
        let expected = volume_of(&capped(&drawn, 3, NEW).unwrap());
        for (by, each) in factors {
            is(
                volume_of(&capped(&weighted(&drawn, by, each), 3, NEW).unwrap()),
                expected,
            );
        }
    }
    // Squares of weights all alike in each section are squares.
    let (w, z) = ([15.0, 9.0, 12.0], [0.0, 12.0, 30.0]);
    let drawn = rings(&w, &z, 0, 0.0);
    let expected = volume_of(&capped(&drawn, 3, NEW).unwrap());
    for (by, each) in factors {
        is(
            volume_of(&capped(&weighted(&drawn, by, each), 3, NEW).unwrap()),
            expected,
        );
    }
}

/// Weights are alike to a part in 1e12, and there the spacing goes from the control points to the curve:
/// on one side the loft is the one without the rule, on the other the one of a middle weight of `1 + 1e-6`.
/// Solidcore, whose volumes these are, goes over at any difference.
#[test]
fn weights_alike_to_a_part_in_1e12_are_none() {
    let by = |middle: f64, rules| {
        let sections: Vec<Vec<PatchSide>> = rings(&[20.0, 10.0, 20.0], &[0.0, 5.0, 40.0], 4, 0.0)
            .iter()
            .map(|s| s.iter().map(|side| with_middle(side, middle)).collect())
            .collect();
        volume_of(&capped(&sections, 3, rules).unwrap())
    };
    let (points, curves) = (18_967.695_016_127, 17_891.046_843_267);
    for alike in [1.0, 1.0 + 1e-13, 1.0 - 1e-13] {
        is(by(alike, NEW), points);
        is(by(alike, SAVED), points);
    }
    for other in [1.0 + 2e-12, 1.0 - 2e-12] {
        is(by(other, NEW), curves);
        is(by(other, SAVED), points);
    }
    assert!((by(1.0 + 1e-6, NEW) - 17_891.050_462).abs() < 1e-5);
}

/// The same loops begun at each of their four joints and run either way, their weights a hair apart: the
/// spacing goes by the least and the greatest weight, 1.6e-12 and 8e-13 apart, and not by the first one.
#[test]
fn where_a_section_starts_does_not_say_whether_its_weights_are_alike() {
    let (r, z) = ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]);
    for (off, new) in [(8e-13, 17_891.046_843_267), (4e-13, 18_967.695_016_127)] {
        let at = [1.0, 1.0 + off, 1.0, 1.0 - off];
        for (start, back) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
            let section = |s: &Vec<PatchSide>| -> Vec<PatchSide> {
                let mut sides: Vec<PatchSide> = (s.iter().enumerate())
                    .map(|(i, side)| {
                        let copied = copy(side, 1.0);
                        let Curve::Nurbs(c) = &copied.curve else {
                            panic!("{:?}", copied.curve)
                        };
                        let mut points = c.points().to_vec();
                        let mut weights = vec![at[i], 1.0, at[(i + 1) % 4]];
                        if back {
                            points.reverse();
                            weights.reverse();
                        }
                        let knots = c.knot_vector().clone();
                        let curve = NurbsCurve::new(knots, points, Some(weights)).unwrap();
                        PatchSide::new(Curve::Nurbs(Arc::new(curve)), copied.interval)
                    })
                    .collect();
                sides.rotate_left(start);
                if back {
                    sides.reverse();
                }
                sides
            };
            let loops: Vec<_> = rings(&r, &z, 4, 0.0).iter().map(section).collect();
            is(volume_of(&capped(&loops, 3, NEW).unwrap()), new);
            is(
                volume_of(&capped(&loops, 3, SAVED).unwrap()),
                18_967.695_016_127,
            );
        }
    }
}

/// The quarter circle `side` as a spline of weights 1, `middle` and 1: near a parabola where that is near 1.
fn with_middle(side: &PatchSide, middle: f64) -> PatchSide {
    let copied = copy(side, 1.0);
    let Curve::Nurbs(c) = &copied.curve else {
        panic!("{:?}", copied.curve)
    };
    let weights = Some(vec![1.0, middle, 1.0]);
    let curve = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), weights).unwrap();
    PatchSide::new(Curve::Nurbs(Arc::new(curve)), copied.interval)
}

/// The wall alone between two whole circles is one cone however it is written. It is a cone with no rule or with
/// one of the two new ones, and a spline with an older one alone, as those lofts were.
#[test]
fn a_wall_between_two_circles_is_a_cone_unless_only_an_older_rule_is_stored() {
    let sections = stack(&[10.0, 12.0], &[0.0, 20.0], 1, 0.0);
    let halves = SAVED.with_steady_halves(true);
    // pi (r + R) times the slant height
    let whole = PI * 22.0 * fmath::hypot(2.0, 20.0);
    for (rules, cone) in [
        (SAVED, true),
        (NEW, true),
        (PINS, true),
        (halves.with_curve_spacing(true), true),
        (halves.with_cubic_ends(true), true),
        (SAVED.with_mitre_chords(true), true),
        (halves.with_mitre_chords(true), false),
        (SAVED.with_whole_curves(true), true),
        (SAVED.with_whole_curves(true).with_mitre_chords(true), true),
        (halves, false),
        (SAVED.with_weighted_spacing(true), false),
    ] {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let walls = loft_uncapped(&sections, &Loft::new(rules), &mut plain.cx(&doc));
        let walls = walls.unwrap().body;
        let spline = |f: scx_brep::Face<'_>| matches!(f.surface(), scx_surface::Surface::Nurbs(_));
        assert_eq!(walls.faces().any(spline), !cone, "{rules:?}");
        let within = RelAccuracy::new(1e-11).unwrap();
        let mut budget = Budget::unlimited();
        let got = area(
            &walls,
            within,
            &mut Scratch::new(),
            &mut budget,
            &Stop::new(),
        );
        is(got.unwrap().value, whole);
    }
    // Anything else asked for keeps the spline, whatever the rule about a rail's corner says.
    for chords in [false, true] {
        let rules = SAVED.with_whole_curves(true).with_mitre_chords(chords);
        let how = Loft::new(rules).with_limited_swell();
        let doc = Document::default();
        let walls = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc));
        let cone = |f: scx_brep::Face<'_>| matches!(f.surface(), scx_surface::Surface::Cone(_));
        assert!(!walls.unwrap().body.faces().any(cone), "{chords}");
    }
}

/// Squares keep their spacing. Curve by curve, an end that would dip leaves by a cubic when asked, as
/// in solidcore, whose volume it is; a lower degree asked for stays.
#[test]
fn the_ends_of_a_capped_loft_are_a_rule_of_their_own() {
    let plain = stack(&[15.0, 9.0, 12.0], &[0.0, 12.0, 30.0], 0, 0.0);
    let text = |b: &Brep| write_text(b).unwrap();
    assert_eq!(
        text(&solid(&plain, NEW).unwrap()),
        text(&solid(&plain, SAVED).unwrap())
    );
    // corners at 20, 18 and 10 from the axis
    let w = [20.0, 18.0, 10.0].map(|w| w * FRAC_1_SQRT_2);
    let dips = rings(&w, &[0.0, 9.5, 10.0], 0, 0.0);
    let by = |degree, rules| volume_of(&capped(&dips, degree, rules).unwrap());
    let ends = SAVED.with_cubic_ends(true);
    assert!((by(3, SAVED) - 7_939.1).abs() < 0.1 && (by(3, ends) - 8_260.9).abs() < 0.1);
    for rules in [NEW, PINS, ends] {
        is(by(3, rules), by(3, ends));
        is(by(2, rules), by(2, SAVED));
    }
    is(by(3, SAVED.with_curve_spacing(true)), by(3, SAVED));
}

/// Three squares whose free end dips: a new loft has one volume through sections and curve by curve
/// (#3775), and it is solidcore's.
#[test]
fn a_new_capped_loft_is_the_loft_through_the_same_squares() {
    for (widths, z, volume) in [
        ([20.0, 60.0, 56.0], [0.0, 10.0, 20.0], 57_753.751_960),
        ([20.0, 48.0, 52.0], [0.0, 4.0, 12.0], 27_228.497_969),
        ([60.0, 62.0, 20.0], [0.0, 20.0, 24.0], 93_852.072_811),
    ] {
        let w = widths.map(|w| w / 2.0);
        let through = volume_of(&solid(&stack(&w, &z, 0, 0.0), NEW).unwrap());
        assert!((through - volume).abs() < 1e-5, "{through}");
        is(
            volume_of(&capped(&rings(&w, &z, 0, 0.0), 3, NEW).unwrap()),
            through,
        );
    }
}

/// Two ways to space the same sections are refused by name on every route, whatever the sections, and
/// before anything is paid for.
#[test]
fn two_spacings_together_are_refused() {
    let both = NEW.with_weighted_spacing(true);
    let is_refused = |got: Result<Brep, MakeError>| {
        let e = got.unwrap_err();
        assert!(
            matches!(
                e,
                MakeError::Loft(LoftError::Refused(LoftRefusal::TwoSpacings))
            ),
            "{e}"
        );
    };
    let (w, z) = ([20.0, 10.0, 20.0], [0.0, 5.0, 40.0]);
    for arcs in [0, 1, 3] {
        is_refused(solid(&stack(&w, &z, arcs, 0.0), both));
        is_refused(solid(&stack(&w[..2], &z[..2], arcs, 0.0), both));
        is_refused(capped(&rings(&w, &z, arcs, 0.0), 3, both));
    }
    let doc = Document::default();
    for grant in [0, 1] {
        let mut plain = PlainCx::with_budget(grant);
        is_refused(
            loft_capped(&rings(&w, &z, 4, 0.0), 3, both, &mut plain.cx(&doc)).map(|m| m.body),
        );
        is_refused(
            loft(
                &stack(&w, &z, 1, 0.0),
                &Loft::new(both),
                &mut plain.cx(&doc),
            )
            .map(|m| m.body),
        );
    }
    let line = |z| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let (a, b) = (Point2::ORIGIN, Point2::new(10.0, 0.0));
        Section::new(frame, vec![Segment::line(a, b)])
    };
    let lines = [line(0.0), line(20.0)];
    let mut plain = PlainCx::new();
    let refused = open_connectors_by(&lines, &[], both, &mut plain.cx(&doc)).unwrap_err();
    assert!(matches!(
        refused,
        MakeError::Loft(LoftError::Refused(LoftRefusal::TwoSpacings))
    ));
    assert_eq!(
        open_connectors_by(&lines, &[], NEW, &mut plain.cx(&doc))
            .unwrap()
            .len(),
        2
    );
    // Each older rule goes with the ends' rule.
    let older = SAVED.with_weighted_spacing(true).with_cubic_ends(true);
    assert!(capped(&rings(&w, &z, 3, 0.0), 3, older).is_ok());
}

/// Bodies written by 0.4.0 (record format 37), 0.5.0 (38), 0.7.1 (39), 0.8.0 (40) and the state just
/// before the two rules came (40), read back: made again with nothing stored, each comes out the same.
#[test]
fn a_loft_made_before_comes_out_the_same_again() {
    for (name, w, z, arcs, from, by_curve) in CASES {
        let body = |rules| {
            if by_curve {
                capped(&rings(&w, &z, arcs, from), 3, rules).unwrap()
            } else {
                solid(&stack(&w, &z, arcs, from), rules).unwrap()
            }
        };
        let (now, new) = (write_text(&body(SAVED)).unwrap(), body(NEW));
        for version in ["v37", "v38", "v39", "v40", "v40b"] {
            let path = format!(
                "{}/tests/data/lofts/{version}_{name}.txt",
                env!("CARGO_MANIFEST_DIR")
            );
            let text = std::fs::read_to_string(path).unwrap();
            let read = read_text(&text, &Document::default(), Limits::default()).unwrap();
            assert_eq!(write_text(&read).unwrap(), now, "{version} {name}");
        }
        assert_eq!(write_text(&new).unwrap() == now, arcs == 0, "{name}");
    }
}
