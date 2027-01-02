// Written for solidcorex. Apache-2.0.
//! A new loft with an end at an angle or with a strength turns the wall the loft has with free ends, as
//! that one is built: where it leaves toward its neighbour, since it would dip behind the end section, and
//! where it is made again by the planes' heights (#4009, `docs/17-loft-decisions.md`).
//!
//! The volumes are worked out by hand apart from the kernel, as profiles turned round the axis.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_make::MakeError;
use scx_make::loft::{
    End, Leave, LeaveRule, Loft, LoftEnd, LoftError, LoftRefusal, LoftRules, Section, SectionPoint,
    Swell, loft, loft_end_frames, loft_uncapped,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_record::write_text;
use scx_surface::Surface;

const NEW: LoftRules = LoftRules::for_new_loft();
/// What 0.13.0 stores with a new loft, each rule by its name: one added since is not among them.
const STORED_BY_0_13: LoftRules = LoftRules::as_saved()
    .with_steady_halves(true)
    .with_curve_spacing(true)
    .with_cubic_ends(true)
    .with_whole_curves(true)
    .with_own_walls(true)
    .with_mitre_chords(true)
    .with_curve_spacing_at_ends(true);
const FREE: LoftEnd = LoftEnd::Free;

type Stack = [&'static [f64]; 2];
type Ends = [LoftEnd; 2];

/// Leaves the first circle toward the second.
const TOWARD: Stack = [&[20.0, 36.0, 37.0], &[0.0, 5.0, 10.0]];
/// Made again by the heights.
const AGAIN: Stack = [&[10.0, 14.0, 20.0], &[0.0, 152.0, 160.0]];
/// As solidcore skins it.
const PLAIN: Stack = [&[20.0, 10.0, 20.0], &[0.0, 5.0, 40.0]];

fn leave(degrees: f64, strength: f64) -> LoftEnd {
    LoftEnd::Leave(Leave {
        angle: degrees.to_radians(),
        strength,
    })
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The circle of radius `r` in `arcs` arcs, the first from the angle `from`.
fn circle(z: f64, r: f64, arcs: u32, from: f64) -> Section {
    let at = |k: u32| {
        let turn = from + TAU * f64::from(k % arcs) / f64::from(arcs);
        Point2::new(r * fmath::cos(turn), r * fmath::sin(turn))
    };
    let sides = match arcs {
        1 => vec![Segment::circle_seamed_at(Point2::ORIGIN, r, at(0), Sense::Forward).unwrap()],
        n => (0..n)
            .map(|k| Segment::arc(Point2::ORIGIN, at(k), at(k + 1), Sense::Forward))
            .collect(),
    };
    Section::new(level(z), sides)
}

fn stack([r, z]: Stack, arcs: u32, from: f64) -> Vec<Section> {
    let each = r.iter().zip(z);
    each.map(|(&r, &z)| circle(z, r, arcs, from)).collect()
}

/// A square of half side `half` whose sides bow in by arcs of radius `1.3` times its side.
fn bowed(z: f64, half: f64) -> Section {
    let p = [(half, -half), (half, half), (-half, half), (-half, -half)];
    let radius = 2.6 * half;
    let far = half + (radius * radius - half * half).sqrt();
    let centre = [(far, 0.0), (0.0, far), (-far, 0.0), (0.0, -far)];
    let at = |(x, y): (f64, f64)| Point2::new(x, y);
    let side =
        |k: usize| Segment::arc(at(centre[k]), at(p[k]), at(p[(k + 1) % 4]), Sense::Reversed);
    Section::new(level(z), (0..4).map(side).collect())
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
fn is(got: f64, expected: f64, within: f64, what: &str) {
    assert!(
        (got / expected - 1.0).abs() < within,
        "{what}: {got}, expected {expected}"
    );
}

fn refusal(r: Result<Brep, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("{other:?}"),
    }
}

/// The control points of the walls, each row from the first section to the last.
fn rows(body: &Brep) -> Vec<Vec<[f64; 3]>> {
    let net = |f: scx_brep::Face<'_>| match f.surface() {
        Surface::Nurbs(n) => Some(n.points().clone()),
        _ => None,
    };
    let nets: Vec<_> = body.faces().filter_map(net).collect();
    nets.iter()
        .flat_map(|n| n.rows().map(<[_]>::to_vec).collect::<Vec<_>>())
        .collect()
}

/// Each loft has the volume by hand, drawn whole and in parts, from the places holes and bosses have
/// their seam, upside down, and with the last section first.
#[test]
fn an_end_turns_the_wall_the_loft_has_without_it() {
    for (of, ends, expected) in [
        (TOWARD, [leave(10.0, 1.0), FREE], 36_889.394_785),
        (TOWARD, [leave(-10.0, 1.0), FREE], 35_608.952_093),
        (TOWARD, [leave(0.0, 1.2), FREE], 36_167.010_305),
        (TOWARD, [leave(10.0, 1.0); 2], 36_921.175_108),
        (TOWARD, [FREE, leave(20.0, 1.0)], 36_569.865_610),
        (AGAIN, [leave(10.0, 1.0), FREE], 97_026.619_129),
        (AGAIN, [leave(-10.0, 1.0), FREE], 50_868.910_042),
        (AGAIN, [leave(0.0, 0.5), FREE], 71_288.656_948),
        (AGAIN, [leave(0.0, 2.0); 2], 69_666.978_810),
        (AGAIN, [leave(10.0, 1.0); 2], 97_223.608_221),
        (PLAIN, [leave(10.0, 1.0), FREE], 16_785.335_929),
    ] {
        let what = format!("{of:?} {ends:?}");
        for (arcs, from) in [(1, 0.0), (1, 0.6131), (2, 1.226), (3, 1.9), (4, TAU / 4.0)] {
            let got = volume_of(&solid(&stack(of, arcs, from), ends, NEW).unwrap());
            is(got, expected, 1e-9, &what);
        }
        let [r, z] = of;
        let down: Vec<Section> = (r.iter().zip(z).rev())
            .map(|(&r, &h)| circle(z[2] - h, r, 1, 0.0))
            .collect();
        let [start, end] = ends;
        let got = volume_of(&solid(&down, [end, start], NEW).unwrap());
        is(got, expected, 1e-9, &format!("{what} upside down"));
        let mut turned = stack(of, 1, 0.0);
        turned.reverse();
        let got = volume_of(&solid(&turned, [end, start], NEW).unwrap());
        is(got, expected, 1e-9, &format!("{what} last first"));
        // the walls alone are the solid's
        let doc = Document::default();
        let sections = stack(of, 1, 0.0);
        let how = Loft::new(NEW).with_ends(start, end);
        let walls = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_eq!(rows(&walls.body), rows(&made(&sections, &how).unwrap()));
    }
}

/// An angle of almost 0 and a strength of almost 1 give almost the free loft, held along the end or at
/// its control points, limited or not, of circles and of sides that bow in, whose rows are raised to
/// hold the angle all along. No angle and a strength of 1 give the free loft itself.
#[test]
fn a_small_angle_makes_a_small_change() {
    let bowed =
        |[r, z]: Stack| -> Vec<Section> { r.iter().zip(z).map(|(&r, &z)| bowed(z, r)).collect() };
    for (what, sections) in [
        ("toward", stack(TOWARD, 1, 0.0)),
        ("again", stack(AGAIN, 1, 0.0)),
        ("again in thirds", stack(AGAIN, 3, 0.4)),
        ("plain", stack(PLAIN, 1, 0.0)),
        ("bowed, toward", bowed(TOWARD)),
        ("bowed, again", bowed(AGAIN)),
    ] {
        let free = solid(&sections, [FREE; 2], NEW).unwrap();
        let same = solid(&sections, [leave(0.0, 1.0); 2], NEW).unwrap();
        assert_eq!(write_text(&free).unwrap(), write_text(&same).unwrap());
        let free = volume_of(&free);
        for ends in [
            [leave(1e-4, 1.0), FREE],
            [leave(-1e-4, 1.0); 2],
            [leave(0.0, 1.000_001); 2],
        ] {
            for rule in [LeaveRule::AlongEnd, LeaveRule::ControlPoints] {
                for swell in [Swell::AsAsked, Swell::Limited] {
                    let mut how = Loft::new(NEW)
                        .with_ends(ends[0], ends[1])
                        .with_leave_rule(rule);
                    how.swell = swell;
                    let got = volume_of(&made(&sections, &how).unwrap());
                    is(
                        got,
                        free,
                        1e-4,
                        &format!("{what} {ends:?} {rule:?} {swell:?}"),
                    );
                }
            }
        }
    }
}

/// The direction and the speed that are shown for an end are those the angle and the strength are
/// measured from, whichever way the free wall is made.
#[test]
fn the_arrow_shown_at_an_end_is_what_its_angle_is_measured_from() {
    let doc = Document::default();
    let at = SectionPoint {
        segment: 0,
        fraction: 0.0,
    };
    for of in [TOWARD, AGAIN, PLAIN] {
        let sections = stack(of, 1, 0.0);
        let frames = loft_end_frames(
            &sections,
            &Loft::new(NEW),
            [at; 2],
            &mut PlainCx::new().cx(&doc),
        );
        let shown = frames.unwrap()[0].leaving;
        let lean = |x: f64, z: f64| fmath::atan2(x, z).to_degrees();
        let shown = lean(shown.x, shown.z);
        for turn in [0.0, 10.0, -10.0] {
            let end = if turn == 0.0 {
                leave(0.0, 1.1)
            } else {
                leave(turn, 1.0)
            };
            let body = solid(&sections, [end, FREE], NEW).unwrap();
            // the row that starts where the circle does
            let rows = rows(&body);
            let row = rows.iter().find(|r| r[0][1].abs() < 1e-9 && r[0][0] > 0.0);
            let (p, q) = (row.unwrap()[0], row.unwrap()[1]);
            let got = lean(q[0] - p[0], q[2] - p[2]);
            assert!(
                (got - shown - turn).abs() < 1e-6,
                "{of:?} {got} {shown} {turn}"
            );
        }
    }
}

/// The rule has no bearing on how a loft between two free circles is written: with it alone the walls are
/// the cone they are without any rule, as a solid and uncapped.
#[test]
fn two_free_circles_stay_a_cone_whether_or_not_the_rule_is_asked_for() {
    let doc = Document::default();
    let sections = stack([&[20.0, 10.0], &[0.0, 15.0]], 1, 0.0);
    let saved = LoftRules::as_saved();
    let written = |rules: LoftRules| {
        let how = Loft::new(rules);
        let walls = loft_uncapped(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
        [walls.body, made(&sections, &how).unwrap()].map(|body| {
            let cones = body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)));
            (cones.count(), write_text(&body).unwrap())
        })
    };
    for base in [saved, STORED_BY_0_13, saved.with_steady_halves(true)] {
        let [without, with] = [false, true].map(|on| written(base.with_leave_from_free(on)));
        assert_eq!(without, with, "{base:?}");
        // an older rule alone keeps the spline it had, uncapped
        let cones = usize::from(base != saved.with_steady_halves(true));
        assert_eq!(without[0].0, cones, "{base:?}");
    }
}

/// A loft stored without the rule is made again as it was, by the wall nobody sees.
#[test]
fn a_saved_loft_keeps_the_wall_its_angle_was_measured_from() {
    let sections = stack(TOWARD, 1, 0.0);
    for (end, expected) in [
        (leave(-10.0, 1.0), 40_495.152_420),
        (leave(0.0, 1.2), 39_916.159_354),
    ] {
        let got = volume_of(&solid(&sections, [end, FREE], STORED_BY_0_13).unwrap());
        is(got, expected, 1e-9, "stored by 0.13.0");
    }
    // where the free wall is neither led nor made again the rule changes nothing
    let sections = stack(PLAIN, 1, 0.0);
    let ends = [leave(10.0, 1.2), leave(-5.0, 1.0)];
    let [new, old] = [NEW, STORED_BY_0_13].map(|r| rows(&solid(&sections, ends, r).unwrap()));
    assert_eq!(new, old);
    // and nothing for a square end
    let ends = [
        LoftEnd::Square {
            weight: 1.0,
            order: 1,
        },
        FREE,
    ];
    let sections = stack(TOWARD, 1, 0.0);
    let [new, old] = [NEW, STORED_BY_0_13].map(|r| rows(&solid(&sections, ends, r).unwrap()));
    assert_eq!(new, old);
}

/// What can't be built is refused by name: an angle that turns the wall down behind its section, one
/// after which a wall made again is not proved to rise (by hand it goes 0.27 past the next section, half a
/// millimetre on, and back, without crossing itself), and a loft that is refused without any angle.
#[test]
fn an_angle_that_cannot_be_had_is_refused_by_name() {
    let steep: Stack = [&[5.0, 20.0, 8.0], &[0.0, 0.5, 10.0]];
    let flat: Stack = [&[20.0, 36.0, 37.0], &[0.0, 0.5, 10.0]];
    for arcs in [1, 3] {
        let got = refusal(solid(
            &stack(steep, arcs, 0.0),
            [leave(10.0, 1.0), FREE],
            NEW,
        ));
        assert_eq!(got, LoftRefusal::LeaveTurnedFlat { end: End::Start });
        let got = refusal(solid(
            &stack(flat, arcs, 0.0),
            [leave(-10.0, 1.0), FREE],
            NEW,
        ));
        let (first, last) = (true, false);
        assert_eq!(got, LoftRefusal::LeaveFolds { first, last });
    }
    let none: Stack = [&[21.0, 104.0, 21.0], &[0.0, 9.5, 10.0]];
    let sections = stack(none, 1, 0.0);
    let free = refusal(solid(&sections, [FREE; 2], NEW));
    assert!(matches!(free, LoftRefusal::NoSoundWall { .. }), "{free:?}");
    assert_eq!(
        refusal(solid(&sections, [leave(5.0, 1.0), FREE], NEW)),
        free
    );
}
