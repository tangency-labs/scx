// Written for solidcorex. Apache-2.0.
//! Lofts along one rail of a section that is moved and turned but keeps its size (PF11294): the
//! volume is the section's area times its middle's way, whether the rail is drawn finer or coarser
//! than the loft's tolerance, and where it turns a true corner.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch, WarningKind};
use scx_make::loft::{
    Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section, loft_rails,
};
use scx_make::{Made, MakeError, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::Surface;

/// The line through `points`.
fn chords(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len() - 1;
    let mut knots = vec![0.0; 2];
    knots.extend((1..n).map(|i| i as f64 / n as f64));
    knots.extend([1.0; 2]);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// `segments` about the point `(x, y, 0)`, their x axis at the angle `a` in the plane z = 0 and
/// their y axis along z.
fn standing(x: f64, y: f64, a: f64, segments: Vec<Segment>) -> Section {
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let frame = Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(s, -c, 0.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    Section::new(frame, segments)
}

/// `n` chords of the arc of radius `r` about `centre` from the angle `from` to `to`.
fn arc(centre: [f64; 2], r: f64, from: f64, to: f64, n: u32) -> Vec<[f64; 3]> {
    (0..=n)
        .map(|i| {
            let a = from + (to - from) * f64::from(i) / f64::from(n);
            [
                centre[0] + r * fmath::cos(a),
                centre[1] + r * fmath::sin(a),
                0.0,
            ]
        })
        .collect()
}

fn lofted(sections: &[Section], rail: &NurbsCurve<3>, tol: f64) -> Made<LoftFaces> {
    along(sections, core::slice::from_ref(rail), tol)
}

/// [`lofted`], or why not.
fn along_or_not(
    sections: &[Section],
    rail: &NurbsCurve<3>,
    tol: f64,
) -> Result<Made<LoftFaces>, MakeError> {
    loft_rails(
        sections,
        &Loft::new(LoftRules::as_saved()),
        core::slice::from_ref(rail),
        RailFit::Scale,
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &mut PlainCx::new().cx(&Document::with_resolution(
            Resolution::new(Length::from_mm(1e-5)).unwrap(),
        )),
    )
}

fn along(sections: &[Section], rails: &[NurbsCurve<3>], tol: f64) -> Made<LoftFaces> {
    ended(sections, LoftEnd::Free, rails, tol)
}

/// [`along`], the loft leaving its first section as `start` says.
fn ended(
    sections: &[Section],
    start: LoftEnd,
    rails: &[NurbsCurve<3>],
    tol: f64,
) -> Made<LoftFaces> {
    loft_rails(
        sections,
        &Loft::new(LoftRules::as_saved()).with_ends(start, LoftEnd::Free),
        rails,
        RailFit::Scale,
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &mut PlainCx::new().cx(&Document::with_resolution(
            Resolution::new(Length::from_mm(1e-5)).unwrap(),
        )),
    )
    .unwrap()
}

fn volume(m: &Made<LoftFaces>) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    mass(&m.body, &spec, &mut Scratch::new(), budget, stop)
        .unwrap()
        .volume
}

/// A pipe of radius 6 round a quarter bend of radius 40, and the same at other sizes: circles at 0,
/// 30, 60 and 90 degrees and one rail round the outside or the inside, drawn in chords 2 and 1.1 times
/// as far off the arc as the loft's tolerance, 0.9 times and a quarter. A joint of the chords lies at
/// every section.
///
/// Pappus: the volume is `36 pi * 20 pi`. The loft's middle runs round the bend with its sections
/// (PF11321), and a station is sized by the rail's distance from it, 6: chords two tolerances off, 0.002
/// of 6, change its area by 0.4 % at most. The chords are no corners: the pipe is one wall. Taken for
/// corners, they gave 31 to 34 % too much outside and 27 % too little inside.
#[test]
fn a_pipe_round_a_bend_keeps_its_size_however_its_rail_is_drawn() {
    let quarter = PI / 2.0;
    for k in [0.1, 0.5, 1.0, 1.5] {
        let (bend, r, tol) = (40.0 * k, 6.0 * k, 6e-3 * k);
        let sections: Vec<Section> = (0..4)
            .map(|i| {
                let a = quarter * f64::from(i) / 3.0;
                let ring = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
                standing(bend * fmath::cos(a), bend * fmath::sin(a), a, vec![ring])
            })
            .collect();
        let right = PI * r * r * bend * quarter;
        let mut sizes = Vec::new();
        for out in [bend + r, bend - r] {
            for off in [2.0, 1.1, 0.9, 0.25] {
                // A chord of the angle a stands `out a^2 / 8` off its arc; three to a section's step.
                let n = 3 * (quarter / (3.0 * (8.0 * off * tol / out).sqrt())).ceil() as u32;
                let rail = chords(&arc([0.0; 2], out, 0.0, quarter, n));
                let made = lofted(&sections, &rail, tol);
                let what = format!("size {k}, rail {out}, {n} chords");
                assert_eq!(made.faces.walls.len(), 1, "{what}");
                let v = volume(&made);
                assert!((v - right).abs() < 0.005 * right, "{what}: {v} for {right}");
                sizes.push(v / right);
            }
        }
        // The chords' length moves the size by no more than the rail: a tolerance or two of 6 across.
        for side in sizes.chunks(4) {
            let (lo, hi) = side
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
            assert!(hi - lo < 0.01, "size {k}: {sizes:?}");
        }
    }
}

/// A pipe of radius 5 that runs 40 straight and then round a bend of radius 30, through three circles:
/// at its start, where the bend begins, and at its end. One rail along its outer or its inner side.
///
/// The volume is the area times the middle's way, `25 pi (40 + 30 a)`. The first two sections are equal,
/// so the run between them is straight (PF10908); the bend past it turns with its sections (PF11321).
/// Each of the two alone left the bend's middle off its arc, and one rail sizes by the distance from it.
#[test]
fn a_straight_run_into_a_bend_keeps_its_size() {
    for degrees in [30.0, 60.0, 90.0] {
        let turn = PI * degrees / 180.0;
        let ring = |x: f64, y: f64, a: f64| {
            let ring = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
            standing(x, y, a, vec![ring])
        };
        let end = [30.0 * fmath::cos(turn), 30.0 * fmath::sin(turn)];
        let sections = [
            ring(30.0, -40.0, 0.0),
            ring(30.0, 0.0, 0.0),
            ring(end[0], end[1], turn),
        ];
        let right = PI * 25.0 * (40.0 + 30.0 * turn);
        for r in [35.0, 25.0] {
            for n in [30, 300] {
                let mut rail = vec![[r, -40.0, 0.0]];
                rail.extend(arc([0.0; 2], r, 0.0, turn, n));
                let v = volume(&lofted(&sections, &chords(&rail), 5e-3));
                assert!(
                    (v - right).abs() < 0.005 * right,
                    "{degrees} degrees, rail {r}, {n} chords: {v} for {right}"
                );
            }
        }
    }
}

/// The pipe of radius 6 round a quarter bend of radius 40, along one rail outside or inside whose
/// chords are of uneven lengths, the lengths changing at a section too: one wall, of its size.
/// Its rail's chords stand up to 1.9 tolerances off the bend. Taken for corners, such changes
/// cut the pipe into more walls.
#[test]
fn a_pipe_round_a_bend_keeps_its_size_with_uneven_chords() {
    let quarter = PI / 2.0;
    let sections: Vec<Section> = (0..4)
        .map(|i| {
            let a = quarter * f64::from(i) / 3.0;
            let ring = Segment::circle(Point2::new(0.0, 0.0), 6.0, Sense::Forward);
            standing(40.0 * fmath::cos(a), 40.0 * fmath::sin(a), a, vec![ring])
        })
        .collect();
    // Where the run from a section to the next is cut, as shares of it.
    let mixed: Vec<f64> = (1..=3)
        .map(|i| 0.025 * f64::from(i))
        .chain((1..13).map(|i| 0.075 + 0.925 * f64::from(i) / 13.0))
        .collect();
    let even = |n: u32| -> Vec<f64> { (1..n).map(|i| f64::from(i) / f64::from(n)).collect() };
    let mut halved = vec![0.04];
    halved.extend((1..8).flat_map(|i| [f64::from(i) / 8.0, f64::from(i) / 8.0 + 0.04]));
    let right = 720.0 * PI * PI;
    for (name, cuts) in [
        ("fine after coarse", [&even(14), &even(30), &even(14)]),
        ("short at each section", [&mixed, &mixed, &mixed]),
        ("long and short in turn", [&halved, &even(12), &halved]),
    ] {
        for r in [46.0, 34.0] {
            let mut angles = Vec::new();
            for (i, cuts) in (0_u32..).zip(cuts) {
                let at = |c: f64| quarter * (f64::from(i) + c) / 3.0;
                angles.push(at(0.0));
                angles.extend(cuts.iter().map(|&c| at(c)));
            }
            angles.push(quarter);
            let points: Vec<[f64; 3]> = angles
                .iter()
                .map(|&a| [r * fmath::cos(a), r * fmath::sin(a), 0.0])
                .collect();
            let made = lofted(&sections, &chords(&points), 6e-3);
            assert_eq!(made.faces.walls.len(), 1, "{name}, rail {r}");
            let v = volume(&made);
            assert!((v - right).abs() < 0.02 * right, "{name}, rail {r}: {v}");
        }
    }
}

/// A bar 10 wide that turns 10 degrees at a section across its mitre and turns back 0.45 along its
/// rail farther on, where no section stands: it is mitred at both, so that each wall is cut in three. The
/// area, 100, times the middle's way: a mitre takes `t` from the leg that the rail is outside of and gives
/// as much to the other, so 10 up to the section and 10.45 past it.
#[test]
fn a_kink_beside_a_short_leg_is_a_corner() {
    let h = 5.0;
    let turn = PI / 18.0;
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let t = h * fmath::sin(turn / 2.0) / fmath::cos(turn / 2.0);
    let bar = |x: f64, y: f64, a: f64, wide: f64| {
        let p = [[-wide, -h], [wide, -h], [wide, h], [-wide, h]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        standing(x, y, a, sides)
    };
    let past = [h - 0.45 * s, t + 0.45 * c];
    let end = past[1] + 10.0;
    let rail = [
        [h, t - 10.0, 0.0],
        [h, t, 0.0],
        [past[0], past[1], 0.0],
        [past[0], end, 0.0],
    ];
    let sections = [
        bar(0.0, t - 10.0, 0.0, h),
        bar(0.0, 0.0, turn / 2.0, h / fmath::cos(turn / 2.0)),
        bar(past[0] - h, end, 0.0, h),
    ];
    let made = lofted(&sections, &chords(&rail), 6e-3);
    assert_eq!(made.faces.walls.len(), 12);
    let (v, right) = (volume(&made), 100.0 * (10.0 - t + 0.45 + 10.0 + t));
    assert!((v - right).abs() < 1e-9 * right, "{v} for {right}");
}

/// A bar 10 wide that runs 30 up y, turns a true corner at a section across its mitre, and runs on:
/// straight for 30 more, or round a bend of radius 40 by 60 degrees through four sections, along one
/// rail up the middle of its outer or its inner side, the bend's part of it in 300 chords.
///
/// The area, 100, times the middle's way: a mitre takes from one leg what it gives the other. Straight
/// on, the loft is ruled and exact. Round the bend the middle turns with the sections. Inside, the rail
/// runs from the mitre straight onto the bend's side, off it by `hypot(35, 5 tan 30) - 35 = 0.12` of 5 at
/// most, for the corner of 60 degrees, and only at the bend's start: 0.62 % is allowed. The corner
/// cuts each wall in two, and that one in three, as the loft comes askew off so wide a mitre and is left
/// as at a corner where the bend starts. Run through smooth, the bend at 10 degrees had 12 % too much inside.
#[test]
fn a_bar_round_a_true_corner_keeps_its_size() {
    let h = 5.0;
    let bar = |x: f64, y: f64, a: f64, wide: f64| {
        let p = [[-wide, -h], [wide, -h], [wide, h], [-wide, h]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        standing(x, y, a, sides)
    };
    for degrees in [2.0, 10.0, 30.0, 60.0] {
        let turn = PI * degrees / 180.0;
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let (half_s, half_c) = (fmath::sin(turn / 2.0), fmath::cos(turn / 2.0));
        let start = [
            bar(0.0, -30.0, 0.0, h),
            bar(0.0, 0.0, turn / 2.0, h / half_c),
        ];
        for d in [h, -h] {
            let corner = [d, d * half_s / half_c, 0.0];
            let up = [[d, -30.0, 0.0], corner];
            let mut sections = start.to_vec();
            sections.push(bar(-30.0 * s, 30.0 * c, turn, h));
            let mut rail = up.to_vec();
            rail.push([-30.0 * s + d * c, 30.0 * c + d * s, 0.0]);
            let made = lofted(&sections, &chords(&rail), 4e-3);
            let v = volume(&made);
            assert_eq!(made.faces.walls.len(), 8, "{degrees} {d}");
            assert!((v - 6000.0).abs() < 1e-6, "{degrees} {d}: {v}");

            let centre = [-40.0 * c, -40.0 * s];
            let mut sections = start.to_vec();
            for i in 1..=4 {
                let a = turn + PI / 12.0 * f64::from(i);
                let (s, c) = (fmath::sin(a), fmath::cos(a));
                sections.push(bar(centre[0] + 40.0 * c, centre[1] + 40.0 * s, a, h));
            }
            // The rail meets the mitre before the bend's start outside, past it inside, and runs
            // from there straight onto the bend's side, where it touches it.
            let mut rail = up.to_vec();
            let past = 2.0 * fmath::atan2(h * half_s / half_c, 40.0 - h);
            let from = if d > 0.0 { turn } else { turn + past };
            rail.extend(arc(centre, 40.0 + d, from, turn + PI / 3.0, 300));
            let made = lofted(&sections, &chords(&rail), 4e-3);
            let (v, right) = (volume(&made), 100.0 * (30.0 + 40.0 * PI / 3.0));
            let walls = if degrees > 45.0 && d < 0.0 { 12 } else { 8 };
            assert_eq!(made.faces.walls.len(), walls, "{degrees} {d}, bend");
            assert!(
                (v - right).abs() < 0.0062 * right,
                "{degrees} {d}, bend: {v} for {right}"
            );
        }
    }
}

/// The bar round a corner with straight legs, the rail's corner cut by a step `long` across it, the
/// section on the step's middle, drawn either way (PF11335).
///
/// - A step the tolerance, 4e-3, hides leaves the bar as it is: 6000. The rail is within the tolerance of
///   the one with a corner, 5 from the middle, so each wire's size is within a part 8e-4 of its own and the
///   volume within 9.6. Run through smooth, the corner of 60 degrees had 1688 outside and 14098 inside.
/// - One it does not hide is refused by name, the section made to end on the rail or it would be off it.
#[test]
fn a_corner_cut_by_a_step_is_whole_or_named() {
    let h = 5.0;
    let bar = |x: f64, y: f64, a: f64, [lo, hi]: [f64; 2]| {
        let p = [[lo, -h], [hi, -h], [hi, h], [lo, h]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        standing(x, y, a, sides)
    };
    for degrees in [10.0, 60.0] {
        let turn = PI * degrees / 180.0;
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let (half_s, half_c) = (fmath::sin(turn / 2.0), fmath::cos(turn / 2.0));
        for d in [h, -h] {
            for (long, hidden) in [
                (1e-6, true),
                (1e-4, true),
                (1e-3, true),
                (1e-2, true),
                (1.0, false),
            ] {
                let t = d * half_s / half_c;
                let back = long / (2.0 * half_c);
                let mut rail = vec![
                    [d, -30.0, 0.0],
                    [d, t - back, 0.0],
                    [d - back * s, t + back * c, 0.0],
                    [-30.0 * s + d * c, 30.0 * c + d * s, 0.0],
                ];
                // where the step crosses the mitre
                let on = d / half_c - back * half_s;
                let wide = h / half_c;
                let across = match (hidden, d > 0.0) {
                    (true, _) => [-wide, wide],
                    (false, true) => [-wide, on],
                    (false, false) => [on, wide],
                };
                let mut sections = vec![
                    bar(0.0, -30.0, 0.0, [-h, h]),
                    bar(0.0, 0.0, turn / 2.0, across),
                    bar(-30.0 * s, 30.0 * c, turn, [-h, h]),
                ];
                for turned in [false, true] {
                    let what = format!("{degrees} {d} {long} {turned}");
                    if turned {
                        sections.reverse();
                        rail.reverse();
                    }
                    if hidden {
                        let made = lofted(&sections, &chords(&rail), 4e-3);
                        let v = volume(&made);
                        assert_eq!(made.faces.walls.len(), 8, "{what}");
                        assert!((v - 6000.0).abs() < 9.6, "{what}: {v}");
                    } else {
                        let refused = loft_rails(
                            &sections,
                            &Loft::new(LoftRules::as_saved()),
                            &[chords(&rail)],
                            RailFit::Scale,
                            Accuracy::new(Length::from_mm(4e-3)).unwrap(),
                            &mut PlainCx::new().cx(&Document::with_resolution(
                                Resolution::new(Length::from_mm(1e-5)).unwrap(),
                            )),
                        )
                        .unwrap_err()
                        .to_string();
                        assert!(
                            refused.starts_with("the rail cuts the corner at section 1 by a step"),
                            "{what}: {refused}"
                        );
                    }
                }
            }
        }
    }
}

/// The section refused by name for standing on a step across a corner of the rail.
fn step_refused(sections: &[Section], rail: &NurbsCurve<3>, tol: f64) -> Option<usize> {
    match refusal(&along_or_not(sections, rail, tol)) {
        Some(LoftRefusal::StepAtCorner { section, .. }) => Some(section),
        _ => None,
    }
}

fn refusal(made: &Result<Made<LoftFaces>, MakeError>) -> Option<LoftRefusal> {
    match made {
        Err(MakeError::Loft(LoftError::Refused(refused))) => Some(*refused),
        _ => None,
    }
}

/// The sections of `made` said to stand across a corner that the loft ran through smooth.
fn straddled(made: &Made<LoftFaces>) -> Vec<usize> {
    let of = |w: &scx_brep::op::Warning| match w.kind {
        WarningKind::SectionMayStraddleCorner { section } => Some(section),
        _ => None,
    };
    made.faces.warnings.iter().filter_map(of).collect()
}

/// The area between the rail `on`, its joints and the places of the sections on it, and the bar's far side,
/// which is `ends` wide at the first and the last of these and `mid` at the one in the middle, evenly on
/// along the rail. At each it is cut in the plane that halves the turn there.
fn tapered(on: &[[f64; 2]], ends: f64, mid: f64) -> f64 {
    let way = |a: [f64; 2], b: [f64; 2]| {
        let long = fmath::hypot(b[0] - a[0], b[1] - a[1]);
        ([(b[0] - a[0]) / long, (b[1] - a[1]) / long], long)
    };
    let last = on.len() - 1;
    let longs: Vec<f64> = on.windows(2).map(|w| way(w[0], w[1]).1).collect();
    let half = longs[..last / 2].iter().sum::<f64>();
    let far = (0..=last).map(|i| {
        let into = way(on[i.max(1) - 1], on[i.max(1)]).0;
        let past = way(on[i.min(last - 1)], on[i.min(last - 1) + 1]).0;
        let n = [into[1] + past[1], -into[0] - past[0]];
        let n = [
            n[0] / fmath::hypot(n[0], n[1]),
            n[1] / fmath::hypot(n[0], n[1]),
        ];
        // (the first half of the way, and the second backwards)
        let gone = longs[..i.min(last - i)].iter().sum::<f64>();
        let wide = ends + (mid - ends) * gone / half;
        let along = wide / (n[0] * into[1] - n[1] * into[0]);
        [on[i][0] + n[0] * along, on[i][1] + n[1] * along]
    });
    let ring: Vec<[f64; 2]> = on
        .iter()
        .copied()
        .chain(far.collect::<Vec<_>>().into_iter().rev())
        .collect();
    let twice: f64 = (0..ring.len())
        .map(|i| (ring[i], ring[(i + 1) % ring.len()]))
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum();
    twice.abs() / 2.0
}

/// A bar 10 wide round 60 degrees, the rail's corner cut by a chord 8 long or rounded at a radius of 2 in 3,
/// 4 or 10 chords, and a section on the turn's middle, drawn either way. The loft goes along the legs and
/// round the turn as the rail does, tapering evenly to the section on it ([`tapered`]), where it ran
/// smooth over all of it and named the section (PF11526). Across 3 chords the section is refused by
/// name (PF11335), and so is a bar that would fold: 10 wide inside a radius of 2.
///
/// With a section across each end of the chord it is exact: the area, 100, times the middle's way. A pipe
/// round a bend in chords that the tolerance hides says nothing, and nor does one whose sections meet it
/// at its joints.
#[test]
fn a_loft_round_a_turn_with_a_section_on_it_goes_along_the_rail() {
    let h = 5.0;
    let turn = PI / 3.0;
    let bar = |[x, y]: [f64; 2], a: f64, lo: f64, hi: f64| {
        let p = [[lo, -h], [hi, -h], [hi, h], [lo, h]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        standing(x, y, a, sides)
    };
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let (half_s, half_c) = (fmath::sin(turn / 2.0), fmath::cos(turn / 2.0));
    let wide = h / half_c;
    for d in [h, -h] {
        // The corner of the rail, and the rail from it by `back` either way.
        let corner = [d, d * half_s / half_c];
        let ends = [[d, -30.0, 0.0], [-30.0 * s + d * c, 30.0 * c + d * s, 0.0]];
        let mut turns = Vec::new();
        let off = 8.0 / (2.0 * half_c);
        turns.push((
            vec![
                [corner[0], corner[1] - off, 0.0],
                [corner[0] - off * s, corner[1] + off * c, 0.0],
            ],
            off * half_s,
        ));
        for n in [3, 4, 10] {
            // (the arc's joints off its circle by nothing, a chord's middle by its sagitta)
            let r = 2.0;
            let start = [corner[0], corner[1] - r * half_s / half_c];
            let sagitta = if n % 2 == 0 {
                0.0
            } else {
                r * (1.0 - fmath::cos(turn / (2.0 * f64::from(n))))
            };
            turns.push((
                arc([start[0] - r, start[1]], r, 0.0, turn, n),
                r / half_c - r + sagitta,
            ));
        }
        for (on, in_by) in turns {
            // the section ends where the rail crosses the mitre, `in_by` from the corner
            let met = d / half_c - in_by;
            let (lo, hi) = if d > 0.0 { (-wide, met) } else { (met, wide) };
            let mut sections = vec![
                bar([0.0, -30.0], 0.0, -h, h),
                bar([0.0, 0.0], turn / 2.0, lo, hi),
                bar([-30.0 * s, 30.0 * c], turn, -h, h),
            ];
            let mut rail = vec![ends[0]];
            rail.extend(&on);
            rail.push(ends[1]);
            for back in [false, true] {
                if back {
                    sections.reverse();
                    rail.reverse();
                }
                if on.len() == 4 {
                    // one chord across the middle of the turn, short beside the legs, is a corner's step
                    assert_eq!(
                        step_refused(&sections, &chords(&rail), 4e-3),
                        Some(1),
                        "{d} {back}"
                    );
                    continue;
                }
                let name = format!("{d}, {} joints, {back}", on.len());
                let made = along_or_not(&sections, &chords(&rail), 4e-3);
                if d > 0.0 && on.len() > 2 {
                    let folds = LoftRefusal::TurnsWithin { span: 0 };
                    assert_eq!(refusal(&made), Some(folds), "{name}");
                    continue;
                }
                let made = made.unwrap();
                assert_eq!(straddled(&made), [0_usize; 0], "{name}");
                let joints = on.len();
                let mut on: Vec<[f64; 2]> = rail.iter().map(|&[x, y, _]| [x, y]).collect();
                let half = on.len() / 2;
                let lean = if on.len().is_multiple_of(2) {
                    let [a, b] = [on[half - 1], on[half]];
                    on.insert(half, [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0]);
                    1.0
                } else {
                    let chords = on.len() - 3;
                    fmath::cos(turn / (2.0 * chords as f64))
                };
                if (d > 0.0) != back {
                    on.reverse();
                }
                let (v, right) = (volume(&made), 10.0 * tapered(&on, 10.0, (hi - lo) * lean));
                // four walls for each leg, each chord and each side of the section on one, and exact; or four
                // in all where the tolerance hides the chords, smooth through the section too, where the taper
                // turns about
                let (walls, off) = match joints {
                    2 => (16, 1e-9),
                    5 => (24, 1e-9),
                    _ => (4, 2.5e-3),
                };
                assert!((v - right).abs() < off * right, "{name}: {v} for {right}");
                assert_eq!(made.faces.walls.len(), walls, "{name}");
            }
        }
        // The chord again, 8 long, with a section across each of its ends.
        let quarter = turn / 4.0;
        let (qs, qc) = (fmath::sin(quarter), fmath::cos(quarter));
        let step = 8.0 - 2.0 * d * qs / qc;
        let first = [0.0, 0.0];
        let second = [-step * half_s, step * half_c];
        let end = [second[0] - 30.0 * s, second[1] + 30.0 * c];
        let joint = |[x, y]: [f64; 2], a: f64| {
            let out = d / qc;
            [x + out * fmath::cos(a), y + out * fmath::sin(a), 0.0]
        };
        let sections = [
            bar([0.0, -30.0], 0.0, -h, h),
            bar(first, quarter, -h / qc, h / qc),
            bar(second, 3.0 * quarter, -h / qc, h / qc),
            bar(end, turn, -h, h),
        ];
        let rail = [
            ends[0],
            joint(first, quarter),
            joint(second, 3.0 * quarter),
            [end[0] + d * c, end[1] + d * s, 0.0],
        ];
        let made = lofted(&sections, &chords(&rail), 4e-3);
        assert_eq!(straddled(&made), [0_usize; 0], "{d}");
        assert_eq!(made.faces.walls.len(), 12);
        let (v, right) = (volume(&made), 100.0 * (60.0 + step));
        assert!((v - right).abs() < 1e-6 * right, "{d}: {v} for {right}");
    }
    let ring = |a: f64| {
        let ring = Segment::circle(Point2::new(0.0, 0.0), 6.0, Sense::Forward);
        standing(40.0 * fmath::cos(a), 40.0 * fmath::sin(a), a, vec![ring])
    };
    let quarter = PI / 2.0;
    let sections: Vec<Section> = (0..4).map(|i| ring(quarter * f64::from(i) / 3.0)).collect();
    for (r, n) in [(46.0, 120), (34.0, 120), (46.0, 3), (34.0, 3)] {
        let rail = chords(&arc([0.0, 0.0], r, 0.0, quarter, n));
        let made = lofted(&sections, &rail, 6e-3);
        assert_eq!(straddled(&made), [0_usize; 0], "{r} {n}");
    }
}

/// Squares 10, 16 and 10 wide at 0, 30 and 60 up, the middle one in a stretch 4 long where the rail runs
/// straight up. The rail turns by 12 degrees over that stretch and the loft goes straight, so nothing is
/// refused, whether the last section is level or cut 8 degrees aslant about its middle: across the rail's
/// plane, or in it, with the square drawn on to where the slant plane cuts it.
///
/// Level: two frustums 28 high and the box between, `2 * 28 (100 + 160 + 256) / 3 + 4 * 256 = 10656`. A
/// slant cut through the middle takes from one side what it gives the other but for the taper beside it,
/// under `2 * 10 * (5 tan 8)^2 (6 / 28) / 3 < 1`; the straight walls to its edges are not the level loft's,
/// and stay within the height of the cut, 0.7, of the last section's area, 100.
#[test]
fn a_section_on_a_flat_between_two_tapers_is_no_corner() {
    let slant = PI * 8.0 / 180.0;
    let (s, c) = (fmath::sin(slant), fmath::cos(slant));
    let last = |normal: Vec3, x: Vec3, wide: [f64; 2]| {
        let p = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
            .map(|[x, y]| Point2::new(5.0 * wide[0] * x, 5.0 * wide[1] * y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        let frame = Frame::new(Point3::new(0.0, 0.0, 60.0), normal, x).unwrap();
        Section::new(frame, sides)
    };
    for (what, end, x, z, most) in [
        ("level", level(0.0, 60.0, square(5.0)), 5.0, 60.0, 16.0),
        (
            "across the rail's plane",
            last(Vec3::new(0.0, s, c), Vec3::X, [1.0, 1.0 / c]),
            5.0,
            60.0,
            71.0,
        ),
        (
            "in the rail's plane",
            last(Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s), [1.0 / c, 1.0]),
            5.0,
            60.0 - 5.0 * s / c,
            71.0,
        ),
    ] {
        let mut sections = vec![
            level(0.0, 0.0, square(5.0)),
            level(0.0, 30.0, square(8.0)),
            end,
        ];
        let mut rail = vec![
            [5.0, 0.0, 0.0],
            [8.0, 0.0, 28.0],
            [8.0, 0.0, 32.0],
            [x, 0.0, z],
        ];
        for back in [false, true] {
            if back {
                sections.reverse();
                rail.reverse();
            }
            let made = lofted(&sections, &chords(&rail), 4e-3);
            let v = volume(&made);
            assert_eq!(made.faces.walls.len(), 4, "{what} {back}");
            // (level: each wire within the tolerance, 4 sides of 16 at most, 60 up)
            assert!((v - 10656.0).abs() < most, "{what} {back}: {v}");
        }
    }
}

/// `segments` in the plane z = `z` about the point `(x, 0, z)`.
fn level(x: f64, z: f64, segments: Vec<Segment>) -> Section {
    let at = Point3::new(x, 0.0, z);
    let frame = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    Section::new(frame, segments)
}

/// The square of half width `h`.
fn square(h: f64) -> Vec<Segment> {
    let p = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

/// Two equal sections 30 apart, squares 10 wide or circles of radius 5, then one of 0.6 the size 12
/// further on and 9 aside (PF10908), along rails that run straight up the equal span and bend over to the
/// small section, smooth, or turning a corner at the middle section.
///
/// Between the equal sections the loft is their prism, whatever comes after: 30 times their area. Beyond,
/// in the slab of 12, a section is sized by the rail's distance from the loft's middle, 7.3 at most here:
/// the middle goes `9 (3 t^2 - t^3) / 2` aside, `t` of the way.
/// With one curve through all three sections the equal span swelled to more than twice its size.
#[test]
fn a_span_between_equal_sections_keeps_its_size_before_a_taper() {
    let circle = |r: f64| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    // Up the side at `d` of the middle, and over to the small section's.
    let rail = |d: f64, smooth: bool| {
        let to = 9.0 + 0.6 * d;
        let leave = if smooth { [d, 34.0] } else { [d + 3.0, 34.0] };
        let p = [
            [d, 0.0],
            [d, 10.0],
            [d, 20.0],
            [d, 30.0],
            leave,
            [to, 38.0],
            [to, 42.0],
        ];
        let half = 5.0 / 7.0;
        let knots = [vec![0.0; 4], vec![half; 3], vec![1.0; 4]].concat();
        let points = p.iter().map(|&[x, z]| [x, 0.0, z]).collect();
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
    };
    for round in [false, true] {
        let of = |h: f64| if round { circle(h) } else { square(h) };
        let area = |h: f64| if round { PI * h * h } else { 4.0 * h * h };
        let sections = [
            level(0.0, 0.0, of(5.0)),
            level(0.0, 30.0, of(5.0)),
            level(9.0, 42.0, of(3.0)),
        ];
        for smooth in [true, false] {
            for rails in [
                vec![rail(5.0, smooth)],
                vec![rail(-5.0, smooth)],
                vec![rail(5.0, smooth), rail(-5.0, smooth)],
            ] {
                let what = format!("round {round}, smooth {smooth}, {} rails", rails.len());
                let made = along(&sections, &rails, 4e-3);
                let mut seen = 0;
                // (a flat wall is its plane; the volume below holds it)
                for p in on_walls(&made).into_iter().filter(|p| p.z <= 30.0) {
                    let from = if round {
                        (p.x * p.x + p.y * p.y).sqrt()
                    } else {
                        p.x.abs().max(p.y.abs())
                    };
                    assert!((from - 5.0).abs() < 4e-3, "{what}: {p:?}");
                    seen += 1;
                }
                assert!(seen > 0, "{what}");
                let past = volume(&made) - 30.0 * area(5.0);
                assert!(
                    past > 0.0 && past < 12.0 * area(7.5),
                    "{what}: {past} past the span"
                );
            }
        }
    }
}

/// Two equal squares 10 wide, 30 apart, then a rectangle 10 by 6, 12 further on and 9 aside, along one
/// smooth rail up the squares' side: the whole volume, against a reference of its own (PF10908).
///
/// All four corners go equally far from the second section to the third, `a = sqrt(9^2 + 2^2 + 12^2)`,
/// so the loft's parameter runs `30 : a` over its spans. Past the equal span, at the share `s` of the
/// second, a cubic that starts along the prism and ends without curvature has gone the part
/// `h = (3 s^2 - s^3) / 2` aside, and stands `a s + (12 - a) h` up.
/// - A rail on that loft's own wall changes nothing. The sections are `10 (10 - 4 h)` and stay level, so
///   the piece is `20 [a (5 - 3/4) + (12 - a) (5 - 1)] = 960 + 5 a`: 4035.6637 with the prism's 3000.
/// - A rail that bows out by `g = 4 s^2 (1 - s)` more sizes the section about its middle by
///   `k = 1 + g / 5`, across the way `d` the middle goes there, and the middle is `g d_x d` further on.
///   The swept volume is the integral of the section's area vector along the middle's way, taken here in
///   4000 steps.
#[test]
fn a_taper_after_an_equal_span_has_the_volume_of_its_swept_section() {
    let a = 229.0_f64.sqrt();
    let deep = [[-5.0, -3.0], [5.0, -3.0], [5.0, 3.0], [-5.0, 3.0]].map(|[x, y]| Point2::new(x, y));
    let last = (0..4)
        .map(|i| Segment::line(deep[i], deep[(i + 1) % 4]))
        .collect();
    let sections = [
        level(0.0, 0.0, square(5.0)),
        level(0.0, 30.0, square(5.0)),
        level(9.0, 42.0, last),
    ];
    for bow in [0.0, 4.0] {
        // the middle, half the depth, the size and the way at `s`
        let at = |s: f64| {
            let h = (3.0 * s * s - s * s * s) / 2.0;
            let dh = (6.0 * s - 3.0 * s * s) / 2.0;
            let (x, z) = (9.0 * dh, a + (12.0 - a) * dh);
            let long = (x * x + z * z).sqrt();
            let d = [x / long, z / long];
            let g = bow * s * s * (1.0 - s);
            let middle = [
                9.0 * h + g * d[0] * d[0],
                a * s + (12.0 - a) * h + g * d[0] * d[1],
            ];
            (middle, 5.0 - 2.0 * h, 1.0 + g / 5.0, d)
        };
        let n = 4000;
        let mut past = 0.0;
        for i in 0..n {
            let s = |j: f64| (f64::from(i) + j) / f64::from(n);
            let (_, half, k, d) = at(s(0.5));
            let (from, to) = (at(s(0.0)).0, at(s(1.0)).0);
            let (dx, dz) = (to[0] - from[0], to[1] - from[1]);
            // the section's side along x, sized across `d` only
            let side = [k - (k - 1.0) * d[0] * d[0], -(k - 1.0) * d[0] * d[1]];
            past += 20.0 * half * k * (side[0] * dz - side[1] * dx);
        }
        if bow == 0.0 {
            assert!((past - (960.0 + 5.0 * a)).abs() < 1e-4, "{past}");
        }
        let right = 3000.0 + past;
        let points = [
            [5.0, 0.0],
            [5.0, 10.0],
            [5.0, 20.0],
            [5.0, 30.0],
            [5.0, 30.0 + a / 3.0],
            [5.0 + (13.5 + bow) / 3.0, 36.0 + a / 6.0],
            [14.0, 42.0],
        ];
        let half = 30.0 / (30.0 + a);
        let knots = [vec![0.0; 4], vec![half; 3], vec![1.0; 4]].concat();
        let points = points.iter().map(|&[x, z]| [x, 0.0, z]).collect();
        let rail = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let v = volume(&along(&sections, &[rail], 1e-4));
        assert!(
            (v - right).abs() < 2e-5 * right,
            "bow {bow}: {v} for {right}"
        );
    }
}

/// Bars 12 deep and 10, 10 and 20 wide, `l = 10 pi` apart up a straight line, along a rail up the side
/// they share, with joints put into it: the loft of PF10908 wherever they are, and drawn either way (PF11442).
///
/// Of the wall's five control points, its first corner again last, three go 10 aside as well where that
/// corner does, two where it does not (drawn back), and the others straight up. The middle section is at
/// the mean `m` over the five of `l / (l + sqrt(l^2 + 100))` and `1 / 2`, so the second span is as wide as
/// `h = l (1 - m) / m` to the first's `l`. At its share `s` the width is `10 + 10 H`, `H = (3 s^2 - s^3) / 2`,
/// at the height `h s + (l - h) H`: with the prism's `120 l` that is `120 [2 l + 3 h / 8 + (l - h) / 2]`,
/// 8939.70, or 8944.36 drawn back. A rail that asks for no station gives that. One that asks for some puts
/// the wires at their way along it, and the skin between them is the loft's to 0.1 %. Without a station the
/// taper was a parabola: 8788.55.
#[test]
fn a_free_taper_after_an_equal_span_does_not_hang_on_the_rail_s_joints() {
    let l = 10.0 * PI;
    let wide = |w: f64| {
        let p = [[5.0 - w, -6.0], [5.0, -6.0], [5.0, 6.0], [5.0 - w, 6.0]]
            .map(|[x, y]| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect()
    };
    for (back, aside) in [(false, 3.0), (true, 2.0)] {
        let m = ((5.0 - aside) * 0.5 + aside * l / (l + (l * l + 100.0).sqrt())) / 5.0;
        let h = l * (1.0 - m) / m;
        let right = 120.0 * (2.0 * l + 3.0 * h / 8.0 + (l - h) / 2.0);
        let mut sections = [
            level(0.0, 0.0, wide(10.0)),
            level(0.0, l, wide(10.0)),
            level(0.0, 2.0 * l, wide(20.0)),
        ];
        if back {
            sections.reverse();
        }
        for joints in [
            &[][..],
            &[1.0],
            &[0.5, 1.0],
            &[1.5],
            &[1.0, 1.5],
            &[1.0, 1.25, 1.5],
        ] {
            let mut rail = vec![[5.0, 0.0, 0.0]];
            rail.extend(joints.iter().map(|&at| [5.0, 0.0, at * l]));
            rail.push([5.0, 0.0, 2.0 * l]);
            if back {
                rail.reverse();
            }
            let made = lofted(&sections, &chords(&rail), 6e-3);
            let v = volume(&made);
            let off = if made.faces.certificate.wires == 3 {
                1e-6
            } else {
                1e-3
            };
            assert!(
                (v - right).abs() < off * right,
                "{joints:?} {back}: {v} for {right}"
            );
        }
    }
}

/// The same squares along a rail straight from section to section: a prism and a ruled piece, `12 (100 +
/// 36 + 60) / 3 = 784`. Past the corner nothing of the equal span is held on.
#[test]
fn past_a_corner_after_an_equal_span_the_loft_is_ruled() {
    let sections = [
        level(0.0, 0.0, square(5.0)),
        level(0.0, 30.0, square(5.0)),
        level(9.0, 42.0, square(3.0)),
    ];
    for [d, to] in [[5.0, 12.0], [-5.0, 6.0]] {
        let rail = chords(&[[d, 0.0, 0.0], [d, 0.0, 30.0], [to, 0.0, 42.0]]);
        let v = volume(&lofted(&sections, &rail, 4e-3));
        assert!((v - 3784.0).abs() < 1e-6, "{d}: {v}");
    }
}

/// Every point of a grid on the NURBS walls of `m`.
fn on_walls(m: &Made<LoftFaces>) -> Vec<Point3> {
    let mut out = Vec::new();
    for &wall in &m.faces.walls {
        let Surface::Nurbs(net) = m.body.face(wall).unwrap().surface() else {
            continue;
        };
        let d = net.domain();
        for i in 0..=16 {
            for j in 0..=64 {
                let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(i) / 16.0;
                let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(j) / 64.0;
                let p = net.point([u, v], [Approach::Above; 2]).unwrap();
                out.push(Point3::from_array(p));
            }
        }
    }
    out
}

/// A quarter bend of radius 40 of a pipe of radius 6 (PF11321), from its two end circles, or with one
/// or two sections between, evenly or not, along one rail outside, inside or on top, from either end.
///
/// Pappus: `36 pi * 20 pi = 720 pi^2`. Every point of the wall is 6 from the bend's circle: the sections
/// between are circles, not only as large. The rail is in chords a quarter of the tolerance, 6e-3, off
/// its arc, and the wall is held along it alone, so a few tolerances are allowed. The loft's middle ran
/// straight between two sections: outside the pipe had 7 times its volume, inside half or none.
#[test]
fn a_quarter_bend_along_one_rail_is_the_pipe_from_any_sections_and_side() {
    let quarter = PI / 2.0;
    let right = 720.0 * PI * PI;
    let ring = |a: f64| {
        let ring = Segment::circle(Point2::new(0.0, 0.0), 6.0, Sense::Forward);
        standing(40.0 * fmath::cos(a), 40.0 * fmath::sin(a), a, vec![ring])
    };
    for shares in [
        vec![0.0, 1.0],
        vec![0.0, 0.5, 1.0],
        vec![0.0, 0.2, 1.0],
        vec![0.0, 0.25, 0.6, 1.0],
    ] {
        for (r, z) in [(46.0, 0.0), (34.0, 0.0), (40.0, 6.0)] {
            // Chords of the angle `a` stand `46 a^2 / 8` off, 0.0014 for 100 of them; a joint at every
            // section above.
            let mut points = arc([0.0; 2], r, 0.0, quarter, 100);
            for p in &mut points {
                p[2] = z;
            }
            for back in [false, true] {
                let mut sections: Vec<Section> = shares.iter().map(|s| ring(s * quarter)).collect();
                let mut points = points.clone();
                if back {
                    sections.reverse();
                    points.reverse();
                }
                let what = format!("sections at {shares:?}, rail {r} {z}, back {back}");
                let made = lofted(&sections, &chords(&points), 6e-3);
                let v = volume(&made);
                assert!((v - right).abs() < 2e-3 * right, "{what}: {v} for {right}");
                for p in on_walls(&made) {
                    let out = (p.x * p.x + p.y * p.y).sqrt() - 40.0;
                    let from = (out * out + p.z * p.z).sqrt();
                    assert!((from - 6.0).abs() < 0.02, "{what}: {p:?} {from}");
                }
            }
        }
    }
}

/// Circles of radius 5 at the ends of a quarter bend of radius 20, and a rail from the outermost point of the
/// one to that of the other. The rail sizes the section about the loft's middle, on the bend: where the
/// rail crosses that, the section has no size (PF11666). It was built, narrowed to a point twice.
///
/// The rail is a Bezier curve; on the diagonal the ones of three points are at the radius given, the cubics
/// go inside in their first half only. One that crosses is refused, naming a place where it does, for both
/// fits, both ways round and at two tolerances. One that stays outside, by a tenth or more, is built, and
/// scaled it has the volume by hand: `pi (r - 20)^2` round the bend, `r` the rail's radius at each angle.
#[test]
fn a_rail_across_the_middle_of_its_loft_is_refused() {
    let ring = |a: f64| {
        let ring = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
        standing(20.0 * fmath::cos(a), 20.0 * fmath::sin(a), a, vec![ring])
    };
    let by = |m: f64| {
        let k = 0.5 * (4.0 * m * core::f64::consts::FRAC_1_SQRT_2 - 25.0);
        vec![[25.0, 0.0, 0.0], [k, k, 0.0], [0.0, 25.0, 0.0]]
    };
    let half = |a: [f64; 2], b: [f64; 2]| {
        let [a, b] = [a, b].map(|[x, y]| [x, y, 0.0]);
        vec![[25.0, 0.0, 0.0], a, b, [0.0, 25.0, 0.0]]
    };
    let straight = vec![[25.0, 0.0, 0.0], [0.0, 25.0, 0.0]];
    for (what, points, crosses) in [
        ("straight", straight, true),
        ("18.5", by(18.5), true),
        ("19.5", by(19.5), true),
        ("19.9", by(19.9), true),
        ("20.1", by(20.1), false),
        ("21", by(21.0), false),
        ("25", by(25.0), false),
        ("half, across", half([13.0, 8.0], [20.0, 22.0]), true),
        ("half, clear", half([15.0, 7.0], [20.0, 24.0]), false),
    ] {
        for back in [false, true] {
            let mut sections = vec![ring(0.0), ring(PI / 2.0)];
            let mut points = points.clone();
            if back {
                sections.reverse();
                points.reverse();
            }
            let degree = points.len() - 1;
            let mut knots = vec![0.0; degree + 1];
            knots.extend(vec![1.0; degree + 1]);
            let rail = NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None);
            let rail = rail.unwrap();
            // The rail's angle round the bend and how far it is outside it.
            let at = |i: u32| {
                let p = rail.point(f64::from(i) / 2e4, Approach::Above).unwrap();
                (
                    fmath::atan2(p[1], p[0]),
                    (p[0] * p[0] + p[1] * p[1]).sqrt() - 20.0,
                )
            };
            let steps: Vec<[(f64, f64); 2]> = (0..20_000).map(|i| [at(i), at(i + 1)]).collect();
            let zeros: Vec<f64> = steps
                .iter()
                .filter(|[a, b]| (a.1 > 0.0) != (b.1 > 0.0))
                .map(|[a, _]| a.0)
                .collect();
            assert_eq!(!zeros.is_empty(), crosses, "{what}");
            let right: f64 = steps
                .iter()
                .map(|[a, b]| 10.0 * PI * (b.0 - a.0).abs() * (a.1 * a.1 + b.1 * b.1))
                .sum();
            for (fit, tol) in [
                (RailFit::Scale, 4e-3),
                (RailFit::Scale, 1e-3),
                (RailFit::Stretch, 4e-3),
            ] {
                let what = format!("{what}, {fit:?} {tol}, back {back}");
                let made = loft_rails(
                    &sections,
                    &Loft::new(LoftRules::as_saved()),
                    core::slice::from_ref(&rail),
                    fit,
                    Accuracy::new(Length::from_mm(tol)).unwrap(),
                    &mut PlainCx::new().cx(&Document::with_resolution(
                        Resolution::new(Length::from_mm(1e-5)).unwrap(),
                    )),
                );
                match made {
                    Err(MakeError::Loft(LoftError::Refused(LoftRefusal::RailMeetsMiddle {
                        span,
                        place,
                    }))) => {
                        assert!(crosses && span == 0, "{what}: {place:?}");
                        let near = |&a: &f64| {
                            let on = Point3::new(20.0 * fmath::cos(a), 20.0 * fmath::sin(a), 0.0);
                            on.distance(place) < 5e-3
                        };
                        assert!(zeros.iter().any(near), "{what}: {place:?} for {zeros:?}");
                    }
                    Err(e) => panic!("{what}: {e}"),
                    Ok(made) => {
                        assert!(!crosses, "{what}: built");
                        let v = volume(&made);
                        if fit == RailFit::Scale {
                            assert!((v - right).abs() < 3e-3 * right, "{what}: {v} for {right}");
                        }
                    }
                }
            }
        }
    }
}

/// Bars 12 deep, 10, 10 and 20 wide, at 0, 45 and 90 degrees round a bend of radius 40, along a rail
/// round the middle of their outer side, that leave the first one free, square, or drafted.
///
/// Laid out they are the same bars along a straight line `20 pi` long, and every row is as deep there and
/// here, its middle on the bend's circle: by Pappus the two volumes are one. Left free, the equal bars are
/// held: 10 wide between them, then `10 + 10 (3 t^2 - t^3) / 2`, together `12 * 10 pi * 23.75`. With a
/// square or drafted end they are not, here as along the line, and the volume is that loft's. The skin
/// runs through a few rows of each bend, so 2e-3 is allowed; the ends make more of a difference.
#[test]
fn a_bend_leaves_a_square_or_drafted_end_as_the_straight_loft_does() {
    let quarter = PI / 2.0;
    let widths = [5.0, 5.0, 10.0];
    let bar = |w: f64| {
        let p = [[-6.0, -w], [6.0, -w], [6.0, w], [-6.0, w]].map(|[x, y]| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let angles = [0.0, 0.5 * quarter, quarter];
    let round: Vec<Section> = angles
        .iter()
        .zip(widths)
        .map(|(&a, w)| standing(40.0 * fmath::cos(a), 40.0 * fmath::sin(a), a, bar(w)))
        .collect();
    let straight: Vec<Section> = angles
        .iter()
        .zip(widths)
        .map(|(&a, w)| standing(40.0, 40.0 * a, 0.0, bar(w)))
        .collect();
    let outside = chords(&arc([0.0; 2], 46.0, 0.0, quarter, 100));
    let beside = chords(&[[46.0, 0.0, 0.0], [46.0, 20.0 * PI, 0.0]]);
    let free = 2850.0 * PI;
    for (what, end) in [
        ("free", LoftEnd::Free),
        (
            "square",
            LoftEnd::Square {
                weight: 1.0,
                order: 1,
            },
        ),
        (
            "drafted",
            LoftEnd::Drafted {
                angle: 0.1,
                weight: 1.0,
                order: 1,
            },
        ),
    ] {
        let bent = volume(&ended(&round, end, core::slice::from_ref(&outside), 6e-3));
        let right = if end == LoftEnd::Free {
            free
        } else {
            let line = volume(&ended(&straight, end, core::slice::from_ref(&beside), 6e-3));
            assert!(
                (line - free).abs() > 5e-3 * free,
                "{what}: {line}, free {free}"
            );
            line
        };
        assert!(
            (bent - right).abs() < 2e-3 * right,
            "{what}: {bent} for {right}"
        );
    }
}

/// Circles of radius 5 at y = -30, 0 and 20, each with its middle 5 beside one rail that comes in straight
/// at 0.4 to the y axis, turns by 0.8 at the middle circle, its mitre, and bends back to the y axis: a
/// choice that steps (PF11445).
///
/// With the last circle parallel to the middle one the loft between them does not bend, and up to the
/// 1e-9 radians that count as parallel it is that loft. Leaning by twice that, the span turns by the whole
/// mitre at once: its volume is that of a loft leaning a millionth, and another than the parallel one's.
#[test]
fn a_leg_past_a_mitre_bends_as_soon_as_its_sections_lean() {
    let (y, z) = (
        volumes_past_a_mitre(&[0.0, 5e-10]),
        volumes_past_a_mitre(&[2e-9, 1e-6]),
    );
    assert!((y[1] - y[0]).abs() < 1e-7 * y[0], "{y:?}");
    assert!((z[1] - z[0]).abs() < 1e-5 * z[0], "{z:?}");
    assert!((z[0] - y[1]).abs() > 1e-2 * y[1], "{y:?} {z:?}");
}

/// The volume of the loft of [`a_leg_past_a_mitre_bends_as_soon_as_its_sections_lean`] for each `lean` of
/// its last circle.
fn volumes_past_a_mitre(leans: &[f64]) -> Vec<f64> {
    let turn = 0.4;
    let radius = 20.0 / fmath::sin(turn);
    let mut rail = vec![[5.0 - 30.0 * fmath::sin(turn) / fmath::cos(turn), -30.0, 0.0]];
    // from the mitre round to the y axis, about a point on the line y = 20
    let middle = 5.0 + radius * fmath::cos(turn);
    rail.extend((0..=40).map(|i| {
        let a = turn * (1.0 - f64::from(i) / 40.0);
        [
            middle - radius * fmath::cos(a),
            20.0 - radius * fmath::sin(a),
            0.0,
        ]
    }));
    let ring = |x: f64, y: f64, a: f64| {
        let ring = Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward);
        standing(x - 5.0, y, a, vec![ring])
    };
    leans
        .iter()
        .map(|&lean| {
            let sections = [
                ring(rail[0][0], -30.0, 0.0),
                ring(5.0, 0.0, 0.0),
                ring(rail[41][0], 20.0, lean),
            ];
            volume(&lofted(&sections, &chords(&rail), 5e-3))
        })
        .collect()
}
