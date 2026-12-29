// Written for solidcorex. Apache-2.0.
//! Lofts along one rail of a section that is moved and turned but keeps its size (PF11294): the
//! volume is the section's area times its middle's way, whether the rail is drawn finer or coarser
//! than the loft's tolerance, and where it turns a true corner.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::loft::{Loft, LoftEnd, LoftFaces, Section, loft_rails};
use scx_make::{Made, RailFit};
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
        &Loft::new().with_ends(start, LoftEnd::Free),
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
/// rail farther on, where no section stands: the corner at the section still cuts each wall in two.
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
    assert_eq!(made.faces.walls.len(), 8);
}

/// A bar 10 wide that runs 30 up y, turns a true corner at a section across its mitre, and runs on:
/// straight for 30 more, or round a bend of radius 40 by 60 degrees through four sections, along one
/// rail up the middle of its outer or its inner side, the bend's part of it in 300 chords.
///
/// The area, 100, times the middle's way: a mitre takes from one leg what it gives the other. Straight
/// on, the loft is ruled and exact. Round the bend the middle turns with the sections. Inside, the rail
/// runs from the mitre straight onto the bend's side, off it by `hypot(35, 5 tan 30) - 35 = 0.12` of 5 at
/// most, for the corner of 60 degrees, and only at the bend's start: 0.62 % is allowed. The corner
/// cuts each wall in two. Run through smooth, the bend at 10 degrees had 12 % too much inside.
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
            assert_eq!(made.faces.walls.len(), 8, "{degrees} {d}, bend");
            assert!(
                (v - right).abs() < 0.0062 * right,
                "{degrees} {d}, bend: {v} for {right}"
            );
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
