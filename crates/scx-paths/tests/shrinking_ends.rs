// Written for solidcorex. Apache-2.0.
//! A sweep whose ends shrink to a point ([`sweep_point_path_ended`], scx#3252): a weld bead's
//! run-out, straight or rounded.
//!
//! The volumes are closed forms. A section square to the path, shrunk by `s` about it, sweeps
//! `(A s^2 - A s^3 kappa . c) ds`, `c` the whole section's centroid from the path (Pappus). Over an
//! end of the length `L` the mean of `s^2` is 1/3 for a taper and 2/3 for a rounded one, and of
//! `s^3` 1/4 and `3 pi / 16`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{Orientation, PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    Caused, PathPiece, PathSweepCause, PointPath, SweepEnd, SweepEndFault, sweep_point_path,
    sweep_point_path_ended,
};
use scx_planar::{Region, Segment};
use scx_surface::frames::Piece;

const SQUARE: SweepEnd = SweepEnd::Square;
const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// How far a volume may be from its closed form, as a share of it.
const VOLUME: f64 = 1e-6;

fn taper(length: f64) -> SweepEnd {
    let length = Length::from_mm(length);
    SweepEnd::Taper { length }
}

fn round(length: f64) -> SweepEnd {
    let length = Length::from_mm(length);
    SweepEnd::Round { length }
}

/// What an end leaves out of a section centred on the path, as a length of it.
fn lost(end: SweepEnd) -> f64 {
    let long = end.length().map_or(0.0, Length::mm);
    match end {
        SweepEnd::Taper { .. } => long * 2.0 / 3.0,
        SweepEnd::Round { .. } => long / 3.0,
        _ => 0.0,
    }
}

fn region(outline: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outline, holes, Document::default().resolution()).unwrap()
}

fn circle(r: f64) -> Vec<Segment> {
    let o = Point2::new(0.0, 0.0);
    vec![Segment::circle(o, r, Sense::Forward)]
}

/// A disk of radius 1 centred on the path.
fn disk() -> Region {
    region(circle(1.0), Vec::new())
}

/// The bead's section, its corner on the path: a leg of 1.5 up the plane's x axis and one down its
/// y axis.
fn bead() -> Region {
    let at = [[0.0, 0.0], [0.0, -1.5], [1.5, 0.0]].map(|[x, y]| Point2::new(x, y));
    let next = at.iter().cycle().skip(1);
    let sides = at.iter().zip(next).map(|(&a, &b)| Segment::line(a, b));
    region(sides.collect(), Vec::new())
}

/// A path with its start's tangent.
type Path = (PointPath, Vec3);

fn at(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn straight(length: f64) -> Path {
    let piece = PathPiece::Polyline(vec![Point3::ORIGIN, at([length, 0.0, 0.0])]);
    let pieces = vec![piece];
    (PointPath { pieces }, Vec3::X)
}

/// The curve in space of scx#3252.
fn in_space() -> Path {
    let fit = [
        [0.0, 0.0, 0.0],
        [10.0, 4.0, 0.0],
        [20.0, 0.0, 3.0],
        [30.0, 4.0, 0.0],
    ]
    .map(at)
    .to_vec();
    let pieces = vec![PathPiece::Spline {
        fit,
        reversed: false,
    }];
    let path = PointPath { pieces };
    let along = path.segs().unwrap()[0].tangents().unwrap().0;
    (path, along)
}

fn sweep(
    region: &Region,
    path: &Path,
    shape: Shape,
    ends: [SweepEnd; 2],
    proofs: Proofs,
) -> Result<Brep, PathSweepCause> {
    leaning(region, path, path.1, shape, ends, proofs)
}

/// [`sweep`] with the section's plane square to `normal` instead of to the path.
fn leaning(
    region: &Region,
    (path, _): &Path,
    normal: Vec3,
    shape: Shape,
    ends: [SweepEnd; 2],
    proofs: Proofs,
) -> Result<Brep, PathSweepCause> {
    let start = path.segs().unwrap()[0].start();
    let plane = Frame::new(start, normal, Vec3::Z).unwrap();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (frame, mut budget) = (PathFrame::Shaped(shape), Budget::unlimited());
    let made = sweep_point_path_ended(region, &plane, path, &frame, ends, &mut cx, &mut budget)?;
    Ok(made.body)
}

/// Whether a sweep owes the proof that no wall of its ends lies on itself.
fn owes_fold(region: &Region, path: &Path, ends: [SweepEnd; 2], proofs: Proofs) -> bool {
    let plane = Frame::new(Point3::ORIGIN, path.1, Vec3::Z).unwrap();
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mark = scratch.owed_mark();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (frame, mut budget) = (PathFrame::Shaped(Shape::PLAIN), Budget::unlimited());
    sweep_point_path_ended(region, &plane, &path.0, &frame, ends, &mut cx, &mut budget).unwrap();
    let owed = scratch.take_owed(mark);
    owed.iter().any(|n| n.owed == Owed::WallsFold)
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let made = mass(body, &spec, &mut scratch, &mut budget, &Stop::new());
    made.unwrap().volume
}

/// `body` is one solid with no finding, `faces` faces and the volume `want`.
fn holds(what: &str, body: &Brep, faces: usize, want: f64) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&doc), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid, "{what}");
    assert_eq!(body.faces().count(), faces, "{what}: faces");
    let got = volume(body);
    let off = (got - want).abs() / want;
    assert!(off <= VOLUME, "{what}: {got} for {want}, off by {off:e}");
}

/// Every pair of ends but two square ones, `a` and `b` long.
fn pairs(a: f64, b: f64) -> Vec<[SweepEnd; 2]> {
    let firsts = [SQUARE, taper(a), round(a)];
    let all = firsts.map(|first| [SQUARE, taper(b), round(b)].map(|last| [first, last]));
    all.into_iter().flatten().skip(1).collect()
}

#[test]
fn a_straight_bead_ends_in_cones_and_domes() {
    let path = straight(10.0);
    for ends in pairs(3.0, 2.0) {
        for proofs in BOTH {
            let made = sweep(&disk(), &path, Shape::PLAIN, ends, proofs).unwrap();
            let want = PI * (10.0 - lost(ends[0]) - lost(ends[1]));
            holds(&format!("{ends:?} {proofs:?}"), &made, 3, want);
        }
    }
}

#[test]
fn a_bead_along_a_drawn_spline_loses_its_ends_share() {
    let path = in_space();
    for proofs in BOTH {
        let whole = sweep(&disk(), &path, Shape::PLAIN, [SQUARE; 2], proofs).unwrap();
        for ends in [
            [taper(3.0), round(3.0)],
            [round(3.0), SQUARE],
            [SQUARE, taper(3.0)],
        ] {
            let made = sweep(&disk(), &path, Shape::PLAIN, ends, proofs).unwrap();
            let want = volume(&whole) - PI * (lost(ends[0]) + lost(ends[1]));
            holds(&format!("{ends:?} {proofs:?}"), &made, 3, want);
        }
    }
}

/// The section's centroid stands off a quarter of a circle, on the inside of the bend.
#[test]
fn a_triangle_on_an_arc_is_held_by_its_centroid() {
    let r = 20.0;
    // counter-clockwise from (20, 0): the plane's y axis, `along x z`, points out of the bend, the bead in
    let arc = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start: at([r, 0.0, 0.0]),
        angle: PI / 2.0,
    };
    let pieces = vec![PathPiece::Exact(vec![arc])];
    let path = (PointPath { pieces }, Vec3::Y);
    let long = r * PI / 2.0;
    let (area, inward) = (0.5 * 1.5 * 1.5, 0.5);
    for ends in pairs(6.0, 9.0) {
        let mut want = 0.0;
        let mut left = long;
        for end in ends {
            let l = end.length().map_or(0.0, Length::mm);
            let [two, three] = match end {
                SweepEnd::Taper { .. } => [1.0 / 3.0, 0.25],
                SweepEnd::Round { .. } => [2.0 / 3.0, 3.0 * PI / 16.0],
                _ => [1.0, 1.0],
            };
            want += area * l * (two - three * inward / r);
            left -= l;
        }
        want += area * left * (1.0 - inward / r);
        for proofs in BOTH {
            let made = sweep(&bead(), &path, Shape::PLAIN, ends, proofs).unwrap();
            let shrunk = ends.iter().filter(|e| **e != SQUARE).count();
            let faces = 3 * (1 + shrunk) + 2 - shrunk;
            holds(&format!("{ends:?} {proofs:?}"), &made, faces, want);
        }
    }
}

#[test]
fn two_ends_that_meet_leave_nothing_between() {
    let path = straight(10.0);
    for (ends, faces) in [
        ([taper(4.0), taper(6.0)], 2),
        ([round(5.0), round(5.0)], 2),
        ([taper(3.0), round(7.0)], 2),
        ([SQUARE, taper(10.0)], 2),
        ([round(10.0), SQUARE], 2),
    ] {
        let made = sweep(&disk(), &path, Shape::PLAIN, ends, Proofs::Prove).unwrap();
        let want = PI * (10.0 - lost(ends[0]) - lost(ends[1]));
        holds(&format!("{ends:?}"), &made, faces, want);
    }
}

#[test]
fn two_square_ends_are_the_plain_sweep() {
    for path in [straight(10.0), in_space()] {
        let made = sweep(&disk(), &path, Shape::PLAIN, [SQUARE; 2], Proofs::Prove).unwrap();
        let start = path.0.segs().unwrap()[0].start();
        let plane = Frame::new(start, path.1, Vec3::Z).unwrap();
        let (doc, mut plain) = (Document::default(), PlainCx::new());
        let frame = PathFrame::Shaped(Shape::PLAIN);
        let mut budget = Budget::unlimited();
        let cx = &mut plain.cx(&doc);
        let right = sweep_point_path(&disk(), &plane, &path.0, &frame, cx, &mut budget).unwrap();
        assert_eq!(made.faces().count(), right.body.faces().count());
        assert_eq!(volume(&made), volume(&right.body));
    }
}

#[test]
fn what_has_no_such_end_is_refused_by_name() {
    let line = straight(10.0);
    let corner = PathPiece::Polyline(
        [[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]]
            .map(at)
            .to_vec(),
    );
    let ring = [
        [0.0, 0.0, 0.0],
        [20.0, -4.0, 0.0],
        [40.0, 0.0, 0.0],
        [20.0, 30.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let ring = PathPiece::Spline {
        fit: ring.map(at).to_vec(),
        reversed: false,
    };
    let of = |piece| PointPath {
        pieces: vec![piece],
    };
    let ring = of(ring);
    let along = ring.segs().unwrap()[0].tangents().unwrap().0;
    let (ring, corner) = ((ring, along), (of(corner), Vec3::X));
    let pipe = region(circle(1.0), vec![circle(0.5)]);
    let (twist, scale) = (
        Shape {
            twist: 1.0,
            ..Shape::PLAIN
        },
        Shape {
            end_scale: 0.5,
            ..Shape::PLAIN
        },
    );
    let one = [SQUARE, taper(3.0)];
    let mm = Length::from_mm;
    let fault = |region: &Region, path: &Path, shape: Shape, ends| {
        let [a, b] = BOTH.map(|p| match sweep(region, path, shape, ends, p) {
            Err(PathSweepCause::End(fault)) => fault,
            other => panic!("{:?}", other.map(|b| b.faces().count())),
        });
        assert_eq!(a, b);
        a
    };
    let plain = Shape::PLAIN;
    assert_eq!(fault(&disk(), &ring, plain, one), SweepEndFault::Closed);
    let at_corner = SweepEndFault::Corner { piece: 0 };
    assert_eq!(fault(&disk(), &corner, plain, one), at_corner);
    assert_eq!(fault(&pipe, &line, plain, one), SweepEndFault::Hole);
    assert_eq!(fault(&disk(), &line, twist, one), SweepEndFault::Twist);
    assert_eq!(fault(&disk(), &line, scale, one), SweepEndFault::Scale);
    let long = SweepEndFault::TooLong {
        ends: mm(10.5),
        path: mm(10.0),
    };
    assert_eq!(fault(&disk(), &line, plain, [taper(4.5), round(6.0)]), long);
    for l in [0.0, -3.0, 1e-5, 0.000_02, 0.001, 0.009_9] {
        let short = SweepEndFault::Length {
            end: 0,
            length: mm(l),
            least: mm(1000.0 * 1e-5),
        };
        assert_eq!(fault(&disk(), &line, plain, [round(l), SQUARE]), short);
    }
}

/// A section turned by a direction is square to the path, so its volume is as before; one kept as
/// drawn is not, and is held to the full check alone.
#[test]
fn sections_held_another_way_shrink_too() {
    let path = in_space();
    let ends = [taper(3.0), round(3.0)];
    for (orientation, square) in [
        (
            Orientation::Direction {
                along: Vec3::Z.normalized().unwrap(),
                least_sine: 1e-3,
            },
            true,
        ),
        (
            Orientation::Parallel {
                least_crossing: 0.1,
            },
            false,
        ),
    ] {
        let shape = Shape {
            orientation,
            ..Shape::PLAIN
        };
        let of = |ends| sweep(&disk(), &path, shape, ends, Proofs::Prove).unwrap();
        let (whole, made) = (of([SQUARE; 2]), of(ends));
        let want = if square {
            volume(&whole) - PI * (lost(ends[0]) + lost(ends[1]))
        } else {
            volume(&made)
        };
        holds(&format!("{orientation:?}"), &made, 3, want);
    }
}

/// What the full check finds wrong with `made`, and what it leaves open.
fn full(made: &Brep, proofs: Proofs) -> (Vec<scx_check::Finding>, Vec<scx_check::Undecided>) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = scx_check::check(made, &mut cx, scx_check::Scope::Full).unwrap();
    assert_eq!(r.class, scx_check::Class::Solid);
    (r.list, r.undecided)
}

/// The full check finds nothing wrong, on a section with a corner on the path too: at a rounded
/// end's point that corner's edge has a tangent. It leaves open only whether two walls cross in the
/// point they meet in (issue 3458), and that only at a rounded end on a curved path, with proofs.
#[test]
fn the_full_check_finds_nothing() {
    let (space, line) = (in_space(), straight(10.0));
    for (name, region) in [("disk", disk()), ("bead", bead())] {
        for (curved, path) in [(false, &line), (true, &space)] {
            for ends in [
                [taper(3.0), round(3.0)],
                [taper(3.0), SQUARE],
                [round(3.0), SQUARE],
            ] {
                for proofs in BOTH {
                    let what = format!("{name}, curved {curved}, {ends:?}, {proofs:?}");
                    let made = sweep(&region, path, Shape::PLAIN, ends, proofs).unwrap();
                    let (list, undecided) = full(&made, proofs);
                    assert!(list.is_empty(), "{what}: {list:?}");
                    let rounded = ends.contains(&round(3.0));
                    let may = curved && name == "bead" && rounded && proofs == Proofs::Prove;
                    let pairs = (undecided.iter())
                        .all(|u| matches!(u, scx_check::Undecided::SsiRefused { .. }));
                    assert!(
                        undecided.is_empty() || (may && pairs),
                        "{what}: {undecided:?}"
                    );
                }
            }
        }
    }
}

/// Ends down to the least length there is, on a bead whose root lies on the path.
///
/// Along the spline none is between 0.02 and 0.1 mm long: there one wall of an end is flat to within
/// the resolution and the wall beside it is not, which a loft does not build yet, whatever its length
/// (a plain sweep along a spline of the radius 500 000 mm meets it too).
#[test]
fn short_ends_are_sound() {
    let ends = [
        [round(0.2), SQUARE],
        [SQUARE, round(0.01)],
        [round(0.02), taper(0.01)],
        [taper(0.01), round(0.01)],
        [round(0.05), SQUARE],
        [taper(0.05), round(0.03)],
    ];
    for (path, ends) in [(straight(10.0), &ends[..]), (in_space(), &ends[..4])] {
        for &ends in ends {
            for proofs in BOTH {
                let what = format!("{ends:?} {proofs:?}");
                let made = sweep(&bead(), &path, Shape::PLAIN, ends, proofs);
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let (list, _) = full(&made, proofs);
                assert!(list.is_empty(), "{what}: {list:?}");
            }
        }
    }
}

const BEND: f64 = 20.0;

/// `before` along x, a bend of the radius [`BEND`] through `angle` to the left, and `after`, without
/// a corner; a straight piece of no length is left out.
fn bent(before: f64, angle: f64, after: f64) -> Path {
    let (s, c) = (sin(angle), cos(angle));
    let joint = at([before, 0.0, 0.0]);
    let on = at([before + BEND * s, BEND * (1.0 - c), 0.0]);
    let line = |a: Point3, b: Point3| PathPiece::Polyline(vec![a, b]);
    let arc = Piece::Arc {
        centre: at([before, BEND, 0.0]),
        axis: Vec3::Z.normalized().unwrap(),
        start: joint,
        angle,
    };
    let mut pieces = Vec::new();
    if before > 0.0 {
        pieces.push(line(Point3::ORIGIN, joint));
    }
    pieces.push(PathPiece::Exact(vec![arc]));
    if after > 0.0 {
        pieces.push(line(on, on + Vec3::new(c, s, 0.0) * after));
    }
    (PointPath { pieces }, Vec3::X)
}

/// The integral over an end of the section's size to the third, from `a` to `b` off its point.
fn cubed(end: SweepEnd, a: f64, b: f64) -> f64 {
    let long = end.length().unwrap().mm();
    let n = 200_000;
    let h = (b - a) / f64::from(n);
    let size = |d: f64| match end {
        SweepEnd::Round { .. } => (d / long * (2.0 - d / long)).sqrt(),
        _ => d / long,
    };
    let sum: f64 = (0..n)
        .map(|i| size(a + h * (f64::from(i) + 0.5)))
        .map(|s| s * s * s)
        .sum();
    sum * h
}

/// Both ends reach over a joint of the path from a line into a bend. The bead's centroid is off the
/// path on the bend's inside or outside, which only the bend's stretch feels.
#[test]
fn an_end_reaches_over_a_joint_of_the_path() {
    let angle = PI / 4.0;
    let (path, arc) = (bent(5.0, angle, 5.0), BEND * angle);
    let (area, off) = (0.5 * 1.5 * 1.5, 0.5);
    for ends in [
        [taper(8.0), round(8.0)],
        [round(8.0), taper(8.0)],
        // from a hair before the joint, and from the joint itself
        [taper(4.7), round(4.99)],
        [round(5.0), taper(5.0)],
    ] {
        let shrunk = lost(ends[0]) + lost(ends[1]);
        let round_bead = PI * (10.0 + arc - shrunk);
        let mut on_bend = arc;
        for end in ends {
            let long = end.length().unwrap().mm();
            if long > 5.0 {
                on_bend += cubed(end, 5.0, long) - (long - 5.0);
            }
        }
        let flat = area * (10.0 + arc - shrunk);
        for proofs in BOTH {
            let what = format!("{ends:?} {proofs:?}");
            let made = sweep(&disk(), &path, Shape::PLAIN, ends, proofs).unwrap();
            holds(&what, &made, made.faces().count(), round_bead);
            let made = sweep(&bead(), &path, Shape::PLAIN, ends, proofs).unwrap();
            let got = volume(&made);
            let side = area * off / BEND * on_bend;
            let near = [flat - side, flat + side].map(|want| (got - want).abs() / want);
            assert!(near[0].min(near[1]) <= VOLUME, "{what}: {got}, {near:?}");
            let (list, _) = full(&made, proofs);
            assert!(list.is_empty(), "{what}: {list:?}");
        }
    }
}

/// Where a section shrinks fast as the path begins to bend, the wall turns there by more than smooth
/// walls may, and it is cut: 1 mm of taper, half on the line.
#[test]
fn a_steep_end_is_cut_at_a_joint_in_it() {
    let path = bent(0.5, PI / 4.0, 0.0);
    let ends = [taper(1.0), SQUARE];
    for proofs in BOTH {
        let made = sweep(&bead(), &path, Shape::PLAIN, ends, proofs).unwrap();
        // three walls to the point, three to where the end begins, three on, and a cap
        assert_eq!(made.faces().count(), 10, "{proofs:?}");
        let on_bend = BEND * PI / 4.0 + cubed(ends[0], 0.5, 1.0) - 0.5;
        let area = 0.5 * 1.5 * 1.5;
        let flat = area * (0.5 + BEND * PI / 4.0 - lost(ends[0]));
        let side = area * 0.5 / BEND * on_bend;
        let got = volume(&made);
        let near = [flat - side, flat + side].map(|want| (got - want).abs() / want);
        assert!(near[0].min(near[1]) <= VOLUME, "{got}, {near:?}");
        let (list, _) = full(&made, proofs);
        assert!(list.is_empty(), "{proofs:?}: {list:?}");
    }
}

/// A section leaning from square creases the wall where the bend begins, also within an end and a hair
/// from where one begins. Its volume is that of the square one times the cosine of its lean.
#[test]
fn a_leaning_section_is_cut_at_a_joint_in_an_end() {
    let (angle, lean) = (PI / 4.0, 0.35_f64);
    let path = bent(5.0, angle, 5.0);
    let normal = Vec3::new(cos(lean), sin(lean), 0.0);
    let long = 10.0 + BEND * angle;
    for (ends, walls) in [
        ([SQUARE; 2], 1),
        ([taper(8.0), SQUARE], 4),
        ([taper(8.0), round(8.0)], 5),
        ([round(4.7), SQUARE], 4),
        ([taper(5.0), round(4.7)], 4),
        ([taper(5.3), round(5.3)], 5),
    ] {
        let caps = ends.iter().filter(|e| **e == SQUARE).count();
        let want = PI * cos(lean) * (long - lost(ends[0]) - lost(ends[1]));
        for proofs in BOTH {
            let what = format!("{ends:?} {proofs:?}");
            let made = leaning(&disk(), &path, normal, Shape::PLAIN, ends, proofs);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let (list, _) = full(&made, proofs);
            assert!(list.is_empty(), "{what}: {list:?}");
            holds(&what, &made, walls + caps, want);
        }
    }
}

/// Two ends that leave 0.9 mm of a bend between them: the wall there bends too.
#[test]
fn a_short_stretch_between_two_ends_bends_with_the_path() {
    let path = bent(0.0, 0.5, 0.0);
    let ends = [taper(4.6), round(4.5)];
    let want = PI * (10.0 - lost(ends[0]) - lost(ends[1]));
    for proofs in BOTH {
        let made = sweep(&disk(), &path, Shape::PLAIN, ends, proofs).unwrap();
        holds(&format!("{proofs:?}"), &made, 3, want);
        // how far a point is from the path
        let off = |p: Point3| {
            let out = (p.x * p.x + (p.y - BEND) * (p.y - BEND)).sqrt() - BEND;
            (out * out + p.z * p.z).sqrt()
        };
        let mut read = 0;
        for e in made.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let [a, mid, b] = [0.0, 0.5, 1.0]
                .map(|t| off(curve.point(interval.min() + t * (interval.max() - interval.min()))));
            if (a - 1.0).abs() < 1e-5 && (b - 1.0).abs() < 1e-5 {
                read += 1;
                assert!((mid - 1.0).abs() < 1e-5, "{proofs:?}: {mid}");
            }
        }
        assert!(read >= 3, "{read}");
    }
}

/// An end that begins a few hundred-thousandths of a millimetre from a joint of the path, or from
/// the other end, begins there: no sliver of wall is left.
#[test]
fn an_end_a_hair_from_a_joint_begins_there() {
    let angle = PI / 4.0;
    let (path, long) = (bent(5.0, angle, 5.0), 10.0 + BEND * angle);
    let normal = Vec3::new(cos(0.35), sin(0.35), 0.0);
    for d in [
        -0.000_05, -0.000_03, -0.000_02, 0.000_02, 0.000_03, 0.000_05,
    ] {
        for ends in [
            [taper(5.0 + d), SQUARE],
            [round(5.0 + d), SQUARE],
            [SQUARE, round(5.0 + d)],
        ] {
            let what = format!("{ends:?}");
            let of = |normal, region: &Region| {
                let made = leaning(region, &path, normal, Shape::PLAIN, ends, Proofs::Prove);
                made.unwrap_or_else(|e| panic!("{what}: {e:?}"))
            };
            let want = PI * (long - lost(ends[0]) - lost(ends[1]));
            for (made, want) in [
                (of(normal, &disk()), want * cos(0.35)),
                (of(Vec3::X, &disk()), want),
            ] {
                let (list, open) = full(&made, Proofs::Prove);
                assert!(
                    list.is_empty() && open.is_empty(),
                    "{what}: {list:?} {open:?}"
                );
                holds(&what, &made, made.faces().count(), want);
            }
            let (list, open) = full(&of(Vec3::X, &bead()), Proofs::Prove);
            assert!(
                list.is_empty() && open.is_empty(),
                "{what}: {list:?} {open:?}"
            );
        }
    }
    let line = straight(10.0);
    for d in [0.000_02, 0.000_03] {
        for ends in [[taper(5.0 - d), round(5.0)], [taper(10.0 - d), SQUARE]] {
            let made = sweep(&bead(), &line, Shape::PLAIN, ends, Proofs::Prove).unwrap();
            let (list, open) = full(&made, Proofs::Prove);
            assert!(
                list.is_empty() && open.is_empty(),
                "{ends:?}: {list:?} {open:?}"
            );
        }
    }
}

/// A disk beside the path moves over to it as it shrinks. Near the tip of a short rounded end the near
/// and the far side of its wall are less than the resolution apart: refused, naming the end. A taper of
/// that length and a longer rounded end are built, with nothing for the full check to find.
#[test]
fn a_rounded_end_beside_the_path_that_lies_on_itself_is_refused() {
    let path = straight(20.0);
    for centre in [Point2::new(3.0, 0.0), Point2::new(0.0, 3.0)] {
        let beside = region(
            vec![Segment::circle(centre, 1.0, Sense::Forward)],
            Vec::new(),
        );
        for proofs in BOTH {
            for (ends, folds) in [([round(2.0), SQUARE], 0), ([taper(3.0), round(2.0)], 1)] {
                let e = sweep(&beside, &path, Shape::PLAIN, ends, proofs).unwrap_err();
                let PathSweepCause::End(SweepEndFault::Folded { end }) = e else {
                    panic!("{ends:?} {proofs:?}: {e:?}")
                };
                assert_eq!(end, folds, "{ends:?} {proofs:?}");
            }
            // between the two the search settles neither, and the body owes the proof
            assert!(owes_fold(&beside, &path, [round(3.0), SQUARE], proofs));
            assert!(!owes_fold(&beside, &path, [taper(2.0), SQUARE], proofs));
            assert!(!owes_fold(&bead(), &path, [round(2.0), round(3.0)], proofs));
            for ends in [[taper(2.0), SQUARE], [taper(3.0), round(10.0)]] {
                let made = sweep(&beside, &path, Shape::PLAIN, ends, proofs).unwrap();
                let want = PI * (20.0 - lost(ends[0]) - lost(ends[1]));
                // the end's wall, the plain one, and a cap or the other end's wall
                holds(&format!("{ends:?} {proofs:?}"), &made, 3, want);
                assert!(full(&made, proofs).0.is_empty(), "{ends:?} {proofs:?}");
            }
        }
    }
}

/// A sweep with such an end pays for each side of each section before it places it, and a stop set
/// before it is told before the path is read.
#[test]
fn the_sections_of_an_end_are_paid_for_and_a_stop_is_told_first() {
    let ends = [round(2.0), SQUARE];
    let plane = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Z).unwrap();
    let on = |sides: usize, path: &PointPath, grant: u64, stop: &Stop| {
        let at = |i: usize| {
            let turn = 2.0 * PI * (i % sides) as f64 / sides as f64;
            Point2::new(10.0 * cos(turn), 10.0 * sin(turn))
        };
        let outline = (0..sides).map(|i| Segment::line(at(i), at(i + 1)));
        let polygon = region(outline.collect(), Vec::new());
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let (frame, mut budget) = (PathFrame::Shaped(Shape::PLAIN), Budget::new(grant));
        let made =
            sweep_point_path_ended(&polygon, &plane, path, &frame, ends, &mut cx, &mut budget);
        (made.map(|m| m.body), budget.used())
    };
    let (path, _) = straight(20.0);
    let sides = 16;
    let (made, all) = on(sides, &path, u64::MAX, &Stop::new());
    assert_eq!(made.unwrap().faces().len(), 2 * sides + 1);
    // twice: for which sides are one curve in every section, and for the sections
    let laid = 48 * sides as u64;
    assert!(all > 2 * laid, "{all}");
    for grant in [0, sides as u64 + 69, laid, all / 2, all - 1] {
        let (made, _) = on(sides, &path, grant, &Stop::new());
        let kind = made.map(|_| ()).unwrap_err().kind();
        assert_eq!(kind, ErrorKind::Exhausted, "{grant}");
    }
    // pieces that hold nothing are paid for too, before the path is read
    let mut long = path.clone();
    let none = PathPiece::Exact(Vec::new());
    long.pieces.extend(vec![none; 4096]);
    let (made, _) = on(sides, &long, 4096, &Stop::new());
    assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted);
    let stop = Stop::new();
    stop.set();
    // the last path is empty, which it is refused for only where it is read
    for path in [path, long, PointPath::default()] {
        let (made, spent) = on(2048, &path, u64::MAX, &stop);
        assert_eq!((made.unwrap_err().kind(), spent), (ErrorKind::Cancelled, 0));
    }
}
