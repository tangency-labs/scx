// Written for solidcorex. Apache-2.0.
//! A sweep whose ends shrink to a point ([`sweep_point_path_ended`], scx#3252): a weld bead's
//! run-out, straight or rounded.
//!
//! The volumes are closed forms. A section square to the path, shrunk by `s` about it, sweeps
//! `(A s^2 - A s^3 kappa . c) ds`, `c` the whole section's centroid from the path (Pappus). Over an
//! end of the length `L` the mean of `s^2` is 1/3 for a taper and 2/3 for a rounded one, and of
//! `s^3` 1/4 and `3 pi / 16`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Orientation, PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    PathPiece, PathSweepCause, PointPath, SweepEnd, SweepEndFault, sweep_point_path,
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
    (path, along): &Path,
    shape: Shape,
    ends: [SweepEnd; 2],
    proofs: Proofs,
) -> Result<Brep, PathSweepCause> {
    let start = path.segs().unwrap()[0].start();
    let plane = Frame::new(start, *along, Vec3::Z).unwrap();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (frame, mut budget) = (PathFrame::Shaped(shape), Budget::unlimited());
    let made = sweep_point_path_ended(region, &plane, path, &frame, ends, &mut cx, &mut budget)?;
    Ok(made.body)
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
    for l in [0.0, -3.0, 1e-5] {
        let short = SweepEndFault::Length {
            end: 0,
            length: mm(l),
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
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let r = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(r.list.is_empty(), "{what}: {:?}", r.list);
                    let rounded = ends.contains(&round(3.0));
                    let may = curved && name == "bead" && rounded && proofs == Proofs::Prove;
                    let pairs = (r.undecided.iter())
                        .all(|u| matches!(u, scx_check::Undecided::SsiRefused { .. }));
                    assert!(
                        r.undecided.is_empty() || (may && pairs),
                        "{what}: {:?}",
                        r.undecided
                    );
                }
            }
        }
    }
}
