// Written for solidcorex. Apache-2.0.
//! PF9299: one rod less another of the same size, turned a degree or two and raised by less
//! than the resolution, so that a film thinner than the resolution joins the wedges at the two
//! ends to the crescents between them. The film's two rims are one edge of four faces, and
//! each wedge touches the rest along it alone. The outside has a shell round each wedge
//! there; both were taken for cavities, and the body had its wedges inside out: the Full check
//! found nothing and scx-mass refused it.
//!
//! The volume is a rod's, `80 pi`, less the common part of the two: over each height the
//! common part of two strips and the slabs between their ends, a polygon, summed over 40000
//! heights by the substitution `z = r sin t` (the figures of [`CASES`]).
//!
//! And two coaxial cylinders whose radii are a hair apart (issue #809, PF10284).
//!
//! And two large bars crossing square with their axes a hair apart (issue #804, PF10282
//! and PF10947).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Finding, Scope, check};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{cylinder, sphere};

/// The turn in degrees, how far the second rod is raised, the volume left.
const CASES: [(f64, f64, f64); 4] = [
    (0.5, 1e-6, 3.574_193_335),
    (0.5, 9e-6, 3.574_193_714),
    (2.0, 2.5e-6, 14.183_094_33),
    (2.0, 9e-6, 14.183_094_43),
];

/// A rod of radius 2, 20 long about the origin raised by `dz`, turned `turn` degrees about z
/// from x, its seam `seam` degrees from the top.
fn rod(turn: f64, dz: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    let (sq, cq) = fmath::sin_cos(seam.to_radians());
    let frame = Frame::new(
        Point3::new(-10.0 * c, -10.0 * s, dz),
        Vec3::new(c, s, 0.0),
        Vec3::new(-s * sq, c * sq, cq),
    )
    .unwrap();
    let mm = Length::from_mm;
    cylinder(&frame, mm(2.0), mm(20.0), &Document::default())
        .unwrap()
        .body
}

fn with<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Either rod less the other: the volume, a clean Full check (which now reads each shell's
/// side), and no void but the outside.
#[test]
fn the_wedges_a_film_joins_are_not_inside_out() {
    for (turn, dz, want) in CASES {
        let (a, b) = (rod(0.0, 0.0, 1.0), rod(turn, dz, -1.0));
        for (x, y) in [(&a, &b), (&b, &a)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{turn} degrees, {dz:e}, {proofs:?}");
                let left = with(proofs, |cx| boolean(x, y, BooleanOp::Subtract, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let found = with(Proofs::Prove, |cx| check(&left, cx, Scope::Full)).unwrap();
                assert!(found.is_clean(), "{what}: {found:?}");
                assert!(
                    !(found.unchecked.iter()).any(|(_, owed)| *owed == Owed::ShellFacing),
                    "{what}: {found:?}"
                );
                let v = volume(
                    &left,
                    RelAccuracy::new(1e-9).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .value;
                assert!((v - want).abs() < 1e-7, "{what}: {v} against {want}");
                assert!(
                    left.regions().all(|r| r.is_solid() || r.is_outside()),
                    "{what}: a void"
                );
                // The film joins the wedges to the crescents: one part.
                let solids = left.regions().filter(|r| r.is_solid()).count();
                assert_eq!(solids, 1, "{what}");
            }
        }
    }
}

/// The control: a set of curved faces that meets itself along an edge and does hold a cavity.
/// A ball of radius 10 less the lens of two balls of radius 12.5 through its equator: the lens's
/// rim is the equator, so all four walls meet along it, no plane supports a shell, and the
/// cavity stays a void between two caps. The caps hold the ball less two caps of height 5,
/// `4000 pi / 3 - 2 (pi 25 32.5 / 3)`.
#[test]
fn a_cavity_that_meets_the_wall_along_an_edge_stays_one() {
    let ball = |z: f64, r: f64| {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        sphere(&frame, Length::from_mm(r), &Document::default())
            .unwrap()
            .body
    };
    let want = core::f64::consts::PI * (4000.0 - 2.0 * 25.0 * 32.5) / 3.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (up, down) = (ball(7.5, 12.5), ball(-7.5, 12.5));
        let lens = with(proofs, |cx| boolean(&up, &down, BooleanOp::Intersect, cx))
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .body;
        let left = with(proofs, |cx| {
            boolean(&ball(0.0, 10.0), &lens, BooleanOp::Subtract, cx)
        })
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
        .body;
        assert!(left.edges().any(|e| e.fins().len() > 2), "{proofs:?}");
        let found = with(Proofs::Prove, |cx| check(&left, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{proofs:?}: {found:?}");
        let v = volume(
            &left,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((v - want).abs() < 1e-5, "{proofs:?}: {v} against {want}");
        let voids = left
            .regions()
            .filter(|r| !r.is_solid() && !r.is_outside())
            .count();
        assert_eq!(voids, 1, "{proofs:?}");
    }
}

/// A cylinder joined with one on top of it that is a hair wider or narrower (issue #809): the two
/// walls are one within the resolution, so the join is a plain cylinder of three faces, at every
/// seam and in either order. The walls' own rims stay where they are, so the joined wall keeps one
/// radius over the whole height, and the volume is within the film between the two.
#[test]
fn coaxial_walls_a_hair_apart_join_at_every_seam() {
    let mut recorded = 0;
    for r in [0.1, 10.0, 10_000.0] {
        for step in [-1e-5, -1e-6, 1e-6, 1e-5] {
            for seam in [0.0, 0.3, 0.6131, 2.5, 5.5] {
                let post = |z: f64, r: f64, h: f64| {
                    let (s, c) = fmath::sin_cos(seam);
                    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0))
                        .unwrap();
                    let mm = Length::from_mm;
                    cylinder(&frame, mm(r), mm(h), &Document::default())
                        .unwrap()
                        .body
                };
                let (low, top) = (post(0.0, r, 3.0 * r), post(3.0 * r, r + step, 3.0 * r));
                for (x, y) in [(&low, &top), (&top, &low)] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let what = format!("r {r}, {step:e}, seam {seam}, {proofs:?}");
                        let body = with(proofs, |cx| boolean(x, y, BooleanOp::Union, cx))
                            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                            .body;
                        assert_eq!(body.faces().count(), 3, "{what}");
                        recorded += rims_recorded(&body, &what);
                        let found =
                            with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                        assert!(found.is_clean(), "{what}: {found:?}");
                        let v = volume(
                            &body,
                            RelAccuracy::new(1e-10).unwrap(),
                            &mut Scratch::new(),
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .value;
                        let area = core::f64::consts::PI * 6.0 * r;
                        let ends = [r * r, (r + step) * (r + step)].map(|q| area * q);
                        let room = 1e-9 * ends[0];
                        let (least, most) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
                        assert!(
                            v >= least - room && v <= most + room,
                            "{what}: {v} not in {ends:?}"
                        );
                    }
                }
            }
        }
    }
    assert!(recorded > 0, "no rim records how far it stands off");
}

/// How many rims of the joined wall record how far they stand off it: a rim read past the
/// resolution, by a rounding. The record is no less than the two radii are apart, and no more than
/// a 64th of the resolution past that.
fn rims_recorded(body: &Brep, what: &str) -> usize {
    let walls = body.faces().filter_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some(c.radius().mm()),
        _ => None,
    });
    let wall = walls.fold(0.0, f64::max);
    let mut recorded = 0;
    for e in body.edges() {
        let EdgeShape::Curve {
            curve: Curve::Circle(rim),
            ..
        } = &e.geometry().shape
        else {
            continue;
        };
        if let Some(held) = e.accuracy().map(|a| a.acc.length().mm()) {
            let off = (rim.radius().mm() - wall).abs();
            assert!(
                held >= off && held <= off + 1e-5 / 64.0,
                "{what}: {held:e} recorded, {off:e} off"
            );
            recorded += 1;
        }
    }
    recorded
}

/// A bar of radius `r`, `6 r` long, its middle `z` over the origin.
fn bar(r: f64, along: Vec3, up: Vec3, z: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam);
    let start = Point3::new(0.0, 0.0, z) - along * (3.0 * r);
    let frame = Frame::new(start, along, up * c + along.cross(up) * s).unwrap();
    let mm = Length::from_mm;
    cylinder(&frame, mm(r), mm(6.0 * r), &Document::default())
        .unwrap()
        .body
}

/// The three Booleans of two bars of radius `r` along x and y, the second `d` higher, their seams
/// at `seams`, in both orders and modes: built, clean under the full check, no edge off its walls,
/// and the volume. The common part's is `16 r^3 / 3`, which `d` changes by less than `d^2 r` times
/// a small number, and it has two faces.
fn bars_are_right(r: f64, d: f64, seams: [f64; 2]) {
    let common = 16.0 * r * r * r / 3.0;
    let rod = 6.0 * core::f64::consts::PI * r * r * r;
    let a = bar(r, Vec3::X, Vec3::Y, 0.0, seams[0]);
    let b = bar(r, Vec3::Y, Vec3::Z, d, seams[1]);
    for (order, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (op, want) in [
                (BooleanOp::Intersect, common),
                (BooleanOp::Subtract, rod - common),
                (BooleanOp::Union, 2.0 * rod - common),
            ] {
                let what = format!("r {r}, {d:e}, seams {seams:?}, {order}, {op:?}, {proofs:?}");
                let body = with(proofs, |cx| boolean(x, y, op, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                if op == BooleanOp::Intersect {
                    assert_eq!(body.faces().count(), 2, "{what}");
                }
                for e in body.edges() {
                    let off = e.accuracy().map_or(0.0, |a| a.acc.length().mm());
                    assert!(off <= 1e-5, "{what}: an edge {off:e} off its walls");
                }
                let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                assert!(found.is_clean(), "{what}: {found:?}");
                let v = volume(
                    &body,
                    RelAccuracy::new(1e-9).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .value;
                assert!((v - want).abs() < 1e-8 * want, "{what}: {v} against {want}");
            }
        }
    }
}

/// Two bars of radius 5000, 30000 long, square to each other with their axes `1e-6` apart (issue
/// #804). The walls pass each other 0.2 mm apart beside `(0, 0, +-5000)`, so the common part has
/// one closed edge and two faces, wherever either bar's seam lies. It came back with a third face
/// and edges 0.13 mm off their walls at every seam but 0.
#[test]
fn large_bars_a_hair_apart_have_one_common_body_at_every_seam() {
    for seams in [[0.0, 0.0], [0.6131, 0.6131], [2.5, 0.3]] {
        bars_are_right(5000.0, 1e-6, seams);
    }
}

/// The first bar's seam at a quarter turn, the second's away from its own: the seam runs over the
/// neck where the walls pass each other, and dips through the other bar by the axes' distance
/// between two crossings (PF10947). Read as one touch, the seam ran on uncut through the piece
/// the second bar takes away, and the full check found the loops crossing.
#[test]
fn a_seam_over_the_neck_of_two_bars_is_cut_at_both_crossings() {
    let quarter = core::f64::consts::FRAC_PI_2;
    for (r, d) in [(0.05, 1e-6), (5.0, 1e-6), (5.0, 1e-5), (5000.0, 1e-6)] {
        bars_are_right(r, d, [quarter, quarter]);
    }
    // The first bar's seam underneath, and the second's over its own neck.
    bars_are_right(5.0, 1e-6, [3.0 * quarter, quarter]);
    bars_are_right(5.0, 1e-6, [0.6131, 0.0]);
    bars_are_right(5.0, 1e-6, [0.6131, 2.0 * quarter]);
}

/// The common part of two bars of radii `ra` and `rb` square to each other, the second `d` higher: over each height
/// a rectangle as wide as the two chords, summed over 4000 heights by `z = r_a sin t`.
fn crossed(ra: f64, rb: f64, d: f64) -> f64 {
    let n = 4000;
    let step = core::f64::consts::PI / f64::from(n);
    let at = |i: i32| {
        let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step - core::f64::consts::FRAC_PI_2);
        let z = ra * s - d;
        4.0 * (ra * c) * (ra * c) * ((rb - z) * (rb + z)).max(0.0).sqrt()
    };
    (0..n).map(at).sum::<f64>() * step
}

/// Row `PF9974`: two bars whose radii and axes are each 1e-6 apart touch at one neck and pass each other 9e-3 apart at the
/// other, and their section is given as two ellipses that cross at both. So a seam by either neck is read against
/// ellipses that cross there. Read against the walls, one on the second neck cleared the section, and the common
/// part and the join were refused for the corner missing there. A bar less the other is two ends that meet in the two
/// corners, which the full check says.
#[test]
fn a_seam_by_a_neck_of_bars_that_touch_at_one_is_read_as_their_section_is_given() {
    let quarter = core::f64::consts::FRAC_PI_2;
    let (r, d) = (5.0, 1e-6);
    let whole = |r: f64| 6.0 * core::f64::consts::PI * r * r * 5.0;
    // The first bar's seam at the lower neck, the second's at the upper; one of them beside its neck; and one off both.
    // Which neck the walls touch at turns with the wider bar. A pair whose seam runs by the touch is refused by name
    // at most other places, before this reading as after it, and is not asked here.
    let necks = [3.0 * quarter, 0.0];
    let wide = [
        necks,
        [3.0 * quarter, 2e-4],
        [quarter, 2.0 * quarter - 2e-4],
    ];
    let slim = [necks, [3.0 * quarter + 2e-4, 0.0], [0.6131, 2e-4]];
    for (wider, places) in [(1e-6, wide), (-1e-6, slim)] {
        let common = crossed(r, r + wider, d);
        for seams in places {
            let a = bar(r, Vec3::X, Vec3::Y, 0.0, seams[0]);
            let start = Point3::new(0.0, -15.0, d);
            let (s, c) = fmath::sin_cos(seams[1]);
            let frame = Frame::new(start, Vec3::Y, Vec3::Z * c + Vec3::X * s).unwrap();
            let mm = Length::from_mm;
            let b = cylinder(&frame, mm(r + wider), mm(30.0), &Document::default());
            let b = b.unwrap().body;
            for (first, x, y) in [(r, &a, &b), (r + wider, &b, &a)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for (op, want) in [
                        (BooleanOp::Intersect, common),
                        (BooleanOp::Union, whole(r) + whole(r + wider) - common),
                        (BooleanOp::Subtract, whole(first) - common),
                    ] {
                        let what =
                            format!("{wider:e}, seams {seams:?}, {first}, {op:?}, {proofs:?}");
                        let body = with(proofs, |cx| boolean(x, y, op, cx))
                            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                            .body;
                        let found =
                            with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                        if op == BooleanOp::Subtract {
                            let pinched =
                                |f: &Finding| matches!(f, Finding::VertexNotManifold { .. });
                            assert_eq!(found.list.len(), 2, "{what}: {found:?}");
                            assert!(found.list.iter().all(pinched), "{what}: {found:?}");
                        } else {
                            assert!(found.is_clean(), "{what}: {found:?}");
                        }
                        let mut budget = Budget::unlimited();
                        let to = RelAccuracy::new(1e-9).unwrap();
                        let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
                        let v = v.unwrap_or_else(|e| panic!("{what}: {e:?}")).value;
                        assert!((v - want).abs() < 1e-7 * want, "{what}: {v} against {want}");
                    }
                }
            }
        }
    }
}

/// Row `PF9974`: a bar of 25 and one 5e-10 thinner, turned in space 1e5 out. A rounding of the coordinates there is as
/// large as the walls' gap at the necks, and a seam 1.6e-4 beside one, read off its stored line, was taken for a
/// touch: the common part and the join were refused. The section is made from the axes, and so is the seam read.
#[test]
fn a_seam_far_out_beside_the_neck_of_bars_nearly_of_one_size_is_cut_where_their_axes_say() {
    let (r, less) = (25.0, 5e-10);
    let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
    let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
    let up = z.cross(x);
    let at = Point3::new(1e5, -7e4, 3e4);
    let bar = |r: f64, axis: Vec3, seam: f64| {
        let (s, c) = fmath::sin_cos(seam);
        let frame = Frame::new(at - axis * 60.0, axis, up * c + axis.cross(up) * s).unwrap();
        let mm = Length::from_mm;
        let made = cylinder(&frame, mm(r), mm(120.0), &Document::default());
        made.unwrap().body
    };
    let whole = |r: f64| core::f64::consts::PI * r * r * 120.0;
    let common = crossed(r - less, r, 0.0);
    let a = bar(r, x, core::f64::consts::FRAC_PI_2);
    let b = bar(r - less, z, 6.3e-6);
    for (op, want) in [
        (BooleanOp::Intersect, common),
        (BooleanOp::Union, whole(r) + whole(r - less) - common),
    ] {
        for (x, y) in [(&a, &b), (&b, &a)] {
            let body = with(Proofs::Sample, |cx| boolean(x, y, op, cx))
                .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
                .body;
            let found = with(Proofs::Sample, |cx| check(&body, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{op:?}: {found:?}");
            let mut budget = Budget::unlimited();
            let to = RelAccuracy::new(1e-9).unwrap();
            let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
            let v = v.unwrap_or_else(|e| panic!("{op:?}: {e:?}")).value;
            assert!((v - want).abs() < 1e-7 * want, "{op:?}: {v} against {want}");
        }
    }
}

/// Row `PF9974`: which section bars that touch at one neck are given goes by their size and by what is asked. Where the
/// touch is good to a small part of the radii's difference it is the tee's, two lobes that cross in one node: so for
/// bars of 0.05 whose radii and axes are 1e-6 apart, a seam on the open neck and one on the touch. Read against two
/// ellipses instead, the common part and the join were refused. And walls of 5 and 5.00002 with their axes 1e-5 apart
/// leave exactly the resolution between them at the lower neck, where their section has a point on the wider bar's seam:
/// the wider less the thinner keeps it.
#[test]
fn a_seam_on_the_touch_of_two_bars_is_read_by_the_section_they_are_given() {
    let quarter = core::f64::consts::FRAC_PI_2;
    let mm = Length::from_mm;
    let bar = |r: f64, axis: Vec3, up: Vec3, d: f64, seam: f64| {
        let (s, c) = fmath::sin_cos(seam);
        let start = Point3::new(0.0, 0.0, d) - axis * (3.0 * r);
        let frame = Frame::new(start, axis, up * c + axis.cross(up) * s).unwrap();
        let made = cylinder(&frame, mm(r), mm(6.0 * r), &Document::default());
        made.unwrap().body
    };
    let whole = |r: f64| 6.0 * core::f64::consts::PI * r * r * r;
    let (both, cut) = (
        [BooleanOp::Intersect, BooleanOp::Union],
        [BooleanOp::Subtract],
    );
    for (r, wider, d, ops) in [
        (0.05, 1e-6, 1e-6, &both[..]),
        (0.05, -1e-6, 1e-6, &both[..]),
        (5.0, 2e-5, 1e-5, &cut[..]),
    ] {
        let common = crossed(r, r + wider, d);
        let a = bar(r, Vec3::X, Vec3::Y, 0.0, quarter);
        let b = bar(r + wider, Vec3::Y, Vec3::Z, d, 2.0 * quarter);
        for (first, x, y) in [(r + wider, &b, &a), (r, &a, &b)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for &op in ops {
                    let what = format!("{r} {wider:e} {d:e}, {first}, {op:?}, {proofs:?}");
                    let want = match op {
                        BooleanOp::Intersect => common,
                        BooleanOp::Union => whole(r) + whole(r + wider) - common,
                        BooleanOp::Subtract => whole(first) - common,
                    };
                    let body = with(proofs, |cx| boolean(x, y, op, cx))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .body;
                    let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                    assert!(found.is_clean(), "{what}: {found:?}");
                    let mut budget = Budget::unlimited();
                    let to = RelAccuracy::new(1e-9).unwrap();
                    let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
                    let v = v.unwrap_or_else(|e| panic!("{what}: {e:?}")).value;
                    assert!((v - want).abs() < 1e-7 * want, "{what}: {v} against {want}");
                }
            }
        }
    }
}

/// PF9974: a bar of 5 less one of 4.9999, raised by 1e-4, which it touches at one neck: the ends of what is left are
/// 1e-7 apart there at most as the walls are stored, one point at the resolution, and the check says so. The seam of
/// the bar taken away runs through the touch or 5e-5 beside it. Beside it, two arcs of the section were joined at a
/// vertex on that seam, 3.5e-5 from either's end, and the body passed for clean.
#[test]
fn a_seam_beside_the_touch_of_two_bars_joins_no_ends_over_it() {
    let half = core::f64::consts::PI;
    let (r, w) = (5.0, 1e-4);
    let mm = Length::from_mm;
    let a = bar(r, Vec3::X, Vec3::Y, 0.0, 0.5 * half);
    let touch = Point3::new(0.0, 0.0, -r);
    let want = 6.0 * half * r * r * r - crossed(r, r - w, -w);
    for beside in [0.0, 1e-5, -1e-5] {
        let (s, c) = fmath::sin_cos(half + beside);
        let start = Point3::new(0.0, -15.0, -w);
        let frame = Frame::new(start, Vec3::Y, Vec3::Z * c + Vec3::X * s).unwrap();
        let b = cylinder(&frame, mm(r - w), mm(30.0), &Document::default());
        let b = b.unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{beside:e}, {proofs:?}");
            let body = with(proofs, |cx| boolean(&a, &b, BooleanOp::Subtract, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
            let [Finding::VertexNotManifold { vertex, pieces: 2 }] = found.list.as_slice() else {
                panic!("{what}: {found:?}");
            };
            let at = body.vertex(*vertex).unwrap().point();
            assert!((at - touch).length() < 1e-7, "{what}: {at:?}");
            for e in body.edges() {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    panic!("{what}: an edge with no curve");
                };
                for t in [interval.min(), interval.max()] {
                    let p = curve.point(t);
                    let off = body.vertices().map(|v| (v.point() - p).length());
                    let off = off.fold(f64::INFINITY, f64::min);
                    assert!(off < 1e-6, "{what}: an end {off:e} from any vertex");
                }
            }
            let mut budget = Budget::unlimited();
            let to = RelAccuracy::new(1e-9).unwrap();
            let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
            let v = v.unwrap_or_else(|e| panic!("{what}: {e:?}")).value;
            assert!((v - want).abs() < 1e-7 * want, "{what}: {v} against {want}");
        }
    }
}

/// PF9974: a short bar along x and a long one that leans to it, near one size. The common part's volume is summed
/// over 20000 heights, each two strips' polygon. One pair of each kind whose seams were read apart:
///
/// - the seam of one bar is cut 6.3e-5 along from the neck, and leaning by 0.05 that is 3e-6 from the other bar's
///   seam, which is a touch there (0.05 by 4e-6), and the same at 2e-4 leaning by 0.3;
/// - a seam would be cut past the ends of its own bar, and the other bar's was said to be clear (0.005), or 8.6e-6
///   from its ends (2e-4 by 4e-6);
/// - a seam is within the resolution of the short bar's wall from one end of it to the other (2e-4 leaning by 0.02).
///
/// Each was refused, the first two in one order alone.
#[test]
fn the_seams_of_two_leaning_bars_at_one_neck_are_read_together() {
    let q = core::f64::consts::FRAC_PI_2;
    let mm = Length::from_mm;
    let up = |along: Vec3, up: Vec3, seam: f64| {
        let (s, c) = fmath::sin_cos(seam);
        up * c + along.cross(up) * s
    };
    let d = 4e-6 - 1e-10;
    for (r, lean, wider, d, seams, common) in [
        (0.05, 0.05, -4e-6, d, [q, 0.0], 7.733_126_770_3e-4),
        (
            2e-4,
            0.3,
            1e-6,
            d,
            [3.0 * q - 0.15, 2.0 * q],
            4.656_145_645_3e-11,
        ),
        (0.005, 0.02, 4e-6, 1e-6, [q, 0.0], 7.810_536_741_9e-7),
        (2e-4, 0.3, 4e-6, 4e-6, [q, 0.0], 4.717_171_776_6e-11),
        (2e-4, 0.02, 1e-6, d, [3.0 * q, 0.0], 4.976_714_353_8e-11),
    ] {
        let start = Point3::new(-r, 0.0, 0.0);
        let frame = Frame::new(start, Vec3::X, up(Vec3::X, Vec3::Y, seams[0])).unwrap();
        let a = cylinder(&frame, mm(r), mm(2.0 * r), &Document::default());
        let (s, c) = fmath::sin_cos(lean);
        let (along, long) = (Vec3::new(c, s, 0.0), 50.0 * r);
        let start = Point3::new(0.0, 0.0, d) - along * long;
        let frame = Frame::new(start, along, up(along, Vec3::Z, seams[1])).unwrap();
        let b = cylinder(&frame, mm(r + wider), mm(2.0 * long), &Document::default());
        let (a, b) = (a.unwrap().body, b.unwrap().body);
        let short = 4.0 * q * r * r * r;
        let both = short + 200.0 * q * r * (r + wider) * (r + wider);
        for (order, x, y) in [("a, b", &a, &b), ("b, a", &b, &a)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (op, want) in [
                    (BooleanOp::Intersect, common),
                    (BooleanOp::Union, both - common),
                ] {
                    let what = format!("r {r}, leaning by {lean}, {order}, {op:?}, {proofs:?}");
                    let body = with(proofs, |cx| boolean(x, y, op, cx))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .body;
                    let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                    assert!(found.is_clean(), "{what}: {found:?}");
                    let mut budget = Budget::unlimited();
                    let to = RelAccuracy::new(1e-9).unwrap();
                    let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
                    let v = v.unwrap_or_else(|e| panic!("{what}: {e:?}")).value;
                    // The resolution over the short bar's walls is 1e-5 / r of it.
                    assert!(
                        (v - want).abs() < 2e-6 * short,
                        "{what}: {v} against {want}"
                    );
                }
            }
        }
    }
}

/// PF9974: two bars of one radius square to each other on axes that meet, their seams beside the node on top at one
/// angle, either way round. Both seams cross the section on one of its branches at the same point, and dip into the
/// other bar by less than the resolution before that. The point was on neither: each seam is apart from the other
/// bar's wall but for its own crossings, and there the other's seam was taken for a part of that wall. The common part
/// and the union were refused, `the pcurve writer refused a traced loop`. The last pair's crossings are 7.4e-6 apart,
/// within the resolution, and are one point too.
#[test]
fn two_seams_that_cross_the_section_at_one_point_are_cut_there() {
    for (r, a, b) in [
        (1.0, 5.236e-4, 5.236e-4),
        (1.0, 5.236e-4, -5.236e-4),
        (12.0, 1e-3, 1e-3),
        (4.0, 1.7e-3, 1.7e-3 + 1.3e-6),
    ] {
        let rod = 6.0 * core::f64::consts::PI * r * r * r;
        let common = 16.0 * r * r * r / 3.0;
        let x = bar(r, Vec3::X, Vec3::Z, 0.0, a);
        let y = bar(r, Vec3::Y, Vec3::Z, 0.0, b);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (op, want) in [
                (BooleanOp::Intersect, common),
                (BooleanOp::Union, 2.0 * rod - common),
            ] {
                let what = format!("r {r}, seams {a} and {b}, {op:?}, {proofs:?}");
                let body = with(proofs, |cx| boolean(&x, &y, op, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
                assert!(found.is_clean(), "{what}: {found:?}");
                let mut budget = Budget::unlimited();
                let to = RelAccuracy::new(1e-9).unwrap();
                let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
                let v = v.unwrap_or_else(|e| panic!("{what}: {e:?}")).value;
                assert!((v - want).abs() < 1e-8 * want, "{what}: {v} against {want}");
            }
        }
    }
}

/// PF9974: two rods of radius 2, 20 long, across each other at half a degree, the second a hair higher, both seams on
/// top. The first's seam dips through the second between two crossings, 0.23 mm out at 1e-6, and is cut at both. Read
/// as one touch the cut was refused, `the pcurve writer refused a traced loop`. The volume of what is left of the
/// first is the integral of the two walls' strips over the height.
#[test]
fn a_seam_over_the_neck_of_rods_at_half_a_degree_is_cut_at_both_crossings() {
    let mm = Length::from_mm;
    let rod = |along: Vec3, z: f64| {
        let start = Point3::new(0.0, 0.0, z) - along * 10.0;
        let frame = Frame::new(start, along, Vec3::Z).unwrap();
        let made = cylinder(&frame, mm(2.0), mm(20.0), &Document::default());
        made.unwrap().body
    };
    let (s, c) = fmath::sin_cos(0.5_f64.to_radians());
    let a = rod(Vec3::X, 0.0);
    for (e, want) in [
        (1e-6, 3.574_193_3),
        (2.5e-6, 3.574_193_3),
        (9e-6, 3.574_193_7),
    ] {
        let b = rod(Vec3::new(c, s, 0.0), e);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{e:e} higher, {proofs:?}");
            let body = with(proofs, |cx| boolean(&a, &b, BooleanOp::Subtract, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let found = with(Proofs::Prove, |cx| check(&body, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            let mut budget = Budget::unlimited();
            let to = RelAccuracy::new(1e-9).unwrap();
            let v = volume(&body, to, &mut Scratch::new(), &mut budget, &Stop::new());
            let v = v.unwrap_or_else(|e| panic!("{what}: {e:?}")).value;
            assert!((v - want).abs() < 2e-7, "{what}: {v} against {want}");
        }
    }
}
