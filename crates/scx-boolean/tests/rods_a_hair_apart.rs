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

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Scope, check};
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
