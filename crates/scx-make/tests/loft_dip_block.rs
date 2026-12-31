// Written for solidcorex. Apache-2.0.
//! A loft whose base rim dips in between two corners, against a block whose face holds those
//! corners (row PF7363).
//!
//! The loft runs from the square of half-size 10 on `z = 0`, its `-y` side an arc dipping in
//! by `dip`, to the square of half-size 13 on `z = 20`. The plane `y = -10` leaves the wall
//! over the arc at the one corner and meets it again at the other, up to 20 dip / (3 + dip)
//! above the base between them. The face pair's trace read that section as none, its two ends
//! being corners of the wall, where the block lay past the plane: every operation failed
//! (`classify_seeds`). With the block before the plane they were right, and are held too.
//!
//! **Truth.** With the arc's point `(x(t), -10 + d(t))` and the wall ruled, the wall is
//! `y = -10 + (1 - s) d(t) - 3 s` at the height `20 s`, over `x = (1 - s) x(t) + s (26 t - 13)`.
//! What the loft holds before the plane is the double integral of `(-10 - y) dx` over
//! `s > d / (3 + d)`, a cubic in `s` integrated exactly, by Simpson's rule in `t`; the whole
//! loft is the frustum of squares, 10640, less the same integral of `(1 - s) d dx`.
//!
//! **The narrow loft** has half-size 8 at the top: its wall `y = -10 + (1 - s) d(t) + 2 s` meets
//! the plane at the two corners `(+-10, -10, 0)` alone. The block past the plane less the loft
//! keeps the plane and the cavity's walls both, meeting at those two points: each is one
//! vertex the two share, and the block before it united with the loft shares them too. The
//! Full check named the first two as touching (`ShellsTouch`, review 1241P): the cavity's walls
//! leave the plane at so small an angle that they are within its allowance for longer than the
//! shared vertex reaches. The union did not share them: neither side held the other's point.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::block;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn dipped(dip: f64, wide: f64) -> Brep {
    let square = |h: f64| [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point2::new(x, y));
    let sides = |p: [Point2; 4]| {
        (0..4)
            .map(|k| Segment::line(p[k], p[(k + 1) % 4]))
            .collect()
    };
    let low = square(10.0);
    let mut base: Vec<Segment> = sides(low);
    let r = (100.0 + dip * dip) / (2.0 * dip);
    base[0] = Segment::arc(
        Point2::new(0.0, dip - 10.0 - r),
        low[0],
        low[1],
        Sense::Reversed,
    );
    let doc = Document::default();
    loft(
        &[
            Section::new(frame([0.0; 3]), base),
            Section::new(frame([0.0, 0.0, 20.0]), sides(square(wide))),
        ],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The volumes of the whole loft and of its part before `y = -10` (module docs).
fn truth(dip: f64, wide: f64) -> [f64; 2] {
    let out = wide - 10.0;
    let r = (100.0 + dip * dip) / (2.0 * dip);
    let half = fmath::asin(10.0 / r);
    let (w, rise) = (fmath::cos(half), 10.0 * fmath::tan(half));
    // the arc's point as (x, d) and dx/dt, a rational quadratic over [-10, 0], [0, rise], [10, 0]
    let arc = |t: f64| {
        let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t];
        let db = [-2.0 * (1.0 - t), 2.0 * (1.0 - 2.0 * t) * w, 2.0 * t];
        let (s, ds) = (b[0] + b[1] + b[2], db[0] + db[1] + db[2]);
        let (x, dx) = (10.0 * (b[2] - b[0]), 10.0 * (db[2] - db[0]));
        (rise * b[1] / s, (dx * s - x * ds) / (s * s))
    };
    // the integral over s in [lo, 1] of (a + b s)(c + e s)
    let quad = |lo: f64, [a, b, c, e]: [f64; 4]| {
        let at = |s: f64| a * c * s + (a * e + b * c) * s * s / 2.0 + b * e * s * s * s / 3.0;
        at(1.0) - at(lo)
    };
    let n = 2000_u32;
    let mut sums = [0.0; 2];
    for k in 0..=n {
        let (d, dx) = arc(f64::from(k) / f64::from(n));
        let weight = match k {
            0 => 1.0,
            _ if k == n => 1.0,
            _ if k % 2 == 1 => 4.0,
            _ => 2.0,
        } / (3.0 * f64::from(n));
        sums[0] += weight * quad(0.0, [d, -d, dx, 2.0 * wide - dx]);
        // a loft narrower at the top is nowhere before the plane
        if out > 0.0 {
            sums[1] += weight * quad(d / (out + d), [-d, out + d, dx, 2.0 * wide - dx]);
        }
    }
    let frustum = 80.0 / 3.0 * (100.0 + 10.0 * wide + wide * wide);
    [frustum - 20.0 * sums[0], 20.0 * sums[1]]
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_block_on_the_line_of_a_dipping_rims_corners_cuts_the_loft_along_the_wall() {
    for dip in [0.01, 0.2, 2.0] {
        let [whole, before] = truth(dip, 13.0);
        let body = dipped(dip, 13.0);
        let doc = Document::default();
        for (y, deep, holds) in [(-10.0, 40.0, whole - before), (-40.0, 30.0, before)] {
            let block = block(
                &frame([-40.0, y, -5.0]),
                [80.0, deep, 40.0].map(Length::from_mm),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            let full = 80.0 * deep * 40.0;
            for (what, a, b, op, want) in [
                ("cut", &body, &block, BooleanOp::Subtract, whole - holds),
                ("wedge", &block, &body, BooleanOp::Subtract, full - holds),
                ("common", &body, &block, BooleanOp::Intersect, holds),
                ("common ba", &block, &body, BooleanOp::Intersect, holds),
                (
                    "union",
                    &body,
                    &block,
                    BooleanOp::Union,
                    full + whole - holds,
                ),
                (
                    "union ba",
                    &block,
                    &body,
                    BooleanOp::Union,
                    full + whole - holds,
                ),
            ] {
                let what = format!("dip {dip} y {y} {what}");
                let out = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let got = volume(&out);
                assert!((got - want).abs() <= 1e-8 * want, "{what}: {got} {want}");
                scx_check::contract(&out, &mut PlainCx::new().cx(&doc), Contacts::Refused)
                    .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
            }
        }
    }
}

/// The narrow loft against the block past the plane (the loft lies inside it, touching its
/// skin from within) and the one before it (touching from without), every operation, under
/// both kinds of proof: the volumes, the Full check with nothing found, and, where the result
/// keeps both the plane and the loft's walls, one vertex at each corner that both pass through.
#[test]
fn a_loft_touching_a_blocks_face_at_two_corners_shares_both_points_with_it() {
    let wide = 8.0;
    for dip in [0.01, 0.2, 2.0] {
        let [whole, _] = truth(dip, wide);
        let body = dipped(dip, wide);
        let doc = Document::default();
        for (y, deep, holds) in [(-10.0, 40.0, whole), (-40.0, 30.0, 0.0)] {
            let block = block(
                &frame([-40.0, y, -5.0]),
                [80.0, deep, 40.0].map(Length::from_mm),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            let full = 80.0 * deep * 40.0;
            let (inside, apart) = (holds > 0.0, holds == 0.0);
            // the operands, the operation, the volume, and whether both boundaries stay
            for (what, a, b, op, want, both) in [
                (
                    "cut",
                    &body,
                    &block,
                    BooleanOp::Subtract,
                    whole - holds,
                    false,
                ),
                (
                    "wedge",
                    &block,
                    &body,
                    BooleanOp::Subtract,
                    full - holds,
                    inside,
                ),
                ("common", &body, &block, BooleanOp::Intersect, holds, false),
                (
                    "common ba",
                    &block,
                    &body,
                    BooleanOp::Intersect,
                    holds,
                    false,
                ),
                (
                    "union",
                    &body,
                    &block,
                    BooleanOp::Union,
                    full + whole - holds,
                    apart,
                ),
                (
                    "union ba",
                    &block,
                    &body,
                    BooleanOp::Union,
                    full + whole - holds,
                    apart,
                ),
            ] {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("dip {dip} y {y} {what} {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let mut scratch = Scratch::new();
                    let stop = Stop::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let out = boolean(a, b, op, &mut cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                        .body;
                    if want == 0.0 {
                        assert_eq!(out.faces().count(), 0, "{what}");
                        continue;
                    }
                    let got = volume(&out);
                    assert!((got - want).abs() <= 1e-8 * want, "{what}: {got} {want}");
                    let full = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
                    assert!(
                        full.list.is_empty() && full.undecided.is_empty(),
                        "{what}: {:?} {:?}",
                        full.list,
                        full.undecided
                    );
                    for x in [-10.0, 10.0] {
                        let at = Point3::new(x, -10.0, 0.0);
                        let there: Vec<_> = out
                            .vertices()
                            .filter(|v| v.point().distance(at) < 1e-6)
                            .collect();
                        if both {
                            let [v] = there.as_slice() else {
                                panic!("{what}: {} vertices at {at:?}", there.len());
                            };
                            // on the plane alone (a point loop), and on the loft's walls
                            let faces: BTreeSet<_> = v
                                .edges()
                                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                                .collect();
                            assert_eq!(faces.len(), 4, "{what}: {faces:?}");
                        } else {
                            assert!(there.len() <= 1, "{what}: {}", there.len());
                        }
                    }
                }
            }
        }
    }
}

/// A loft whose one base side is an arc leaving the corner `(-10, -10, 0)` along the block's
/// face, inside the block past it: the two touch at that corner alone, to second order along
/// the arc, and the difference holds it as one vertex of both.
#[test]
fn a_loft_leaving_its_corner_along_a_blocks_face_is_never_left_touching_it() {
    let corners =
        [[-10.0, -10.0], [10.0, -6.0], [10.0, 10.0], [-10.0, 10.0]].map(|[x, y]| Point2::new(x, y));
    let mut base: Vec<Segment> = (0..4)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect();
    base[0] = Segment::arc(
        Point2::new(-10.0, 42.0),
        corners[0],
        corners[1],
        Sense::Forward,
    );
    let small =
        [[-8.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]].map(|[x, y]| Point2::new(x, y));
    let top = (0..4)
        .map(|k| Segment::line(small[k], small[(k + 1) % 4]))
        .collect();
    let doc = Document::default();
    let body = loft(
        &[
            Section::new(frame([0.0; 3]), base),
            Section::new(frame([0.0, 0.0, 20.0]), top),
        ],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let block = block(
        &frame([-40.0, -10.0, -5.0]),
        [80.0, 40.0, 40.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = boolean(&block, &body, BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .body;
        let full = scx_check::check(&out, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(
            full.list.is_empty() && full.undecided.is_empty(),
            "{proofs:?}: {:?} {:?}",
            full.list,
            full.undecided
        );
        let at = Point3::new(-10.0, -10.0, 0.0);
        let there = out.vertices().filter(|v| v.point().distance(at) < 1e-6);
        assert_eq!(there.count(), 1, "{proofs:?}");
        let (got, want) = (volume(&out), 128_000.0 - volume(&body));
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{proofs:?}: {got} {want}"
        );
    }
}
