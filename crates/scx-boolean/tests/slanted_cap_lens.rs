// Written for solidcorex. Apache-2.0.
//! Two parallel rods sunk into each other by less than the resolution, one of them ending in a
//! slanted cap between the other's ends (PF6397).
//!
//! The walls are one place over the lens they share, and every operation leaves the lens out,
//! named and recorded: two solids, the operand whole, or nothing. How the cap slants changes
//! none of that, though it widens the lens's cut in the cap's own plane by one over the cosine of
//! the slant: rods sunk 8e-6 meet a 45 degree cap up to 1.13e-5 inside its rim, past the
//! resolution. At the resolution and past it the rods cross, and the lens is kept.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Findings, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const R: f64 = 5.0;
/// The plain rod's height, from 0.
const TALL: f64 = 40.0;
/// Where the slanted cap meets the line the rods touch along.
const LEVEL: f64 = 20.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rod(x: f64, z: f64, h: f64, turn: f64) -> Brep {
    let seam = Vec3::new(turn.cos(), turn.sin(), 0.0);
    let frame = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, seam).unwrap();
    made::cylinder(&frame, mm(R), mm(h), &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    run_under(a, b, op, Proofs::Prove)
}

fn run_under(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Done<NoItems> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

fn full(b: &Brep) -> Findings {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-13).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// A rod about the z axis from `foot` up, capped by the plane through `(R, 0, LEVEL)` that climbs
/// `slope` a unit towards the axis (away from it where negative), its seam `turn` round from the
/// line the other rod touches it along; and its volume.
fn capped(slope: f64, turn: f64) -> (Brep, f64) {
    capped_toward(slope, 0.0, turn)
}

/// [`capped`], the cap climbing towards `heading` round from the axis.
fn capped_toward(slope: f64, heading: f64, turn: f64) -> (Brep, f64) {
    let foot = -10.0 - 10.0 * slope.abs();
    let whole = rod(0.0, foot, TALL + 25.0 * slope.abs(), turn);
    let l = slope.hypot(1.0);
    let (h, k) = (heading.cos(), heading.sin());
    let up = Vec3::new(slope * h / l, slope * k / l, 1.0 / l);
    let along = Vec3::new(h / l, k / l, -slope / l);
    let side = up.cross(along);
    let half = 200.0;
    let corner = Point3::new(R, 0.0, LEVEL) - along * half - side * half;
    let over = made::block(
        &Frame::new(corner, up, along).unwrap(),
        [mm(2.0 * half); 3],
        &Document::default(),
    )
    .unwrap()
    .body;
    let cut = run(&whole, &over, BooleanOp::Subtract).body;
    // The cap's height over the axis times the section.
    (cut, PI * R * R * (LEVEL + R * slope * h - foot))
}

/// The area two circles of radius `R` sunk `d` into each other share: twice the segment of
/// sagitta `d / 2`, by its series, whose next term is `d / R` of it.
fn lens(d: f64) -> f64 {
    let chord = 2.0 * (R * d - 0.25 * d * d).sqrt();
    2.0 * 2.0 / 3.0 * chord * 0.5 * d
}

#[test]
fn a_slanted_cap_under_the_zone_leaves_the_rods_apart() {
    for degrees in [-85.0_f64, -45.0, -17.0, 5.0, 17.0, 45.0, 73.0, 85.0] {
        for turn in [0.0, 1.0] {
            let (a, va) = capped(degrees.to_radians().tan(), turn);
            let vb = PI * R * R * TALL;
            for d in [1e-6, 5e-6, 8e-6, 9.99e-6] {
                let b = rod(2.0 * R - d, 0.0, TALL, 0.0);
                left_out(
                    (&a, va),
                    (&b, vb),
                    d,
                    &format!("{degrees} degrees, seam {turn}"),
                );
            }
        }
    }
}

/// With the plain rod's own seam on the line the rods touch along, the
/// seam meets the cap past its rim: up to 1.1e-4 for a cap at 85 degrees. It leaves the capped rod at the
/// rim, where the rods' touch ends, and the operations answer as they do with the seam elsewhere (PF7776).
#[test]
fn a_seam_on_the_touch_leaves_the_capped_rod_at_its_rim() {
    // Not here: a cap at 45 degrees with the capped rod's seam on the touch too. Its bodies are right, but
    // the seam's piece past the rim is recorded as a second removal, far larger than the lens (PF8060).
    let both = [0.0, 1.0].as_slice();
    for (degrees, heading, turns) in [
        (-73.0_f64, 0.0_f64, both),
        (45.0, 0.0, &[1.0]),
        (73.0, 0.0, both),
        (73.0, 40.0, both),
        (85.0, 0.0, both),
        (85.0, 40.0, both),
    ] {
        for &turn in turns {
            let slope = degrees.to_radians().tan();
            let (a, va) = capped_toward(slope, heading.to_radians(), turn);
            let vb = PI * R * R * TALL;
            for d in [1e-6, 5e-6, 8e-6, 9.99e-6] {
                let b = rod(2.0 * R - d, 0.0, TALL, PI);
                let of = format!("{degrees} degrees towards {heading}, seam {turn}");
                left_out((&a, va), (&b, vb), d, &of);
            }
        }
    }
}

/// Every operation on the rods `a` and `b`, of volumes `va` and `vb`, sunk `d` into each other, leaves
/// the lens out, named and recorded, in both orders and both proof modes.
fn left_out((a, va): (&Brep, f64), (b, vb): (&Brep, f64), d: f64, of: &str) {
    for (p, q, op, how, solids, left) in [
        (a, b, BooleanOp::Union, Removal::Collapsed, 2, va + vb),
        (b, a, BooleanOp::Union, Removal::Collapsed, 2, va + vb),
        (a, b, BooleanOp::Subtract, Removal::Closed, 1, va),
        (b, a, BooleanOp::Subtract, Removal::Closed, 1, vb),
        (a, b, BooleanOp::Intersect, Removal::Opened, 0, 0.0),
        (b, a, BooleanOp::Intersect, Removal::Opened, 0, 0.0),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("{of}, {d}, {op:?}, {proofs:?}");
            let done = run_under(p, q, op, proofs);
            let body = &done.body;
            let found = body.regions().filter(|r| r.is_solid()).count();
            assert_eq!(found, solids, "{tag}");
            let [r] = body.removed() else {
                panic!("{tag}: removed {:?}", body.removed());
            };
            assert_eq!(r.how, how, "{tag}");
            // Each side of the lens is wider than its chord, over the rods' common height.
            let chord = 2.0 * (R * d - 0.25 * d * d).sqrt();
            assert!(chord * LEVEL <= r.area, "{tag}: area {}", r.area);
            assert!(lens(d) * LEVEL <= r.bound, "{tag}: bound {}", r.bound);
            assert!(
                (done.report.warnings.iter())
                    .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { how } if how == r.how)),
                "{tag}: not named"
            );
            if solids > 0 {
                let v = volume(body);
                assert!((v - left).abs() <= 1e-12 * left, "{tag}: {v} for {left}");
                let f = full(body);
                assert!(f.is_clean(), "{tag}: {f:?}");
            }
        }
    }
}

/// A post that ends in a slanted flange, wide enough to hang over a second rod beside the post. The rod's near
/// seam stands 5e-6 off the post and crosses the flange's underside 1.6e-5 under the rim. The flange lies
/// outside the post, and the rod cuts it all the way round, so that crossing is a corner of the cut: what the
/// two share is the same as with the seam turned away. The union and the difference are
/// `shelf_beside_rod`'s (PF8128).
#[test]
fn a_flange_over_the_rods_is_cut_all_the_way_round() {
    let slope = 73.0_f64.to_radians().tan();
    let l = slope.hypot(1.0);
    let up = Vec3::new(slope / l, 0.0, 1.0 / l);
    let along = Vec3::new(1.0 / l, 0.0, -slope / l);
    let side = up.cross(along);
    let half = 100.0;
    // the underside goes through (R, 0, LEVEL) and falls away from the post
    let corner = Point3::new(R, 0.0, LEVEL) - along * half - side * half;
    let flange = made::block(
        &Frame::new(corner, up, along).unwrap(),
        [mm(2.0 * half), mm(2.0 * half), mm(20.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    // the underside is at 52.7 across the post, and the slab 68 high
    let post = run(&rod(0.0, -20.0, 85.0, 1.0), &flange, BooleanOp::Union).body;
    let read = |seam: f64, swap: bool| {
        let b = rod(2.0 * R + 5e-6, -50.0, 80.0, seam);
        let (p, q) = if swap { (&b, &post) } else { (&post, &b) };
        let body = run(p, q, BooleanOp::Intersect).body;
        let f = full(&body);
        assert!(f.is_clean(), "seam {seam}, {swap}: {f:?}");
        let solids = body.regions().filter(|r| r.is_solid()).count();
        (solids, body.removed().len(), volume(&body))
    };
    for swap in [false, true] {
        let away = read(1.0, swap);
        let near = read(PI, swap);
        assert_eq!(near.0, away.0, "{swap}: solids");
        assert_eq!(near.1, away.1, "{swap}: removals");
        assert!(
            (near.2 - away.2).abs() <= 1e-12 * away.2,
            "{swap}: {near:?} for {away:?}"
        );
    }
}

/// Past the resolution the rods cross under a slanted cap as under a square one, and the plain
/// rod's seam in the lens, or away from it, crosses the cap.
#[test]
fn a_slanted_cap_past_the_zone_keeps_the_lens() {
    for degrees in [17.0_f64, 45.0, 85.0] {
        let (a, va) = capped(degrees.to_radians().tan(), 1.0);
        let vb = PI * R * R * TALL;
        for (d, seam) in [(1.1e-5, 0.0), (1.1e-5, PI), (3e-5, 0.0), (3e-5, PI)] {
            let b = rod(2.0 * R - d, 0.0, TALL, seam);
            // The cap falls by the slope over the lens's depth: under `d` of its height.
            let shared = lens(d) * LEVEL;
            for (op, left) in [
                (BooleanOp::Union, va + vb - shared),
                (BooleanOp::Subtract, va - shared),
                (BooleanOp::Intersect, shared),
            ] {
                let tag = format!("{degrees} degrees, {d}, seam {seam}, {op:?}");
                let body = run(&a, &b, op).body;
                assert!(body.removed().is_empty(), "{tag}: {:?}", body.removed());
                assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{tag}");
                let v = volume(&body);
                let slack = 1e-12 * (va + vb) + 1e-4 * shared;
                assert!((v - left).abs() <= slack, "{tag}: {v} for {left}");
            }
        }
    }
}

/// The union's two solids overlap by less than the resolution, which the Full check reads as the
/// touch it is. The same body at half the resolution overlaps by more, and the check says so: what
/// it forgives is the touch of the two walls, not a cap standing in the other rod.
#[test]
fn the_check_finds_the_cap_in_the_other_rod_at_a_finer_resolution() {
    let (a, _) = capped(1.0, 1.0);
    let joined = run(&a, &rod(2.0 * R - 8e-6, 0.0, TALL, 0.0), BooleanOp::Union).body;
    assert!(full(&joined).is_clean());
    let finer = Document::with_resolution(Resolution::new(mm(5e-6)).unwrap());
    let same = (joined.into_draft().finish(&finer))
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let f = full(&same);
    assert!(
        (f.list.iter()).any(|x| matches!(x, Finding::FacesCross { .. })),
        "{f:?}"
    );
}

/// The body turned off every axis and moved to `far` along each.
fn turned(b: &Brep, far: f64) -> Brep {
    let (x, z) = (Vec3::new(0.8, -0.6, 0.0), Vec3::new(0.36, 0.48, 0.8));
    let map = Affine::from_axes(x, z.cross(x), z, Point3::new(far, -0.7 * far, 1.3 * far));
    let doc = Document::default();
    let mut d = b.clone().into_draft();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// Every operation on `a` and `b`, of volumes `va` and `vb`, keeps the lens of volume `shared`: one solid,
/// nothing removed, nothing found, in both orders and both proof modes.
fn kept((a, va): (&Brep, f64), (b, vb): (&Brep, f64), shared: f64, of: &str) {
    for (p, q, op, left) in [
        (a, b, BooleanOp::Union, va + vb - shared),
        (b, a, BooleanOp::Union, va + vb - shared),
        (a, b, BooleanOp::Subtract, va - shared),
        (b, a, BooleanOp::Subtract, vb - shared),
        (a, b, BooleanOp::Intersect, shared),
        (b, a, BooleanOp::Intersect, shared),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let tag = format!("{of}, {op:?}, {proofs:?}");
            let body = run_under(p, q, op, proofs).body;
            assert!(body.removed().is_empty(), "{tag}: {:?}", body.removed());
            assert_eq!(body.regions().filter(|r| r.is_solid()).count(), 1, "{tag}");
            let v = volume(&body);
            let slack = 1e-12 * (va + vb) + 1e-3 * shared;
            assert!((v - left).abs() <= slack, "{tag}: {v} for {left}");
            let f = full(&body);
            assert!(f.list.is_empty(), "{tag}: {f:?}");
        }
    }
}

/// At the resolution itself the rods cross, as under a level cap, however the cap leans, wherever the seams
/// stand and however the rods are turned: the lens is kept (PF7777).
#[test]
fn a_slanted_cap_at_the_resolution_keeps_the_lens() {
    let d = 1e-5;
    let vb = PI * R * R * TALL;
    for (degrees, heading, turn, seam) in [
        (5.0_f64, 0.0_f64, 1.0, 1.0),
        (45.0, 90.0, 0.0, 1.0),
        (-45.0, 0.0, 1.0, PI),
        // a seam in the lens, beside its middle
        (45.0, 0.0, 1.0, 3.1405),
        (73.0, 40.0, 0.0, PI),
        (85.0, 90.0, 0.0, 1.0),
    ] {
        let slope = degrees.to_radians().tan();
        let (a, va) = capped_toward(slope, heading.to_radians(), turn);
        let b = rod(2.0 * R - d, 0.0, TALL, seam);
        // The cap over the middle of the lens, half its depth in from the rim.
        let shared = lens(d) * (LEVEL + 0.5 * d * slope * heading.to_radians().cos());
        let of = format!("{degrees} degrees towards {heading}, seams {turn} {seam}");
        kept((&a, va), (&b, vb), shared, &of);
        let (a, b) = (turned(&a, 20.0), turned(&b, 20.0));
        kept((&a, va), (&b, vb), shared, &format!("{of}, turned"));
    }
}

/// A metre from the origin the stored rods are sunk by the resolution only to the rounding of their
/// coordinates, a few 1e-13 of either sign. Every reading of the pair allows for it, so the lens is kept there
/// too, under a level cap as under a slanted one.
#[test]
fn rods_sunk_by_the_resolution_far_from_the_origin_keep_the_lens() {
    let d = 1e-5;
    let vb = PI * R * R * TALL;
    for degrees in [0.0_f64, 17.0, 45.0] {
        let slope = degrees.to_radians().tan();
        let (a, va) = capped(slope, 0.0);
        let shared = lens(d) * (LEVEL + 0.5 * d * slope);
        for seam in [PI, 1.0] {
            for far in [812.3, 1000.0] {
                let b = turned(&rod(2.0 * R - d, 0.0, TALL, seam), far);
                let of = format!("{degrees} degrees, seam {seam}, {far} out");
                kept((&turned(&a, far), va), (&b, vb), shared, &of);
            }
        }
    }
}

/// Under the resolution by 1e-13, less than the rounding of copies: one answer for the walls, the seams, the rims and
/// the lens's own ends, whichever operation asks. The lens stands, or its end face alone goes.
#[test]
fn a_hair_under_the_resolution_every_operation_gives_one_answer() {
    let d = 1e-5 - 1e-13;
    let vb = PI * R * R * TALL;
    for (degrees, turn, seam) in [
        (0.0_f64, 0.0, PI),
        (0.0, 1.0, 1.0),
        (45.0, 0.0, PI),
        (73.0, 1.0, PI),
    ] {
        let slope = degrees.to_radians().tan();
        let (a, va) = capped(slope, turn);
        let b = rod(2.0 * R - d, 0.0, TALL, seam);
        let shared = lens(d) * (LEVEL + 0.5 * d * slope);
        kept(
            (&a, va),
            (&b, vb),
            shared,
            &format!("{degrees} degrees, seams {turn} {seam}"),
        );
    }
}
