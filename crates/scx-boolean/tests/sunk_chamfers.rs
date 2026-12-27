// Written for solidcorex. Apache-2.0.
//! PF7907: two parallel rods of radius 5 sunk about `2e-5` into each other, each ending in a flat cone
//! (5 to 2 over 0.3) from one level up, the first one's seam in the middle of the lens they share.
//!
//! That seam's corner is a tenth of the depth under the other cone. Going up its own cone the seam
//! crosses the other half the depth on, and passes the other's rim the whole depth on. About `2e-5` deep
//! the crossing stands the resolution from both. As a place of its own it joined the two, which are farther
//! apart than one place may be, and the operation was refused (`SpreadPastCoincidence`, and a hair
//! deeper `ShorterThanResolution`). The lens closes there (PF7022), and every one of them builds.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const R: f64 = 5.0;
/// The top radius of a cone and its height.
type Cone = [f64; 2];
const FLAT: Cone = [2.0, 0.3];
/// The level both cones start at.
const LEVEL: f64 = 30.0;

/// A rod at `(x, 0)` from `z` to [`LEVEL`], the cone on top, both seams `turn` radians round from `+x`,
/// and its volume.
fn rod(x: f64, z: f64, turn: f64, [top, rise]: Cone) -> (Brep, f64) {
    let doc = Document::default();
    let at = |z: f64| {
        Frame::new(
            Point3::new(x, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
        )
        .unwrap()
    };
    let mm = Length::from_mm;
    let wall = made::cylinder(&at(z), mm(R), mm(LEVEL - z), &doc)
        .unwrap()
        .body;
    let cone = made::cone(&at(LEVEL), [mm(R), mm(top)], mm(rise), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&wall, &cone, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let frustum = PI * rise * (R * R + R * top + top * top) / 3.0;
    (body, PI * R * R * (LEVEL - z) + frustum)
}

/// The volume two such rods share, `common` the height their walls do.
///
/// The circles' lens is two segments, each of sagitta `depth / 2`, so of a half angle `t` with
/// `sin(t / 2)^2 = depth / 4R` and of area `R^2 (2t - sin 2t) / 2`, summed as a series. Over it the cones
/// share a roof: across the lens a triangle of area `slope w^2 / 4` on its width `w` there, `slope` the
/// harmonic mean of theirs, so, the lens being two parabolas to `depth / R`, a height of
/// `slope depth / 5` on average.
fn shared(depth: f64, common: f64, cones: [Cone; 2]) -> f64 {
    let [one, two] = cones.map(|[top, rise]| rise / (R - top));
    let slope = 2.0 * one * two / (one + two);
    let t = 4.0 * fmath::asin((depth / (4.0 * R)).sqrt());
    let segment = R * R / 2.0
        * (fmath::powi(t, 3) / 6.0 - fmath::powi(t, 5) / 120.0 + fmath::powi(t, 7) / 5040.0);
    2.0 * segment * (common + slope * depth / 5.0)
}

/// The volume and the error stated, to the finest accuracy it is measured at.
fn volume(body: &Brep) -> (f64, f64) {
    let read = |to: f64| {
        let to = scx_mass::RelAccuracy::new(to).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        scx_mass::volume(body, to, &mut scratch, &mut budget, &Stop::new()).ok()
    };
    let v = [1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 5e-8]
        .into_iter()
        .find_map(read)
        .unwrap();
    (v.value, v.error)
}

/// What is wrong with the operation: nothing where it gives one valid solid of the volume `want` that
/// the Full check finds clean. A flap thinner than the resolution may be taken out and named.
///
/// The volume is held to `want` closely, and the error stated with it apart, more loosely: where the
/// lens closes on the two cones the faces are not always read to the finest accuracy.
fn wrong([a, b]: [&Brep; 2], op: BooleanOp, want: f64, proofs: Proofs) -> Option<String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = match boolean(a, b, op, &mut cx) {
        Ok(done) => done.body,
        Err(e) => return Some(format!("{e:?}")),
    };
    let solids = body.regions().filter(|r| r.is_solid()).count();
    if solids != 1 {
        return Some(format!("{solids} solids"));
    }
    let (tol, stated) = match op {
        BooleanOp::Intersect => (want * 1e-7, want * 2e-6),
        BooleanOp::Union | BooleanOp::Subtract => (1e-8, 1e-7),
    };
    let (v, error) = volume(&body);
    let near = (v - want).abs() <= tol && error <= stated;
    if !near {
        return Some(format!("volume {v:e} to {error:e} for {want:e}"));
    }
    if let Err(e) = scx_check::contract(&body, &mut cx, Contacts::Refused) {
        return Some(format!("{e:?}"));
    }
    match scx_check::check(&body, &mut cx, Scope::Full) {
        Ok(found) if found.is_clean() => None,
        found => Some(format!("full check: {found:?}")),
    }
}

/// What is wrong with the six operations of two rods `a` and `b`, each given with its volume, that share
/// the volume `lens`, in both proof modes.
fn six([(a, va), (b, vb)]: [&(Brep, f64); 2], lens: f64, bad: &mut Vec<String>, tag: &str) {
    for (op, two, want) in [
        (BooleanOp::Union, [a, b], va + vb - lens),
        (BooleanOp::Union, [b, a], va + vb - lens),
        (BooleanOp::Intersect, [a, b], lens),
        (BooleanOp::Intersect, [b, a], lens),
        (BooleanOp::Subtract, [a, b], va - lens),
        (BooleanOp::Subtract, [b, a], vb - lens),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if let Some(why) = wrong(two, op, want, proofs) {
                let why: String = why.chars().take(300).collect();
                bad.push(format!("{tag} {op:?} {proofs:?}: {why}"));
            }
        }
    }
}

/// The second rod from the first one's bottom and from a level above it, on both sides of the depth
/// where the crossing is the resolution from the corner.
#[test]
fn two_flat_chamfers_share_the_lens_with_a_seam_in_it() {
    let mut bad = Vec::new();
    let a = rod(0.0, -30.0, 0.0, FLAT);
    for depth in [1.9e-5, 1.98e-5, 1.99e-5, 2e-5, 2.01e-5, 2.02e-5, 2.1e-5] {
        for z in [-30.0, -10.0] {
            let b = rod(2.0 * R - depth, z, PI + 1.0, FLAT);
            let lens = shared(depth, LEVEL - z, [FLAT; 2]);
            six([&a, &b], lens, &mut bad, &format!("{depth:e} from {z}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// A cone's seam near the lens's end, where two rules order the half-edges at one corner: the lens
/// closes on the two cones past the rims (PF7022), and the seam meets the section only once there
/// (PF9275). Either rod's seam, 0.88 and 0.85 of the way from the lens's middle to its end.
#[test]
fn a_seam_near_the_end_of_the_lens_meets_the_closing_section_once() {
    let mut bad = Vec::new();
    let (depth, cones) = (5e-5, [[2.0, 3.0], [4.9, 1.0]]);
    let end = (depth / R).sqrt();
    for (tag, one, two) in [("first", 0.88 * end, 1.5), ("second", 1.5, PI - 0.85 * end)] {
        let a = rod(0.0, 10.0, one, cones[0]);
        let b = rod(2.0 * R - depth, 12.0, two, cones[1]);
        let lens = shared(depth, LEVEL - 12.0, cones);
        six([&a, &b], lens, &mut bad, &format!("seam of the {tag}"));
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
