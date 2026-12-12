// Written for solidcorex. Apache-2.0.
//! A block face crossing a cylinder at a small angle beside the cylinder's seam (the pin's
//! #24064, the plane-against-cylinder half of `classify::strips`: the cylinder's piece beside
//! the crossing stays within coincidence of the plane, and the seam lies in it).
//!
//! The cylinder of radius 12.5 and height 10 on the z axis, its seam (the frame's x axis)
//! turned to `seam`; the block `[c, c + 30] x [-15, 15] x [2, 8]`, its face the plane `x = c`
//! with `c = R cos(alpha)`, so the face meets the wall at the angle `alpha` along the chord
//! `y = +-R sin(alpha)`, a cap of depth `R (1 - cos alpha)` (6e-6 at 1e-3 rad: under the
//! coincidence, 1e-5; 2.5e-5 and 1e-4 beyond it) outside the face. The seam at `seam = 0`
//! stands that depth off the face, inside the cap's strip; at `+-alpha` it stands on a
//! chord end, and at 3 alpha beyond it.
//!
//! At 1e-3 rad on a radius 12.5 the cap is 6e-6 deep, under the coincidence: the walls touch
//! there, and the union (the same volume to the cap's 6e-7) builds whether the seam stands at
//! the chord's end (where `strips` makes the seam's piece and the face's one strip) or not;
//! disable `strips` and the seam-at-the-end unions refuse `NonManifold`. At radius 50 the
//! same angle leaves 2.5e-5, a real cap.
//!
//! The closed forms: the cap is the circular segment beyond the chord, `R^2 acos(c / R) - c
//! sqrt(R^2 - c^2)`, times the block's 6 height; the union, each difference and the common
//! part follow from the two volumes. A cap under the coincidence is thinner than the
//! resolution: the common part, the cap alone, is gone (Brett 12-12, PF3173): empty, named and
//! recorded over the cap's closed form. scx may refuse the differences as thin, typed, but a
//! built body must be the closed form and the union, which does not form the cap's cell, must
//! always build.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const TALL: f64 = 10.0;
const HIGH: f64 = 6.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn operands(r: f64, alpha: f64, seam: f64) -> (Brep, Brep, f64) {
    let doc = Document::default();
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .unwrap();
    let cylinder = made::cylinder(&axis, Length::from_mm(r), Length::from_mm(TALL), &doc)
        .unwrap()
        .body;
    let c = r * fmath::cos(alpha);
    let corner = Frame::new(
        Point3::new(c, -1.2 * r, 2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [2.4 * r, 2.4 * r, HIGH].map(Length::from_mm);
    let block = made::block(&corner, size, &doc).unwrap().body;
    (cylinder, block, c)
}

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    contacts: Contacts,
) -> Result<Result<Done<NoItems>, String>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    // An empty result has no body to hold to the contract ([`crate::x::gone`] checks it).
    if done.body.faces().next().is_none() {
        return Ok(Ok(done));
    }
    Ok(scx_check::contract(&done.body, &mut cx, contacts)
        .map(|_| done)
        .map_err(|e| format!("{e:?}")))
}

#[test]
fn a_block_face_crossing_a_cylinder_at_a_small_angle_beside_its_seam() {
    let mut bad = Vec::new();
    let mut built = 0;
    for (alpha, r) in [(1e-3, 12.5), (1e-3, 50.0), (2e-3, 12.5), (4e-3, 12.5)] {
        for seam in [0.0, alpha, -alpha, 3.0 * alpha, PI] {
            let (cyl, block, c) = operands(r, alpha, seam);
            let cap = (r * r * fmath::acos(c / r) - c * (r * r - c * c).sqrt()) * HIGH;
            let (vc, vb) = (vol(&cyl), vol(&block));
            // a cap thinner than the coincidence is a touch: the union may hold the chord as
            // an edge of four fins (strict radial order), and every volume stands off by up
            // to the cap
            let depth = r * (1.0 - fmath::cos(alpha));
            let thin = depth <= 1e-5;
            let (contacts, slack) = if thin {
                (Contacts::Radial, cap + 1e-7)
            } else {
                (Contacts::Refused, 1e-7)
            };
            let cases = [
                (&cyl, &block, BooleanOp::Union, vc + vb - cap, "union"),
                (
                    &block,
                    &cyl,
                    BooleanOp::Union,
                    vc + vb - cap,
                    "union flipped",
                ),
                (
                    &cyl,
                    &block,
                    BooleanOp::Subtract,
                    vc - cap,
                    "cylinder less block",
                ),
                (
                    &block,
                    &cyl,
                    BooleanOp::Subtract,
                    vb - cap,
                    "block less cylinder",
                ),
                (&cyl, &block, BooleanOp::Intersect, cap, "common"),
            ];
            for (a, b, op, want, what) in cases {
                let tag = format!("alpha {alpha:e} r {r} seam {seam:e} {what}");
                match run(a, b, op, contacts) {
                    Ok(Err(e)) => bad.push(format!("{tag}: contract {e}")),
                    Ok(Ok(done)) if done.body.faces().next().is_none() => {
                        // Only the thin cap alone may be gone.
                        if !thin || op != BooleanOp::Intersect {
                            bad.push(format!("{tag}: empty"));
                        }
                        crate::x::gone(&done, want, &tag);
                    }
                    Ok(Ok(done)) => {
                        let body = done.body;
                        built += 1;
                        let got = vol(&body);
                        println!("{tag}: built {got} (want {want})");
                        if (got - want).abs() > slack {
                            bad.push(format!("{tag}: {got}, want {want}"));
                        }
                    }
                    Err(e) => {
                        println!("{tag}: refused {e:?}");
                        if matches!(e, BooleanError::Defect(_)) || op == BooleanOp::Union {
                            bad.push(format!("{tag}: {e:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
    assert!(built > 0);
}
