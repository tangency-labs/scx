// Written for solidcorex. Apache-2.0.
//! A thin ring cut by a leaning block, meshed at a fine angle and a coarse chord,
//! its tube on both sides of the radius under which the angle's floor widens the turn.

#![allow(clippy::unwrap_used, clippy::panic, missing_docs)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin_cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_tess::{DISPLAY_ANGLE_FLOOR, MeshTolerance, display_plan};
use scx_testkit::bodies::made::{block, torus};

/// The ring's radius.
const RING: f64 = 2.4;
/// The tool's half width.
const TOOL: f64 = 1.6;
/// The plan's chord and angle.
const CHORD: f64 = 0.03;
const ANGLE: f64 = 0.045;

/// The ring of tube radius `tube`, cut 0.9 off its x axis by a block whose side leans `lean`
/// radians out of the ring's plane.
fn cut_ring(tube: f64, lean: f64) -> Brep {
    let (mm, doc) = (Length::from_mm, Document::default());
    let flat = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&flat, mm(RING), mm(tube), &doc).unwrap().body;
    let (x, y) = (sqrt(RING * RING - 0.81), 0.9);
    let along = Vec3::new(-y / RING, x / RING, 0.0);
    let (s, c) = sin_cos(lean);
    let (side, up) = (along * c + Vec3::Z * s, Vec3::Z * c - along * s);
    let across = side.cross(up);
    let corner = Point3::new(x, y, 0.0) - (up + across + side) * TOOL;
    let at = Frame::new(corner, across, side).unwrap();
    let tool = block(&at, [mm(TOOL), mm(2.0 * TOOL), mm(2.0 * TOOL)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&ring, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// Tubes thinner than the chord, just under the radius where the angle's turn sags the floor, and
/// just over it, cut by a leaning block, mesh under every mode.
#[test]
fn a_thin_ring_cut_on_a_slant_meshes_on_both_sides_of_the_floors_radius() {
    let cutoff = DISPLAY_ANGLE_FLOOR * CHORD / (1.0 - cos(0.5 * ANGLE));
    let mut failed = Vec::new();
    for share in [0.15, 0.35, 0.7, 0.99, 1.01, 2.0] {
        for lean in [0.35, 0.6, 1.3] {
            let body = cut_ring(share * cutoff, lean);
            let ask = MeshTolerance {
                chord: CHORD,
                angle: Some(ANGLE),
            };
            let spec = ask.spec(body.span(), body.resolution()).unwrap();
            for proofs in [Proofs::Defer, Proofs::Sample, Proofs::Prove] {
                let mut budget = Budget::new(1 << 24);
                let plan = display_plan(&body, &spec, proofs, &mut budget, &Stop::new());
                match plan {
                    Ok((plan, _)) if plan.unmeshed.is_empty() => {}
                    Ok((plan, _)) => {
                        failed.push(format!("{share} {lean} {proofs:?}: {:?}", plan.unmeshed));
                    }
                    Err(e) => failed.push(format!("{share} {lean} {proofs:?}: {e}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
