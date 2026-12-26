// Written for solidcorex. Apache-2.0.
//! PF4788: a wall that crosses a face where the face ends and the next one goes on. The block's top is
//! whole, or two faces that join on the line the tool's wall crosses it along: each half then keeps to one
//! side of the wall, and the cut must be there all the same. Every face is a NURBS net.

#![allow(missing_docs, clippy::unwrap_used)]

use scx_boolean::{BooleanOp, Cut, boolean, imprint_curves};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The cylinder's radius.
const R: f64 = 32.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

/// The block over `[-1, 1] x [0, 1] x [-1, 0]`, its top cut in two faces along `x = 0` or whole.
fn stock(split: bool) -> Brep {
    let doc = Document::default();
    let at = frame([-1.0, 0.0, -1.0], Vec3::Z, Vec3::X);
    let made = block(&at, [mm(2.0), mm(1.0), mm(1.0)], &doc).unwrap();
    if !split {
        return made.body;
    }
    let line = Line::new(Point3::ORIGIN, Vec3::Y).unwrap();
    let cut = Cut::whole(Curve::Line(line));
    let body = imprint_curves(
        &made.body,
        made.faces.top,
        &[cut],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .done
    .body;
    assert_eq!(body.faces().count(), 7);
    body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `op` of the nets of `a` and `b`, whose volume is `want`, if anything.
fn fault(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, want: f64) -> Option<String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = match boolean(a, b, op, &mut cx) {
        Ok(done) => done.body,
        Err(e) => return Some(e.to_string()),
    };
    let got = volume(&body);
    if (got - want).abs() > 1e-9 {
        return Some(format!("volume {got}, want {want}"));
    }
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    (!report.is_clean() || !report.undecided.is_empty())
        .then(|| format!("{report:?}").chars().take(400).collect())
}

#[test]
fn a_wall_through_the_joint_of_two_faces_cuts_as_through_one_face() {
    let doc = Document::default();
    let net = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let slab = frame([0.0, 0.25, -0.5], Vec3::Z, Vec3::X);
    let slab = block(&slab, [mm(2.0), mm(0.5), mm(1.0)], &doc)
        .unwrap()
        .body;
    // A bar along `y` that touches the plane `x = 0` where the block's top is; its seam, and with it
    // its net's joints, an eighth of a turn from there.
    let slant = Vec3::new(1.0, 0.0, 1.0);
    let bar = frame([R, 0.25, 0.0], Vec3::Y, slant);
    let bar = cylinder(&bar, mm(R), mm(0.5), &doc).unwrap().body;
    // The bar's part of the block, by half a unit of `y`: `1 - x(z)` over `-1 <= z <= 0`,
    // where `x = R - sqrt(R^2 - z^2)`.
    let under = 0.5 * ((R * R - 1.0).sqrt() + R * R * fmath::asin(1.0 / R));
    let in_bar = 0.5 * (1.0 - R + under);
    let in_slab = 0.25;
    let mut wrong = Vec::new();
    for (name, tool, common) in [("slab", &slab, in_slab), ("bar", &bar, in_bar)] {
        let (tool, own) = (net(tool), volume(tool));
        for split in [false, true] {
            let stock = net(&stock(split));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (what, a, b, op, want) in [
                    (
                        "stock less tool",
                        &stock,
                        &tool,
                        BooleanOp::Subtract,
                        2.0 - common,
                    ),
                    (
                        "tool less stock",
                        &tool,
                        &stock,
                        BooleanOp::Subtract,
                        own - common,
                    ),
                    ("both", &stock, &tool, BooleanOp::Union, 2.0 + own - common),
                ] {
                    if let Some(e) = fault(a, b, op, proofs, want) {
                        wrong.push(format!("{name}, split {split}, {proofs:?}, {what}: {e}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
