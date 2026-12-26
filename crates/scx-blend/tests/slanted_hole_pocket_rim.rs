// Written for solidcorex. Apache-2.0.
//! Row `PF8844`: the open rim of a slanted hole that a pocket cuts into, chamfered.
//!
//! A plate 40 by 40 by 10 (top at z 0) has a hole of radius 5 whose axis leans 30 degrees in +x
//! and meets the top at the origin, so its rim is an ellipse. A pocket 3 deep, its walls the planes
//! x = -3.7 and y = -0.6, takes the rim's part inside them away: what is left is one open edge, a
//! little over half the ellipse, chamfered by equal distances.
//!
//! The chamfer runs on past both ends to the pocket's walls. On some seams of the hole its net then
//! holds more than one whole turn of the ellipse, and one end was cut on the wrong turn: the face's
//! loop ran the wrong way round, and the body was refused (`blend_finish`).
//!
//! Truth: at each station of the ellipse the chamfer stands `d` along the top and `d` along the
//! hole's wall (its arc length there), in the plane square to the ellipse (`docs/04`, D59). The
//! volume between chord, top and wall is integrated over the stations by a parallel curve's area
//! element, over the whole ellipse less what lies in the pocket. The plate itself is `16000`, less
//! the hole's `250 pi / cos 30`, less the pocket's box, plus the hole's part in that box. The sums
//! agree to 1e-6 at twice the steps.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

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

/// The plate with its hole, the hole's seam `seam` round from +y, and its pocket.
fn body(seam: f64, cx: &mut Cx<'_>) -> Brep {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let at = |a: f64, b: f64, c: f64| Frame::new(Point3::new(a, b, c), Vec3::Z, x).unwrap();
    let plate = block(&at(-20.0, -20.0, -10.0), [mm(40.0), mm(40.0), mm(10.0)], cx)
        .unwrap()
        .body;
    let axis = Vec3::new(0.5, 0.0, 0.75_f64.sqrt());
    let base = Point3::new(-7.5, 0.0, -15.0 * 0.75_f64.sqrt());
    let across = Vec3::new(0.75_f64.sqrt(), 0.0, -0.5);
    let from = Vec3::Y * fmath::cos(seam) + across * fmath::sin(seam);
    let tool = cylinder(
        &Frame::new(base, axis, from).unwrap(),
        mm(5.0),
        mm(30.0),
        cx,
    )
    .unwrap()
    .body;
    let holed = boolean(&plate, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let sunk = block(&at(-3.7, -0.6, -3.0), [mm(23.7), mm(20.6), mm(3.0)], cx)
        .unwrap()
        .body;
    boolean(&holed, &sunk, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The hole's edges on the top plane.
fn rim(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.2, 0.5, 0.8].iter().all(|s| {
                let p = curve.point(interval.min() + s * (interval.max() - interval.min()));
                p.z.abs() < 1e-6 && (p.x * p.x * 0.75 + p.y * p.y - 25.0).abs() < 1e-4
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

const PLATE: f64 = 13_752.477_025;
/// The chamfer's distance and the body's volume with it.
const TRUTHS: [(f64, f64); 4] = [
    (0.1, 13_752.379_148),
    (0.5, 13_749.950_695),
    (1.0, 13_741.980_712),
    (1.5, 13_727.995_117),
];

fn blended(b: &Brep, size: Size, section: Section, what: &str, cx: &mut Cx<'_>) -> Brep {
    let edges = rim(b);
    assert!(!edges.is_empty(), "{what}");
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let out = blend_with(b, &[ask], &BlendOptions::default(), cx)
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .done
        .body;
    let found = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    out
}

fn chamfered(seam: f64, nets: bool, proofs: Proofs) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut b = body(seam.to_radians(), &mut cx);
    assert!((vol(&b) - PLATE).abs() < 1e-5, "{}", vol(&b));
    if nets {
        b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    }
    for (d, want) in TRUTHS {
        let what = format!("seam {seam} nets {nets} {proofs:?} chamfer {d}");
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let got = vol(&blended(&b, size, Section::Chord, &what, &mut cx));
        // the chamfer's net is traced to the fitting accuracy: over its width and its length,
        // under 30, that is the most the volume may be off by
        let near = doc.resolution().approx().mm() * d * core::f64::consts::SQRT_2 * 30.0 + 1e-6;
        assert!(
            (got - want).abs() <= near,
            "{what}: {got}, want {want} to {near:.1e}"
        );
    }
}

#[test]
fn a_slanted_rim_ending_at_a_pocket_is_chamfered_wherever_the_holes_seam_is() {
    for seam in [0.0, 90.0, 270.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            chamfered(seam, false, proofs);
        }
    }
}

#[test]
fn a_slanted_rim_ending_at_a_pocket_is_chamfered_on_nets() {
    for seam in [0.0, 90.0] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            chamfered(seam, true, proofs);
        }
    }
}

/// A round of the same rim takes the same material wherever the hole's seam is.
#[test]
fn a_slanted_rim_ending_at_a_pocket_is_rounded_alike_wherever_the_holes_seam_is() {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut first = None;
    for seam in [270.0_f64, 0.0, 90.0] {
        let what = format!("seam {seam} round 1");
        let b = body(seam.to_radians(), &mut cx);
        let size = Size::Radius(mm(1.0));
        let got = vol(&blended(&b, size, Section::Circle, &what, &mut cx));
        let want = *first.get_or_insert(got);
        assert!((got - want).abs() < 2e-4, "{what}: {got}, want {want}");
        assert!(got < PLATE, "{what}: {got}");
    }
}
