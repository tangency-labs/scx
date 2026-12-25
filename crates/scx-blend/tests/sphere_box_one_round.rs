// Written for solidcorex. Apache-2.0.
//! Row `PF7073` (case-lab report, `sphere_box`): a box 10 by 10 standing on a ball of radius
//! 10, every edge rounded 3, turned about the ball's axis. The ball's seam runs down to the
//! junction. It parts only the ball's parameters, so the body is one body at every angle: the
//! round of a side, or of an upright edge's foot, that the seam comes to is one face with one
//! edge on each side. Here the seam leaves across the round its foot is under: a side's own
//! (tan of the angle up to 1/4), or the corner's (past 2/5).
//!
//! The control is the same body with the ball's poles turned level, its seam nowhere near.
//! The volume was derived apart from the kernels: 4675.087043517724.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const TRUTH: f64 = 4_675.087_043_517_724;
/// The ball's radius, half the box's side, and the heights of its bottom and top.
const R: f64 = 10.0;
const A: f64 = 5.0;
const TOP: f64 = 15.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The ball at `(x, 0, 0)`, its poles up or level, united with the box turned by `deg`.
fn body(deg: f64, x: f64, level: bool, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let o = Point3::new(x, 0.0, 0.0);
        let ball = if level {
            Frame::new(o, Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0)).unwrap()
        } else {
            Frame::new(o, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap()
        };
        let ball = sphere(&ball, mm(R), cx).unwrap().body;
        let bottom = (R * R - 2.0 * A * A).sqrt() - 2.0;
        let (s, c) = fmath::sin_cos(deg.to_radians());
        let at = Point3::new(x - A * c + A * s, -A * s - A * c, bottom);
        let at = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let size = [mm(2.0 * A), mm(2.0 * A), mm(TOP - bottom)];
        let stood = block(&at, size, cx).unwrap().body;
        boolean(&ball, &stood, BooleanOp::Union, cx).unwrap().body
    })
}

/// Every edge between two faces: all but the ball's seam and the box's hidden part.
fn edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            matches!(on[..], [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The body rounded 3, held to a clean check and the volume.
fn rounded(deg: f64, x: f64, level: bool, proofs: Proofs) -> Brep {
    let name = format!("{deg} degrees, x {x}, level {level}, {proofs:?}");
    let sharp = body(deg, x, level, proofs);
    let asks = [BlendAsk {
        edges: edges(&sharp),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(&sharp, &asks, &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
    .done
    .body;
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(found.list.is_empty(), "{name}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
    let got = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the corners' rounds are nets within the resolution, 1e-5, of the rolling ball's surface
    // at the most, over their area of about 80
    assert!((got - TRUTH).abs() <= 1e-5, "{name}: {got}");
    out
}

/// The control's faces, and 55 edges and 30 vertices, whatever the angle.
fn one_body(angles: &[f64], x: f64, proofs: Proofs) {
    assert_eq!(rounded(0.0, 0.0, true, proofs).faces().count(), 26);
    for &deg in angles {
        let out = rounded(deg, x, false, proofs);
        let got = [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ];
        assert_eq!(got, [26, 55, 30], "{deg} degrees, x {x}, {proofs:?}");
    }
}

#[test]
fn the_seam_under_a_side_parts_no_round() {
    one_body(&[0.0, 5.0, 14.0], 0.0, Proofs::Sample);
}

#[test]
fn the_seam_under_a_corner_parts_no_round() {
    one_body(&[21.9, 25.0, 45.0, 60.0, 300.0], 0.0, Proofs::Sample);
}

#[test]
fn the_same_body_far_out() {
    one_body(&[10.0, 45.0], 2000.0, Proofs::Sample);
}

#[test]
fn the_same_body_proved() {
    one_body(&[0.0, 25.0, 45.0], 0.0, Proofs::Prove);
}
