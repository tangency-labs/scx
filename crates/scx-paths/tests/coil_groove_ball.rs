// Written for solidcorex. Apache-2.0.
//! Row `PF9477`: a coil's groove cut from a ball, both its rims chamfered by one distance. The
//! groove is a triangle of side 3 wound at pitch 8, its outer side upright at the ball's radius 10
//! and its corner toward the axis, so its two flanks meet in a crease along the bottom, and where
//! that leaves the ball the rims meet in a tip. The rim of a flank ends there on the flank's own side,
//! the crease, and a chamfer runs on past it to the other's. The flank was carried on only the
//! way the rim mostly goes, along the coil, so the run stopped at the tip and every size was
//! refused, by a contact nobody had looked for.
//!
//! The truth is an integral made without the kernel. Each rim takes, along its length, the
//! part of its square section between the ball, the flank and the chord of the two feet `d` along
//! each, less what the rim's own curvature takes from it. At a tip the two chamfers end in
//! each other's plane: the ball and the flanks taken flat there, that is -0.346099 d^3 each, right
//! to d^4.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_make::sphere;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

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

/// The ball of radius 10 less the coil's groove.
fn grooved() -> Brep {
    let doc = Document::default();
    let deep = 1.5 * 3.0_f64.sqrt();
    let c = [(10.0, -17.5), (10.0, -14.5), (10.0 - deep, -16.0)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..3)
        .map(|i| Segment::line(c[i], c[(i + 1) % 3]))
        .collect();
    let triangle = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let helix = Helix {
        pitch: 8.0,
        turns: 4.0,
        law: &[],
    };
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let coil = sweep_helix(&triangle, &plane, Point3::ORIGIN, Vec3::Z, &helix, cx).unwrap();
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, Length::from_mm(10.0), cx).unwrap();
    boolean(&ball.body, &coil.body, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The rims' edges, those between the ball and a flank, one flank's after the other's.
fn rims(b: &Brep) -> Vec<EdgeId> {
    let ball = |f: FaceId| matches!(b.face(f).unwrap().surface(), Surface::Sphere(_));
    let mut by: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in b.edges() {
        let f: Vec<FaceId> = e.fins().map(|x| x.face).collect();
        // an edge at a pole of the ball has one use
        if let [f, g] = f[..]
            && ball(f) != ball(g)
        {
            by.entry(if ball(f) { g } else { f })
                .or_default()
                .push(e.id());
        }
    }
    assert_eq!(by.values().map(Vec::len).collect::<Vec<_>>(), [3, 3]);
    by.into_values().flatten().collect()
}

/// Both rims chamfered by `d` take `want` of the body, within `by`, and leave a solid the Full
/// check finds nothing on.
fn takes(d: f64, proofs: Proofs, want: f64, by: f64) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = grooved();
    let ask = [BlendAsk {
        edges: rims(&body),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    let out = blend_with(&body, &ask, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("d {d}: {e}"))
        .done
        .body;
    let took = vol(&body) - vol(&out);
    assert!((took - want).abs() <= by, "d {d}: {took} against {want}");
    assert_eq!(out.faces().count(), 5);
    let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "d {d}: {:?}", found.list);
    assert_eq!(found.class, Class::Solid);
}

/// What the integral leaves out is of order `d^4`, 0.34 d^4 as measured at 0.3 and at 0.1; the net a
/// chamfer is fitted by, along 197 mm of rim, stays under 1e-7 at the small sizes.
fn left_out(d: f64) -> f64 {
    0.5 * d * d * d * d + 1e-7
}

#[test]
fn both_rims_of_a_coil_groove_chamfered_by_0_3() {
    takes(0.3, Proofs::Sample, 7.504_246, left_out(0.3));
}

#[test]
fn both_rims_of_a_coil_groove_chamfered_by_0_1() {
    takes(0.1, Proofs::Sample, 0.834_496_178, left_out(0.1));
}

#[test]
fn both_rims_of_a_coil_groove_chamfered_by_a_hundredth() {
    takes(0.01, Proofs::Sample, 0.008_347_232, left_out(0.01));
}

#[test]
fn both_rims_of_a_coil_groove_chamfered_by_a_thousandth() {
    takes(0.001, Proofs::Sample, 8.347_431e-5, left_out(0.001));
}
