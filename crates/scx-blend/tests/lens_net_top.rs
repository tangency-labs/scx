// Written for solidcorex. Apache-2.0.
//! The lens two posts share, its top held as a net, both top edges rounded (row `PF10408`): the two
//! rounds part from each wall edge along one tangent, and their check is decided.
#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::Surface;
use scx_surface::blend::Section;

const POST: f64 = 10.0;
const HALF: f64 = 9.0;
const HIGH: f64 = 5.0;
const ROUND: f64 = 0.5;

/// The lens of two circles of radius `r`, their centres `2 HALF` apart.
fn lens(r: f64) -> f64 {
    2.0 * (r * r * acos(HALF / r) - HALF * sqrt(r * r - HALF * HALF))
}

/// The lens's volume, its walls' arcs drawn in as the round of a ball rises: Simpson's rule over the
/// angle of the round's section.
fn rounded() -> f64 {
    let steps = 2000_u32;
    let width = std::f64::consts::FRAC_PI_2 / f64::from(steps);
    let at = |i: u32| {
        let cos = cos(f64::from(i) * width);
        lens(POST - ROUND * (1.0 - cos)) * ROUND * cos
    };
    let inner: f64 = (1..steps)
        .map(|i| at(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    lens(POST) * (HIGH - ROUND) + (at(0) + inner + at(steps)) * width / 3.0
}

#[test]
fn the_rounds_of_a_lens_with_a_net_top_are_decided() {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let set = Settings::new().with_proofs(Proofs::Prove);
    let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let mut post = |x: f64| {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        scx_make::cylinder(&at, mm(POST), mm(HIGH), cx)
            .unwrap()
            .body
    };
    let (a, b) = (post(0.0), post(2.0 * HALF));
    let part = boolean(&a, &b, BooleanOp::Intersect, cx).unwrap().body;
    let top = part
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - HIGH).abs() < 1e-9))
        .unwrap()
        .id();
    let face = part.face(top).unwrap();
    let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let mut draft = part.edit();
    draft.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let part = draft.finish(&doc).unwrap().0;
    let ask = BlendAsk {
        edges: part
            .face(top)
            .unwrap()
            .uses()
            .map(|u| u.edge().id())
            .collect(),
        size: Size::Radius(mm(ROUND)),
        section: Section::Circle,
    };
    let body = blend(&part, &[ask], cx).unwrap().done.body;
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let volume = scx_mass::volume(
        &body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    assert!((volume - rounded()).abs() < 1e-6, "{volume} {}", rounded());
    let check = scx_check::check(&body, cx, scx_check::Scope::Full).unwrap();
    assert!(check.is_clean(), "{:?} {:?}", check.list, check.undecided);
}
