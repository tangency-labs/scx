// Written for solidcorex. Apache-2.0.
//! A side drafted in until the top beside it is twice the radius of the rounded upright across
//! from it (row `PF10826`, issue #1309): the rounds on the drafted side are made again, and one's
//! rail then ends on the circle of the other round's top arc, past the arc's own end. The body
//! was 1.0017 mm3 too large with a clean check (row `PF11635`).
//!
//! The volumes integrate the body's sections at each height without a kernel, as
//! `leaning_round_past_upright` in `scx-blend` does.
#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Plane, Surface, blend::Section};

/// The block 20 x 20 x 10, its uprights at (0, 20), (20, 20) and (20, 0) rounded 5, its side at
/// x = 20 then drafted in by `deg` about its foot: sound, and its volume.
fn drafted(deg: f64, proofs: Proofs) -> f64 {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let block = scx_make::block(&Frame::WORLD, [mm(20.0), mm(20.0), mm(10.0)], &mut cx);
    let block = block.unwrap().body;
    let upright = |x: f64, y: f64| -> EdgeId {
        let middle = Point3::new(x, y, 5.0);
        let on = |e: &scx_brep::Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - middle).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        };
        block.edges().find(on).unwrap().id()
    };
    let ask = BlendAsk {
        edges: vec![upright(0.0, 20.0), upright(20.0, 20.0), upright(20.0, 0.0)],
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let rounded = scx_blend::blend(&block, &[ask], &mut cx).unwrap().done.body;
    let side = rounded
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if {
                p.frame().z().as_vec().x.abs() > 0.99 && p.frame().origin().x > 19.0
            })
        })
        .unwrap()
        .id();
    let foot = Frame::WORLD;
    let done = scx_offset::draft_faces(
        &rounded,
        &[side],
        &Plane::new(foot),
        foot.z(),
        scx_local::DraftAngle::FromPull(deg.to_radians()),
        &mut cx,
    );
    let body = done.unwrap().body;
    let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{deg} {proofs:?}: {report:?}"
    );
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(
        &body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value
}

#[test]
fn a_side_leaned_in_by_twice_the_round_across_from_it() {
    for (deg, truth) in [
        (44.999, 2_794.667_042_109_79),
        (45.0, 2_794.629_510_370_912),
        (45.001, 2_794.591_977_289_781_4),
        (30.0, 3_245.098_843_528_665),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = drafted(deg, proofs);
            assert!(
                (got - truth).abs() < 1e-9 * truth,
                "{deg} {proofs:?}: {got}"
            );
        }
    }
}
