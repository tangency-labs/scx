// Written for solidcorex. Apache-2.0.
//! The pin's `an_equal_area_g2_rounds_enclosure_holds_the_closed_form_volume_whatever_its_net`
//! (#35296, folded into `PF4099`; repin-c22), its geometry half: the block 40 x 30 x 20 with
//! its edge through (20, 30, 20) rounded r 3 at curvature continuity (G2) and the default
//! equal-area fullness. An equal-area section takes off the circular round's area,
//! (1 - pi / 4) r^2, along the 40 mm edge, so the body is 24000 - 40 (1 - pi / 4) 9 exactly.
//! The pin's other half reads the volume on the round's definition rather than its net, which
//! scx does not do yet (`PF4099`): scx reads the net.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

#[test]
fn an_equal_area_g2_round_takes_off_the_circular_round_s_area() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&frame, [40.0, 30.0, 20.0].map(Length::from_mm), &doc)
        .unwrap()
        .body;
    let ask = BlendAsk {
        edges: vec![edge_at(&block, Point3::new(20.0, 30.0, 20.0))],
        size: Size::Radius(Length::from_mm(3.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend(&block, &[ask], &mut cx).unwrap().done.body;
    assert_eq!(
        (
            got.faces().count(),
            got.edges().count(),
            got.vertices().count()
        ),
        (7, 15, 10)
    );
    let class = scx_check::check(&got, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    let v = volume(
        &got,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = 24000.0 - 40.0 * (1.0 - PI / 4.0) * 9.0;
    assert!(
        (v.value - want).abs() <= 1e-9 * want + v.error,
        "{} (error {}) against {want}",
        v.value,
        v.error
    );
}
