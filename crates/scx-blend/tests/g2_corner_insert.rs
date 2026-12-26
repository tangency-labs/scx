// Written for solidcorex. Apache-2.0.
//! Row `PT12`: a setback corner of G2 rounds goes through the insert. Three G2 rounds of
//! radius 1 meet at the block corner `(10, 10, 10)`; the corner's fill is the G2 fill (since
//! `PF911` the pin's order-2 least-energy fill, `fill_hole_with`, `order2_corner.rs`), where
//! the insert took the G1 fill and refused (`ViaSetback { Ball, Section }`). Truth is closed form: equal rounds on
//! square planes have the least setback `r` and the default `max(1.5 r, r + r / 4)`, so
//! each round's rail ends at the corner are `1.5` along its edge and `1` off each face.
//! The body is a sound solid, has one fill, and repeats bit for bit.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [Length::from_mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

fn asks(body: &Brep) -> Vec<BlendAsk> {
    [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)]
        .map(|q| BlendAsk {
            edges: vec![edge_at(body, q)],
            size: Size::Radius(Length::from_mm(1.0)),
            section: G2,
        })
        .to_vec()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Blended {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx).unwrap()
}

#[test]
fn a_g2_corner_is_filled_with_its_rail_ends_at_the_closed_form_setbacks() {
    let body = block();
    let asks = asks(&body);
    let got = run(&body, &asks);
    let b = &got.done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.fills().len(), 1);
    assert!(!got.fills()[0].faces().is_empty());
    // each round's rail ends: 1.5 back along its edge, 1 off each of its faces
    let ends = [
        p(8.5, 9.0, 10.0),
        p(8.5, 10.0, 9.0),
        p(9.0, 8.5, 10.0),
        p(10.0, 8.5, 9.0),
        p(9.0, 10.0, 8.5),
        p(10.0, 9.0, 8.5),
    ];
    for q in ends {
        let near = b
            .vertices()
            .map(|v| (v.point() - q).length())
            .fold(f64::INFINITY, f64::min);
        assert!(near <= 1e-9, "no vertex at {q:?} ({near})");
    }
    let again = run(&body, &asks);
    assert_eq!(
        scx_record::encode(b).unwrap(),
        scx_record::encode(&again.done.body).unwrap()
    );
}
