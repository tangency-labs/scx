// Written for solidcorex. Apache-2.0.
//! A blend carries the body's removed features (`Brep::removed`, PF2821): the rounds and
//! chamfers are built into the body's own draft, or Boolean'd onto it with the body as `a`,
//! so the result answers for the record the body carries, once, whatever route it took.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Removal, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const NOTED: Removed = Removed {
    how: Removal::Closed,
    area: 9.0,
    bound: 9e-5,
    owed: None,
};

/// The block [0, 3]^3 carrying [`NOTED`].
fn noted_block() -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = block(&f, [3.0; 3].map(mm), &doc()).unwrap().body;
    let mut d = b.edit();
    d.note_removed(NOTED);
    d.finish(&doc()).unwrap().0
}

fn blended(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    blend(body, &asks, &mut cx).unwrap().done.body
}

#[test]
fn rounds_and_chamfers_carry_the_body_s_records() {
    let b = noted_block();
    let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let one = vec![all[0]];
    let round = blended(&b, all, Size::Radius(mm(0.5)), Section::Circle);
    assert_eq!(round.removed(), [NOTED], "all edges rounded");
    let chamfer = blended(
        &b,
        one,
        Size::Chamfer(Chamfer::Equal(mm(0.5))),
        Section::Chord,
    );
    assert_eq!(chamfer.removed(), [NOTED], "one edge chamfered");
}
