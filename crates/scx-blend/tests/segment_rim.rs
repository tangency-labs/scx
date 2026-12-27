// Written for solidcorex. Apache-2.0.
//! A cylinder protruding from a block leaves a circular segment at its lower end.
//! Rounding both the chord and the arc leaves two corner patches collapsed at
//! the ends of the torus. The supports meet past the trim at those poles.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Document, Edge};
use scx_check::{Class, Scope};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn segment(radius: f64) -> (scx_check::Findings, u64) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let block = scx_make::block(&at(-10., -12., -9.), [mm(20.), mm(24.), mm(18.)], cx)
        .unwrap()
        .body;
    let boss = scx_make::cylinder(&at(-11., 3., -1.5), mm(7.), mm(13.), cx)
        .unwrap()
        .body;
    let stock = boolean(&block, &boss, BooleanOp::Union, cx).unwrap().body;
    let on_end = |p: Point3| (p.z + 1.5).abs() < 1e-9;
    let edges: Vec<_> = stock
        .edges()
        .filter(|e| on_end(e.start().point()) && on_end(e.end().point()))
        .map(Edge::id)
        .collect();
    assert_eq!(edges.len(), 2);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(radius)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let body = blend_with(&stock, &[ask], &options, cx).unwrap().done.body;
    assert_eq!(body.faces().len(), 13);
    let mut check = PlainCx::new();
    let report = scx_check::check(&body, &mut check.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid);
    (report, check.charged())
}

#[test]
fn the_chord_and_arc_of_a_segment_round_together() {
    // At 0.30 the proof needs almost the full cell cap on both ends.
    for radius in [0.15, 0.30] {
        let (report, _) = segment(radius);
        assert!(report.is_clean(), "{radius}: {report:?}");
    }
}

#[test]
fn a_long_run_goes_to_the_intersector_before_the_cells_run_out() {
    let (report, work) = segment(0.4);
    // The intersector may leave either end open. Do not require that it
    // stays undecided if it learns to resolve these pairs.
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.len() <= 2, "{report:?}");
    // About 313k units instead of 498k for the full check alone.
    assert!(work < 400_000, "{work}");
}
