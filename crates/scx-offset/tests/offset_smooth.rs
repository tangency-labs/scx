// Written for solidcorex. Apache-2.0.
//! A smooth body of closed-form faces offset whole (row `PT16`, research 88 "PT16 as built"):
//! a rounded box, every edge between faces with one tangent plane, keeps its topology, its
//! rounds and corner balls on radii moved by the distance. Its volume is the box's Steiner
//! formula, `abc + 2r(ab + bc + ca) + pi r^2 (a + b + c) + 4/3 pi r^3` for the core `a x b x c`
//! grown by `r`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_offset::{Join, offset_faces, shell};
use scx_surface::blend::Section;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}
fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}
fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
/// The core 24 x 14 x 4 grown by `r`.
fn grown(r: f64) -> f64 {
    let (a, b, c) = (24.0, 14.0, 4.0);
    a * b * c
        + 2.0 * r * (a * b + b * c + a * c)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r
}
/// A 30 x 20 x 10 block with every edge rounded at 3: the core grown by 3.
fn rounded_box() -> Brep {
    let b = scx_make::block(
        &Frame::WORLD,
        [30.0, 20.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ask = BlendAsk {
        edges: b.edges().map(Edge::id).collect(),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}
fn whole(b: &Brep, d: f64) -> Vec<(FaceId, Length)> {
    b.faces().map(|f| (f.id(), mm(d))).collect()
}

#[test]
fn a_rounded_box_offset_whole_keeps_its_topology() {
    let b = rounded_box();
    assert!((vol(&b) - grown(3.0)).abs() <= 1e-6 * grown(3.0));
    for (d, r) in [(-2.0, 1.0), (2.0, 5.0)] {
        for join in [Join::Extend, Join::Round] {
            let made = with_cx(|cx| offset_faces(&b, &whole(&b, d), join, cx))
                .unwrap_or_else(|e| panic!("{d} {join:?}: {e:?}"))
                .body;
            assert_eq!(made.faces().len(), b.faces().len());
            assert_eq!(made.edges().len(), b.edges().len());
            let (got, want) = (vol(&made), grown(r));
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{d} {join:?}: {got} != {want}"
            );
        }
    }
}

#[test]
fn a_rounded_box_shelled_closed_leaves_the_wall() {
    let b = rounded_box();
    let made = with_cx(|cx| shell(&b, &[], mm(-2.0), Join::Extend, cx))
        .unwrap()
        .body;
    let (got, want) = (vol(&made), grown(3.0) - grown(1.0));
    assert!((got - want).abs() <= 1e-6 * want, "{got} != {want}");
}

#[test]
fn a_rounded_box_offset_past_its_rounds_drops_them() {
    // Moved in by 3 or more, the rounds' radii reach zero: no carry. The rounds and balls drop
    // and the offset is the sharp block's, 23 x 13 x 3, as the pin's executive mates the
    // planes across them (PF1090, `scx_offset` `drop`; this was a refusal before).
    let b = rounded_box();
    let made = with_cx(|cx| offset_faces(&b, &whole(&b, -3.5), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let (got, want) = (vol(&made), 23.0 * 13.0 * 3.0);
    assert!((got - want).abs() <= 1e-9 * want, "{got} != {want}");
    assert_eq!(made.faces().len(), 6);
}
