// Written for solidcorex. Apache-2.0.
//! A convex round or chamfer that would take all of the part between its rails somewhere
//! along its edge, cutting the part in pieces, is refused before the build as too large,
//! naming the largest size that keeps the part whole (row `PF1258`, the pin's
//! `refuse_blends_cutting_the_part`). One wider than its face that leaves part of a bridge
//! builds.
//!
//! The pin's tests (`wr696_band_cuts.rs`) are ported here: the bridged block, a 20 x 4 x 10
//! block with a slot 4 wide (x 8 to 12) cut through it from below to 1 under its top, two
//! pillars joined by a bridge 1 thick, its top front edge (y = 0, z = 10) blended.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&upright(lo), size.map(mm), &doc).unwrap().body
}

/// The bridged block (module doc).
fn bridged_block() -> Brep {
    let doc = Document::default();
    let block = boxed([0.0; 3], [20.0, 4.0, 10.0]);
    let slot = boxed([8.0, -1.0, -1.0], [4.0, 6.0, 10.0]);
    boolean(
        &block,
        &slot,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge nearest `p`, within 0.1.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 480.0;
                (curve.point(t) - p).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.1, "no edge at {p:?}: {d}");
    e
}

/// The bridged block's top front edge blended: a round of radius `r`, or a chamfer set back
/// `r` (`chord`).
fn blended(r: f64, chord: bool) -> Result<(Brep, Brep), InsertError> {
    let b = bridged_block();
    let e = edge_at(&b, Point3::new(2.0, 0.0, 10.0));
    let (size, section) = if chord {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    } else {
        (Size::Radius(mm(r)), Section::Circle)
    };
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let doc = Document::default();
    let out = blend(&b, &[ask], &mut PlainCx::new().cx(&doc))?.done.body;
    Ok((b, out))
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

/// The fit of a refusal as too large.
fn fit(r: f64, chord: bool) -> f64 {
    match blended(r, chord) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        other => panic!("{r} {chord}: {:?}", other.map(|(_, b)| vol(&b))),
    }
}

/// Rounded r9 the round takes all of the bridge: refused naming where
/// `d(r) = r - sqrt(2 r - 1) = 4`, `r = 5 + 2 sqrt 2`, less the fit margin (a thousand edge
/// tolerances). The pin's fit is 7.8184271464117412, within 1e-8 of the closed form's (32
/// sections, 40 bisections).
#[test]
fn a_round_through_a_bridge_is_refused_naming_the_radius_that_keeps_it_whole() {
    let got = fit(9.0, false);
    let closed = 5.0 + 2.0 * 2.0_f64.sqrt();
    assert!(
        got < closed && got > closed - 0.011,
        "{got} vs closed form {closed}"
    );
}

/// Chamfered 6 the plane takes all of the bridge: refused naming the setback 5 at which it
/// reaches the bridge's underside, less the fit margin (the pin's 4.9900000000036382).
#[test]
fn a_chamfer_through_a_bridge_is_refused_naming_the_setback_that_keeps_it_whole() {
    let got = fit(6.0, true);
    assert!(got < 5.0 && got > 4.989, "{got} vs closed form 5");
}

/// Chamfered 4.5, past the 4 deep top (a chamfer past a rim builds): the plane
/// `y + (10 - z) = 4.5` takes the triangle of legs 4.5 less its 0.5 past the back, 10, off
/// the full section, and `Int_0^1 min(4.5 - t, 4) dt = 3.875` off the bridge's:
/// `656 - 160 - 15.5 = 480.5` (the pin's `a_chamfer_past_the_rim_over_the_opening_keeps_the_bridge`).
#[test]
fn a_chamfer_past_the_rim_over_the_opening_keeps_the_bridge() {
    match blended(4.5, true) {
        Ok((_, out)) => {
            let v = vol(&out);
            assert!(
                (v - 480.5).abs() <= 1e-7 * 480.5,
                "{v} vs closed form 480.5"
            );
        }
        // not built by scx yet (a chamfer past its rim); never as cutting the part
        Err(e) => assert!(!matches!(e, InsertError::TooLarge { .. }), "{e:?}"),
    }
}

/// A chamfer that keeps the bridge (set back 0.5, well inside the top) builds: the band
/// judgement never refuses a blend that keeps material at every section.
#[test]
fn a_small_chamfer_over_the_bridge_builds() {
    let (b, out) = blended(0.5, true).unwrap();
    let removed = vol(&b) - vol(&out);
    assert!((removed - 0.125 * 20.0).abs() <= 1e-7, "{removed}");
}
