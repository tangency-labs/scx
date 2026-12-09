// Written for solidcorex. Apache-2.0.
//! A block and a prism of the same height whose cubic wall crosses the block's side at a small
//! angle, the shape of PF2074 (2) (`scx_boolean` `contact::band_crossings`): the block
//! 10 x 10 x 1 on the origin, and the prism over the outline closed on its left by the cubic
//! Bézier (10 + e, 15) (10 - c, 15 - 20/3) (10 - c, -5 + 20/3) (10 + e, -5), whose wall dips
//! `d = 3 (e + c) / 4 - e` into the block's side x = 10. With `u = t - 1/2` and `k = e + c` the
//! cubic is `x = 10 - d + 3 k u²`, `y = 5 - 20 u`, so it crosses the side at `u = ±u0`,
//! `u0² = d / 3 k`, at the angle `6 k u0 / 20`. The two top faces (and the two bottom faces)
//! lie on one plane, and the prism's top edge crosses the block's top edge at that angle,
//! twice, the two within the coincidence (1e-5) of each other over a band about
//! `2e-5 / angle` long at each crossing. The lens they bound is `∫ 20 (d - 3 k u²) du` over
//! `[-u0, u0]`, `80 d u0 / 3`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

fn prism(profile: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(profile, vec![], doc.resolution()).expect("region");
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(1.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The block and the cubic-walled prism for the dip `d` and `k = e + c`.
fn operands(d: f64, k: f64) -> (Brep, Brep) {
    let p = Point2::new;
    let block = prism(vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]);
    let e = 0.75 * k - d;
    let c = k - e;
    let wall = prism(vec![
        Segment::Cubic {
            start: p(10.0 + e, 15.0),
            c1: p(10.0 - c, 15.0 - 20.0 / 3.0),
            c2: p(10.0 - c, -5.0 + 20.0 / 3.0),
            end: p(10.0 + e, -5.0),
        },
        Segment::line(p(10.0 + e, -5.0), p(20.0, -10.0)),
        Segment::line(p(20.0, -10.0), p(20.0, 20.0)),
        Segment::line(p(20.0, 20.0), p(10.0 + e, 15.0)),
    ]);
    (block, wall)
}

/// The volumes of `block ∩ wall` and `block \ wall`, both of height 1.
fn closed_forms(d: f64, k: f64) -> [f64; 2] {
    let u0 = (d / (3.0 * k)).sqrt();
    let lens = 80.0 / 3.0 * d * u0;
    [lens, 100.0 - lens]
}

/// Each dip and spread builds `block ∩ wall` and `block \ wall` as Solids at the closed forms
/// to 1e-9 relative, clean under the full check. The crossings are near-tangent (1e-4 to
/// 1e-3 rad). Stage 2 names them (the block's top edge is a line, met by a face-edge test),
/// so these do not reach the band rule, which only W's 160-256 KB records reach so far
/// (coord test gap, PF2074 (2)); they hold the closed forms about it.
#[test]
fn a_cubic_wall_crossing_a_block_s_side_at_a_small_angle_cuts_its_lens() {
    let mut bad = Vec::new();
    for (d, k) in [
        (4.5e-5, 0.0667),
        (3e-5, 0.0667),
        (2e-4, 0.0667),
        (4.5e-5, 0.667),
        (4.5e-5, 0.00667),
    ] {
        let (a, b) = operands(d, k);
        let want = closed_forms(d, k);
        for (op, want) in [BooleanOp::Intersect, BooleanOp::Subtract]
            .into_iter()
            .zip(want)
        {
            match with_cx(|cx| boolean(&a, &b, op, cx)) {
                Ok(r) => {
                    let check = with_cx(|cx| scx_check::check(&r.body, cx, Scope::Full)).unwrap();
                    let v = vol(&r.body);
                    if check.class != Class::Solid
                        || !check.list.is_empty()
                        || (v - want).abs() > 1e-9 * want
                    {
                        bad.push(format!("d {d:e} k {k} {op:?}: {v} vs {want} {check:?}"));
                    }
                }
                Err(e) => bad.push(format!("d {d:e} k {k} {op:?}: {e:?}")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
