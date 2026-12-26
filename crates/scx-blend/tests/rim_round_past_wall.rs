// Written for solidcorex. Apache-2.0.
//! A rim rounded wider than the short face beside it, whose far side is the foot it stands on, with
//! the round rolled past that foot ([`EdgeOverflow::RollPast`], row `PF8766`): a low boss's top rim,
//! a shallow counterbore's rim, half a boss. What lies past the foot is the part's own floor: the
//! round's arc ends on it and never cuts into it.
//!
//! In the section, `u` out from the wall along the kept face, the round of radius `r` is
//! `r - sqrt(r^2 - (r - u)^2)` deep, or `h`, the short face's height, where that is less. Turned about
//! the axis at radius `R -+ u`, integrated in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{arc, block, cut, cylinder, edge_at, extrude_xy, line, mm, union, vol, with_cx};

/// The integrals over `u` from 0 to `r` of the depth and of the depth times `u`.
fn section(h: f64, r: f64) -> [f64; 2] {
    // `v = r - u`, from the arc's top (0) to where it meets the floor
    let v = (r * r - (r - h) * (r - h)).sqrt();
    let c = r - v;
    let under = 0.5 * (v * (r * r - v * v).sqrt() + r * r * fmath::asin(v / r));
    let area = r * v - under;
    let first = r * v * v / 2.0 - (r * r * r - fmath::powi(r - h, 3)) / 3.0;
    [h * c + area, h * c * c / 2.0 + r * area - first]
}

fn rounded(b: &Brep, e: EdgeId, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let options = BlendOptions {
        edge_overflow: EdgeOverflow::RollPast,
        ..BlendOptions::default()
    };
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &options, &mut cx).map(|d| d.done.body)
}

fn sound(case: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The user's part: a plate 40 x 40 x 10 with a boss 8 in radius and 0.5 high.
fn boss_on_plate() -> (Brep, EdgeId) {
    let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
    let b = union(&plate, &cylinder([0.0, 0.0, 10.0], UP, 8.0, 0.5));
    let e = edge_at(&b, [0.0, 8.0, 10.5]);
    (b, e)
}

#[test]
fn a_low_boss_rounded_past_its_foot_ends_on_the_plate() {
    let (b, e) = boss_on_plate();
    // the peer's truths, from the section alone
    for (r, stated) in [
        (0.6, 16_096.726_695),
        (0.8904, 16_092.766_736),
        (1.0, 16_091.130_149),
        (4.0, f64::NAN),
        (7.0, f64::NAN),
    ] {
        let [s, m] = section(0.5, r);
        let want = 16_000.0 + PI * 32.0 - 2.0 * PI * (8.0 * s - m);
        assert!(
            stated.is_nan() || (want - stated).abs() < 1e-6,
            "{r}: {want}"
        );
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("r {r} {proofs:?}");
            let out = rounded(&b, e, r, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
            assert!(
                (vol(&out) - want).abs() < 1e-6,
                "{case}: {} {want}",
                vol(&out)
            );
            // the plate's six, the boss's top and the round: its side is gone
            assert_eq!(out.faces().count(), 8, "{case}");
            sound(&case, &out);
        }
    }
}

/// Just past the height the wall is still used up whole, and the volume runs on through it.
#[test]
fn the_volume_runs_on_through_the_boss_s_own_height() {
    let (b, e) = boss_on_plate();
    for r in [0.4999_f64, 0.5, 0.5001] {
        let [s, m] = section(r.min(0.5), r);
        let want = 16_000.0 + PI * 32.0 - 2.0 * PI * (8.0 * s - m);
        let out = rounded(&b, e, r, Proofs::Sample).unwrap_or_else(|e| panic!("{r}: {e}"));
        assert!((vol(&out) - want).abs() < 1e-6, "{r}: {} {want}", vol(&out));
        sound(&format!("{r}"), &out);
    }
}

/// A counterbore's rim, a boss on a round plate, one with a hole beside it, and half a boss, whose
/// rim is an open arc ending on a face through the axis.
#[test]
fn other_low_rims_rounded_past_their_foot_end_on_the_floor() {
    let plate = block([-20.0, -20.0, 0.0], [40.0, 40.0, 10.0]);
    let boss = cylinder([0.0, 0.0, 10.0], UP, 8.0, 0.5);
    let bore = cut(&plate, &cylinder([0.0, 0.0, 9.5], UP, 8.0, 2.0));
    let disc = union(&cylinder([0.0, 0.0, 0.0], UP, 20.0, 10.0), &boss);
    let holed = cut(
        &union(&plate, &boss),
        &cylinder([14.0, 14.0, -1.0], UP, 2.0, 20.0),
    );
    let half = vec![
        arc([0.0, 0.0], 8.0, -PI / 2.0, PI),
        line([0.0, 8.0], [0.0, -8.0]),
    ];
    let half = union(&plate, &extrude_xy(half, vec![], 10.0, 10.5));
    for (what, b, at, turn, out) in [
        ("counterbore", &bore, [0.0, 8.0, 10.0], 2.0 * PI, 1.0),
        ("on a disc", &disc, [0.0, 8.0, 10.5], 2.0 * PI, -1.0),
        ("beside a hole", &holed, [0.0, 8.0, 10.5], 2.0 * PI, -1.0),
        ("half", &half, [8.0, 0.0, 10.5], PI, -1.0),
    ] {
        let e = edge_at(b, at);
        for r in [0.6, 1.0, 3.0] {
            let [s, m] = section(0.5, r);
            let takes = turn * (8.0 * s + out * m);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("{what} r {r} {proofs:?}");
                let done = rounded(b, e, r, proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
                let took = vol(b) - vol(&done);
                assert!((took - takes).abs() < 1e-6, "{case}: {took} not {takes}");
                sound(&case, &done);
            }
        }
    }
}

/// Wider than the boss itself there is no ball about its axis: refused, a size that builds named.
#[test]
fn a_round_wider_than_the_boss_is_refused() {
    let (b, e) = boss_on_plate();
    for r in [8.5, 12.0] {
        let refused = rounded(&b, e, r, Proofs::Sample).unwrap_err();
        assert_eq!(
            refused.kind(),
            scx_num::error::ErrorKind::Refused,
            "{refused}"
        );
    }
}

/// The boss written as nets: rounded past its foot as the exact one, or refused, never cut into the
/// plate.
#[test]
fn a_low_net_boss_ends_on_the_plate_or_is_refused() {
    let (b, e) = boss_on_plate();
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("no curve");
    };
    let p = curve.point(interval.mid());
    let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let e = edge_at(&net, [p.x, p.y, p.z]);
    let [s, m] = section(0.5, 1.0);
    let takes = 2.0 * PI * (8.0 * s - m);
    match rounded(&net, e, 1.0, Proofs::Sample) {
        Err(e) => assert!(format!("{e}").contains("too large"), "{e}"),
        Ok(out) => assert!((vol(&net) - vol(&out) - takes).abs() < 1e-5),
    }
}
