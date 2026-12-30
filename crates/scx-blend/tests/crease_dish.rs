// Written for solidcorex. Apache-2.0.
//! #2399 A and B. The rail on the flat passes the left corner of the top, or the rail
//! on the dish passes the front corner of the groove. The ball still rolls on the same
//! plane and cone. The left side or the groove now cuts the round too.
//!
//! Volumes in mm³ from the issue's independent height integral, including the two
//! extra readings near the groove. In coordinates p = (x+y-3)/√2, s = (y-x+10)/√2,
//! a = 7/√2, a ball centre is (r, t, 11+hypot(a-r,t)-r√2). Take the highest ball
//! at (p,s) between the rails, clipped at the top (in B, the round of radius 6).
//! The maximum satisfies t-s = sqrt(p(2r-p)) t / hypot(a-r,√2 t).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{Lies, Overflow, blend, crease_sheet, plan_under};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Settings;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{block, cone, cylinder};
use scx_num::budget::Budget;
use scx_num::cert::Proofs;
use scx_num::vector3d::Vec3;

use crate::sc::b5::{close_abs, frame, mirror, mm, moved, p3, round_ask, vol, with_settings};

/// The groove and dish meet at z = 13. The block cutting the flat leaves x + y >= 3.
fn dish(rounded: bool) -> Brep {
    with_settings(&Settings::new().with_proofs(Proofs::Prove), |cx| {
        let at = |x, z| frame(p3(x, 0.0, z), Vec3::Z, Vec3::X);
        let mut b = block(&at(0.0, 0.0), [mm(20.0); 3], cx).unwrap().body;
        let groove = cylinder(&at(10.0, -1.0), mm(2.0), mm(22.0), cx)
            .unwrap()
            .body;
        let dish = cone(&at(10.0, 13.0), [mm(2.0), mm(10.0)], mm(8.0), cx)
            .unwrap()
            .body;
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let turned = frame(
            p3(1.5 - 5.0 * s, 1.5 + 5.0 * s, -1.0),
            Vec3::Z,
            Vec3::new(-s, -s, 0.0),
        );
        let wedge = block(&turned, [mm(10.0), mm(20.0), mm(22.0)], cx)
            .unwrap()
            .body;
        for tool in [&groove, &wedge, &dish] {
            b = boolean(&b, tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        if rounded {
            let top = b
                .edges()
                .find(|e| {
                    e.ends().into_iter().all(|v| {
                        let p = b.vertex(v).unwrap().point();
                        p.x.abs() < 1e-6 && (p.z - 20.0).abs() < 1e-6
                    })
                })
                .unwrap()
                .id();
            b = blend(&b, &[round_ask(vec![top], 6.0)], cx)
                .unwrap()
                .done
                .body;
        }
        b
    })
}

/// The flat meets the cone in the one hyperbola, in either hand.
fn crease(b: &Brep) -> EdgeId {
    let mut edges = b.edges().filter(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Hyperbola(_),
                ..
            }
        )
    });
    let edge = edges.next().unwrap().id();
    assert!(edges.next().is_none());
    edge
}

/// Reflection reverses radial order but preserves curve parameters. Turn
/// the reflected edge as well so the leave is at the other end of the run.
fn other_hand(b: &Brep) -> Brep {
    let reflected = moved(b, &mirror(0));
    let mut draft = reflected.edit();
    draft.turn_edge(crease(&reflected));
    draft.finish(&Document::default()).unwrap().0
}

/// The short cut on the far wall is part of the kept boundary even when
/// omitting it would change the volume by less than the integration error.
fn check_wall(rounded: bool, radius: f64) {
    let original = dish(rounded);
    let mirrored = other_hand(&original);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let ends = [&original, &mirrored].map(|b| {
            with_settings(&settings, |cx| {
                let asks = [round_ask(vec![crease(b)], radius)];
                let tol = cx.doc.resolution().approx();
                let mut budget = Budget::unlimited();
                let plan = plan_under(b, &asks, tol, &mut budget, cx.stop, proofs.into()).unwrap();
                let [Overflow::Leaves { leave, .. }] = plan.overflows() else {
                    panic!("{proofs:?}: {:?}", plan.overflows());
                };
                let sheet = crease_sheet(b, &asks, proofs.into(), tol, &mut budget, cx)
                    .unwrap()
                    .unwrap();
                let inside = sheet
                    .inside(b, cx)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{proofs:?}: {leave:?}, {:?}", sheet.faces()));
                assert!(
                    inside.on().iter().any(
                        |(_, lies)| matches!(lies, Lies::On(fs) if fs.contains(&leave.onto()))
                    ),
                    "{proofs:?}: {leave:?}, {:?}",
                    inside.on()
                );
                leave.end()
            })
        });
        assert_ne!(ends[0], ends[1]);
    }
}

#[test]
fn the_left_side_cuts_the_sheet() {
    check_wall(false, 1.0);
}

#[test]
fn the_groove_cuts_the_sheet_even_at_a_short_overrun() {
    check_wall(true, 2.36);
}

fn check(rounded: bool, radius: f64, expected: f64) {
    let original = dish(rounded);
    let mirrored = other_hand(&original);
    for (hand, b) in [("original", &original), ("mirror", &mirrored)] {
        let asks = [round_ask(vec![crease(b)], radius)];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("r {radius}, {hand}, {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let result = with_settings(&settings, |cx| blend(b, &asks, cx))
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
            let found =
                with_settings(&settings, |cx| scx_check::check(&result, cx, Scope::Full)).unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
            close_abs(vol(&result), expected, 0.00015, &what);
        }
    }
}

#[test]
fn flat_before_the_left_side() {
    check(false, 0.77, 7_450.677_712);
}

#[test]
fn flat_just_onto_the_left_side() {
    check(false, 0.78, 7_450.638_8);
}

#[test]
fn flat_across_the_left_side() {
    check(false, 1.0, 7_449.631_168);
}

#[test]
fn dish_before_the_groove() {
    check(true, 2.3, 7_310.035_196);
}

// The rail reaches (8,0,13) at 5√2/3.
#[test]
fn dish_just_above_the_foot() {
    check(true, 2.357, 7_309.499_150);
}

#[test]
fn dish_just_below_the_foot() {
    check(true, 2.3571, 7_309.498_197);
}

#[test]
fn dish_three_microns_past_the_foot() {
    check(true, 2.36, 7_309.470_543);
}

#[test]
fn dish_onto_the_groove() {
    check(true, 2.4, 7_309.085_378);
}

#[test]
fn dish_across_the_groove() {
    check(true, 2.5, 7_308.092_430);
}

#[test]
fn dish_at_three() {
    // The issue reports 7302.5296. Integrating the same height field with
    // 512 and 1024 panels per interval gives 7302.529282 in both runs.
    check(true, 3.0, 7_302.529_282);
}
