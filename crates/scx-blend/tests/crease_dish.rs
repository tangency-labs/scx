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
//!
//! With a groove of radius g and a dish of slope m (height by radius) from its foot at z0, cut
//! by the flat x+y = c, a = (10-c)/√2 and a ball centre is
//! (r, t, z0+m(hypot(a-r,t)-g)-r√(1+m²)). The same integral gives the volumes there.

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
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b5::{close_abs, frame, mirror, mm, moved, p3, round_ask, vol, with_settings};

/// A block with a groove, a dish on it, and a corner cut off flat.
#[derive(Clone, Copy)]
struct Shape {
    /// The groove's radius.
    groove: f64,
    /// Where the groove and the dish meet.
    foot: f64,
    /// The dish's radius at z = 21, past the top.
    wide: f64,
    /// The flat leaves x + y >= this.
    flat: f64,
    /// Whether the top's left edge is rounded by 6.
    rounded: bool,
    /// Where the seams of the groove and the dish are, as the angle about their axis.
    seam: f64,
}

/// The issue's body: the groove and dish meet at z = 13. The block cutting the flat leaves
/// x + y >= 3.
const ISSUE: Shape = Shape {
    groove: 2.0,
    foot: 13.0,
    wide: 10.0,
    flat: 3.0,
    rounded: false,
    seam: 0.0,
};

fn dish(rounded: bool) -> Brep {
    made(Shape { rounded, ..ISSUE })
}

fn made(shape: Shape) -> Brep {
    let Shape {
        groove: g,
        foot,
        wide,
        flat,
        rounded,
        seam,
    } = shape;
    with_settings(&Settings::new().with_proofs(Proofs::Prove), |cx| {
        let corner = frame(p3(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
        let mut b = block(&corner, [mm(20.0); 3], cx).unwrap().body;
        let (sin, cos) = fmath::sin_cos(seam);
        let at = |z| frame(p3(10.0, 0.0, z), Vec3::Z, Vec3::new(cos, sin, 0.0));
        let groove = cylinder(&at(-1.0), mm(g), mm(22.0), cx).unwrap().body;
        let dish = cone(&at(foot), [mm(g), mm(wide)], mm(21.0 - foot), cx)
            .unwrap()
            .body;
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let turned = frame(
            p3(0.5 * flat - 5.0 * s, 0.5 * flat + 5.0 * s, -1.0),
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
/// `walls` far walls are crossed onto, each at an end of its own.
fn check_wall(original: &Brep, radius: f64, walls: usize) {
    let mirrored = other_hand(original);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let ends = [original, &mirrored].map(|b| {
            with_settings(&settings, |cx| {
                let asks = [round_ask(vec![crease(b)], radius)];
                let tol = cx.doc.resolution().approx();
                let mut budget = Budget::unlimited();
                let plan = plan_under(b, &asks, tol, &mut budget, cx.stop, proofs.into()).unwrap();
                let leaves = plan.overflows().iter().map(|o| match o {
                    Overflow::Leaves { leave, .. } => leave,
                    o => panic!("{proofs:?}: {o:?}"),
                });
                let leaves: Vec<_> = leaves.collect();
                assert_eq!(leaves.len(), walls, "{proofs:?}: {leaves:?}");
                let sheet = crease_sheet(b, &asks, proofs.into(), tol, &mut budget, cx)
                    .unwrap()
                    .unwrap();
                let inside = sheet
                    .inside(b, cx)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{proofs:?}: {leaves:?}, {:?}", sheet.faces()));
                for leave in &leaves {
                    assert!(
                        inside.on().iter().any(
                            |(_, lies)| matches!(lies, Lies::On(fs) if fs.contains(&leave.onto()))
                        ),
                        "{proofs:?}: {leave:?}, {:?}",
                        inside.on()
                    );
                }
                leaves.iter().map(|l| l.end()).collect::<Vec<_>>()
            })
        });
        match (ends[0].as_slice(), ends[1].as_slice()) {
            ([a], [b]) => assert_ne!(a, b),
            ([a, b], [c, d]) => assert!(a != b && c != d, "{ends:?}"),
            _ => panic!("{ends:?}"),
        }
    }
}

#[test]
fn the_left_side_cuts_the_sheet() {
    check_wall(&dish(false), 1.0, 1);
}

#[test]
fn the_groove_cuts_the_sheet_even_at_a_short_overrun() {
    check_wall(&dish(true), 2.36, 1);
}

/// On the wide dish the flat's rail passes the left corner at the top while the dish's rail
/// passes the groove's at the foot.
#[test]
fn the_left_side_and_the_groove_cut_the_sheet_at_once() {
    check_wall(&made(WIDE), 2.0, 2);
}

fn check(rounded: bool, radius: f64, expected: f64) {
    check_on(&dish(rounded), radius, expected);
}

fn check_on(original: &Brep, radius: f64, expected: f64) {
    let mirrored = other_hand(original);
    for (hand, b) in [("original", original), ("mirror", &mirrored)] {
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

/// Where the seams of the groove and the dish lie: away from the edge rounded, on it, and at the
/// foot of the dish the rail runs past, as the angle about their axis.
const SEAMS: [f64; 3] = [1.3, 2.95, core::f64::consts::PI];

/// `b` turned about an axis through the origin along (0.3, -0.5, 0.81).
fn turned(b: &Brep, angle: f64) -> Brep {
    let axis = Vec3::new(0.3, -0.5, 0.81);
    moved(b, &Affine::rotation(Point3::ORIGIN, axis, angle).unwrap())
}

// The cut of the round by the groove touches the groove's rim where the rail crosses it. A
// place beside that touch was read as a second crossing at some sizes, on some turns.
#[test]
fn dish_onto_the_groove_however_the_body_is_turned() {
    let b = dish(true);
    for angle in [0.7123, 2.9] {
        let b = turned(&b, angle);
        check_on(&b, 2.39, 7_309.182_319);
        check_on(&b, 2.4, 7_309.085_378);
        check_on(&b, 2.41, 7_308.988_005);
        check_on(&b, 2.45, 7_308.594_221);
    }
}

#[test]
fn dish_onto_the_groove_at_the_sizes_beside() {
    check(true, 2.39, 7_309.182_319);
    check(true, 2.41, 7_308.988_005);
    check(true, 2.45, 7_308.594_221);
}

#[test]
fn dish_onto_the_groove_wherever_its_seam_is() {
    for seam in SEAMS {
        let b = made(Shape {
            rounded: true,
            seam,
            ..ISSUE
        });
        check_on(&b, 2.4, 7_309.085_378);
        check_on(&turned(&b, 0.7123), 2.4, 7_309.085_378);
    }
}

/// A groove of radius 3, a dish widening by 1.5 a mm of height up to radius 9 at the top, and
/// the flat at x + y = 4.
const WIDE: Shape = Shape {
    groove: 3.0,
    foot: 16.0,
    wide: 10.5,
    flat: 4.0,
    ..ISSUE
};

// 7371.534747 as it stands. At 1.5 the flat's rail alone passes a corner.
#[test]
fn wide_dish_across_the_left_side() {
    check_on(&made(WIDE), 1.0, 7_369.357_396);
    check_on(&made(WIDE), 1.5, 7_366.440_067);
}

#[test]
fn wide_dish_across_both_corners() {
    let b = made(WIDE);
    check_on(&b, 2.0, 7_362.314_664);
    check_on(&b, 2.5, 7_357.134_392);
    check_on(&b, 3.0, 7_351.085_869);
}

#[test]
fn wide_dish_across_both_corners_however_it_is_turned() {
    let b = made(WIDE);
    for angle in [0.7123, 2.9] {
        check_on(&turned(&b, angle), 2.0, 7_362.314_664);
    }
    for seam in SEAMS {
        check_on(&made(Shape { seam, ..WIDE }), 2.0, 7_362.314_664);
    }
}

// The dish rising by 1.5 a mm of radius instead, from z = 13. 7324.597740 as it stands.
#[test]
fn steep_dish_across_both_corners() {
    let b = made(Shape {
        foot: 13.0,
        wide: 3.0 + 8.0 / 1.5,
        ..WIDE
    });
    check_on(&b, 2.0, 7_311.696_336);
    check_on(&b, 2.5, 7_304.563_309);
}
