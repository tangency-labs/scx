// Written for solidcorex. Apache-2.0.
//! SolidCraft `engine/src/tests.rs::a_notched_half_torus_rounds_its_flat_face_loops` (batch
//! B11 of row PF3018, SolidCraft #18565) as an scx library test: the flat face of a half torus
//! (centre circle radius 30, tube radius 8, cut at `z = 0`) rounded 0.8 where a notch of
//! diameter 1.9 is cut 4 deep into the outer rim, its side 0.00002 clear of the torus's seam.
//! The two picks take the inner rim and the outer rim's arc (the notch's arc meets that at a
//! corner, so it is not in its tangent chain); a third pick on the notch's arc rounds the whole
//! outer loop. Each builds one solid, Full clean, with the picked edges' corners rounded away.
//!
//! Volumes: the half torus with both rims rounded and no notch is a closed form (Pappus on the
//! corners between the flat face and the tube, below). SolidCraft read 18885.45 and 18885.04
//! from its mesh; here the notch takes between nothing and its whole cylinder
//! (`pi 0.95^2 4`) from the closed form, and rounding its arc takes a little more.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{
    Where, chain, circle, classify, cut, edges_at, extrude_xy, frame, mm, round, sound, vol,
    with_cx,
};

/// `integral (a + s k cos t)^2 k cos t dt` over `[t0, t1]`, `s` = +-1: the volume of revolution
/// (over `pi`) under a circular arc `x = a + s k cos t`, `z = z0 + k sin t`.
fn swept(a: f64, s: f64, k: f64, t0: f64, t1: f64) -> f64 {
    let c1 = |t: f64| fmath::sin(t);
    let c2 = |t: f64| 0.5 * (t + fmath::sin(t) * fmath::cos(t));
    let c3 = |t: f64| fmath::sin(t) - fmath::powi(fmath::sin(t), 3) / 3.0;
    let d = |f: &dyn Fn(f64) -> f64| f(t1) - f(t0);
    k * (a * a * d(&c1) + 2.0 * s * a * k * d(&c2) + k * k * d(&c3))
}

/// The half torus `R` 30, `r` 8 above `z = 0`, its rims on the flat face rounded `rho`: the
/// half torus less, at each rim, the corner between the flat face, the tube and the round's
/// circle (centre `rho` up, `r - rho` from the tube's centre), swept about the axis.
fn rounded_half_torus(rho: f64) -> f64 {
    let (big, r) = (30.0, 8.0);
    let s = ((r - rho) * (r - rho) - rho * rho).sqrt();
    // the round meets the tube at the height zc, at angle psi on the tube's section and phi on
    // the round's (from its lowest point, where it meets the flat face)
    let zc = rho * r / (r - rho);
    let (psi, phi) = (fmath::asin(zc / r), fmath::asin((zc - rho) / rho));
    let outer = swept(big, 1.0, r, 0.0, psi) - swept(big + s, 1.0, rho, -FRAC_PI_2, phi);
    let inner = swept(big - s, -1.0, rho, -FRAC_PI_2, phi) - swept(big, -1.0, r, 0.0, psi);
    PI * PI * big * r * r - PI * (outer + inner)
}

#[test]
fn a_notched_half_torus_rounds_its_flat_face_loops() {
    let (cx, cy): (f64, f64) = (37.988_125_118_5, 0.949_921_038_509);
    // the notch's innermost point on the flat face, 0.95 in from the rim along its centre's ray
    let a = fmath::atan2(cy, cx);
    let notch_in = fmath::hypot(cx, cy) - 0.95;
    let at = |s: f64, a: f64, z: f64| [s * fmath::cos(a), s * fmath::sin(a), z];
    let rims = [
        [-20.673_237_657_3, -7.524_443_153_16, 0.0],
        [-35.708_319_589_9, -12.996_765_446_4, 0.0],
    ];
    let notch_arc = [notch_in * fmath::cos(a), notch_in * fmath::sin(a), 0.0];

    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(30.0),
            mm(8.0),
            cx,
        )
        .unwrap()
        .body
    });
    let lower = crate::sc::block([-39.0, -39.0, -9.0], [78.0, 78.0, 9.0]);
    let half = cut(&torus, &lower);
    let notched = cut(&half, &extrude_xy(circle([cx, cy], 0.95), vec![], 0.0, 4.0));

    let whole = rounded_half_torus(0.8);
    let notch = PI * 0.95 * 0.95 * 4.0;
    let mut two_picks = None;
    for with_notch in [false, true] {
        let mut ps = rims.to_vec();
        if with_notch {
            ps.push(notch_arc);
        }
        let picks = edges_at(&notched, &ps);
        let b = round(&notched, &chain(&notched, &picks), 0.8)
            .unwrap_or_else(|e| panic!("notch {with_notch}: {e:?}"));
        sound(&format!("notch {with_notch}"), &b);
        for (what, p) in [
            ("inner rim", at(22.1, PI, 0.1)),
            ("outer rim", at(37.9, PI, 0.1)),
        ] {
            assert_eq!(
                classify(&b, p),
                Where::Outside,
                "notch {with_notch}: the {what}'s corner is rounded away"
            );
        }
        let notch_corner = if with_notch {
            Where::Outside
        } else {
            Where::Inside
        };
        assert_eq!(
            classify(&b, at(notch_in - 0.1, a, 0.1)),
            notch_corner,
            "notch {with_notch}: the notch's corner"
        );
        for (what, p) in [
            ("the tube", at(30.0, PI, 4.0)),
            ("beside the notch's corner", at(notch_in - 0.6, a, 0.9)),
        ] {
            assert_eq!(
                classify(&b, p),
                Where::Inside,
                "notch {with_notch}: {what} is material"
            );
        }
        let v = vol(&b);
        // the pin's volumes for the same picks (its blend with the fix set SolidCraft runs)
        let pin = if with_notch {
            18_885.024_122_443_81
        } else {
            18_885.392_334_473_68
        };
        assert!(
            (v - pin).abs() < 1e-9 * pin,
            "notch {with_notch}: volume {v}, the pin's {pin}"
        );
        assert!(
            v < whole && v > whole - notch,
            "notch {with_notch}: volume {v}, the rounded half torus {whole} less up to {notch}"
        );
        match two_picks {
            None => two_picks = Some(v),
            Some(v1) => assert!(
                v < v1 && v > v1 - 1.0,
                "the notch's round takes a little: {v} after {v1}"
            ),
        }
    }
}

/// The closed form against the rounded half torus with no notch.
#[test]
fn a_half_torus_rounded_on_both_rims_is_its_pappus_volume() {
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(30.0),
            mm(8.0),
            cx,
        )
        .unwrap()
        .body
    });
    let lower = crate::sc::block([-39.0, -39.0, -9.0], [78.0, 78.0, 9.0]);
    let half = cut(&torus, &lower);
    let picks = edges_at(&half, &[[-22.0, 0.0, 0.0], [-38.0, 0.0, 0.0]]);
    let b = round(&half, &chain(&half, &picks), 0.8).unwrap();
    sound("no notch", &b);
    let (v, want) = (vol(&b), rounded_half_torus(0.8));
    assert!((v - want).abs() < 1e-9 * want, "{v} vs {want}");
}

/// The half torus with a boss of radius 0.95 and height 1.9 under its flat face, across the
/// torus's seam, and a notch of radius 0.7 cut 3 up into the outer rim at (0, 38): the pin's
/// `both_flat_face_loops_of_a_notched_half_torus_round` (`solidcore-ops`' `tests/blend.rs`).
fn bossed_and_notched() -> Brep {
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(30.0),
            mm(8.0),
            cx,
        )
        .unwrap()
        .body
    });
    let half = cut(
        &torus,
        &crate::sc::block([-39.0, -39.0, -9.0], [78.0, 78.0, 9.0]),
    );
    let boss = extrude_xy(
        circle([29.984_954_243_751_982, 0.950_01], 0.95),
        vec![],
        -1.9,
        0.0,
    );
    let joined = crate::sc::union(&half, &boss);
    cut(
        &joined,
        &extrude_xy(circle([0.0, 38.0], 0.7), vec![], -1.0, 3.0),
    )
}

/// Row `PF9238`: both rims of that part rounded 0.8, the outer one's way round the notch too, and
/// the same on its NURBS twin. The outer rim's round goes on past the torus net's seam as one face,
/// whose net runs once round and past both its ends: a corner on it was placed at the net's start
/// and the next at its end, a turn apart, and the mitre between them was refused. The volume is the
/// pin's own integral over the meridian's areas and the circles' crossings.
#[test]
fn both_flat_loops_of_a_notched_half_torus_round_on_its_net() {
    let body = bossed_and_notched();
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    for (what, b) in [("torus", body), ("net", twin)] {
        let picks = edges_at(
            &b,
            &[[-38.0, 0.0, 0.0], [0.0, 37.3, 0.0], [-22.0, 0.0, 0.0]],
        );
        let out = round(&b, &chain(&b, &picks), 0.8).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(what, &out);
        // at z 0.1 the rounded rims are at radii 22.4573 and 37.5427, the notch's at 1.1127
        for (inside, outside) in [
            ([-37.4, 0.0, 0.1], [-37.8, 0.0, 0.1]),
            ([-22.6, 0.0, 0.1], [-22.3, 0.0, 0.1]),
            ([0.0, 36.8, 0.1], [0.0, 37.2, 0.1]),
            ([0.0, 37.35, 3.1], [0.0, 37.35, 2.9]),
        ] {
            assert_eq!(classify(&out, inside), Where::Inside, "{what}: {inside:?}");
            assert_eq!(
                classify(&out, outside),
                Where::Outside,
                "{what}: {outside:?}"
            );
        }
        let (v, want) = (vol(&out), 18_892.193_389_756_47);
        // each round is within 1e-5, the resolution, of the ball's surface, over less than its two
        // rims by a quarter turn of 0.8 and half as much again: 2 pi (37.3 + 22.7) 1.9, 717 mm2
        assert!((v - want).abs() < 717.0 * 1e-5, "{what}: {v}, {want}");
    }
}

/// Row `PF9453`: the outer rim and the notch's arc of the half torus, rounded on its NURBS twin at
/// sizes either side of 0.8. The seam parts the rim, and since a round goes on past a support's seam
/// as one face its net runs past a whole turn of the rim and lies over itself at the notch's corner.
/// From 0.72 up the mitre there was looked for on the copy a turn away and refused. Each size is Full
/// clean and has the volume of the round on the torus itself, which is under the closed form with no
/// notch by no more than the notch's own cylinder and 1 mm3, room for what the round along the notch's
/// arc takes.
#[test]
fn a_notched_half_torus_s_twin_rounds_past_the_rim_s_seam() {
    let torus = with_cx(|cx| {
        scx_make::torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(30.0),
            mm(8.0),
            cx,
        )
        .unwrap()
        .body
    });
    let half = cut(
        &torus,
        &crate::sc::block([-39.0, -39.0, -9.0], [78.0, 78.0, 9.0]),
    );
    let notched = cut(
        &half,
        &extrude_xy(circle([0.0, 38.0], 0.7), vec![], 0.0, 3.0),
    );
    let twin = scx_bodyq::nurbs_twin(&notched, &[]).unwrap().body;
    let notch = PI * 0.7 * 0.7 * 3.0;
    let picks = [[-22.0, 0.0, 0.0], [-38.0, 0.0, 0.0], [0.0, 37.3, 0.0]];
    let mut wrong = Vec::new();
    for r in [0.6, 0.8, 1.0] {
        let [on_torus, on_net] = [&notched, &twin].map(|b| {
            round(b, &chain(b, &edges_at(b, &picks)), r).map(|made| {
                sound(&format!("r {r}"), &made);
                vol(&made)
            })
        });
        match (on_torus, on_net) {
            (Ok(v), Ok(n)) => {
                let whole = rounded_half_torus(r);
                assert!(
                    v < whole && v > whole - notch - 1.0,
                    "r {r}: {v}, no notch {whole}"
                );
                assert!((v - n).abs() < 1e-7 * v, "r {r}: {v}, its twin {n}");
            }
            (v, n) => wrong.push(format!("r {r}: {v:?}, its twin {n:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
