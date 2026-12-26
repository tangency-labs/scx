// Written for solidcorex. Apache-2.0.
//! The two SolidCraft kernel tests of row `PF5476` built in scx from plain values.
//!
//! A chamfer at the foot of a ring standing on a plate (major radius 17, minor 3, its centre on
//! the plate's top), each setback measured along its face (ruling D59, row `PF5783`; on the
//! tube the arc `d`, a turn of `t = d / 3` from the edge, where SolidCraft's test and the pin
//! take the chord: docs/12 `chamfer-section-chord-setback`): up to 3.1961 (the root of
//! `(3 + d) cos(d / 3) = 3`, where the line is tangent at its foot) its line clears the tube;
//! from there to the tube's top, `3 pi / 2` round from the edge, its line meets the tube before
//! its foot there and the chamfer is built to its feet with the tube's sliver past the line
//! taken off (as `chamfer_round_wall` and `sc_past_rim`'s boss rule it, row `PF4599`); from the
//! top on it is refused naming the tube. What a chamfer `d` adds is by Pappus about z: the
//! triangle of the edge `(20, 0)`, the plate's foot `(20 + d, 0)` and the tube's foot
//! `(17 + 3 cos t, 3 sin t)`, less the tube's circular segment between the edge and that foot.
//!
//! A round of a boss's foot on a base whose rim the boss's foot touches (#16404: base radius
//! 25, 15 tall; boss radius 17.5, its axis 7.5 off the base's) or comes within 1 of (6.5 off):
//! the round, wider than the base's top beside the touch, is cut off by the base's wall carried
//! on up, as the pin builds it. What it adds is the round's section about the boss's axis, each
//! ring of it at the distance `s` from that axis kept over the angles inside the base's
//! cylinder: `int s h(s) (pi - 2 asin((s^2 + off^2 - 25^2) / (2 off s))) ds` over
//! `s` in `[17.5, 17.5 + r]`, `h(s) = r - sqrt(r^2 - (17.5 + r - s)^2)` (midpoint rule).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{InsertError, PlanError, SizeError, TraceError};
use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::Frame;

use crate::sc::{
    block, chamfer, cylinder, edge_at, mm, refused, rel, round, sound, union, vol, with_cx,
};

fn ring_on_plate() -> Brep {
    let plate = block([-35.0, -35.0, -10.0], [70.0, 70.0, 10.0]);
    let ring = with_cx(|cx| scx_make::torus(&Frame::WORLD, mm(17.0), mm(3.0), cx))
        .unwrap()
        .body;
    union(&plate, &ring)
}

/// What a chamfer `d` of the ring's foot adds (module docs).
fn ring_chamfer_adds(d: f64) -> f64 {
    let t = d / 3.0;
    let (qx, qz) = (17.0 + 3.0 * fmath::cos(t), 3.0 * fmath::sin(t));
    let triangle = 0.5 * d * qz;
    let middle = (20.0 + 20.0 + d + qx) / 3.0;
    let segment = 4.5 * (t - fmath::sin(t));
    let reach = 4.0 * fmath::powi(fmath::sin(0.5 * t), 3) / (t - fmath::sin(t));
    let at = 17.0 + reach * fmath::cos(0.5 * t);
    2.0 * PI * (triangle * middle - segment * at)
}

/// SolidCraft `issue_1080_tests::a_chamfer_past_a_ring_s_top_names_the_one_that_fits`, its
/// sizes measured along the tube (ruling D59): the top is `3 pi / 2` = 4.7124 round, not the
/// chord's `3 sqrt(2)` = 4.2426, so 4.243 and 4.3 build.
#[test]
fn a_chamfer_short_of_a_ring_s_top_builds_to_its_feet_and_past_it_is_refused() {
    let body = ring_on_plate();
    let before = vol(&body);
    let e = edge_at(&body, [20.0, 0.0, 0.0]);
    for d in [2.9, 3.0, 3.2, 4.0, 4.242, 4.3, 4.712] {
        let made = chamfer(&body, &[e], d).unwrap_or_else(|err| panic!("{d}: {err:?}"));
        sound(&format!("chamfer {d}"), &made);
        let (added, want) = (vol(&made) - before, ring_chamfer_adds(d));
        assert!(rel(added, want) < 1e-7, "{d}: {added} vs {want}");
    }
    // Past the tube's top there is no chamfer on its curve: refused as one whose line runs
    // through the tube, never as any other failure.
    for d in [4.713, 5.0, 7.0] {
        let err = refused(chamfer(&body, &[e], d));
        let InsertError::Plan(PlanError::Trace {
            cause:
                TraceError::Size {
                    cause:
                        SizeError::ChamferThroughFace {
                            fits: Some(fits), ..
                        },
                    ..
                },
            ..
        }) = &err
        else {
            panic!("{d}: {err:?}");
        };
        assert!((fits.mm() - 1.5 * PI).abs() < 1e-6, "{d}: {fits:?}");
    }
}

/// What a round `r` of the boss's foot adds, the boss's axis `off` from the base's (module docs).
fn boss_round_adds(r: f64, off: f64) -> f64 {
    let n = 200_000_u32;
    let step = r / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let s = 17.5 + (f64::from(i) + 0.5) * step;
        let u = 17.5 + r - s;
        let h = r - (r * r - u * u).max(0.0).sqrt();
        let c = (s * s + off * off - 625.0) / (2.0 * off * s);
        let kept = PI - 2.0 * fmath::asin(c.clamp(-1.0, 1.0));
        sum += s * h * kept;
    }
    sum * step
}

/// SolidCraft `scx::ops::blend::tests::a_round_beside_a_face_that_narrows_to_a_point_is_refused`.
#[test]
fn a_round_beside_a_face_that_narrows_to_a_point_is_cut_off_by_the_base_s_wall() {
    for (off, radii) in [(7.5, &[0.5, 1.0, 2.0][..]), (6.5, &[0.9, 1.0, 2.0][..])] {
        let base = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 25.0, 15.0);
        let boss = cylinder([0.0, -off, 15.0], [0.0, 0.0, 1.0], 17.5, 25.0);
        let body = union(&base, &boss);
        let before = vol(&body);
        let e = edge_at(&body, [17.5, -off, 15.0]);
        for &r in radii {
            let made = round(&body, &[e], r).unwrap_or_else(|err| panic!("{off}, r{r}: {err:?}"));
            sound(&format!("{off}, r{r}"), &made);
            let (added, want) = (vol(&made) - before, boss_round_adds(r, off));
            assert!(rel(added, want) < 1e-7, "{off}, r{r}: {added} vs {want}");
        }
    }
}
