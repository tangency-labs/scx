// Written for solidcorex. Apache-2.0.
//! Issue 2834. The round along a wall's foot over a hole with a boss across its mouth: the boss
//! stands through the fill, the hole goes up through it beside the boss, and where the boss is
//! lower than the fill, the fill lies on it.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, InsertError, KeepError, Size};
use scx_brep::op::Settings;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::b3::{
    block, close, cut, edge_near, extrude_on, fillet, frame, full_clean, mm, p3, polygon,
    round_ask, shells, union, vol, with_cx,
};
use crate::sc::b5::with_settings;

/// A plate 60 by 60 by 20 under `z = 0` with a wall 20 high on `y > 0`.
const STEP: f64 = 60.0 * 60.0 * 20.0 + 60.0 * 20.0 * 20.0;

/// An upright cylinder of radius `r` about `(x, y)` from `z0` to `z1`, its seam at `turn` degrees.
fn post([x, y]: [f64; 2], r: f64, [z0, z1]: [f64; 2], turn: f64) -> Brep {
    let a = turn.to_radians();
    let at = frame(
        p3(x, y, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
    );
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(z1 - z0), cx))
        .unwrap()
        .body
}

fn step() -> Brep {
    union(
        &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
        &block([0.0, 0.0, -20.0], [60.0, 20.0, 20.0]),
    )
}

/// The half chord of a circle of radius `r` about `c` at `y`.
fn half(y: f64, c: f64, r: f64) -> f64 {
    (r * r - (y - c) * (y - c)).max(0.0).sqrt()
}

/// How high the round of `r` stands over the plate at `y`.
fn fill(y: f64, r: f64) -> f64 {
    if y <= -r {
        0.0
    } else {
        r - (r * r - (y + r) * (y + r)).max(0.0).sqrt()
    }
}

/// The step rounded with `r`, a hole through the plate and a boss `top` high, whose spans in `x` at
/// `y` are `hole` and `boss`: the round's fill is not over the open part of the hole, and the boss
/// is what stands out of the fill.
fn want(
    r: f64,
    top: f64,
    deep: f64,
    hole: impl Fn(f64) -> [f64; 2],
    boss: impl Fn(f64) -> [f64; 2],
) -> f64 {
    let n = 400_000;
    let d = 12.0 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let y = -12.0 + (f64::from(i) + 0.5) * d;
        let (h, [a, b], [p, q]) = (fill(y, r), hole(y), boss(y));
        let both = (b.min(q) - a.max(p)).max(0.0);
        sum += (q - p) * (top - h).max(0.0) - (b - a - both) * h - (b - a) * deep;
    }
    STEP + 60.0 * r * r * (1.0 - PI / 4.0) + sum * d
}

/// The area under the round of `r`, over the plate, from its edge there to `y`.
fn under(r: f64, y: f64) -> f64 {
    let t = (y + r).max(0.0);
    r * t - 0.5 * (t * (r * r - t * t).sqrt() + r * r * fmath::asin(t / r))
}

fn right(b: &Brep, r: f64, want: f64, what: &str) {
    right_within(b, r, want, 2e-9, what);
}

fn right_within(b: &Brep, r: f64, want: f64, tol: f64, what: &str) {
    let made = fillet(b, &[p3(2.0, 0.0, 0.0)], r).unwrap_or_else(|e| panic!("{what}: {e}"));
    full_clean(&made, what);
    assert_eq!(shells(&made), 1, "{what}");
    close(vol(&made), want, tol, what);
}

/// An upright cone about `(x, y)` whose radius goes from the first of `radii` at `z0` to the other at `z1`.
fn cone([x, y]: [f64; 2], radii: [f64; 2], [z0, z1]: [f64; 2]) -> Brep {
    let at = frame(
        p3(x, y, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    with_cx(|cx| scx_make::cone(&at, radii.map(mm), mm(z1 - z0), cx))
        .unwrap()
        .body
}

/// The hole of radius 1 at `(30, -3)` and the boss of radius 1 at `(x, y)`.
fn bossed(at: [f64; 2], top: f64, turns: [f64; 2]) -> Brep {
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], turns[0]));
    // from inside the plate, but not in the hole
    let boss = cut(
        &post(at, 1.0, [-1.0, top], turns[1]),
        &post([30.0, -3.0], 1.0, [-2.0, 0.0], turns[0]),
    );
    union(&holed, &boss)
}

fn bossed_volume(at: [f64; 2], top: f64, r: f64) -> f64 {
    let hole = |y: f64| [30.0 - half(y, -3.0, 1.0), 30.0 + half(y, -3.0, 1.0)];
    let boss = |y: f64| [at[0] - half(y, at[1], 1.0), at[0] + half(y, at[1], 1.0)];
    want(r, top, 20.0, hole, boss)
}

#[test]
fn a_round_goes_round_a_boss_across_a_hole() {
    let at = [31.0, -3.0];
    for top in [0.5, 2.0, 5.0] {
        for r in [2.5, 3.0, 4.0, 5.0, 7.0, 9.0] {
            let b = bossed(at, top, [0.0, 0.0]);
            let what = format!("boss {top} high, round {r}");
            right(&b, r, bossed_volume(at, top, r), &what);
        }
    }
}

/// A round whose edge on the plate only touches the hole's far side, and one a little wider and
/// narrower. Just touching, the hole was closed by the fill, with no word of it.
#[test]
fn a_round_that_just_reaches_past_a_hole_goes_round_the_boss_across_it() {
    for (hole, boss, at) in [
        (2.5, 1.5, [28.5, -4.0]),
        (2.5, 1.5, [31.5, -3.5]),
        (2.0, 1.5, [29.0, -3.5]),
    ] {
        let holed = cut(&step(), &post([30.0, -3.0], hole, [-30.0, 1.0], 50.0));
        for top in [0.5, 2.5] {
            let b = union(&holed, &post(at, boss, [0.0, top], 20.0));
            let reach = 3.0 + hole;
            for r in [reach - 0.1, reach, reach + 0.1] {
                let span = |y: f64| [30.0 - half(y, -3.0, hole), 30.0 + half(y, -3.0, hole)];
                let foot = |y: f64| [at[0] - half(y, at[1], boss), at[0] + half(y, at[1], boss)];
                let what = format!("hole {hole}, boss {boss} at {at:?}, {top} high, round {r}");
                right(&b, r, want(r, top, 20.0, span, foot), &what);
            }
        }
    }
}

#[test]
fn a_round_goes_round_a_boss_across_a_hole_wherever_their_seams_lie() {
    let at = [31.0, -3.0];
    for turns in [
        [60.0, 0.0],
        [0.0, 120.0],
        [60.0, 120.0],
        [90.0, 90.0],
        [180.0, 180.0],
        [270.0, 37.0],
    ] {
        for top in [0.5, 5.0] {
            let b = bossed(at, top, turns);
            let what = format!("seams {turns:?}, boss {top} high");
            right(&b, 6.0, bossed_volume(at, top, 6.0), &what);
        }
    }
}

#[test]
fn a_round_goes_round_a_boss_on_any_side_of_a_hole() {
    for at in [
        [29.0, -3.0],
        [30.0, -4.0],
        [30.0, -2.0],
        [30.8, -3.9],
        [31.6, -2.6],
        [31.5, -3.0],
    ] {
        for top in [0.5, 5.0] {
            let b = bossed(at, top, [20.0, 20.0]);
            let what = format!("boss at {at:?}, {top} high");
            right(&b, 6.0, bossed_volume(at, top, 6.0), &what);
        }
    }
}

#[test]
fn a_round_goes_round_a_bar_that_parts_a_hole_and_over_a_blind_one() {
    let hole = |y: f64| [30.0 - half(y, -3.0, 1.0), 30.0 + half(y, -3.0, 1.0)];
    for (deep, top) in [(20.0, 5.0), (20.0, 0.5), (4.0, 5.0), (4.0, 0.5)] {
        let holed = cut(
            &step(),
            &post(
                [30.0, -3.0],
                1.0,
                [if deep > 19.0 { -30.0 } else { -deep }, 1.0],
                0.0,
            ),
        );
        let b = union(&holed, &block([29.7, -5.0, 0.0], [30.2, -1.0, top]));
        let bar = |y: f64| {
            if (-5.0..=-1.0).contains(&y) {
                [29.7, 30.2]
            } else {
                [0.0, 0.0]
            }
        };
        let what = format!("bar {top} high, hole {deep} deep");
        right(&b, 6.0, want(6.0, top, deep, hole, bar), &what);
    }
}

/// The issue's own part: the wall is 6 high, and the ball of 9 rolls on its top edge, its foot
/// `sqrt(72)` from the wall. The boss starts 1 inside the hole. With the boss 2 high too.
#[test]
fn a_round_on_a_low_wall_goes_round_a_boss_across_a_hole() {
    let low = union(
        &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
        &block([0.0, 0.0, -20.0], [60.0, 20.0, 6.0]),
    );
    let holed = cut(&low, &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
    // two circles of radius 1 whose centres are 1 apart
    let lens = 2.0 * PI / 3.0 - 3.0_f64.sqrt() / 2.0;
    let plain = STEP - 60.0 * 20.0 * 14.0;
    for top in [0.5, 2.0] {
        let b = union(&holed, &post([31.0, -3.0], 1.0, [-1.0, top], 0.0));
        close(vol(&b), plain - (20.0 - top) * PI + lens, 1e-12, "the part");
        for r in [2.5_f64, 9.0] {
            // the ball's middle stands `foot` from the wall and `r` over the plate
            let foot = if r > 6.0 {
                (r * r - (r - 6.0) * (r - 6.0)).sqrt()
            } else {
                r
            };
            let fill = |y: f64| {
                if y < -foot {
                    0.0
                } else {
                    r - (r * r - (y + foot) * (y + foot)).sqrt()
                }
            };
            let n = 400_000;
            let d = 2.0 / f64::from(n);
            let mut sum = 0.0;
            for i in 0..n {
                let y = -4.0 + (f64::from(i) + 0.5) * d;
                let (h, q) = (fill(y), half(y, -3.0, 1.0));
                // the hole is about x = 30 and the boss about x = 31
                let both = (2.0 * q - 1.0).max(0.0);
                sum += 2.0 * q * (top - h).max(0.0) - (2.0 * q - both) * h - 40.0 * q;
            }
            let side = (r * r - foot * foot).max(0.0).sqrt();
            let under = r * foot - 0.5 * (side * foot + r * r * fmath::asin(foot / r));
            let volume = plain + 60.0 * under + sum * d + lens;
            right(&b, r, volume, &format!("round {r}, boss {top} high"));
        }
    }
}

/// The hole drilled after the boss was made, through the boss too: the boss keeps the hole's side, and
/// the hole is open all the way up.
#[test]
fn a_round_goes_round_a_boss_a_hole_was_drilled_through_the_side_of() {
    let deep = 20.0;
    for x in [31.0, 31.5] {
        for top in [0.5, 2.0, 5.0] {
            let boss = union(&step(), &post([x, -3.0], 1.0, [-1.0, top], 70.0));
            let b = cut(&boss, &post([30.0, -3.0], 1.0, [-30.0, 30.0], 0.0));
            for r in [2.5, 6.0, 9.0] {
                let n = 400_000;
                let d = 2.0 / f64::from(n);
                let mut sum = 0.0;
                for i in 0..n {
                    let y = -4.0 + (f64::from(i) + 0.5) * d;
                    let (h, q) = (fill(y, r), half(y, -3.0, 1.0));
                    let both = (2.0 * q - (x - 30.0)).max(0.0);
                    sum += (2.0 * q - both) * (top - h).max(0.0) - 2.0 * q * (h + deep);
                }
                let want = STEP + 60.0 * r * r * (1.0 - PI / 4.0) + sum * d;
                right(&b, r, want, &format!("boss at {x}, {top} high, round {r}"));
            }
        }
    }
}

/// The boss touching the hole's rim from outside, along one line.
#[test]
fn a_round_beside_a_boss_that_touches_a_hole_is_right_or_refused() {
    for top in [0.5, 2.0, 5.0] {
        let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
        let b = union(&holed, &post([32.0, -3.0], 1.0, [0.0, top], 70.0));
        for r in [2.5, 6.0, 9.0] {
            let what = format!("touching, {top} high, round {r}");
            match fillet(&b, &[p3(2.0, 0.0, 0.0)], r) {
                Ok(made) => {
                    full_clean(&made, &what);
                    close(vol(&made), bossed_volume([32.0, -3.0], top, r), 2e-9, &what);
                }
                Err(e) => assert!(
                    matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                    "{what}: {e}"
                ),
            }
        }
    }
}

/// A second hole with a boss across it, a plain hole and a plain boss in the band of one round.
#[test]
fn a_round_goes_round_two_bosses_across_holes_beside_a_plain_hole_and_boss() {
    for top in [0.5, 5.0] {
        let first = bossed([31.0, -3.0], top, [0.0, 0.0]);
        let holed = cut(&first, &post([45.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
        let boss = cut(
            &post([44.0, -3.0], 1.0, [-1.0, top], 0.0),
            &post([45.0, -3.0], 1.0, [-2.0, 0.0], 0.0),
        );
        let two = union(&holed, &boss);
        let hole = cut(&two, &post([10.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
        let b = union(&hole, &post([18.0, -3.0], 1.0, [-1.0, top], 0.0));
        let none = |_: f64| [0.0, 0.0];
        let span = |x: f64| move |y: f64| [x - half(y, -3.0, 1.0), x + half(y, -3.0, 1.0)];
        let plain = want(6.0, top, 20.0, none, none);
        let volume = 2.0 * bossed_volume([31.0, -3.0], top, 6.0)
            + want(6.0, top, 20.0, span(10.0), none)
            + want(6.0, top, 20.0, none, span(18.0))
            - 3.0 * plain;
        right(&b, 6.0, volume, &format!("two pairs, bosses {top} high"));
    }
}

/// The hole leans along `x`: its walls run on as they lean, up through the fill.
#[test]
fn a_round_goes_round_a_boss_across_a_leaning_hole() {
    for lean in [0.3_f64, 5.0, -5.0] {
        let a = lean.to_radians();
        let (cos, sin) = (fmath::cos(a), fmath::sin(a));
        let tan = sin / cos;
        let at = frame(
            p3(30.0 - 30.0 * tan, -3.0, -30.0),
            Vec3::new(sin, 0.0, cos),
            Vec3::new(0.0, 1.0, 0.0),
        );
        let drill = with_cx(|cx| scx_make::cylinder(&at, mm(1.0), mm(31.0 / cos), cx))
            .unwrap()
            .body;
        // stands on the plate, over the hole
        for top in [0.5, 5.0] {
            let b = union(
                &cut(&step(), &drill),
                &post([31.0, -3.0], 1.0, [0.0, top], 0.0),
            );
            let r = 6.0;
            // the hole's part over the boss's foot is measured along the lean, in strips
            let (n, m) = (4000, 40);
            let d = 2.0 / f64::from(n);
            let mut sum = 0.0;
            for i in 0..n {
                let y = -4.0 + (f64::from(i) + 0.5) * d;
                let (w, q) = (half(y, -3.0, 1.0) / cos, half(y, -3.0, 1.0));
                let h = fill(y, r);
                let mut open = 0.0;
                for k in 0..m {
                    let z = h * (f64::from(k) + 0.5) / f64::from(m);
                    let x = 30.0 + z * tan;
                    let both = ((x + w).min(31.0 + q) - (x - w).max(31.0 - q)).max(0.0);
                    open += 2.0 * w - both;
                }
                sum += 2.0 * q * (top - h).max(0.0) - open * h / f64::from(m) - 2.0 * w * 20.0;
            }
            let volume = STEP + 60.0 * r * r * (1.0 - PI / 4.0) + sum * d;
            let what = format!("leaning {lean}, boss {top} high");
            let made =
                fillet(&b, &[p3(2.0, 0.0, 0.0)], r).unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            close(vol(&made), volume, 1e-7, &what);
        }
    }
}

/// The step with the hole of 1 and a boss `top` high at `at` whose radius at height `z` is
/// `1 + z slope`, rounded with `r`: strips along `x`, each cut into slices.
fn leaning_volume(r: f64, at: [f64; 2], top: f64, slope: f64) -> f64 {
    let (n, m) = (16000, 60);
    let d = 7.0 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let y = -7.0 + (f64::from(i) + 0.5) * d;
        let (h, q) = (fill(y, r), half(y, -3.0, 1.0));
        let boss = |z: f64| half(y, at[1], (1.0 + z * slope).max(0.0));
        let slices = |from: f64, to: f64, of: &dyn Fn(f64) -> f64| {
            let dz = (to - from).max(0.0) / f64::from(m);
            (0..m)
                .map(|k| of(from + (f64::from(k) + 0.5) * dz) * dz)
                .sum::<f64>()
        };
        let open = |z: f64| {
            let [a, b] = [at[0] - boss(z), at[0] + boss(z)];
            2.0 * q - ((30.0 + q).min(b) - (30.0 - q).max(a)).max(0.0)
        };
        sum += slices(h, top, &|z| 2.0 * boss(z)) - slices(0.0, h, &open) - 40.0 * q;
    }
    STEP + 60.0 * r * r * (1.0 - PI / 4.0) + sum * d
}

/// Rounds that reach a little way over the hole of 1 at `y = -3` or the boss across it, and that just
/// touch the hole's far side, with 0.1 to either side.
const OVER_AND_TOUCHING: [f64; 9] = [1.5, 1.9, 2.4, 2.5, 3.4, 3.9, 4.0, 4.1, 6.0];

/// Rounds `b` with each of [`OVER_AND_TOUCHING`]: up to `built` it is the volume `want`; wider, it is that or
/// refused, by a name and not as a defect or a spent budget.
fn right_or_refused(b: &Brep, built: f64, want: impl Fn(f64) -> f64, what: &str) {
    full_clean(b, what);
    for r in OVER_AND_TOUCHING {
        let what = format!("{what}, round {r}");
        match fillet(b, &[p3(2.0, 0.0, 0.0)], r) {
            Ok(made) => {
                full_clean(&made, &what);
                close(vol(&made), want(r), 1e-7, &what);
            }
            Err(e) => {
                assert!(r > built, "{what}: {e}");
                let kind = e.kind();
                assert!(
                    matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
                    "{what}: {e}"
                );
            }
        }
    }
}

/// A boss tapered in, or out, across the hole: the hole goes up through the fill beside it. Where fill lies
/// on the boss, a round over 3.9 at the low one, there is no telling how the boss's walls go on, and the round
/// is refused by name.
#[test]
fn a_leaning_boss_across_a_hole_is_right_or_refused() {
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
    for top in [0.5, 5.0] {
        for degrees in [-5.0_f64, 5.0] {
            let a = degrees.to_radians();
            let slope = fmath::sin(a) / fmath::cos(a);
            // the boss beside the hole, on its far side and on its near one
            for at in [[31.0, -3.0], [30.0, -4.5], [30.0, -1.9]] {
                let what = format!("walls at {degrees} degrees, {top} high, at {at:?}");
                let boss = cone(at, [1.0, 1.0 + top * slope], [0.0, top]);
                let volume = |r: f64| leaning_volume(r, at, top, slope);
                let built = if top < 1.0 { 3.9 } else { 6.0 };
                right_or_refused(&union(&holed, &boss), built, volume, &what);
            }
        }
    }
}

/// The rows of issue 3342: the round's edge just touches the hole's far side, beside a boss that leans in, or
/// out, by 5 degrees from its foot.
#[test]
fn a_round_that_touches_a_hole_past_a_leaning_boss_does_not_close_it() {
    let low = union(
        &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
        &block([0.0, 0.0, -20.0], [60.0, 20.0, 6.0]),
    );
    let holed = cut(&low, &post([30.0, -3.0], 2.5, [-30.0, 10.0], 0.0));
    let slope = fmath::sin(5.0_f64.to_radians()) / fmath::cos(5.0_f64.to_radians());
    for (slope, rows) in [
        (-slope, [(5.4, 79182.392), (5.5, 79195.648)]),
        (slope, [(5.4, 79187.525), (5.5, 79200.778)]),
    ] {
        let boss = cone([28.5, -4.0], [1.5, 1.5 + 2.5 * slope], [0.0, 2.5]);
        let b = union(&holed, &boss);
        full_clean(&b, "the part");
        for (r, want) in rows {
            right_within(&b, r, want, 1e-8, &format!("slope {slope}, round {r}"));
        }
    }
}

/// Leaning bosses of more shapes, bored and not, beside a through and a blind hole: each round is what the
/// hole and the boss make of a step rounded before them.
#[test]
fn a_round_goes_round_leaning_bosses_as_if_it_was_made_first() {
    let slant = |lean: f64| {
        let at = frame(
            p3(30.2, -2.5, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let side = polygon(&[[0.0, 0.0], [2.0, 0.0], [2.0 + lean, 5.0], [lean, 5.0]]);
        extrude_on(&at, side, vec![], 0.0, 1.1)
    };
    // a post that leans by 10 degrees
    let (s, c) = (
        fmath::sin(10.0_f64.to_radians()),
        fmath::cos(10.0_f64.to_radians()),
    );
    let at = frame(
        p3(31.0 - 4.0 * s / c, -3.0, -4.0),
        Vec3::new(s, 0.0, c),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let long = with_cx(|cx| scx_make::cylinder(&at, mm(1.0), mm(12.0), cx))
        .unwrap()
        .body;
    let long = cut(&long, &block([0.0, -20.0, -10.0], [60.0, 20.0, 0.0]));
    let leaning = cut(&long, &block([0.0, -20.0, 5.0], [60.0, 20.0, 20.0]));
    let on = [31.0, -3.0];
    let bore = |x: f64, floor: f64| Some(post([x, -3.0], 0.2, [floor, 9.0], 20.0));
    let bosses = [
        ("a cone", cone(on, [1.0, 0.2], [0.0, 5.0]), None),
        (
            "a cone, bored",
            cone(on, [1.0, 0.8], [0.0, 5.0]),
            bore(31.4, 0.3),
        ),
        (
            "a cone, bored over the mouth",
            cone(on, [1.0, 0.8], [0.0, 5.0]),
            bore(30.5, 0.0),
        ),
        (
            "a post on a cone",
            union(
                &cone(on, [1.0, 0.6], [0.0, 0.3]),
                &post(on, 0.6, [0.3, 5.0], 0.0),
            ),
            None,
        ),
        ("a slanted block", slant(0.8), None),
        ("a block slanted off", slant(-0.8), None),
        ("a leaning post", leaning, None),
    ];
    for deep in [30.0, 6.0] {
        let hole = post([30.0, -3.0], 1.0, [-deep, 10.0], 0.0);
        for (name, boss, bore) in &bosses {
            let all = |of: &Brep| {
                let b = union(&cut(of, &hole), boss);
                bore.iter().fold(b, |b, q| cut(&b, q))
            };
            let b = all(&step());
            for r in [2.5, 6.0] {
                let first = all(&fillet(&step(), &[p3(2.0, 0.0, 0.0)], r).unwrap());
                let what = format!("{name}, a hole {deep} deep, round {r}");
                right_within(&b, r, vol(&first), 1e-8, &what);
            }
        }
    }
}

/// A boss that spreads over all of a hole's mouth: a hole through the plate goes up to it, a blind one, which the
/// fill would shut in, is refused by name.
#[test]
fn a_round_under_a_boss_that_spreads_over_the_mouth_opens_a_through_hole_alone() {
    let slope = fmath::sin(20.0_f64.to_radians()) / fmath::cos(20.0_f64.to_radians());
    let boss = cone([31.0, -3.0], [1.0, 1.0 + 5.0 * slope], [0.0, 5.0]);
    let all = |of: &Brep, deep: f64| {
        let hole = post([30.0, -3.0], 1.0, [-deep, 10.0], 0.0);
        union(&cut(of, &hole), &boss)
    };
    let r = 4.0;
    let first = fillet(&step(), &[p3(2.0, 0.0, 0.0)], r).unwrap();
    right_within(
        &all(&step(), 30.0),
        r,
        vol(&all(&first, 30.0)),
        1e-8,
        "through",
    );
    let e = fillet(&all(&step(), 6.0), &[p3(2.0, 0.0, 0.0)], r).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    assert!(
        e.to_string().contains("make the round before the cut"),
        "{e}"
    );
}

/// What a bore of `q` about `y` from `floor` up takes of the boss `top` high and of the fill of the
/// round of `r` over it: the bore is open through the fill.
fn bore_volume(y: f64, q: f64, [floor, top]: [f64; 2], r: f64) -> f64 {
    let n = 200_000;
    let d = 2.0 * q / f64::from(n);
    (0..n)
        .map(|i| {
            let at = y - q + (f64::from(i) + 0.5) * d;
            2.0 * half(at, y, q) * (fill(at, r).max(top) - floor) * d
        })
        .sum()
}

/// A blind bore down the boss's top goes up through the fill as the hole beside the boss does: under a
/// low boss, whose top and bore the fill covers, and a high one, at two turns of the seams.
#[test]
fn a_round_goes_round_a_bored_boss_across_a_hole() {
    let at = [31.0, -3.0];
    for turns in [[0.0, 0.0], [40.0, 130.0]] {
        for top in [0.5, 5.0] {
            let down = post([31.4, -3.0], 0.2, [0.5 * top, top + 1.0], turns[1]);
            let b = cut(&bossed(at, top, turns), &down);
            for r in OVER_AND_TOUCHING.into_iter().chain([9.0]) {
                let want = bossed_volume(at, top, r) - bore_volume(-3.0, 0.2, [0.5 * top, top], r);
                let what = format!("bored, {top} high, seams at {turns:?}, round {r}");
                right(&b, r, want, &what);
            }
        }
    }
}

/// Other bores down the boss: two, one with a counterbore, a square pocket, one into the plate, and one that
/// comes out over the hole's mouth, which the hole beside the boss goes up through. Each is what the same
/// bore cut out of the rounded part leaves. One across the mouth's edge, with a counterbore over the mouth,
/// or out through the plate is refused by name where the fill reaches the mouth.
#[test]
fn a_round_goes_round_a_boss_with_other_bores_or_is_refused() {
    let at = |x: f64, q: f64, floor: f64| post([x, -3.0], q, [floor, 6.0], 0.0);
    let kept = [
        (
            "two",
            union(
                &at(31.5, 0.2, 0.2),
                &post([31.2, -3.6], 0.15, [0.1, 6.0], 0.0),
            ),
        ),
        (
            "counterbored",
            union(&at(31.4, 0.15, 0.1), &at(31.4, 0.35, 0.3)),
        ),
        ("square", block([31.2, -3.3, 0.2], [31.6, -2.8, 6.0])),
        ("into the plate", at(31.5, 0.2, -3.0)),
        ("over the mouth", at(30.5, 0.2, 0.0)),
        ("wide, over the mouth", at(30.5, 0.45, 0.0)),
    ];
    let refused = [
        ("across the mouth's edge", at(31.0, 0.2, -3.0)),
        (
            "counterbored over the mouth",
            union(&at(30.5, 0.15, 0.0), &at(30.5, 0.3, 0.3)),
        ),
        ("out through the plate", at(31.5, 0.2, -30.0)),
    ];
    let of = |b: &Brep, r: f64| fillet(b, &[p3(2.0, 0.0, 0.0)], r);
    for top in [0.5, 5.0] {
        let b = bossed([31.0, -3.0], top, [0.0, 0.0]);
        for r in [1.9, 2.5, 6.0] {
            let whole = of(&b, r).unwrap();
            for (name, tool) in &kept {
                let what = format!("{name}, {top} high, round {r}");
                right(&cut(&b, tool), r, vol(&cut(&whole, tool)), &what);
            }
            for (name, tool) in &refused {
                let what = format!("{name}, {top} high, round {r}");
                match of(&cut(&b, tool), r) {
                    Ok(made) => {
                        assert!(r < 2.0, "{what}: built");
                        close(vol(&made), vol(&cut(&whole, tool)), 2e-9, &what);
                    }
                    Err(e) => {
                        assert!(r > 2.0, "{what}: {e}");
                        assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
                        let way = "make the round before the cut";
                        assert!(e.to_string().contains(way), "{what}: {e}");
                    }
                }
            }
        }
    }
}

/// Bores that end where neither the hole beside the boss nor a cut straight up from the boss's end opens them:
/// through an arm over the plate, over the mouth, or half over each, up into an arm's or the boss's own
/// underside, twice in the one top, slanting, and into the hole's wall. Each is refused by name.
#[test]
fn a_round_does_not_close_a_bore_that_ends_elsewhere() {
    let tube = |from: Point3, to: Point3, q: f64| {
        let d = to - from;
        // square to every one of them
        let across = if d.y == 0.0 { Vec3::Y } else { Vec3::X };
        let at = frame(from, d * (1.0 / d.length()), across);
        with_cx(|cx| scx_make::cylinder(&at, mm(q), mm(d.length()), cx))
            .unwrap()
            .body
    };
    let up = |x: f64, floor: f64| post([x, -3.0], 0.15, [floor, 9.0], 30.0);
    let none = bossed([31.0, -3.0], 5.0, [0.0, 0.0]);
    let mut parts: Vec<(String, Brep)> = Vec::new();
    for top in [0.7, 5.0] {
        let b = bossed([31.0, -3.0], top, [0.0, 0.0]);
        // arms from the boss over the plate and over the mouth
        let out = union(&b, &block([31.5, -3.3, 0.4], [34.0, -2.7, 0.7]));
        let over = union(&b, &block([28.0, -3.3, 0.4], [30.5, -2.7, 0.7]));
        let rows = [
            ("through an arm over the plate", &out, up(33.0, 0.1)),
            ("through an arm over the mouth", &over, up(29.6, 0.1)),
            ("through an arm over the mouth's edge", &over, up(29.0, 0.1)),
            (
                "up into an arm",
                &out,
                post([33.0, -3.0], 0.15, [0.2, 0.6], 30.0),
            ),
            (
                "up into the boss over the mouth",
                &b,
                post([30.5, -3.0], 0.15, [-0.2, 0.3], 30.0),
            ),
            (
                "slanting",
                &b,
                tube(p3(31.0, -3.0, 0.2), p3(31.6, -3.0, top + 1.0), 0.12),
            ),
            (
                "into the hole's wall",
                &b,
                tube(
                    p3(30.8, -3.0, -1.0),
                    p3(31.2 + 0.1 * top, -3.0, top + 1.0),
                    0.1,
                ),
            ),
        ];
        for (name, b, tool) in rows {
            parts.push((format!("{name}, {top} high"), cut(b, &tool)));
        }
    }
    let twice = [
        post([31.3, -3.4], 0.12, [4.0, 9.0], 0.0),
        post([31.3, -2.6], 0.12, [4.0, 9.0], 0.0),
        tube(p3(31.3, -3.4, 4.0), p3(31.3, -2.6, 4.0), 0.12),
    ];
    let twice = union(&union(&twice[0], &twice[1]), &twice[2]);
    parts.push(("twice in the one top".into(), cut(&none, &twice)));
    for (name, part) in &parts {
        full_clean(part, name);
        for r in [2.5, 6.0] {
            let what = format!("{name}, round {r}");
            let e = fillet(part, &[p3(2.0, 0.0, 0.0)], r).err();
            let e = e.unwrap_or_else(|| panic!("{what}: built"));
            assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
            let way = "make the round before the cut";
            assert!(e.to_string().contains(way), "{what}: {e}");
        }
    }
}

/// A blind bore in a low step of the boss, with a higher part of it hanging over the bore: the bore goes up through
/// the fill over the step, and not into what hangs there.
#[test]
fn a_bore_under_a_shelf_of_the_boss_goes_up_through_the_fill_alone() {
    let b = bossed([31.0, -3.0], 5.0, [0.0, 0.0]);
    for shelf in [1.4, 3.0] {
        let slotted = cut(&b, &block([31.3, -5.0, 0.7], [33.0, 0.0, shelf]));
        let bore = post([31.6, -3.0], 0.12, [0.3, shelf], 0.0);
        for r in [2.5, 4.0, 6.0] {
            let whole = fillet(&slotted, &[p3(2.0, 0.0, 0.0)], r).unwrap();
            let what = format!("a shelf at {shelf}, round {r}");
            right(&cut(&slotted, &bore), r, vol(&cut(&whole, &bore)), &what);
        }
    }
}

/// Whether `e` says that the fill would close a cut.
fn sealed(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::Kept {
            cause: KeepError::SealedCut { .. },
            ..
        }
    )
}

/// A pocket 0.6 wide in the boss's side: where the fill keeps out of it the part is the one without the pocket
/// less what the pocket takes, and where the fill stands in its mouth the round is refused by name. It was
/// filled, or closed with a hollow left in it, with no word of either.
#[test]
fn a_round_does_not_fill_a_pocket_in_the_side_of_a_boss_across_a_hole() {
    let low = union(
        &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
        &block([0.0, 0.0, -20.0], [60.0, 20.0, 6.0]),
    );
    let holed = cut(&low, &post([30.0, -3.0], 2.5, [-30.0, 9.0], 0.0));
    let plain = union(&holed, &post([28.5, -4.0], 1.5, [0.0, 2.5], 0.0));
    let bored = cut(&plain, &post([28.5, -4.0], 0.5, [1.0, 9.0], 0.0));
    let edge = [p3(2.0, 0.0, 0.0)];
    // the fill is as high as this at the boss's side to the wall, 2.5 from it
    let high = |r: f64| fill(-2.5, r);
    for (what, floor, pocket) in [
        // the lowest the fill may not reach; none reaches these two
        ("away", None, block([26.5, -4.3, 0.5], [27.5, -3.7, 1.1])),
        ("over", None, block([29.4, -4.3, 0.5], [30.4, -3.7, 1.1])),
        (
            "to the wall",
            Some(0.5),
            block([28.2, -3.0, 0.5], [28.8, -2.0, 1.1]),
        ),
        (
            "to the wall, low",
            Some(0.2),
            block([28.2, -3.0, 0.2], [28.8, -2.0, 0.6]),
        ),
    ] {
        for (how, whole) in [("plain", &plain), ("bored", &bored)] {
            let part = cut(whole, &pocket);
            let takes = vol(whole) - vol(&part);
            // just under and just over 3.7 and 4.581, where the fill comes up to 0.2 and to 0.5
            for r in [0.3, 1.5, 2.5, 3.67, 3.73, 4.0, 4.55, 4.61, 5.4, 5.5, 5.6] {
                let what = format!("{how}, pocket {what}, round {r}");
                let made = fillet(&part, &edge, r);
                if floor.is_some_and(|z| high(r) > z) {
                    let e = made.map(|b| vol(&b)).expect_err(&what);
                    assert!(sealed(&e), "{what}: {e}");
                } else {
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                    full_clean(&made, &what);
                    assert_eq!(shells(&made), 1, "{what}");
                    let want = vol(&fillet(whole, &edge, r).unwrap()) - takes;
                    close(vol(&made), want, 2e-9, &what);
                }
            }
        }
    }
}

/// A leaning boss lower than the fill over the mouth is refused by name whatever its top is, as with a flat one:
/// how its walls go on through the fill on it is not told. Where it stands out of the fill, or the fill keeps off
/// the mouth, the round goes round it. The fill is 0.127 high at the hole's middle at 4, and 0.804 at 6.
#[test]
fn a_leaning_boss_under_the_fill_is_refused_by_name_whatever_its_top() {
    // seen along y: from x 30.2 to 32.2, its top rising from the first height to the other
    let tilted = |lo: f64, hi: f64| {
        let at = frame(
            p3(0.0, -2.5, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        extrude_on(
            &at,
            polygon(&[[30.2, 0.0], [32.2, 0.0], [32.2, hi], [30.2, lo]]),
            vec![],
            0.0,
            1.1,
        )
    };
    let edge = [p3(2.0, 0.0, 0.0)];
    let hole = |b: &Brep| cut(b, &post([30.0, -3.0], 1.0, [-30.0, 20.0], 0.0));
    for (lo, hi, buried) in [(0.3, 0.5, true), (0.49, 0.5, true), (1.0, 3.0, false)] {
        let boss = tilted(lo, hi);
        for r in [2.5, 4.0, 6.0] {
            let what = format!("top from {lo} to {hi}, round {r}");
            let made = fillet(&union(&hole(&step()), &boss), &edge, r);
            if buried && r > 5.0 {
                let e = made.map(|b| vol(&b)).expect_err(&what);
                assert!(sealed(&e), "{what}: {e}");
            } else {
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                full_clean(&made, &what);
                let first = union(&hole(&fillet(&step(), &edge, r).unwrap()), &boss);
                close(vol(&made), vol(&first), 2e-9, &what);
            }
        }
    }
}

/// A low top under a tall part of the same boss, sloping or flat. Beside a boss that leans anywhere, how the fill goes on
/// over it is not told, so a round whose fill covers its upper end is refused by name and never opens the hole over the
/// slope. A slope that starts at the foot, or whose upper end is out of the fill, is a wall, and the hole goes up beside it.
#[test]
fn a_low_sloping_top_beside_a_tall_part_of_the_boss_is_refused_by_name() {
    let at = frame(
        p3(30.2, -2.5, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let edge = [p3(2.0, 0.0, 0.0)];
    let low = |from: f64, to: f64, lean: f64| {
        let side = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0 + lean, 8.0],
            [0.4 + lean, 8.0],
            [0.4, to],
        ];
        let mut side = side.to_vec();
        if from > 0.0 {
            side.push([0.0, from]);
        }
        extrude_on(&at, polygon(&side), vec![], 0.0, 1.1)
    };
    for deep in [30.0, 6.0] {
        let hole = |b: &Brep| cut(b, &post([30.0, -3.0], 1.0, [-deep, 20.0], 0.0));
        for (from, to, lean, top) in [
            (0.2, 0.3, 0.0, true),
            (0.3, 0.2, 0.0, true),
            (0.25, 0.2501, 0.0, true),
            (0.2, 0.3, 0.3, true),
            (0.25, 0.25, 0.3, true),
            (0.0, 0.3, 0.0, false),
            (3.2, 3.3, 0.0, false),
        ] {
            let boss = low(from, to, lean);
            for r in [2.5, 4.0, 6.0, 9.0] {
                let what = format!("from {from} to {to}, lean {lean}, {deep} deep, round {r}");
                let made = fillet(&union(&hole(&step()), &boss), &edge, r);
                // the fill's height at the boss's near side, 2.5 from the wall
                let fill = r - f64::sqrt(r * r - (r - 2.5) * (r - 2.5));
                if top && from.max(to) < fill {
                    let e = made.map(|b| vol(&b)).expect_err(&what);
                    assert!(sealed(&e), "{what}: {e}");
                    continue;
                }
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                full_clean(&made, &what);
                let first = union(&hole(&fillet(&step(), &edge, r).unwrap()), &boss);
                close(vol(&made), vol(&first), 2e-9, &what);
            }
        }
    }
}

/// [`full_clean`] of a body with a pointed cone. The full check leaves the cone's face undecided against the two faces
/// it meets in the round, and does so too where the round is made first. Nothing else may be open.
fn clean_but_at_a_cone(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    let on_cone = |f| (b.face(f)).is_some_and(|f| matches!(f.surface(), Surface::Cone(_)));
    let known = |u: &Undecided| matches!(*u, Undecided::SsiRefused { a, b, .. } if on_cone(a) || on_cone(b));
    assert!(
        found.list.is_empty() && found.undecided.len() <= 2 && found.undecided.iter().all(known),
        "{what}: {found:?}"
    );
    assert_eq!(found.class, Class::Solid, "{what}");
}

/// Bosses whose walls all start at the foot and meet above it, at a ridge, a corner or a tip over the mouth: they
/// end there as one with a top does, so a low one is refused by name, and one that stands out of the fill is built.
#[test]
fn a_wedge_a_pyramid_and_a_pointed_cone_under_the_fill_are_refused_by_name() {
    let along_y = frame(
        p3(0.0, -2.5, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    // seen along y, from x 30.2 to 32.2
    let wedge = |h: f64, foot: f64| {
        let mut side = vec![[30.2, 0.0], [32.2, 0.0], [32.2, h]];
        if foot > 0.0 {
            side.push([30.2, foot]);
        }
        extrude_on(&along_y, polygon(&side), vec![], 0.0, 1.1)
    };
    // the roof over x 30.2 to 32.2 with its ridge at x 30.6, sloped off to both of its ends at y -2.5 and -3.6
    let pyramid = |h: f64| {
        let roof = polygon(&[[30.2, 0.0], [32.2, 0.0], [30.6, h]]);
        let roof = extrude_on(&along_y, roof, vec![], 0.0, 1.1);
        let along_x = frame(
            p3(30.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        );
        [-2.5_f64, -3.6].iter().fold(roof, |roof, &end| {
            let out = end + (end + 3.05).signum();
            // the sloped side goes through the foot's edge and the tip at y -3.05
            let past = |z: f64| end + (-3.05 - end) * z / h;
            let off = [
                [end, 0.0],
                [past(2.0 * h), 2.0 * h],
                [out, 2.0 * h],
                [out, 0.0],
            ];
            let off = if out > end {
                polygon(&[off[0], off[3], off[2], off[1]])
            } else {
                polygon(&off)
            };
            cut(&roof, &extrude_on(&along_x, off, vec![], 0.0, 3.0))
        })
    };
    let cone = |h: f64| {
        let at = frame(p3(30.5, -3.0, 0.0), Vec3::Z, Vec3::X);
        with_cx(|cx| scx_make::cone(&at, [mm(0.8), mm(0.0)], mm(h), cx))
            .unwrap()
            .body
    };
    let edge = [p3(2.0, 0.0, 0.0)];
    let hole = |b: &Brep| cut(b, &post([30.0, -3.0], 1.0, [-30.0, 20.0], 0.0));
    let cases = [
        ("a wedge", wedge(0.5, 0.0), wedge(8.0, 0.0)),
        ("a wedge on a step", wedge(0.5, 0.01), wedge(8.0, 0.01)),
        ("a pyramid", pyramid(0.3), pyramid(8.0)),
        ("a pointed cone", cone(0.3), cone(8.0)),
    ];
    for (what, low, high) in cases {
        for (boss, is_low) in [(low, true), (high, false)] {
            for r in [6.0, 9.0] {
                let what = format!("{what}, low {is_low}, round {r}");
                let made = fillet(&union(&hole(&step()), &boss), &edge, r);
                if is_low {
                    let e = made.map(|b| vol(&b)).expect_err(&what);
                    assert!(sealed(&e), "{what}: {e}");
                } else {
                    let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                    if what.starts_with("a pointed cone") {
                        clean_but_at_a_cone(&made, &what);
                    } else {
                        full_clean(&made, &what);
                    }
                    let first = union(&hole(&fillet(&step(), &edge, r).unwrap()), &boss);
                    close(vol(&made), vol(&first), 2e-9, &what);
                }
            }
        }
    }
}

/// Low bosses with no corner above the foot, half a rod lying on the plate and a cap of a ball: there is no upper end
/// of a wall to ask, and the fill lies on them.
#[test]
fn a_lying_rod_and_a_cap_under_the_fill_are_refused_by_name() {
    let under = block([20.0, -20.0, -9.0], [40.0, 20.0, 0.0]);
    let rod = |from: Point3, along: Vec3, r: f64| {
        let at = frame(from, along, Vec3::Z);
        let rod = with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(2.4), cx));
        cut(&rod.unwrap().body, &under)
    };
    let ball = {
        let at = frame(p3(30.6, -3.0, -0.7), Vec3::Z, Vec3::X);
        with_cx(|cx| scx_make::sphere(&at, mm(1.0), cx))
            .unwrap()
            .body
    };
    // the wedge's ridge stands out of the fill, and the half cone in front of it does not
    let wedge = {
        let at = frame(
            p3(30.2, -2.5, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let side = polygon(&[[1.2, 0.0], [3.0, 0.0], [2.2, 8.0]]);
        extrude_on(&at, side, vec![], 0.0, 1.1)
    };
    let low = {
        let at = frame(p3(30.6, -3.3, 0.0), Vec3::X, Vec3::Z);
        let cone = with_cx(|cx| scx_make::cone(&at, [mm(0.3), mm(0.25)], mm(1.0), cx));
        cut(&cone.unwrap().body, &under)
    };
    let edge = [p3(2.0, 0.0, 0.0)];
    let hole = |b: &Brep| cut(b, &post([30.0, -3.0], 1.0, [-30.0, 20.0], 0.0));
    for (what, boss) in [
        (
            "a rod along the edge",
            rod(p3(30.2, -3.0, 0.0), Vec3::X, 0.3),
        ),
        (
            "a rod across the edge",
            rod(p3(30.6, -4.5, 0.0), Vec3::Y, 0.3),
        ),
        ("a cap of a ball", cut(&ball, &under)),
        ("a tall wedge with a low half cone", union(&wedge, &low)),
    ] {
        let part = union(&hole(&step()), &boss);
        full_clean(&part, what);
        for r in [6.0, 9.0] {
            let what = format!("{what}, round {r}");
            let e = fillet(&part, &edge, r).map(|b| vol(&b)).expect_err(&what);
            assert!(sealed(&e), "{what}: {e}");
        }
    }
}

/// A block that leans far out of the hole's outline: over the mouth it is under the fill of 9 all the way. One whose
/// top is above the fill does not end there, so the hole goes up beside it as beside one that leans less. The fill
/// of 9 is 2.78 high at the top's near edge, over the one 2.5 high: that one ends under it and is refused.
#[test]
fn a_block_that_leans_out_of_the_mouth_under_the_fill_is_no_low_boss() {
    let at = frame(
        p3(30.2, -2.5, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let edge = [p3(2.0, 0.0, 0.0)];
    let hole = |b: &Brep| cut(b, &post([30.0, -3.0], 1.0, [-30.0, 20.0], 0.0));
    for top in [2.5, 5.0] {
        let side = polygon(&[[0.0, 0.0], [2.0, 0.0], [5.0, top], [3.0, top]]);
        let boss = extrude_on(&at, side, vec![], 0.0, 1.1);
        for r in [4.0, 6.0, 9.0] {
            let what = format!("top {top}, round {r}");
            let made = fillet(&union(&hole(&step()), &boss), &edge, r);
            if top < 9.0 - f64::sqrt(81.0 - 6.5 * 6.5) && r > 8.0 {
                let e = made.map(|b| vol(&b)).expect_err(&what);
                assert!(sealed(&e), "{what}: {e}");
                continue;
            }
            let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            let first = union(&hole(&fillet(&step(), &edge, r).unwrap()), &boss);
            close(vol(&made), vol(&first), 2e-9, &what);
        }
    }
}

/// An arm high over the fill holds the boss to the wall, so that its faces run on into the part's: the blind hole
/// beside it is kept open as without the arm. A bore down such a boss is refused by name, and so is a pocket
/// in its side that the fill reaches.
#[test]
fn a_round_goes_round_a_boss_with_an_arm_to_the_wall() {
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-4.0, 1.0], 35.0));
    let arm = block([30.6, -3.4, 8.0], [31.3, 1.0, 9.0]);
    let boss = union(&holed, &post([31.0, -3.0], 1.0, [0.0, 10.0], 35.0));
    let part = union(&boss, &arm);
    let hole = |y: f64| [30.0 - half(y, -3.0, 1.0), 30.0 + half(y, -3.0, 1.0)];
    let foot = |y: f64| [31.0 - half(y, -3.0, 1.0), 31.0 + half(y, -3.0, 1.0)];
    let takes = vol(&part) - vol(&boss);
    let pocket = block([31.2, -2.7, 0.1], [31.6, -1.5, 0.35]);
    let bore = post([31.4, -3.4], 0.2, [0.5, 30.0], 35.0);
    for r in [2.5, 3.4, 4.0, 6.0] {
        let what = format!("an arm, round {r}");
        right(&part, r, want(r, 10.0, 4.0, hole, foot) + takes, &what);
        let made = fillet(&cut(&part, &pocket), &[p3(2.0, 0.0, 0.0)], r);
        // the fill is lower than the pocket where it meets the boss
        if r < 3.0 {
            let whole = fillet(&part, &[p3(2.0, 0.0, 0.0)], r).unwrap();
            let less = vol(&part) - vol(&cut(&part, &pocket));
            close(vol(&made.unwrap()), vol(&whole) - less, 2e-9, &what);
        } else {
            let e = made.map(|b| vol(&b)).expect_err(&what);
            assert!(sealed(&e), "{what}: {e}");
        }
        let e = fillet(&cut(&part, &bore), &[p3(2.0, 0.0, 0.0)], r).expect_err(&what);
        assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
    }
}

/// A square hole, a whole side of it under the boss: blind it is kept open beside the boss, and the walls of the hole
/// that only the boss's underside meets are no hole in the boss.
#[test]
fn a_round_goes_round_a_boss_over_a_whole_side_of_a_square_hole() {
    let holed = cut(&step(), &block([29.0, -4.0, -4.0], [31.0, -2.0, 1.0]));
    let hole = |y: f64| {
        if (-4.0..=-2.0).contains(&y) {
            [29.0, 31.0]
        } else {
            [0.0, 0.0]
        }
    };
    let foot = |y: f64| {
        if (-4.5..=-1.5).contains(&y) {
            [30.5, 32.0]
        } else {
            [0.0, 0.0]
        }
    };
    for top in [0.5, 5.0] {
        let b = union(&holed, &block([30.5, -4.5, 0.0], [32.0, -1.5, top]));
        for r in [2.5, 6.0] {
            let what = format!("square, {top} high, round {r}");
            right(&b, r, want(r, top, 4.0, hole, foot), &what);
        }
    }
}

/// A bridge on two feet in the band stays on the body, and a blind bore down it that ends higher than the fill
/// stays open: it was filled with no word of it.
#[test]
fn a_bore_over_the_fill_in_a_boss_on_two_feet_stays_open() {
    let bridge = cut(
        &block([28.0, -3.0, 0.0], [34.0, -1.0, 6.0]),
        &block([29.5, -5.0, -1.0], [32.5, 1.0, 4.0]),
    );
    let whole = union(&step(), &bridge);
    for floor in [1.0, 2.5, 4.0, 5.0] {
        let down = post([28.8, -2.0], 0.3, [floor, 9.0], 35.0);
        for r in [3.0] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("floor {floor}, round {r}, {proofs:?}");
                let want = vol(&cut(&rounded(&whole, r, proofs).unwrap(), &down));
                let made = rounded(&cut(&whole, &down), r, proofs);
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                full_clean(&made, &what);
                close(vol(&made), want, 1e-9, &what);
            }
        }
    }
}

/// A boss 1.2 wide about `(30, -4.4)` across the mouth of a hole about `(30, -6)`, the near end of that mouth 5 from
/// the wall: a round under 5 is clear of the mouth and stands against the boss, 3.2 from the wall.
fn past_the_mouth(top: f64) -> Brep {
    let holed = cut(&step(), &post([30.0, -6.0], 1.0, [-30.0, 1.0], 35.0));
    union(&holed, &post([30.0, -4.4], 1.2, [0.0, top], 35.0))
}

/// The fill is clear of the hole's mouth but not of the boss across it: a pocket in the boss's side to the wall was
/// filled with no word of it. It is refused by name, also where the boss runs on into the part, by an arm to the
/// wall or a bore through the plate, and where the fill is lower than the pocket it is built.
#[test]
fn a_round_clear_of_the_mouth_does_not_fill_a_pocket_in_the_boss() {
    let low = block([29.7, -3.8, 0.05], [30.3, -2.0, 0.2]);
    let round = {
        let at = frame(p3(30.0, -3.7, 0.13), Vec3::Y, Vec3::X);
        with_cx(|cx| scx_make::cylinder(&at, mm(0.1), mm(1.4), cx))
            .unwrap()
            .body
    };
    let high = block([29.7, -3.8, 0.5], [30.3, -2.0, 0.8]);
    let arm = union(
        &past_the_mouth(10.0),
        &block([29.6, -4.8, 8.0], [30.3, 1.0, 9.0]),
    );
    let through = cut(
        &past_the_mouth(4.0),
        &post([30.0, -4.6], 0.2, [-40.0, 9.0], 35.0),
    );
    let parts = [
        ("low", past_the_mouth(1.0)),
        ("high", past_the_mouth(4.0)),
        ("with an arm", arm),
        ("bored through", through),
    ];
    for (name, whole) in &parts {
        for (pocket, tool) in [
            ("square", &low),
            ("round", &round),
            ("over the fill", &high),
        ] {
            let part = cut(whole, tool);
            let what = format!("{name}, {pocket} pocket");
            full_clean(&part, &what);
            let takes = vol(whole) - vol(&part);
            // at 3.4 the fill is lower than every pocket, but sampled the round one is refused
            let least = if pocket == "round" { 4.1 } else { 3.4 };
            for r in [least, 4.5, 4.9] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{what}, round {r}, {proofs:?}");
                    let made = rounded(&part, r, proofs);
                    // these may be refused as too large a size, before the pocket is looked at
                    let too_large = *name == "bored through"
                        || proofs == Proofs::Sample
                            && (*name == "with an arm" || pocket == "round");
                    // the boss is 3.2 from the wall
                    let floor = match pocket {
                        "square" => 0.05,
                        "round" => 0.03,
                        _ => 0.5,
                    };
                    if fill(-3.2, r) > floor {
                        let e = made.map(|b| vol(&b)).expect_err(&what);
                        let named = sealed(&e) || too_large && e.kind() == ErrorKind::Refused;
                        assert!(named, "{what}: {e}");
                    } else if let (true, Err(e)) = (too_large, &made) {
                        assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
                    } else {
                        let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                        full_clean(&made, &what);
                        let plain = rounded(whole, r, proofs).unwrap();
                        close(vol(&made), vol(&plain) - takes, 2e-9, &what);
                    }
                }
            }
        }
    }
}

/// And a blind bore down that boss stays open below the fill's height, where 0.0014 of it was filled at 4.9, and
/// where it ends higher than the fill.
#[test]
fn a_round_clear_of_the_mouth_keeps_a_bore_in_the_boss_open() {
    for (top, floor) in [(0.3, 0.1), (4.0, 0.1), (4.0, 2.0), (6.0, 5.0)] {
        let down = post([30.0, -3.9], 0.2, [floor, 9.0], 70.0);
        let whole = past_the_mouth(top);
        let part = cut(&whole, &down);
        for r in [3.4, 4.1, 4.9] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{top} high from {floor}, round {r}, {proofs:?}");
                let want = vol(&cut(&rounded(&whole, r, proofs).unwrap(), &down));
                let made = rounded(&part, r, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
                full_clean(&made, &what);
                assert_eq!(shells(&made), 1, "{what}");
                close(vol(&made), want, 1e-9, &what);
            }
        }
    }
}

/// With a bore through its side, which the fill would run into.
#[test]
fn a_boss_bored_through_its_side_across_a_hole_is_refused_by_name() {
    let b = bossed([31.0, -3.0], 5.0, [0.0, 0.0]);
    let along = frame(
        p3(28.0, -3.0, 0.6),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let side = with_cx(|cx| scx_make::cylinder(&along, mm(0.2), mm(6.0), cx))
        .unwrap()
        .body;
    let b = cut(&b, &side);
    full_clean(&b, "bored through its side");
    for r in [4.0, 6.0] {
        let e = fillet(&b, &[p3(2.0, 0.0, 0.0)], r).err();
        let e = e.unwrap_or_else(|| panic!("round {r}: built"));
        assert!(
            matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
            "round {r}: {e}"
        );
    }
}

/// The round's edge just touches the hole's far side, and the boss has a blind bore down its top. The
/// hole was closed by the fill, with no word of it: 79211.4110 where 79196.9099 is right.
#[test]
fn a_round_that_touches_a_hole_past_a_bored_boss_does_not_close_it() {
    let low = union(
        &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
        &block([0.0, 0.0, -20.0], [60.0, 20.0, 6.0]),
    );
    let hole = post([30.0, -3.0], 2.5, [-30.0, 10.0], 0.0);
    let bored = |of: &Brep| {
        let boss = union(&cut(of, &hole), &post([28.5, -4.0], 1.5, [0.0, 2.5], 0.0));
        cut(&boss, &post([28.5, -4.0], 0.5, [1.0, 3.0], 0.0))
    };
    let b = bored(&low);
    full_clean(&b, "the part");
    let span = |y: f64| [30.0 - half(y, -3.0, 2.5), 30.0 + half(y, -3.0, 2.5)];
    let foot = |y: f64| [28.5 - half(y, -4.0, 1.5), 28.5 + half(y, -4.0, 1.5)];
    // the wall is 6 high here, and the bore 1.5 deep
    let volume = |r: f64| want(r, 2.5, 20.0, span, foot) - 60.0 * 20.0 * 14.0 - 0.375 * PI;
    for (r, by_hand) in [(5.4, 79183.656), (5.5, 79196.910)] {
        close(volume(r), by_hand, 1e-8, "by hand");
    }
    for r in [5.4, 5.5, 5.6] {
        right(&b, r, volume(r), &format!("round {r}"));
    }
    let first = fillet(&low, &[p3(2.0, 0.0, 0.0)], 5.5).unwrap();
    let made = bored(&first);
    full_clean(&made, "the round first");
    close(vol(&made), volume(5.5), 2e-9, "the round first");
}

/// An arm of a post beside the hole hangs over its mouth, lower than the fill: how far up the hole goes
/// is not told, and the round is refused by name. Made before the hole, as the refusal says, it is right.
#[test]
fn a_round_under_an_arm_over_the_mouth_of_a_hole_is_refused_by_name() {
    let at = [31.0, -3.0];
    let all = |of: &Brep| {
        let holed = cut(of, &post([30.0, -3.0], 1.0, [-30.0, 10.0], 0.0));
        let pair = union(&holed, &post(at, 1.0, [0.0, 0.6], 0.0));
        let post = union(&pair, &post([36.0, -3.0], 1.0, [0.0, 2.0], 0.0));
        union(&post, &block([28.0, -3.3, 0.8], [36.0, -2.7, 1.1]))
    };
    let b = all(&step());
    full_clean(&b, "the part");
    // from 2.4 up the fill reaches the mouth
    for r in OVER_AND_TOUCHING.into_iter().skip(2) {
        let e = fillet(&b, &[p3(2.0, 0.0, 0.0)], r).err();
        let e = e.unwrap_or_else(|| panic!("round {r}: built"));
        assert_eq!(e.kind(), ErrorKind::Refused, "round {r}: {e}");
        let way = "make the round before the cut";
        assert!(e.to_string().contains(way), "round {r}: {e}");
    }
    // the fill of a round of 4 is under the arm and no higher than the boss, 0.54 at its near side
    let made = all(&fillet(&step(), &[p3(2.0, 0.0, 0.0)], 4.0).unwrap());
    full_clean(&made, "the round first");
    let none = |_: f64| [0.0, 0.0];
    let foot = |y: f64| [36.0 - half(y, -3.0, 1.0), 36.0 + half(y, -3.0, 1.0)];
    // the part without the arm: the pair, and the post that holds it
    let without = |r: f64| {
        bossed_volume(at, 0.6, r) + want(r, 2.0, 0.0, none, foot) - want(r, 2.0, 0.0, none, none)
    };
    let volume = vol(&b) + without(4.0) - without(0.0);
    close(vol(&made), volume, 2e-9, "the round first");
}

/// The same arm where the round reaches the boss and not the open mouth: the hole is as it was, and the
/// round goes round the boss.
#[test]
fn a_round_short_of_the_mouth_under_an_arm_goes_round_the_boss() {
    let at = [30.0, -1.6];
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
    let pair = union(&holed, &post(at, 1.0, [0.0, 2.0], 0.0));
    let arm = union(
        &post([38.0, -3.0], 1.0, [-1.0, 2.0], 0.0),
        &block([27.0, -3.3, 0.4], [38.0, -2.7, 0.7]),
    );
    let b = union(&pair, &arm);
    full_clean(&b, "the part");
    let none = |_: f64| [0.0, 0.0];
    let boss = |y: f64| [at[0] - half(y, at[1], 1.0), at[0] + half(y, at[1], 1.0)];
    for r in [1.5, 1.9] {
        // what the round adds: beside the boss, not in it
        let added = want(r, 2.0, 0.0, none, boss) - want(0.0, 2.0, 0.0, none, boss);
        right(&b, r, vol(&b) + added, &format!("round {r}"));
    }
}

/// A turn about a leaning axis off the origin.
fn turn() -> Affine {
    Affine::rotation(p3(3.0, -5.0, 2.0), Vec3::new(0.3, -0.5, 0.8), 1.1).unwrap()
}

/// `b` moved by `turn`, and where that takes a point.
fn moved(b: &Brep, turn: Affine) -> (Brep, impl Fn(Point3) -> Point3 + use<>) {
    let doc = Document::default();
    let mut draft = b.edit();
    draft.transform(&turn, &doc).unwrap();
    let made = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let to = move |p: Point3| {
        Point3::ORIGIN
            + turn.x_axis() * p.x
            + turn.y_axis() * p.y
            + turn.z_axis() * p.z
            + turn.translation_part()
    };
    (made, to)
}

/// `b` as it stands and turned, rounded with each of `sizes` under both kinds of proofs: `want`, or
/// refused by name where `may_refuse`.
fn right_both_ways(
    b: &Brep,
    sizes: &[f64],
    may_refuse: bool,
    want: impl Fn(f64) -> f64,
    what: &str,
) {
    full_clean(b, what);
    let (turned, to) = moved(b, turn());
    let pick = p3(2.0, 0.0, 0.0);
    for &r in sizes {
        for (b, at, how) in [(b, pick, "as it stands"), (&turned, to(pick), "turned")] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{what}, {how}, round {r}, {proofs:?}");
                let ask = round_ask(vec![edge_near(b, at, 1e-6)], r);
                let settings = Settings::new().with_proofs(proofs);
                let made = with_settings(&settings, |cx| {
                    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), cx)
                });
                match made {
                    Ok(made) => {
                        full_clean(&made.done.body, &what);
                        assert_eq!(shells(&made.done.body), 1, "{what}");
                        close(vol(&made.done.body), want(r), 2e-9, &what);
                    }
                    Err(e) => assert!(
                        may_refuse
                            && matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                        "{what}: {e}"
                    ),
                }
            }
        }
    }
}

/// The round's edge on the plate runs along a straight side of the loop: exactly on it, and 1e-5 to
/// either side. On it the trace has no contact, and the hole was closed with no word of it: the bar's
/// 96259.2425 where 96258.2828 is right.
#[test]
fn a_round_whose_edge_runs_along_a_straight_side_of_the_mouth_leaves_it_open() {
    let touch = |at: f64| [at - 1e-5, at, at + 1e-5];
    // a bar across a round hole, its end 5 from the wall
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
    let hole = |y: f64| [30.0 - half(y, -3.0, 1.0), 30.0 + half(y, -3.0, 1.0)];
    // the strips end where the bar does
    let bar = |y: f64| {
        if (-5.0..=-1.0).contains(&y) {
            [29.7, 30.2]
        } else {
            [0.0, 0.0]
        }
    };
    for top in [0.3, 5.0] {
        let b = union(&holed, &block([29.7, -5.0, 0.0], [30.2, -1.0, top]));
        let volume = |r: f64| want(r, top, 20.0, hole, bar);
        right_both_ways(&b, &touch(5.0), false, volume, &format!("bar {top} high"));
    }
    // a pocket through the plate and one 4 deep, their far side 4 from the wall, alone and with a block
    // across the near side: all of it boxes, by the area under the round's arc
    let round = |r: f64| STEP + 60.0 * r * r * (1.0 - PI / 4.0);
    for (floor, deep) in [(-30.0, 20.0), (-4.0, 4.0)] {
        let open = cut(&step(), &block([28.0, -4.0, floor], [32.0, -2.0, 1.0]));
        let taken = |r: f64| 4.0 * (2.0 * deep + under(r, -2.0) - under(r, -4.0));
        let volume = |r: f64| round(r) - taken(r);
        right_both_ways(
            &open,
            &touch(4.0),
            false,
            volume,
            &format!("pocket {deep} deep"),
        );
        for top in [0.3, 5.0] {
            let b = union(&open, &block([29.5, -3.0, 0.0], [30.5, -1.2, top]));
            // the block is 1 wide: with a top under the fill, what stands out of the fill is up to where
            // the fill is as high
            let volume = |r: f64| {
                let above = (r - top).max(0.0);
                let level = -r + (r * r - above * above).sqrt();
                let to = if top < r {
                    level.clamp(-3.0, -1.2)
                } else {
                    -1.2
                };
                let out = top * (to + 3.0) - (under(r, to) - under(r, -3.0));
                round(r) - taken(r) + out + under(r, -2.0) - under(r, -3.0)
            };
            let what = format!("pocket {deep} deep, a block {top} high across it");
            right_both_ways(&b, &touch(4.0), false, volume, &what);
        }
    }
}

/// `b` 100 times as large, rounded along the wall's foot with `r` 100 times as large: `want` a million times.
fn right_when_large(b: &Brep, r: f64, want: f64, what: &str) {
    let what = format!("{what}, round {r}, 100 times as large");
    let (large, _) = moved(b, Affine::uniform_scaling(Point3::ORIGIN, 100.0).unwrap());
    let made =
        fillet(&large, &[p3(200.0, 0.0, 0.0)], 100.0 * r).unwrap_or_else(|e| panic!("{what}: {e}"));
    full_clean(&made, &what);
    assert_eq!(shells(&made), 1, "{what}");
    close(vol(&made) * 1e-6, want, 2e-9, &what);
}

/// The boss over the mouth's near side, over its far side and only touching it, on a part of six metres:
/// what the mouth is moved out by is a part of the lengths there, not one length for all parts, which
/// left a plate of 0.0006 beside a boss of 200 and no Boolean that finishes.
#[test]
fn a_round_goes_round_a_boss_across_a_hole_on_a_large_part() {
    for (at, top) in [
        ([30.0, -1.6], 0.3),
        ([30.5, -1.8], 2.0),
        ([31.0, -3.0], 5.0),
    ] {
        let b = bossed(at, top, [0.0, 0.0]);
        for r in [2.0, 2.5, 4.0, 6.0] {
            let what = format!("boss at {at:?}, {top} high");
            right_when_large(&b, r, bossed_volume(at, top, r), &what);
        }
    }
    let beside = 0.5_f64.sqrt() * 2.0;
    let at = [30.0 + beside, -3.0 + beside];
    let b = bossed(at, 0.3, [0.0, 0.0]);
    for r in [1.0, 2.0] {
        right_when_large(
            &b,
            r,
            bossed_volume(at, 0.3, r),
            "a boss that touches the hole",
        );
    }
}

/// A wall longer than the hole is wide stands over its mouth, on both sides of it, and two bosses stand
/// across one hole. The wall's sides lie between two strips of the sum.
#[test]
fn a_round_goes_round_a_wall_over_a_hole_and_two_bosses_across_one() {
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
    let hole = |y: f64| [30.0 - half(y, -3.0, 1.0), 30.0 + half(y, -3.0, 1.0)];
    for top in [0.3, 5.0] {
        let b = union(&holed, &block([28.0, -2.91, 0.0], [32.0, -1.2, top]));
        let over = |y: f64| {
            let on = (-2.91..=-1.2).contains(&y);
            if on { [28.0, 32.0] } else { [0.0, 0.0] }
        };
        let volume = |r: f64| want(r, top, 20.0, hole, over);
        right_both_ways(&b, &[2.5, 4.5], false, volume, &format!("wall {top} high"));

        let posts = [29.0, 31.0].map(|x| post([x, -3.0], 0.6, [0.0, top], 0.0));
        let b = union(&union(&holed, &posts[0]), &posts[1]);
        let one = |x: f64| move |y: f64| [x - half(y, -3.0, 0.6), x + half(y, -3.0, 0.6)];
        let volume = |r: f64| {
            want(r, top, 20.0, hole, one(29.0)) + want(r, top, 20.0, hole, one(31.0))
                - want(r, top, 20.0, hole, |_| [0.0, 0.0])
        };
        right_both_ways(
            &b,
            &[3.0, 5.0],
            false,
            volume,
            &format!("bosses {top} high"),
        );
    }
}

/// The wall ends over the middle of the hole and of the boss: the fill ends there, flat.
#[test]
fn a_round_along_a_wall_that_ends_over_a_hole_goes_round_the_boss_across_it() {
    let wall = |to: f64| {
        union(
            &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
            &block([0.0, 0.0, -20.0], [to, 20.0, 20.0]),
        )
    };
    for to in [30.0, 30.5, 31.0] {
        let holed = cut(&wall(to), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
        for top in [0.3, 5.0] {
            let b = union(&holed, &post([31.0, -3.0], 1.0, [0.0, top], 0.0));
            let clip = |c: f64| {
                move |y: f64| {
                    let h = half(y, -3.0, 1.0);
                    [(c - h).min(to), (c + h).min(to)]
                }
            };
            let volume = |r: f64| {
                // what of the boss and of the hole lies past the wall's end has no fill over it
                let past = |c: f64| {
                    let d = (to - c).clamp(-1.0, 1.0);
                    fmath::acos(d) - d * (1.0 - d * d).sqrt()
                };
                want(r, top, 20.0, clip(30.0), clip(31.0))
                    - (60.0 - to) * 400.0
                    - (60.0 - to) * r * r * (1.0 - PI / 4.0)
                    + top * past(31.0)
                    - 20.0 * past(30.0)
            };
            let what = format!("wall to {to}, boss {top} high");
            right_both_ways(&b, &[2.5, 4.5], false, volume, &what);
        }
    }
}

/// Rounds whose radius grows along the edge, over a hole with a boss across it (issue 3342): the envelope of
/// the balls, and circles square to the edge. The volumes are sums of the fill's height over the plate, apart
/// from the kernel.
#[test]
fn a_varying_round_goes_round_a_boss_across_a_hole() {
    let wall = union(
        &block([0.0, -40.0, -20.0], [60.0, 20.0, 0.0]),
        &block([0.0, 0.0, -20.0], [60.0, 20.0, 12.0]),
    );
    let holed = cut(&wall, &post([30.0, -3.0], 2.5, [-30.0, 1.0], 0.0));
    let b = union(&holed, &post([28.5, -4.0], 1.5, [0.0, 2.5], 0.0));
    let (turned, to) = moved(&b, turn());
    for (radii, want) in [
        ([3.101999, 5.501999], [86260.9939, 86261.1164]),
        ([4.201999, 6.601999], [86391.1125, 86391.3025]),
        ([4.301999, 6.701999], [86404.3672, 86404.5640]),
        ([4.401999, 6.801999], [86417.8606, 86418.0644]),
        ([5.301999, 7.701999], [86550.1479, 86550.4206]),
    ] {
        let stands = |p: Point3| p;
        let ways: [(&Brep, &dyn Fn(Point3) -> Point3); 2] = [(&b, &stands), (&turned, &to)];
        // the turned part once: that takes the time
        for (b, to) in ways.into_iter().take(if radii[0] < 4.0 { 2 } else { 1 }) {
            for (round, want, proofs) in [
                (LawRound::RollingBall, want[0], Proofs::Prove),
                (LawRound::RollingBall, want[0], Proofs::Sample),
                (LawRound::CrossSection, want[1], Proofs::Prove),
                (LawRound::CrossSection, want[1], Proofs::Sample),
            ] {
                let what = format!("radii {radii:?}, {round:?}, {proofs:?}");
                let edge = edge_near(b, to(p3(2.0, 0.0, 0.0)), 1e-6);
                let from = (b.edge(edge).unwrap().ends().into_iter())
                    .find(|&v| {
                        (b.vertex(v).unwrap().point() - to(p3(0.0, 0.0, 0.0))).length() < 1e-6
                    })
                    .unwrap();
                let law = EdgeLaw::new(Measure::Radius, round, &radii.map(mm), from);
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Law(Arc::new(law.unwrap())),
                    section: Section::Circle,
                };
                let settings = Settings::new().with_proofs(proofs);
                let made = with_settings(&settings, |cx| {
                    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), cx)
                });
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).done.body;
                full_clean(&made, &what);
                assert_eq!(shells(&made), 1, "{what}");
                let got = vol(&made);
                assert!((got - want).abs() < 1e-4, "{what}: {got} against {want}");
            }
        }
    }
}

/// The pocket 4 by 2 through the plate, a block 1 wide and `low` high across its near side, and with `high`
/// another beside it, 0.5 wide and that high.
fn pocket_and_blocks(low: f64, high: Option<f64>) -> Brep {
    let open = cut(&step(), &block([28.0, -4.0, -30.0], [32.0, -2.0, 1.0]));
    let b = union(&open, &block([29.5, -3.0, 0.0], [30.5, -1.2, low]));
    match high {
        Some(top) => union(&b, &block([31.0, -3.3, 0.0], [31.5, -1.5, top])),
        None => b,
    }
}

/// Its volume with a round of `r`: a block closes the mouth under it, and stands out of the fill up to where that
/// is as high.
fn pocket_and_blocks_volume(low: f64, high: Option<f64>, r: f64) -> f64 {
    let block = |wide: f64, [from, end]: [f64; 2], top: f64| {
        let above = (r - top).max(0.0);
        let to = if top < r {
            (-r + (r * r - above * above).sqrt()).clamp(from, end)
        } else {
            end
        };
        let out = top * (to - from) - (under(r, to) - under(r, from));
        wide * (out + under(r, -2.0) - under(r, from))
    };
    let open = 4.0 * (2.0 * 20.0 + under(r, -2.0) - under(r, -4.0));
    STEP + 60.0 * r * r * (1.0 - PI / 4.0) - open
        + block(1.0, [-3.0, -1.2], low)
        + high.map_or(0.0, |top| block(0.5, [-3.3, -1.5], top))
}

/// A block far lower than the fill, 0.00008 to 0.001 high, alone and beside one 2 high: the fill lies on it, over
/// the mouth too. The step the mouth goes up first was 0.00064 at least, over the top of a block lower than that,
/// and what lay on the block over the mouth was cut off with no word of it: 1.14 of the 96297.9014 at a round of
/// 6, by the area under its arc.
#[test]
fn a_fill_lies_on_a_boss_far_lower_than_itself() {
    for high in [None, Some(2.0)] {
        for low in [
            0.000_081, 0.0001, 0.0003, 0.0006, 0.00063, 0.00064, 0.00065, 0.001,
        ] {
            let b = pocket_and_blocks(low, high);
            let volume = |r: f64| pocket_and_blocks_volume(low, high, r);
            let what = format!("a block {low} high, another {high:?}");
            right_both_ways(&b, &[2.5, 4.0, 6.0], false, volume, &what);
        }
    }
    close(
        pocket_and_blocks_volume(0.0006, None, 6.0),
        96_297.901_408,
        1e-10,
        "the volume",
    );
}

/// Lower than eight times the resolution there is no room for the step under the block's top: refused, by the
/// cut's name, where the fill goes over the mouth. Short of the mouth, and just up to it, the round goes over the
/// block by itself, with exact proofs.
#[test]
fn a_boss_too_low_to_step_under_is_refused_by_name() {
    for high in [None, Some(2.0)] {
        for low in [0.000_015, 0.000_04, 0.000_079] {
            let b = pocket_and_blocks(low, high);
            let volume = |r: f64| pocket_and_blocks_volume(low, high, r);
            let what = format!("a block {low} high, another {high:?}");
            for r in [1.3, 1.9, 2.0] {
                right(&b, r, volume(r), &format!("{what}, round {r}"));
            }
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for r in [2.5, 4.0, 6.0] {
                    let what =
                        format!("a block {low} high, another {high:?}, round {r}, {proofs:?}");
                    let e = rounded(&b, r, proofs).err();
                    let e = e.unwrap_or_else(|| panic!("{what}: built"));
                    assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
                    assert!(e.to_string().contains("lies under the fill"), "{what}: {e}");
                }
            }
        }
    }
}

/// `b` rounded along the wall's foot, 2 from its corner, with `r`.
fn rounded(b: &Brep, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    rounded_at(b, p3(2.0, 0.0, 0.0), r, proofs)
}

fn rounded_at(b: &Brep, at: Point3, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = round_ask(vec![edge_near(b, at, 1e-6)], r);
    let settings = Settings::new().with_proofs(proofs);
    with_settings(&settings, |cx| {
        scx_blend::blend_with(b, &[ask], &BlendOptions::default(), cx)
    })
    .map(|made| made.done.body)
}

/// A slot on a part of 0.6, its straight side 0.02 from the wall and a boss across that side: the fill goes over
/// a strip of the mouth twice as wide as the resolution, and exactly as wide. The fill there is some 1e-9 high
/// and no volume shows whether the strip is open: the edges do. The slot's side stays the mouth's edge, and the
/// round's own edge ends at the slot's round ends, on either side of it. A strip exactly as wide as the
/// resolution may be refused; it is not closed.
#[test]
fn a_strip_of_the_mouth_as_wide_as_the_resolution_is_not_closed() {
    let ends = [28.0, 32.0].map(|x| post([x, -3.0], 1.0, [-30.0, 1.0], 0.0));
    let slot = block([28.0, -4.0, -30.0], [32.0, -2.0, 1.0]);
    let slot = union(&union(&slot, &ends[0]), &ends[1]);
    let b = union(
        &cut(&step(), &slot),
        &post([30.0, -2.2], 1.0, [0.0, 0.3], 0.0),
    );
    let (small, _) = moved(&b, Affine::uniform_scaling(Point3::ORIGIN, 0.01).unwrap());
    full_clean(&small, "the part");
    for (wide, may_refuse) in [(1e-5, true), (2e-5, false), (1e-4, false)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("a strip {wide} wide, {proofs:?}");
            let r = 0.02 + wide;
            let made = match rounded_at(&small, p3(0.02, 0.0, 0.0), r, proofs) {
                Ok(made) => made,
                Err(e) => {
                    // a Boolean of the way there has no answer for such a width
                    let named = e.to_string().contains("the Boolean does not finish");
                    assert!(may_refuse && named, "{what}: {e}");
                    continue;
                }
            };
            full_clean(&made, &what);
            assert_eq!(shells(&made), 1, "{what}");
            // the spans in x of the edges on the plate, or the hair above it, along the line at `y`
            let along = |y: f64| -> Vec<[f64; 2]> {
                let on = |p: Point3| (p.y - y).abs() < 1e-6 && p.z.abs() < 1e-6;
                let ends = made.edges().map(|e| [e.start().point(), e.end().point()]);
                ends.filter(|e| e.iter().all(|&p| on(p)))
                    .map(|[p, q]| [p.x.min(q.x), p.x.max(q.x)])
                    .collect()
            };
            let over = |spans: &[[f64; 2]], x: f64| spans.iter().any(|s| s[0] < x && x < s[1]);
            let (side, foot) = (along(-0.02), along(-r));
            // beside the boss, which is from 0.2902 to 0.3098
            for x in [0.285, 0.315] {
                assert!(over(&side, x), "{what}: the slot's side at {x}: {side:?}");
                assert!(!over(&foot, x), "{what}: the round's edge at {x}: {foot:?}");
            }
            for x in [0.1, 0.5] {
                assert!(over(&foot, x), "{what}: the round's edge at {x}: {foot:?}");
            }
        }
    }
}

/// An arm of a post beside the hole, over its mouth and just above the fill of a round of 6: the hole goes up
/// past the fill and stops under the arm, however thin that is. Within eight times the resolution of the fill's
/// top it is refused, by the cut's name.
#[test]
fn a_round_whose_fill_ends_just_under_an_arm_over_the_mouth_is_right() {
    let holed = cut(&step(), &post([30.0, -3.0], 1.0, [-30.0, 1.0], 0.0));
    let pair = union(&holed, &post([30.0, -1.6], 1.0, [0.0, 2.0], 0.0));
    let stands = union(&pair, &post([38.0, -3.0], 1.0, [-1.0, 8.0], 0.0));
    let none = |_: f64| [0.0, 0.0];
    let hole = |y: f64| [30.0 - half(y, -3.0, 1.0), 30.0 + half(y, -3.0, 1.0)];
    let boss = |x: f64, c: f64| move |y: f64| [x - half(y, c, 1.0), x + half(y, c, 1.0)];
    // the arm keeps off the fill: the round adds what it adds without it
    let without = |r: f64| {
        want(r, 2.0, 20.0, hole, boss(30.0, -1.6)) + want(r, 8.0, 0.0, none, boss(38.0, -3.0))
            - want(r, 8.0, 0.0, none, none)
    };
    let added = without(6.0) - without(0.0);
    for thick in [0.0003, 0.5] {
        for (gap, room) in [
            (0.0, false),
            (0.00004, false),
            (0.000_079, false),
            (0.000_082, true),
            (0.0001, true),
            (0.00064, true),
            (0.00128, true),
            (0.01, true),
        ] {
            let low = 6.0 + gap;
            let b = union(
                &stands,
                &block([27.0, -3.3, low], [38.0, -2.7, low + thick]),
            );
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("an arm {thick} thick, {gap} over the fill, {proofs:?}");
                match rounded(&b, 6.0, proofs) {
                    Ok(made) => {
                        assert!(room, "{what}: built");
                        full_clean(&made, &what);
                        assert_eq!(shells(&made), 1, "{what}");
                        close(vol(&made), vol(&b) + added, 2e-9, &what);
                    }
                    Err(e) => {
                        assert!(!room, "{what}: {e}");
                        assert_eq!(e.kind(), ErrorKind::Refused, "{what}: {e}");
                        assert!(e.to_string().contains("lies under the fill"), "{what}: {e}");
                    }
                }
            }
        }
    }
}

/// The cone of `radii`, 2.4 long from `from` along `along`, as far as it stands over the plate.
fn lying_cone(from: Point3, along: Vec3, radii: [f64; 2]) -> Brep {
    let x = if along == Vec3::X { Vec3::Z } else { Vec3::X };
    let at = frame(from, along, x);
    let cone = with_cx(|cx| scx_make::cone(&at, radii.map(mm), mm(2.4), cx));
    cut(
        &cone.unwrap().body,
        &block([20.0, -60.0, -9.0], [40.0, 20.0, 0.0]),
    )
}

/// Issue 4289. A cone on its side meets the plate in a hyperbola, or in a parabola where its side is parallel to the
/// plate. The mouth it lies across is read all the same: the round builds what it does made first, or is refused by
/// name, and never fills the hole.
#[test]
fn a_round_goes_round_a_cone_on_its_side_across_a_hole() {
    let edge = [p3(2.0, 0.0, 0.0)];
    let (along, across) = (Vec3::X, Vec3::Y);
    let slope = 0.2 / 2.4;
    let mut cones = vec![
        (
            "tilted down",
            p3(30.8, -4.5, 0.2),
            Vec3::new(0.0, 1.0, -slope),
            [0.5, 0.3],
        ),
        (
            "tilted up",
            p3(30.8, -4.5, 0.2),
            Vec3::new(0.0, 1.0, slope),
            [0.5, 0.3],
        ),
        ("across, wide", p3(30.8, -4.5, 0.2), across, [1.5, 0.5]),
        ("along, wide", p3(29.3, -3.4, 0.2), along, [1.5, 0.5]),
        // its round end stands clear of the plate, 0.38 to 0.96 up, with no corner at its upper end
        (
            "tilted far up",
            p3(30.8, -4.5, 0.2),
            Vec3::new(0.0, 1.0, 0.2),
            [0.5, 0.3],
        ),
    ];
    for lift in [0.2, 0.01, -0.01, -0.2] {
        cones.push(("across", p3(30.8, -4.5, lift), across, [0.5, 0.3]));
        cones.push(("along", p3(29.3, -3.4, lift), along, [0.5, 0.3]));
    }
    for floor in [-30.0, -2.0] {
        let hole = |b: &Brep| cut(b, &post([30.0, -3.0], 1.0, [floor, 20.0], 0.0));
        for (way, from, dir, radii) in &cones {
            let boss = lying_cone(*from, *dir, *radii);
            let part = union(&hole(&step()), &boss);
            full_clean(&part, way);
            for r in [1.9, 2.5, 4.0, 9.0] {
                let what = format!("{way} from {from:?}, floor {floor}, round {r}");
                let made = fillet(&part, &edge, r);
                let made = match made {
                    Ok(made) => made,
                    // the fill of 9 is higher than the cone
                    Err(e) if r > 4.0 => {
                        assert!(sealed(&e), "{what}: {e}");
                        continue;
                    }
                    Err(e) => panic!("{what}: {e}"),
                };
                full_clean(&made, &what);
                let first = union(&hole(&fillet(&step(), &edge, r).unwrap()), &boss);
                close(vol(&made), vol(&first), 2e-9, &what);
            }
        }
    }
}

/// A pocket a cone on its side leaves in the plate, its mouth in the band of the round along the plate's outer edge:
/// the round goes over it as over any other pocket.
#[test]
fn a_round_goes_over_the_pocket_of_a_cone_on_its_side() {
    let edge = [p3(2.0, -40.0, 0.0)];
    for (from, along) in [
        (p3(29.0, -37.0, 0.2), Vec3::X),
        (p3(29.0, -37.0, -0.2), Vec3::X),
        (p3(29.0, -38.2, 0.01), Vec3::Y),
    ] {
        let at = frame(from, along, Vec3::Z);
        let cone = with_cx(|cx| scx_make::cone(&at, [mm(0.5), mm(0.3)], mm(2.4), cx));
        let cone = cone.unwrap().body;
        for r in [2.0, 4.0, 6.0] {
            let what = format!("from {from:?}, round {r}");
            let made = fillet(&cut(&step(), &cone), &edge, r);
            let made = made.unwrap_or_else(|e| panic!("{what}: {e}"));
            full_clean(&made, &what);
            let first = cut(&fillet(&step(), &edge, r).unwrap(), &cone);
            close(vol(&made), vol(&first), 2e-9, &what);
        }
    }
}
