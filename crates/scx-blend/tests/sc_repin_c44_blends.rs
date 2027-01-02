// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers of the pin's repin-c44 range (1cc827a823), as geometry: each result is one
//! solid that checks clean at Full, of the volume worked out here.
//!
//! - #44272: two chamfers in one step, each wider than the narrow face between their edges and one
//!   of them wider than the next narrow face too.
//! - #43441: a low rib with a round on its top edge wider than the rib and one at its other foot.
//! - #44061: a boss with a rounded rim, its foot round higher than the wall left under the rim.
//! - #43826: a slot's edge rounded wider than the upright it runs into.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use crate::sc::b3::{
    block, chamfer, cut, cylinder, extrude_on, fillet, p3, plane_xy, polygon, union,
};
use crate::sc_repin_c41_blends::{holds, simpson};

/// What a round of radius 1 leaves out of the corner of a unit square.
const CORNER: f64 = 1.0 - 0.25 * PI;

/// The integral of `f` over `from..to`, finely stepped at both ends, where `f` may start or stop
/// upright.
fn eased(f: impl Fn(f64) -> f64, from: f64, to: f64) -> f64 {
    let long = to - from;
    let g = |t: f64| f(from + long * t * t * (3.0 - 2.0 * t)) * 6.0 * t * (1.0 - t);
    simpson(g, 0.0, 1.0) * long
}

/// The outline without what lies past the line through `a` and `b` on the side of `corner`.
fn without(outline: &[[f64; 2]], a: [f64; 2], b: [f64; 2], corner: [f64; 2]) -> Vec<[f64; 2]> {
    let side = |p: [f64; 2]| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    let gone = side(corner).signum();
    let mut left = Vec::new();
    for (&p, &q) in outline.iter().zip(outline.iter().cycle().skip(1)) {
        let (dp, dq) = (gone * side(p), gone * side(q));
        if dp <= 0.0 {
            left.push(p);
        }
        if dp * dq < 0.0 {
            let t = dp / (dp - dq);
            left.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
        }
    }
    left
}

/// Twice the area of an outline, by the sum over its sides.
fn twice_area(outline: &[[f64; 2]]) -> f64 {
    let next = outline.iter().cycle().skip(1);
    let sides = outline.iter().zip(next);
    sides.map(|(a, b)| a[0] * b[1] - b[0] * a[1]).sum::<f64>()
}

/// A bar 18 long whose section has two narrow faces side by side at one corner. The edges at both
/// ends of the upper one get one chamfer each, `size` along their faces, where the faces carried on
/// would hold them. What is left is the section cut by both planes.
#[test]
fn two_chamfers_run_past_the_narrow_faces_beside_them() {
    let long = 18.0;
    let outline = [
        [3.6, 0.0],
        [27.0, 0.0],
        [27.0, 22.0],
        [0.0, 22.0],
        [0.0, 4.1],
        [1.1, 1.0],
    ];
    for size in [4.0, 4.5, 5.2] {
        let mut left = outline.to_vec();
        for i in [4, 5] {
            let v: [f64; 2] = outline[i];
            let along = |w: [f64; 2]| {
                let d = [w[0] - v[0], w[1] - v[1]];
                let k = size / (d[0] * d[0] + d[1] * d[1]).sqrt();
                [v[0] + k * d[0], v[1] + k * d[1]]
            };
            let (a, b) = (along(outline[i - 1]), along(outline[(i + 1) % 6]));
            left = without(&left, a, b, v);
        }
        let bar = extrude_on(&plane_xy(), polygon(&outline), vec![], 0.0, long);
        let picks = [4, 5].map(|i: usize| p3(outline[i][0], outline[i][1], 0.5 * long));
        for picks in [picks, [picks[1], picks[0]]] {
            let what = format!("chamfers of {size}, the first at {:?}", picks[0]);
            let got = chamfer(&bar, &picks, size).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, 0.5 * twice_area(&left) * long, &what);
        }
    }
}

/// A rib `wide` by `tall` on a plate. The ball on its left top edge is wider than the rib, so its
/// surface goes from the left side to the right top edge; the same round lies in the right foot.
#[test]
fn a_low_rib_takes_a_top_round_wider_than_itself_and_a_foot_round() {
    let (half, thick) = (22.0, 6.0);
    for (wide, tall, r) in [(2.4_f64, 3.6, 3.3_f64), (1.8, 3.2, 3.0), (2.1, 3.1, 2.4)] {
        // the ball's axis stands `r` from the left side and `r` from the right top edge
        let drop = (r * r - (r - wide) * (r - wide)).sqrt();
        let gone = eased(
            |x| drop - (r * r - (r - x) * (r - x)).max(0.0).sqrt(),
            0.0,
            wide,
        );
        for long in [9.0, 34.0] {
            let plate = block([-half, 0.0, 0.0], [half, long, thick]);
            let rib = block([0.0, 0.0, thick], [wide, long, thick + tall]);
            let body = union(&plate, &rib);
            let whole = 2.0 * half * thick + wide * tall;
            let want = (whole + CORNER * r * r - gone) * long;
            let top = p3(0.0, 0.5 * long, thick + tall);
            let foot = p3(wide, 0.5 * long, thick);
            let what = format!("rib {wide} by {tall}, round {r}, {long} long");
            let both =
                fillet(&body, &[top, foot], r).unwrap_or_else(|e| panic!("{what}, both: {e:?}"));
            holds(&both, want, &what);
            let one = fillet(&body, &[top], r).unwrap_or_else(|e| panic!("{what}, top: {e:?}"));
            let two = fillet(&one, &[foot], r).unwrap_or_else(|e| panic!("{what}, foot: {e:?}"));
            holds(&two, want, &what);
        }
    }
}

/// A boss of radius 9 whose rim is rounded by 4.5, with `wall` of its side left under the round.
/// The foot's ball is higher than that wall and rests on the rounded rim.
#[test]
fn a_foot_round_higher_than_the_wall_rests_on_the_rounded_rim() {
    let (big, rim, half, thick) = (9.0_f64, 4.5_f64, 24.0, 8.0);
    let flat = big - rim;
    for (wall, r) in [(1.3_f64, 3.2_f64), (2.4, 3.2), (1.0, 2.0)] {
        // the ball's centre is `r` over the plate and `r + rim` from the rim's section's centre
        let out = flat + ((r + rim) * (r + rim) - (r - wall) * (r - wall)).sqrt();
        let touch = flat + (out - flat) * rim / (r + rim);
        let boss = |q: f64| wall + (rim * rim - (q - flat) * (q - flat)).max(0.0).sqrt();
        let foot = |q: f64| r - (r * r - (q - out) * (q - out)).max(0.0).sqrt();
        let round =
            |f: &dyn Fn(f64) -> f64, from: f64, to: f64| 2.0 * PI * eased(|q| q * f(q), from, to);
        let added = round(&foot, touch, out) - round(&boss, touch, big);
        let boss_volume = PI * flat * flat * (wall + rim) + round(&boss, flat, big);
        let plate = block([-half, -half, 0.0], [half, half, thick]);
        let want = 4.0 * half * half * thick + boss_volume + added;
        for (base, axis) in [(thick, 1.0), (thick + wall + rim, -1.0)] {
            let post = cylinder([0.0, 0.0, base], [0.0, 0.0, axis], big, wall + rim);
            let body = union(&plate, &post);
            let what = format!("wall {wall}, round {r}, drawn along {axis}");
            let top = p3(0.0, big, thick + wall + rim);
            let body = fillet(&body, &[top], rim).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let foot = p3(0.0, big, thick);
            let got = fillet(&body, &[foot], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, want, &what);
        }
    }
}

/// A slot 12 wide through a plate and the wall on it. The wall's upright at the slot is rounded by
/// `ru`, then the plate's edge at the slot by `r`, which goes on in under the wall's round.
#[test]
fn a_slots_edge_rounded_wider_than_the_upright_it_runs_into() {
    let (from, to) = (14.0, 26.0);
    for (ru, r) in [(2.0_f64, 3.0_f64), (2.5, 4.2), (3.0, 1.7)] {
        let plate = block([0.0, 0.0, -9.0], [40.0, 42.0, 0.0]);
        let wall = block([0.0, 22.0, 0.0], [40.0, 33.0, 21.0]);
        let slot = block([from, -1.0, -10.0], [to, 50.0, 30.0]);
        let body = cut(&union(&plate, &wall), &slot);
        let what = format!("upright {ru}, slot's edge {r}");
        let body = fillet(&body, &[p3(from, 22.0, 10.0)], ru)
            .unwrap_or_else(|e| panic!("{what}, upright: {e:?}"));
        let got =
            fillet(&body, &[p3(from, 11.0, 0.0)], r).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        // at `u` from the slot the edge's round takes this off the plate's top, as far in as the
        // upright's round stands back
        let back = |r: f64, u: f64| r - (r * r - (r - u) * (r - u)).max(0.0).sqrt();
        let beyond = eased(|u| back(r, u) * back(ru, u), 0.0, r.min(ru));
        let left = 40.0 - (to - from);
        let whole = left * (42.0 * 9.0 + 11.0 * 21.0);
        let want = whole - CORNER * ru * ru * 21.0 - CORNER * r * r * 22.0 - beyond;
        holds(&got, want, &what);
    }
}
