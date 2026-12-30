// Written for solidcorex. Apache-2.0.
//! Rounds of the pin's repin-c42 range (ad0b97bd24), as geometry: each result is one solid that
//! checks clean at Full, of the volume worked out here.
//!
//! - #42951: a round wider than the narrow strip it stands on, whose ends are slanted.
//! - #43192: a post's foot round that rolls out over the rounded rim of the ledge it stands on.
//!
//! - Two bodies this pin gets wrong and scx right: a chamfer wider than the side beside it, and a
//!   round over a chamfer in one step with another round.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::fmath;

use crate::sc::b3::{
    block, chamfer, cylinder, extrude_on, fillet, p3, plane_xy, polygon, union, vol,
};
use crate::sc_repin_c41_blends::{holds, simpson};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A strip `flat` wide runs along the edge `x = 0` at the foot of a wall, with a round of
/// `hollow` between them. Both ends of the part lean by `slope`. The edge's round is wider than
/// the strip: its ball rests on the side and on the hollow round.
#[test]
fn a_round_wider_than_a_strip_with_slanted_ends_rests_on_the_hollow_beside_it() {
    let (long, low, tall, wall) = (15.0_f64, 9.0, 21.0, 6.0);
    for (flat, hollow, r) in [
        (0.4_f64, 4.2_f64, 1.3_f64),
        (0.7, 2.8, 1.0),
        (1.2, 2.4, 1.7),
    ] {
        let foot = flat + hollow;
        // heights over the strip: the top of the part, and the ball's upper side about `(r, at)`
        let at = hollow - ((hollow + r) * (hollow + r) - (r - flat) * (r - flat)).sqrt();
        let top = |x: f64| {
            if x <= flat {
                0.0
            } else {
                hollow - (hollow * hollow - (x - flat) * (x - flat)).sqrt()
            }
        };
        let off = |t: f64| {
            let x = r - r * fmath::cos(t);
            (top(x) - at - r * fmath::sin(t)) * r * fmath::sin(t)
        };
        let end = fmath::acos((r - flat) / (hollow + r));
        let mid = fmath::acos((r - flat) / r);
        let gone = simpson(off, 0.0, mid) + simpson(off, mid, end);
        let whole = foot * low + wall * tall + (1.0 - 0.25 * PI) * hollow * hollow;
        for slope in [0.0, 0.1, 0.4, -0.25] {
            let part = |from: f64, to: f64, h: f64| {
                let ends = [
                    [from, slope * from],
                    [to, slope * to],
                    [to, slope * to + long],
                    [from, slope * from + long],
                ];
                extrude_on(&plane_xy(), polygon(&ends), vec![], 0.0, h)
            };
            let what = format!("strip {flat}, round {r}, slope {slope}");
            let body = union(&part(0.0, foot, low), &part(foot, foot + wall, tall));
            let inside = p3(foot, slope * foot + 0.5 * long, low);
            let body = fillet(&body, &[inside], hollow).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&body, whole * long, &what);
            let got = fillet(&body, &[p3(0.0, 0.5 * long, low)], r)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, (whole - gone) * long, &what);
        }
    }
}

/// A post of radius 8 on a disc of radius 15 whose rim is rounded 3.5: 3.5 of the ledge is flat.
/// The foot's round is wider than that, so its ball touches the post and the rim's round.
#[test]
fn a_posts_foot_round_rolls_out_over_the_ledges_rounded_rim() {
    let (wide, thick, post, tall, q) = (15.0_f64, 6.0_f64, 8.0, 5.5, 3.5_f64);
    let (cx, cz) = (wide - q, thick - q);
    let rim = simpson(
        |a| {
            let x = cx + q * fmath::cos(a);
            PI * x * x * q * fmath::cos(a)
        },
        0.0,
        FRAC_PI_2,
    );
    let whole = PI * wide * wide * cz + rim + PI * post * post * tall;
    let disc = cylinder([0.0; 3], UP, wide, thick);
    let part = union(
        &disc,
        &cylinder([0.0, 0.0, thick - 1.0], UP, post, tall + 1.0),
    );
    let part = fillet(&part, &[p3(0.0, wide, thick)], q).unwrap();
    holds(&part, whole, "the rounded disc");
    for r in [3.7_f64, 4.4, 5.1] {
        let x = post + r;
        let z = cz + ((q + r) * (q + r) - (x - cx) * (x - cx)).sqrt();
        let ground = |u: f64| {
            if u <= cx {
                thick
            } else {
                cz + (q * q - (u - cx) * (u - cx)).sqrt()
            }
        };
        let fill = |t: f64| {
            let u = x - r * fmath::cos(t);
            2.0 * PI * u * (z - r * fmath::sin(t) - ground(u)) * r * fmath::sin(t)
        };
        let mid = fmath::acos((x - cx) / r);
        let end = fmath::acos((x - cx) / (q + r));
        let want = whole + simpson(fill, 0.0, mid) + simpson(fill, mid, end);
        let got =
            fillet(&part, &[p3(0.0, post, thick)], r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        holds(&got, want, &format!("radius {r}"));
    }
}

/// Twice the area of the polygon through `corners`.
fn doubled(corners: &[[f64; 2]]) -> f64 {
    let next = corners.iter().cycle().skip(1);
    let cross = corners
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1]);
    cross.sum::<f64>().abs()
}

/// An upright edge beside a side 1.4213 wide, chamfered by more than that: the flat passes the
/// short side and ends on the one beyond it, so the body is the prism less what lies outside one
/// plane. solidcore takes too much (bug:chamfer-wider-than-the-short-side-beside-it-too-deep).
#[test]
fn a_chamfer_wider_than_the_side_beside_it_is_one_flat_cut() {
    let corners = [
        [0.0, 0.0],
        [24.0, 0.0],
        [24.0, 16.0],
        [2.0, 16.0],
        [0.9, 15.1],
        [0.0, 12.5],
    ];
    let (edge, short, beyond) = (corners[3], corners[4], corners[5]);
    let prism = extrude_on(&plane_xy(), polygon(&corners), vec![], 0.0, 10.0);
    let whole = 0.5 * doubled(&corners);
    let run = fmath::hypot(edge[0] - short[0], edge[1] - short[1]);
    for size in [1.0, 1.3, 1.5, 1.8, 2.3] {
        // the flat goes through these two points, `size` along either side's line
        let far = [edge[0] + size, edge[1]];
        let along = size / run;
        let near = [0, 1].map(|i| edge[i] + along * (short[i] - edge[i]));
        let gone = if size <= run {
            doubled(&[edge, far, near])
        } else {
            // where the flat meets the side beyond the short one
            let side = |p: [f64; 2]| {
                (near[0] - far[0]) * (p[1] - far[1]) - (near[1] - far[1]) * (p[0] - far[0])
            };
            let t = side(short) / (side(short) - side(beyond));
            let end = [0, 1].map(|i| short[i] + t * (beyond[i] - short[i]));
            doubled(&[edge, far, end, short])
        };
        let got = chamfer(&prism, &[p3(edge[0], edge[1], 5.0)], size)
            .unwrap_or_else(|e| panic!("{size}: {e:?}"));
        holds(&got, (whole - 0.5 * gone) * 10.0, &format!("size {size}"));
    }
}

/// A block's top edge chamfered 0.5 along x = 40 and y = 28, then the edge where the first chamfer
/// meets the top rounded, wide enough to take that chamfer in, in one step with the bottom edge
/// y = 0. The two rounds are 15 apart: the bottom's fill comes off on its own, whatever the other
/// takes. solidcore takes more (bug:round-over-a-chamfer-takes-more-beside-another-round).
#[test]
fn a_round_over_a_chamfer_takes_the_same_beside_a_round_far_from_it() {
    let brick = block([0.0; 3], [40.0, 28.0, 19.0]);
    let picks = [p3(40.0, 14.0, 19.0), p3(18.0, 28.0, 19.0)];
    let part = chamfer(&brick, &picks, 0.5).unwrap();
    let (over, low) = (p3(39.5, 12.0, 19.0), p3(18.0, 0.0, 0.0));
    for r in [1.4, 1.75, 1.9, 2.6] {
        let alone = fillet(&part, &[over], r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        let both = fillet(&part, &[over, low], r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        let want = vol(&alone) - (1.0 - 0.25 * PI) * r * r * 40.0;
        holds(&both, want, &format!("radius {r}"));
    }
}
