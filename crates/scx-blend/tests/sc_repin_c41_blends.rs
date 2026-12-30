// Written for solidcorex. Apache-2.0.
//! Rounds and chamfers of the pin's repin-c41 range (42939542c5), as geometry: each result is one
//! solid that checks clean at Full, of the volume worked out here.
//!
//! - #38522: a blend along a wall's foot, over a hole that cuts into the wall and reaches out past
//!   the blend.
//! - #43347: a foot's round just too large for its low wall.
//! - #42851: a round larger than the small round face beside its edge.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;

use crate::sc::b3::{
    block, cut, cylinder, extrude_on, fillet, full_clean, p2, p3, plane_xy, round_or_chamfer,
    union, vol,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

#[track_caller]
pub(crate) fn holds(body: &Brep, want: f64, what: &str) {
    full_clean(body, what);
    let v = vol(body);
    // what the approximation of a net may move, 1e-5 over some hundred mm2
    assert!((v - want).abs() <= 1e-3, "{what}: {v}, want {want}");
}

/// Simpson's rule over `from..to`.
pub(crate) fn simpson(f: impl Fn(f64) -> f64, from: f64, to: f64) -> f64 {
    let n = 8000_u32;
    let h = (to - from) / f64::from(n);
    (0..=n)
        .map(|i| {
            let w = match i {
                0 | 8000 => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * f(from + h * f64::from(i))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// A wall 6 thick on a floor, 28 long, and an upright hole of radius 1.5 whose axis stands 1.2 in
/// front of the wall: it goes 3 deep into the floor and `top` up into the wall. The blend fills the
/// foot but for the hole, which stays open all the way through the fill.
#[test]
fn a_blend_along_a_wall_leaves_a_hole_that_reaches_past_it_open() {
    let (long, r, off, deep) = (28.0, 1.5_f64, 1.2_f64, 3.0);
    let part = union(
        &block([0.0, -24.0, -10.0], [long, 6.0, 0.0]),
        &block([0.0, 0.0, -1.0], [long, 6.0, 12.0]),
    );
    // the hole's section inside the wall: past a chord `off` from its centre
    let bite = r * r * fmath::acos(off / r) - off * (r * r - off * off).sqrt();
    for top in [0.4, 1.1] {
        let drilled = cut(&part, &cylinder([14.0, -off, -deep], UP, r, deep + top));
        let body = (30.0 * 10.0 + 6.0 * 12.0) * long - PI * r * r * deep - bite * top;
        for size in [1.4, 2.2, 2.6] {
            for round in [true, false] {
                // the fill's height at `u` from the wall, and its area
                let height = |u: f64| {
                    if round {
                        size - (size * size - (size - u) * (size - u)).max(0.0).sqrt()
                    } else {
                        size - u
                    }
                };
                let fill = size * size * if round { 1.0 - 0.25 * PI } else { 0.5 };
                // over the hole, u = off + r sin t from the wall to the blend's far side
                let open = simpson(
                    |t| {
                        let c = r * fmath::cos(t);
                        2.0 * c * c * height(off + r * fmath::sin(t))
                    },
                    -fmath::asin(off / r),
                    fmath::asin((size - off) / r),
                );
                let picks = [p3(3.0, 0.0, 0.0), p3(25.0, 0.0, 0.0)];
                let what = format!("top {top}, size {size}, round {round}");
                let got = round_or_chamfer(&drilled, &picks, size, round)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                holds(&got, body + fill * long - open, &what);
            }
        }
    }
}

/// A wall 5 high on a floor. The ball of a radius `r` over 5 touches the floor and the wall's top
/// edge, so its centre is `sqrt(r^2 - (r - 5)^2)` out: the round ends on that edge.
#[test]
fn a_round_a_hair_too_large_for_a_low_wall_ends_on_its_top_edge() {
    let (tall, long) = (5.0, 18.0);
    let part = union(
        &block([-12.0, 0.0, -6.0], [26.0, long, 0.0]),
        &block([-12.0, 0.0, -1.0], [0.0, long, tall]),
    );
    let body = (38.0 * 6.0 + 12.0 * tall) * long;
    for over in [1e-4, 1e-3, 1e-2, 0.06, 0.8] {
        let r = tall + over;
        // under the arc from the floor to the edge, the angle from straight down
        let end = fmath::acos(1.0 - tall / r);
        let out = r * fmath::sin(end);
        let fill = r * out - 0.5 * r * r * end - 0.5 * out * (r - tall);
        let got = fillet(&part, &[p3(0.0, 9.0, 0.0)], r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        holds(&got, body + fill * long, &format!("radius {r}"));
    }
}

/// Twice the area swept from the origin along the arc about `c` of radius `r`, `from..to`.
fn swept(c: [f64; 2], r: f64, from: f64, to: f64) -> f64 {
    r * r * (to - from) + c[0] * r * (fmath::sin(to) - fmath::sin(from))
        - c[1] * r * (fmath::cos(to) - fmath::cos(from))
}

/// A plate with a flat side `x = 0`, whose outline comes up from the x axis on an arc of 21 and
/// smoothly over an arc of 3 to the flat side. The corner between that small arc and the flat side
/// is rounded: a small ball rests on the small arc, a larger one rolls on to the large one.
#[test]
fn a_round_larger_than_the_small_round_beside_it_rolls_on_over_the_next() {
    let (large, small, thick) = (21.0_f64, 3.0_f64, 6.0);
    let c = [12.0, 0.0];
    let run = large - small;
    let d = [
        small - 0.5,
        (run * run - (small - 0.5 - c[0]) * (small - 0.5 - c[0])).sqrt(),
    ];
    let top = d[1] + (small * small - d[0] * d[0]).sqrt();
    let join = fmath::atan2(d[1], d[0] - c[0]);
    let end = fmath::atan2(top - d[1], -d[0]);
    let on = |c: [f64; 2], r: f64, a: f64| p2(c[0] + r * fmath::cos(a), c[1] + r * fmath::sin(a));
    let far = p2(c[0] + large, 0.0);
    let (meet, corner) = (on(c, large, join), p2(0.0, top));
    let plate = extrude_on(
        &plane_xy(),
        vec![
            Segment::line(p2(0.0, 0.0), far),
            Segment::arc(p2(c[0], c[1]), far, meet, Sense::Forward),
            Segment::arc(p2(d[0], d[1]), meet, corner, Sense::Forward),
            Segment::line(corner, p2(0.0, 0.0)),
        ],
        vec![],
        0.0,
        thick,
    );
    for r in [1.5, 2.7, 3.0, 3.4, 4.5] {
        // the ball's centre stands `r` from the flat side
        let y = ((large - r) * (large - r) - (c[0] - r) * (c[0] - r)).sqrt();
        let touch = fmath::atan2(y, r - c[0]);
        let area = if touch < join {
            swept(c, large, 0.0, touch) + swept([r, y], r, touch, PI)
        } else {
            let y = d[1] + ((small - r) * (small - r) - (d[0] - r) * (d[0] - r)).sqrt();
            let touch = fmath::atan2(y - d[1], r - d[0]);
            swept(c, large, 0.0, join) + swept(d, small, join, touch) + swept([r, y], r, touch, PI)
        };
        let got = fillet(&plate, &[p3(0.0, top, 0.5 * thick)], r)
            .unwrap_or_else(|e| panic!("{r}: {e:?}"));
        holds(&got, 0.5 * area * thick, &format!("radius {r}"));
    }
    let whole = swept(c, large, 0.0, join) + swept(d, small, join, end);
    holds(&plate, 0.5 * whole * thick, "the plate");
}
