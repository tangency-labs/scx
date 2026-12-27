// Written for solidcorex. Apache-2.0.
//! A chamfer wider than the thin end of its wedge that ends at a plug standing on the edge's
//! other end (row `PF9077`, from the pin's #38655): its rail on the floor leaves over the wall
//! `y = 0` where the wedge is narrower than the chamfer, and at the plug it runs out inside the
//! floor, so it is capped there on the plug's cylinder carried on under the slope.
//!
//! **Truth.** The wedge is `35 <= x <= 95`, `0 <= y <= 3 (x - 15) / 80`, `4 <= z <= 6`, the plug
//! the cylinder of radius 1.5 about `x = 88`, `z = 5`. At the height `w` over the floor and the
//! depth `s` under the slope, `s + w < d`, the chamfer takes the length along the slope from the
//! end `x = 35`, or the wall at `x = 15 + s l / 3`, to the plug, `l = |(80, 3)|`. Over `s` that is
//! linear on each side of the wedge's width at its end, `k = 60 / l`; over `w` it is summed here.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{self, block, cut, edge_at, extrude_xy, frame, mm, polygon, sound, vol, with_cx};

/// The wedge under the slope, with the plug of a bore through the part it is cut from.
fn wedge() -> Brep {
    let arm = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [15.0, 0.0],
            [95.0, 3.0],
            [95.0, 30.0],
            [0.0, 30.0],
        ]),
        vec![],
        0.0,
        10.0,
    );
    let f = frame([88.0, -35.0, 5.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(1.5), mm(70.0), cx))
        .unwrap()
        .body;
    cut(
        &block([35.0, 0.0, 4.0], [60.0, 4.0, 2.0]),
        &cut(&arm, &bore),
    )
}

/// What the chamfer of `d` takes (module docs).
fn taken(d: f64) -> f64 {
    let l = fmath::hypot(80.0, 3.0);
    let k = 60.0 / l;
    let at = |w: f64| {
        let end = 88.0 - (2.25 - (w - 1.0) * (w - 1.0)).sqrt();
        let e = d - w;
        let near = 35.0 * e.min(k);
        let far = if e > k {
            15.0 * (e - k) + (e * e - k * k) * l / 6.0
        } else {
            0.0
        };
        (end * e - near - far) * l / 80.0
    };
    // Simpson's rule on either side of the bend at `w = d - k`
    let sum = |a: f64, b: f64| {
        let n = 200_u32;
        let h = (b - a) / f64::from(n);
        let inner: f64 = (1..n)
            .map(|i| f64::from(2 + 2 * (i % 2)) * at(a + h * f64::from(i)))
            .sum();
        (at(a) + at(b) + inner) * h / 3.0
    };
    let bend = (d - k).max(0.0);
    sum(0.0, bend) + sum(bend, d)
}

#[test]
fn a_chamfer_wider_than_its_wedge_s_thin_end_builds_up_to_a_plug() {
    let b = wedge();
    let e = edge_at(&b, [65.0, 1.875, 4.0]);
    // the end is 0.75 wide
    for d in [0.3, 0.5, 0.74, 0.76, 0.8, 1.0] {
        let made = sc::chamfer(&b, &[e], d).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        sound(&format!("{d}"), &made);
        let (took, want) = (vol(&b) - vol(&made), taken(d));
        assert!(
            (took - want).abs() < 1e-6 * want,
            "{d}: took {took}, not {want}"
        );
    }
}
