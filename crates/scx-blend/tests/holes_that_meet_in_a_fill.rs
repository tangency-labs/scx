// Written for solidcorex. Apache-2.0.
//! Straight holes under a concave blend that goes over their mouths (scx issue 4036): two that cross inside the fill,
//! one that rises out of it, and blind ones that lean by little (scx issue 1089). Each part is the same whichever is
//! made first, the blend or the holes.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::BlendOptions;
use scx_brep::Brep;
use scx_brep::op::Settings;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc::b3::{
    block, chamfer, chamfer_ask, close, cut, edge_near, extrude_on, fillet, frame, full_clean, mm,
    p3, polygon, round_ask, shells, union, vol, with_cx,
};
use crate::sc::b5::with_settings;

/// A bar 30 along y: a floor at z 10 for x < 15, and behind it a wall from (15, 10) up to (15 - `lean`, 18).
fn bar(lean: f64) -> Brep {
    let at = frame(
        p3(0.0, 30.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let side = polygon(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 18.0],
        [15.0 - lean, 18.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    extrude_on(&at, side, vec![], 0.0, 30.0)
}

/// A rod of radius `r` about the line through `c` along `d`, from `back` before `c` to `ahead` past it.
fn rod(c: Point3, d: [f64; 3], r: f64, [back, ahead]: [f64; 2]) -> Brep {
    let d = Vec3::new(d[0], d[1], d[2]);
    let z = d * (1.0 / d.length());
    let x = z.cross(if z.z.abs() > 0.9 { Vec3::Y } else { Vec3::Z });
    let at = frame(c - z * back, z, x * (1.0 / x.length()));
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(back + ahead), cx))
        .unwrap()
        .body
}

/// The wall of `lean` with `holes` and then its foot blended, beside its foot first and then the holes.
fn alike(lean: f64, holes: &[Brep], (size, round): (f64, bool), what: &str) {
    let what = format!("{what}, lean {lean}, size {size}, round {round}");
    let foot = |b: &Brep| {
        let at = [p3(15.0, 2.0, 10.0)];
        let made = if round {
            fillet(b, &at, size)
        } else {
            chamfer(b, &at, size)
        };
        made.unwrap_or_else(|e| panic!("{what}: {e}"))
    };
    let all = |b: &Brep| holes.iter().fold(b.clone(), |b, h| cut(&b, h));
    let (made, first) = (foot(&all(&bar(lean))), all(&foot(&bar(lean))));
    full_clean(&made, &what);
    close(vol(&made), vol(&first), 1e-9, &what);
    assert_eq!(shells(&made), shells(&first), "{what}");
    assert_eq!(made.faces().count(), first.faces().count(), "{what}");
}

/// Two holes side by side in the wall whose lines cross in front of it, inside the fill: behind the crossing each goes
/// on to the fill's face, in either order.
#[test]
fn two_holes_that_cross_in_the_fill_both_come_out_of_it() {
    for lean in [0.0, 2.0] {
        let x = 15.0 - 2.0 * lean / 8.0;
        let one = rod(p3(x, 13.8, 12.0), [1.0, -1.0, 0.0], 0.5, [12.0, 8.0]);
        let other = rod(p3(x, 16.2, 12.0), [1.0, 1.0, 0.0], 0.5, [12.0, 8.0]);
        for blend in [(5.0, true), (3.0, false), (4.0, false)] {
            alike(lean, &[one.clone(), other.clone()], blend, "one, other");
            alike(lean, &[other.clone(), one.clone()], blend, "other, one");
        }
    }
}

/// A hole that rises steeply out of a chamfer, its mouth partly above it.
#[test]
fn a_hole_that_rises_out_of_a_chamfer_past_its_upper_edge_is_built() {
    for (lean, z) in [(2.0, 12.5), (4.0, 11.5), (4.0, 12.5)] {
        let c = p3(15.0 - (z - 10.0) * lean / 8.0, 15.0, z);
        let hole = rod(c, [1.0, 0.0, -0.6], 0.8, [12.0, 25.0]);
        alike(lean, &[hole], (3.0, false), &format!("at {z}"));
    }
}

/// The rows of issue 1089: a blind hole of 0.5 in the floor 2 from the wall, 5 deep along itself, that leans by 0.001 to
/// 0.3 along the edge, from the wall or to it, under a round and a chamfer of 3, and a round by a chord of 3. What the hole takes of the fill is an
/// integral over its mouth, an ellipse: it runs up to the lower `t` with (u - k t)^2 + (r - t)^2 = r^2 under a round of r,
/// with `k` the lean off the wall and `u` the distance to the round's edge on the floor, and to u / (1 + k) under
/// the chamfer.
#[test]
fn a_blind_hole_that_leans_by_little_stays_open_through_the_fill() {
    let step = union(
        &block([0.0, 0.0, 0.0], [40.0, 30.0, 20.0]),
        &block([0.0, 0.0, 20.0], [40.0, 10.0, 30.0]),
    );
    let (r, pi) = (0.5, core::f64::consts::PI);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (along, off) in [
            (0.0, 0.0),
            (0.001, 0.0),
            (0.02, 0.0),
            (0.1, 0.0),
            (0.3, 0.0),
            (0.0, 0.1),
            (0.0, -0.1),
        ] {
            let lean: f64 = along + off;
            let (sin, cos) = (fmath::sin(lean), fmath::cos(lean));
            let d = if off == 0.0 {
                [sin, 0.0, cos]
            } else {
                [0.0, sin, cos]
            };
            let hole = rod(p3(20.0, 12.0, 20.0), d, r, [5.0, 9.0]);
            // a round by its chord of 3 is one of 3 / sqrt 2
            for (size, round) in [(3.0, true), (3.0 / 2f64.sqrt(), true), (3.0, false)] {
                let what = format!("along {along}, off {off}, {size}, round {round}, {proofs:?}");
                let k = if off == 0.0 { 0.0 } else { sin / cos };
                // the mouth's half axes along the edge and off it
                let (a, b) = if off == 0.0 {
                    (r / cos, r)
                } else {
                    (r, r / cos)
                };
                let n = 20_000;
                let open: f64 = (0..n)
                    .map(|i| {
                        let phi = pi * ((f64::from(i) + 0.5) / f64::from(n) - 0.5);
                        let u = (size - 2.0 - b * fmath::sin(phi)).max(0.0);
                        let t = if round {
                            let (p, q) = (1.0 + k * k, size + k * u);
                            (q - (q * q - p * u * u).sqrt()) / p
                        } else {
                            u / (1.0 + k)
                        };
                        2.0 * a * b * fmath::cos(phi) * fmath::cos(phi) * t * pi / f64::from(n)
                    })
                    .sum();
                let fill = size * size * if round { 1.0 - pi / 4.0 } else { 0.5 };
                let want = 28_000.0 + 40.0 * fill - pi * r * r * 5.0 - open;
                let part = cut(&step, &hole);
                let edge = vec![edge_near(&part, p3(1.0, 10.0, 20.0), 1e-6)];
                let ask = if round {
                    round_ask(edge, size)
                } else {
                    chamfer_ask(edge, size)
                };
                let settings = Settings::new().with_proofs(proofs);
                let made = with_settings(&settings, |cx| {
                    scx_blend::blend_with(&part, &[ask], &BlendOptions::default(), cx)
                });
                let made = made.unwrap_or_else(|e| panic!("{what}: {e}")).done.body;
                full_clean(&made, &what);
                close(vol(&made), want, 1e-9, &what);
                assert_eq!(made.faces().count(), 11, "{what}");
            }
        }
    }
}
