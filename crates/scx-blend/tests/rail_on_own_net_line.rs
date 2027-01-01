// Written for solidcorex. Apache-2.0.
//! A round along the end rim of a wall that is one spline net, its section closed and smooth. The
//! rail on the wall is a line of the wall's own net (issue 3647), so the wall's use of it states
//! rounding and no more: how far the round's fit stands from that line is the round's use's to state.
//! Stated on the wall's use too, it took half of what the body check allows the pair, and the check
//! then measured the two faces' images against each other in tens of thousands of pieces.
//!
//! The volume by hand: the round takes off the corner between a square of side `r` and its quarter
//! disc, carried round the rim. With `A = (1 - pi / 4) r^2` that corner's area and
//! `M = (5/6 - pi/4) r^3` its moment about the wall, a rim of length `L` that turns once round loses
//! `A L - 2 pi M`, whatever its shape, as long as it bends less than `1 / r`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendOptions, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::net_tube;

use crate::sc::b3::{chain, frame, p3, round_ask, vol};

fn with<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// A closed uniform cubic spline as Bezier pieces, three control points a piece and the first again.
fn pieces(ctrl: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let n = ctrl.len();
    let on = |a: [f64; 2], b: [f64; 2], t: f64| [0, 1].map(|k| a[k] + (b[k] - a[k]) * t);
    let mut pts = Vec::new();
    for i in 0..n {
        let [p, q, r] = [0, 1, 2].map(|k| ctrl[(i + k) % n]);
        let (b1, b2) = (on(q, r, 1.0 / 3.0), on(q, r, 2.0 / 3.0));
        pts.extend([on(on(p, q, 2.0 / 3.0), b1, 0.5), b1, b2]);
    }
    pts.push(pts[0]);
    pts
}

/// The length and the area of the closed chain of cubics `pts`, by Simpson's rule on 2000 steps a piece.
fn length_and_area(pts: &[[f64; 2]]) -> (f64, f64) {
    const N: usize = 2000;
    let (mut length, mut area) = (0.0, 0.0);
    for b in (0..pts.len() - 1).step_by(3).map(|i| &pts[i..i + 4]) {
        for k in 0..=N {
            let t = k as f64 / N as f64;
            let s = 1.0 - t;
            let at = [0, 1].map(|c| {
                s * s * s * b[0][c]
                    + 3.0 * s * s * t * b[1][c]
                    + 3.0 * s * t * t * b[2][c]
                    + t * t * t * b[3][c]
            });
            let by = [0, 1].map(|c| {
                3.0 * (s * s * (b[1][c] - b[0][c])
                    + 2.0 * s * t * (b[2][c] - b[1][c])
                    + t * t * (b[3][c] - b[2][c]))
            });
            let w = match k {
                0 | N => 1.0,
                _ if k % 2 == 1 => 4.0,
                _ => 2.0,
            } / (3.0 * N as f64);
            length += w * fmath::hypot(by[0], by[1]);
            area += 0.5 * w * (at[0] * by[1] - at[1] * by[0]);
        }
    }
    (length, area)
}

struct Rim {
    ctrl: Vec<[f64; 2]>,
    high: f64,
    r: f64,
}

/// `n` control points round an oval of half axes `a` and `b`, `c` and `d` in the second and third turn.
fn round(n: usize, [a, b]: [f64; 2], [c, d]: [f64; 2]) -> Vec<[f64; 2]> {
    (0..n)
        .map(|k| {
            let t = TAU * k as f64 / n as f64;
            [
                a * fmath::cos(t) + c * fmath::cos(2.0 * t),
                b * fmath::sin(t) + d * fmath::sin(3.0 * t),
            ]
        })
        .collect()
}

fn rims() -> Vec<Rim> {
    let rim = |ctrl, high, r| Rim { ctrl, high, r };
    let none = [0.0; 2];
    vec![
        rim(round(12, [9.0, 9.0], none), 36.0, 1.0),
        rim(round(12, [21.0, 13.5], none), 44.0, 1.5),
        rim(round(24, [21.0, 13.5], none), 44.0, 1.5),
        rim(round(12, [18.0, 18.0], none), 24.0, 4.0),
        rim(round(8, [16.0, 11.0], [1.5, 0.0]), 50.0, 1.5),
    ]
}

impl Rim {
    /// The solid with its upper rim rounded; `turned`, its wall's net run the other way up.
    fn body(&self, turned: bool, proofs: Proofs) -> Brep {
        let (n, pts) = (self.ctrl.len(), pieces(&self.ctrl));
        let mut knots = vec![0.0; 4];
        knots.extend((1..n).flat_map(|k| [k as f64; 3]));
        knots.extend([n as f64; 4]);
        // about the x axis by half a turn, the section still runs with the solid on its left
        let place = |x: f64, y: f64, z: f64| if turned { [x, -y, -z] } else { [x, y, z] };
        let held = (pts.iter())
            .flat_map(|&[x, y]| [0.0, self.high].map(|z| place(x, y, z)))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(3, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(pts.len(), 2, held).unwrap(),
            None,
        )
        .unwrap()
        .with_periods();
        let up = if turned { -Vec3::Z } else { Vec3::Z };
        let cap = |z: f64, out: Vec3| {
            let [x, y, z] = place(0.0, 0.0, z);
            frame(p3(x, y, z), out, Vec3::X)
        };
        let doc = Document::default();
        let caps = [cap(0.0, -up), cap(self.high, up)];
        let b = net_tube(&net, caps, &doc).unwrap().finish(&doc).unwrap().0;
        let [x, y, z] = place(pts[0][0], pts[0][1], self.high);
        let ask = round_ask(chain(&b, &[p3(x, y, z)]), self.r);
        let settings = Settings::new().with_proofs(proofs);
        with(&settings, |cx| {
            blend_with(&b, &[ask], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body
    }

    fn volume(&self) -> f64 {
        let (length, area) = length_and_area(&pieces(&self.ctrl));
        let r = self.r;
        let (corner, moment) = ((1.0 - PI / 4.0) * r * r, (5.0 / 6.0 - PI / 4.0) * r * r * r);
        area * self.high - corner * length + TAU * moment
    }
}

/// Every use of an edge states no less than it stands off, and the wall's of its rail only rounding.
#[test]
fn a_rail_along_its_walls_net_states_the_walls_own_distance() {
    for (i, rim) in rims().iter().enumerate() {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for turned in [false, true] {
                let what = format!("rim {i}, {proofs:?}, turned {turned}");
                let body = rim.body(turned, proofs);
                let mut rails = 0;
                for f in body.faces() {
                    let own_wall = matches!(f.surface(), Surface::Nurbs(_));
                    for u in f.loops().flat_map(scx_brep::Loop::uses) {
                        let (
                            EdgeShape::Curve { curve, interval },
                            UseGeom::Pcurve { curve: on, .. },
                        ) = (u.edge().shape(), u.geom())
                        else {
                            continue;
                        };
                        let off = (0..=997).fold(0.0_f64, |m, k| {
                            let t = interval.min() + interval.length() * f64::from(k) / 997.0;
                            m.max((f.surface().point(on.point(t)) - curve.point(t)).length())
                        });
                        let stated = u.bound().map_or(0.0, |r| r.acc.length().mm());
                        assert!(off <= stated + 1e-12, "{what}: {off:e}, stated {stated:e}");
                        if own_wall {
                            assert!(stated < 1e-9, "{what}: {stated:e}");
                            rails += 1;
                        }
                    }
                }
                // the lower rim, the rail, and the seam from both sides
                assert_eq!(rails, 4, "{what}");
            }
        }
    }
}

/// The rounded solids are right by hand, and their whole check is done within one grant, the oval's
/// with twice the pieces too. With the round's distance stated on the wall's use the second rim took
/// 69,632 units and the last 95,232; the most any takes is now 13,312.
#[test]
fn the_check_of_a_rounded_net_rim_stays_small() {
    for (i, rim) in rims().iter().enumerate() {
        for turned in [false, true] {
            let what = format!("rim {i}, turned {turned}");
            let body = rim.body(turned, Proofs::Sample);
            let (got, want) = (vol(&body), rim.volume());
            assert!((got - want).abs() < 2e-6, "{what}: {got}, by hand {want}");
            let grant = Settings::new().with_budget(20_000);
            let found = with(&grant, |cx| scx_check::check(&body, cx, Scope::Full))
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(found.is_clean(), "{what}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
        }
    }
}
