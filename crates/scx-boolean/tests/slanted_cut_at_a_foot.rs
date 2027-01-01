// Written for solidcorex. Apache-2.0.
//! Row `PF13412` (#4135): a slanted plane, the bottom of a round groove and the foot of a post in the
//! groove that meet in one point, and the place a thousandth to either side.
//!
//! A block 60 x 30 x 20, its top at z = 20, a groove of radius 1 about the line x = 30, z = 20, and a post
//! 1 x 1 in it, its front at y = 1. The plane `y + (20 - z) = s` cuts the front top edge away. It meets the
//! post's front at z = 19 where s = 2, which is where the foot's front edge is lowest. The Boolean
//! was right there all along: what ended in `Defect(Piece)` was given a part that the chamfer had left with a
//! groove wall that crosses itself (`post_in_groove` in scx-blend).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The part's axes in the world: as drawn, or turned out of all three.
fn turned(on: bool, [x, y, z]: [f64; 3]) -> Vec3 {
    if !on {
        return Vec3::new(x, y, z);
    }
    let (c, s) = (fmath::cos(0.7), fmath::sin(0.7));
    let (x, y) = (c * x - s * y, s * x + c * y);
    let (c, s) = (fmath::cos(0.4), fmath::sin(0.4));
    Vec3::new(c * x + s * z, y, c * z - s * x)
}

fn frame(on: bool, at: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let at = Point3::ORIGIN + turned(on, at);
    Frame::new(at, turned(on, z), turned(on, x)).unwrap()
}

fn block(f: &Frame, size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(f, size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> Brep {
    cx(proofs, |cx| boolean(a, b, how, cx).unwrap().body)
}

fn vol(b: &Brep) -> f64 {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let near = RelAccuracy::new(1e-11).unwrap();
    volume(b, near, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// How much of the post's part within the groove lies above the plane: at each x the groove is
/// `h = sqrt(1 - x^2)` deep, and the plane `s - y` below the top. By Simpson's rule over x.
fn foot_above(s: f64) -> f64 {
    let over = |h: f64, u: f64| {
        if u <= h {
            0.5 * u * u
        } else {
            0.5 * h * h + h * (u - h)
        }
    };
    let at = |x: f64| {
        let h = (1.0 - x * x).sqrt();
        over(h, s - 1.0) - over(h, (s - 2.0).max(0.0))
    };
    let n = 4000_u32;
    let step = 1.0 / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * at(-0.5 + step * f64::from(i))
        })
        .sum();
    sum * step / 3.0
}

#[test]
fn a_plane_through_the_foot_of_a_post_in_a_groove() {
    // the whole foot: the area under the circle's arc over half a radius either side, 1 deep
    let foot_whole = 0.5 * 0.75_f64.sqrt() + core::f64::consts::PI / 6.0;
    let up = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    for on in [false, true] {
        let whole = block(&frame(on, [0.0; 3], up, x), [60.0, 30.0, 20.0]);
        let axis = frame(on, [30.0, -1.0, 20.0], [0.0, 1.0, 0.0], x);
        let mm = Length::from_mm;
        let groove = made::cylinder(&axis, mm(1.0), mm(41.0), &Document::default())
            .unwrap()
            .body;
        let post = block(&frame(on, [29.5, 1.0, 18.0], up, x), [1.0, 1.0, 2.0]);
        let part = op(&whole, &groove, BooleanOp::Subtract, Proofs::Prove);
        let part = op(&part, &post, BooleanOp::Union, Proofs::Prove);
        let foot = op(&post, &groove, BooleanOp::Intersect, Proofs::Prove);
        for s in [1.999, 2.0, 2.001] {
            // a block over the plane, from 10 below the top
            let f = frame(on, [-5.0, s - 10.0, 10.0], [0.0, -1.0, 1.0], x);
            let cut = op(
                &part,
                &block(&f, [70.0, 40.0, 9.0]),
                BooleanOp::Subtract,
                Proofs::Prove,
            );
            let post_above = 0.5 * (fmath::powi(s - 1.0, 2) - fmath::powi((s - 2.0).max(0.0), 2));
            for net in [false, true] {
                let twin = |b: &Brep| {
                    if net {
                        nurbs_twin(b, &[]).unwrap().body
                    } else {
                        b.clone()
                    }
                };
                let cut = twin(&cut);
                for (what, tool, all, above) in [
                    ("foot", twin(&foot), foot_whole, foot_above(s)),
                    ("post", twin(&post), 2.0, post_above),
                ] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let got = [
                            (op(&tool, &cut, BooleanOp::Intersect, proofs), all - above),
                            (op(&cut, &tool, BooleanOp::Intersect, proofs), all - above),
                            (op(&tool, &cut, BooleanOp::Subtract, proofs), above),
                        ];
                        for (i, (body, truth)) in got.iter().enumerate() {
                            let case = format!("{what} {s} turned {on} net {net} {proofs:?} {i}");
                            let v = vol(body);
                            assert!((v - truth).abs() < 1e-7, "{case}: {v}, not {truth}");
                            let r = cx(Proofs::Prove, |cx| {
                                scx_check::check(body, cx, Scope::Full).unwrap()
                            });
                            assert!(r.is_clean(), "{case}: {r:?}");
                        }
                        let back = op(&cut, &tool, BooleanOp::Subtract, proofs);
                        let left = vol(&cut) - vol(&back);
                        let case = format!("{what} {s} turned {on} net {net} {proofs:?}");
                        assert!((left - (all - above)).abs() < 1e-6, "{case}: {left}");
                    }
                }
            }
        }
    }
}
