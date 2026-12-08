// Written for solidcorex. Apache-2.0.
//! Booleans of a ring torus and a block one of whose walls touches its inner equator (`PF895`):
//! the wall cuts the torus in a figure of eight with its node at the touch. The torus has the
//! radii `R` and `r` about `z`, the block is `y >= R - r` around it.
//!
//! Hand-derived truth: the part past the wall, over the meridian disk `rho = R - r cos(t)`, is
//! an arc of `2 acos((R - r) / rho)`, so
//! `V = 4 r^2 int_0^pi rho acos((R - r) / rho) sin^2(t) dt`, an entire integrand on the closed
//! interval, taken by Simpson's rule at 4,000 steps and at 2,000 (they agree to `1e-10`). The
//! torus is `2 pi^2 R r^2`. The pin builds each of these, at the touch and at each offset, to the
//! same volumes within `1e-12` of their size, as [`PIN`] has them, with one or two faces more.
//!
//! A wall off the touch by less than opens the node past the tolerance gives the same eight,
//! and each edge records how far it may stand from the section. It moves the volume by the
//! eight's area times the offset, some `1e-9` of it here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Method};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const BIG: f64 = 10.0;
const SMALL: f64 = 4.0;

fn world(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The torus and the block whose wall stands `off` past the touch, carried by `map`.
fn pair(off: f64, map: Option<&Affine>) -> [Brep; 2] {
    let doc = Document::default();
    let mm = Length::from_mm;
    let ring = made::torus(&world([0.0; 3]), mm(BIG), mm(SMALL), &doc)
        .unwrap()
        .body;
    let block = made::block(
        &world([-20.0, BIG - SMALL + off, -10.0]),
        [mm(40.0), mm(20.0), mm(20.0)],
        &doc,
    )
    .unwrap()
    .body;
    [ring, block].map(|b| match map {
        Some(m) => {
            let mut d = b.edit();
            d.transform(m, &doc).unwrap();
            d.finish(&doc).map(|(b, _)| b).unwrap()
        }
        None => b,
    })
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The part past the wall at the touch (module docs), by `n` steps.
fn past(n: u32) -> f64 {
    let inner = BIG - SMALL;
    let f = |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        let rho = BIG - SMALL * cs;
        rho * fmath::acos((inner / rho).min(1.0)) * sn * sn
    };
    let h = PI / f64::from(n);
    let sum: f64 = (1..n)
        .map(|i| f(h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    4.0 * SMALL * SMALL * (f(0.0) + f(PI) + sum) * h / 3.0
}

/// The pin's volume of each op at the touch, its operands placed as [`pair`]'s.
const PIN: [f64; 3] = [919.0905615426244, 2239.1828468059703, 18239.18284680597];

/// Every op of the pair, both ways round, each under the contract, its closed form and the
/// pin's volume. Each edge of the eight records its distance from the section where the wall is
/// off the touch, by no less than the node's opening, and nothing where it is on it.
fn all(off: f64, map: Option<&Affine>) {
    let doc = Document::default();
    let [ring, block] = pair(off, map);
    let (cap, whole) = (past(4000), 2.0 * PI * PI * BIG * SMALL * SMALL);
    assert!((cap - past(2000)).abs() <= 1e-9);
    let slab = 40.0 * 20.0 * 20.0;
    // The wall's own distance past the touch, as its doubles have it.
    let gap = (BIG - SMALL + off - (BIG - SMALL)).abs();
    let opens = |gap: f64| (2.0 * (BIG - SMALL).max(SMALL) * gap).sqrt();
    // At most the opening of a gap wider by the rounding of lengths near 20.
    let (opening, most) = (opens(gap), 1.001 * opens(gap + 4e-14));
    for (a, b, op, want, pin) in [
        (&ring, &block, BooleanOp::Intersect, cap, PIN[0]),
        (&block, &ring, BooleanOp::Intersect, cap, PIN[0]),
        (&ring, &block, BooleanOp::Subtract, whole - cap, PIN[1]),
        (
            &block,
            &ring,
            BooleanOp::Subtract,
            slab - cap,
            slab - PIN[0],
        ),
        (&ring, &block, BooleanOp::Union, whole + slab - cap, PIN[2]),
        (&block, &ring, BooleanOp::Union, whole + slab - cap, PIN[2]),
    ] {
        let what = format!("{op:?} at {off}");
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = boolean(a, b, op, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let v = volume(&body);
        let stated: Vec<f64> = body
            .edges()
            .filter_map(scx_brep::Edge::accuracy)
            .map(|r| match r.basis {
                Basis::Certified(c) => {
                    assert_eq!(
                        (c.claim, c.method),
                        (Claim::CurveToIntersection, Method::Interval)
                    );
                    r.acc.reveal_length().mm()
                }
                _ => panic!("{what}: {r:?}"),
            })
            .collect();
        scx_check::contract(&body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: contract: {e:?}"));
        assert!((v - want).abs() <= 1e-9 * want, "{what}: {v}, not {want}");
        assert!((v - pin).abs() <= 1e-9 * want, "{what}: {v}, the pin {pin}");
        if map.is_none() && gap == 0.0 {
            assert!(stated.is_empty(), "{what}: {stated:?}");
        } else if map.is_none() {
            assert!(stated.len() >= 2, "{what}: {stated:?}");
            for s in stated {
                assert!(
                    s >= opening && s <= most,
                    "{what}: {s} for {opening} to {most}"
                );
            }
        }
    }
}

#[test]
fn a_wall_touching_the_inner_equator() {
    all(0.0, None);
}

/// The last opens the node by a tenth less than the `1e-5` the two bodies meet within.
#[test]
fn a_wall_just_off_the_inner_equator() {
    for off in [1e-13, -1e-13, 2e-12, -2e-12] {
        all(off, None);
    }
}

/// Turned and moved, the touch is off by the placing's rounding.
#[test]
fn a_wall_touching_the_inner_equator_turned_and_moved() {
    let turn = Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let map = Affine::translation(Vec3::new(13.0, -4.0, 5.0)) * turn.unwrap();
    all(0.0, Some(&map));
}
