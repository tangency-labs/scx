// Written for solidcorex. Apache-2.0.
//! Two bodies whose walls share a side line there to the second order, and cross again far from
//! it (row PF8689).
//!
//! **Truth.** The volume between the two walls where they have changed places, summed over the
//! walls themselves by a rule of its own ([`overlap`]).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{LoftRules, Section, loft_piecewise};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

const HIGH: f64 = 20.0;

/// The body between the wall and `y = to`: on every section (evenly up [`HIGH`]) the wall is
/// `y = c[0] t^2 + c[1] t^3 + c[2] t^4 + c[3] t^5`, `x = 10 t`, and as the loft skins it between.
fn body(sections: &[[f64; 4]], to: f64) -> Brep {
    let last = f64::from(u32::try_from(sections.len() - 1).unwrap());
    let sections: Vec<Section> = (0_u32..)
        .zip(sections)
        .map(|(i, &[a, b, c, d])| {
            let y = [
                0.0,
                0.0,
                0.1 * a,
                0.3 * a + 0.1 * b,
                0.6 * a + 0.4 * b + 0.2 * c,
                a + b + c + d,
            ];
            let p: Vec<Point2> = (0_u32..)
                .zip(y)
                .map(|(j, y)| Point2::new(2.0 * f64::from(j), y))
                .collect();
            let at = |x: f64, y: f64| Point2::new(x, y);
            let mut round = vec![
                Segment::bezier(&p).unwrap(),
                Segment::line(p[5], at(10.0, to)),
                Segment::line(at(10.0, to), at(0.0, to)),
                Segment::line(at(0.0, to), p[0]),
            ];
            if to < 0.0 {
                round = round.iter().rev().map(Segment::reversed).collect();
            }
            let z = Point3::new(0.0, 0.0, HIGH * f64::from(i) / last);
            Section::new(Frame::new(z, Vec3::Z, Vec3::X).unwrap(), round)
        })
        .collect();
    let (doc, settings, mut scratch, stop) = parts(Proofs::Prove);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    loft_piecewise(&sections, LoftRules::as_saved(), &mut cx)
        .unwrap()
        .body
}

/// The heights `y` of the wall of `b` at the middles of `n[0]` even steps of `x` on the levels at
/// the middles of `n[1]` even steps of `z`: the wall's own point there, found by halving; zeros
/// for a body whose wall is flat, and no number past the wall's end, where the loft skins the last
/// of it as a face of its own (beyond every crossing here, the upper wall well above the lower).
fn heights(b: &Brep, n: [u32; 2]) -> Vec<f64> {
    let wall = b.faces().find(|f| {
        let Surface::Nurbs(n) = f.surface() else {
            return false;
        };
        let e = n.domain();
        let [p, q] = [0.0, 1.0].map(|s| f.surface().point(e.evaluate(s, 0.5)));
        (p.x - q.x).abs() > 7.0 && p.y.abs().min(q.y.abs()) < 1e-6
    });
    let mid = |i: u32, n: u32| (f64::from(i) + 0.5) / f64::from(n);
    let Some(f) = wall else {
        return vec![0.0; (n[0] * n[1]) as usize];
    };
    let Surface::Nurbs(net) = f.surface() else {
        unreachable!()
    };
    let e = net.domain();
    let at = |s: f64, v: f64| f.surface().point(e.evaluate(s, v));
    let halve = |up: bool, below: &dyn Fn(f64) -> bool| {
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..48 {
            let m = 0.5 * (lo + hi);
            if below(m) == up { lo = m } else { hi = m }
        }
        0.5 * (lo + hi)
    };
    let mut out = Vec::new();
    for j in 0..n[1] {
        let z = HIGH * mid(j, n[1]);
        let v = halve(at(0.5, 1.0).z > at(0.5, 0.0).z, &|v| at(0.5, v).z < z);
        for i in 0..n[0] {
            let x = 10.0 * mid(i, n[0]);
            let s = halve(at(1.0, v).x > at(0.0, v).x, &|s| at(s, v).x < x);
            let q = at(s, v);
            if (q.z - z).abs() > 1e-9 || (q.x - x).abs() > 1e-9 {
                out.push(f64::NAN);
                continue;
            }
            out.push(at(s, v).y);
        }
    }
    out
}

/// The volume where `upper`'s wall stands under `lower`'s, by the midpoint rule over the two
/// walls themselves, `v` being the height evenly.
fn overlap(upper: &Brep, lower: &Brep) -> f64 {
    let n = [400, 80];
    let (u, l) = (heights(upper, n), heights(lower, n));
    let sum: f64 = u.iter().zip(&l).map(|(u, l)| (l - u).max(0.0)).sum();
    sum * 10.0 * HIGH / f64::from(n[0] * n[1])
}

fn parts(proofs: Proofs) -> (Document, Settings, Scratch, Stop) {
    let settings = Settings::new().with_proofs(proofs);
    (Document::default(), settings, Scratch::new(), Stop::new())
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, BooleanError> {
    let (doc, settings, mut scratch, stop) = parts(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `k x^3 (x - 6) / 1000` over the lower wall: a line from side to side.
fn line(k: f64) -> [f64; 4] {
    [0.0, -6.0 * k, 10.0 * k, 0.0]
}

/// `5 x^3 ((x - 5)^2 + c) / 10^4` over the lower wall: a loop, where `c` falls below 0.
fn ring(c: f64) -> [f64; 4] {
    [0.0, 12.5 + 0.5 * c, -50.0, 50.0]
}

/// The two bodies, the wall of the first over that of the second by `over`, and every Boolean of
/// them held to the volume between the walls. `refused` names the operations that have no answer:
/// those say that they do not.
fn held(bow: &[f64], over: &[[f64; 4]], refused: &[BooleanOp]) {
    let sum = |(&a, &[_, b, c, d]): (&f64, &[f64; 4])| [a, b, c, d];
    let both: Vec<_> = bow.iter().zip(over).map(sum).collect();
    let bare: Vec<_> = bow.iter().map(|&a| [a, 0.0, 0.0, 0.0]).collect();
    let (upper, lower) = (body(&both, 24.0), body(&bare, -5.0));
    let under = overlap(&upper, &lower);
    assert!(under > 1.0, "{bow:?}: the walls change places over {under}");
    let (u, l) = (volume(&upper), volume(&lower));
    for (op, want) in [
        (BooleanOp::Intersect, under),
        (BooleanOp::Union, u + l - under),
        (BooleanOp::Subtract, u - under),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = run(&upper, &lower, op, proofs);
            if refused.contains(&op) {
                let named = matches!(got, Err(BooleanError::Unsupported(_)));
                assert!(named, "{bow:?} {op:?} {proofs:?}: {got:?}");
                continue;
            }
            let got = volume(&got.unwrap_or_else(|e| panic!("{bow:?} {op:?} {proofs:?}: {e:?}")));
            // The rule's own error over these walls is under 5e-4 (its volume of a whole body
            // against the body's own).
            assert!(
                (got - want).abs() < 1e-3,
                "{bow:?} {op:?} {proofs:?}: {got} for {want}"
            );
        }
    }
}

#[test]
fn a_line_far_from_the_shared_side_is_cut() {
    held(&[0.5, 1.0, 0.2], &[1.0, 2.5, 2.0].map(line), &[]);
    held(&[0.3, -0.6, 0.4, 0.1], &[1.0, 2.0, 1.2, 1.8].map(line), &[]);
}

/// The union is joined through the loop and meets itself along the shared side, an edge of four
/// faces: no manifold solid.
#[test]
fn a_loop_far_from_the_shared_side_is_cut() {
    let over = [4.0, -4.0, 4.0].map(ring);
    held(&[0.0; 3], &over, &[BooleanOp::Union]);
    held(&[0.5, 1.0, 0.2], &over, &[BooleanOp::Union]);
}

/// The surfaces' own search does not settle this pair: refused, never cut without the loop.
#[test]
fn a_loop_that_is_not_settled_is_refused() {
    use BooleanOp::{Intersect, Subtract, Union};
    let over = [4.0, -4.0, -3.0, 4.0].map(ring);
    held(&[0.3, -0.6, 0.4, 0.1], &over, &[Intersect, Subtract, Union]);
}
