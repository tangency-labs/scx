// Written for solidcorex. Apache-2.0.
//! A round that stops square at an earlier one standing in its way, and the cuts that follow it (rows
//! `PF9234`, `PF9730`, Brett D166): the floor edges of a corner between two walls rounded one after the
//! other, the first round tighter than the second or widening away from the corner, then a side of the
//! joint cut off. Inside a corner the rounds fill, outside it they take the same volume away.
//!
//! The truth is an integral of heights over the floor, written without the kernel: a round of `r` in the
//! plane square to its edge stands `r - sqrt(r^2 - (r - d)^2)` over the floor at `d` from the wall; the
//! first runs from wall to wall, the second starts where the first one's rail met its edge, and where both
//! stand the higher one counts.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)] // test

use scx_blend::{BlendAsk, EdgeLaw, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::{block, cut, edge_at, mm, vertex_at, vol};

/// The options of a blend asked to stop at the end of its edge.
fn stopping() -> scx_blend::BlendOptions {
    scx_blend::BlendOptions {
        ends: scx_blend::EndStyle::Square,
        ..scx_blend::BlendOptions::default()
    }
}

/// How long the two edges are, and how high the walls.
const LONG: f64 = 35.0;
const TALL: f64 = 10.0;

/// The floor's corner at the origin, walls along x and y: inside a block, or the block standing in it.
fn corner(inside: bool) -> Brep {
    let part = block([0.0, 0.0, 0.0], [LONG, LONG, TALL]);
    if inside {
        let round_it = block([-5.0, -5.0, -5.0], [LONG + 5.0, LONG + 5.0, TALL + 5.0]);
        cut(&round_it, &part)
    } else {
        part
    }
}

/// `b` with the edge through `at` rounded: `radii` from its end at the corner to its other, evenly.
fn round(b: &Brep, at: [f64; 3], from: [f64; 3], radii: [f64; 2], proofs: Proofs) -> Brep {
    let size = if radii[0].to_bits() == radii[1].to_bits() {
        Size::Radius(mm(radii[0]))
    } else {
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &radii.map(mm),
            vertex_at(b, from),
        );
        Size::law(law.unwrap())
    };
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
        size,
        section: Section::Circle,
    };
    with(proofs, |cx| blend_with(b, &[ask], &stopping(), cx))
        .unwrap_or_else(|e| panic!("{at:?}, {radii:?}, {proofs:?}: {e:?}"))
        .done
        .body
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The integral over `d` from `a` to `b` of a round of `r`'s height at `d` from its wall, none of it past `r`.
fn under(r: f64, a: f64, b: f64) -> f64 {
    let (a, b) = (a.min(r), b.min(r));
    if b <= a {
        return 0.0;
    }
    let circle = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r));
    r * (b - a) - (circle(r - a) - circle(r - b))
}

/// What the two rounds fill of the floor over `x >= off[0]`, `y >= off[1]`: the first along y at the wall x 0
/// by a radius from `first[0]` at the corner to `first[1]`, the second along x by `second`.
fn filled(first: [f64; 2], second: f64, off: [f64; 2]) -> f64 {
    let slice = |y: f64| {
        let r = first[0] + (first[1] - first[0]) * y / LONG;
        let own = under(r, off[0], LONG);
        if y >= second {
            return own;
        }
        let high = second - (second * second - (second - y) * (second - y)).sqrt();
        // where the first round has come down to the second one's height
        let down = if high >= r {
            0.0
        } else {
            r - (r * r - (r - high) * (r - high)).sqrt()
        };
        let from = down.max(first[0]).max(off[0]);
        own - under(r, from, LONG) + high * (LONG - from)
    };
    let mut cuts = vec![off[1], second.max(off[1]), LONG];
    // where the first round's end stops standing over the second one: a bend of the integrand
    let over = |y: f64| {
        let r = first[0] + (first[1] - first[0]) * y / LONG;
        let e = r - first[0];
        let high =
            second - (second * second - (second - y).max(0.0) * (second - y).max(0.0)).sqrt();
        r - (r * r - e * e).sqrt() - high
    };
    if over(off[1]) < 0.0 && over(second) > 0.0 {
        let (mut lo, mut hi) = (off[1], second);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if over(mid) < 0.0 { lo = mid } else { hi = mid }
        }
        cuts.insert(1, lo);
    }
    // the heights rise like a root at a wall and at a rail: both ends smoothed
    let n = 4000;
    cuts.windows(2)
        .map(|w| {
            let sum: f64 = (0..n)
                .map(|i| {
                    let t = (f64::from(i) + 0.5) / f64::from(n);
                    let (s, ds) = (t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t));
                    slice(w[0] + (w[1] - w[0]) * s) * ds
                })
                .sum();
            sum * (w[1] - w[0]) / f64::from(n)
        })
        .sum()
}

/// Two constant rounds do not overlap on the floor, so the integral has a closed form there.
#[test]
fn the_heights_integral_gives_two_constant_rounds_their_closed_form() {
    for (a, b) in [(4.0, 8.0), (3.0, 3.5)] {
        let c = 1.0 - core::f64::consts::FRAC_PI_4;
        let want = c * (a * a * LONG + b * b * (LONG - a));
        let got = filled([a, a], b, [0.0; 2]);
        assert!((got - want).abs() < 5e-5, "{a}, {b}: {got}, want {want}");
    }
}

#[test]
fn a_round_that_stops_square_at_an_earlier_one_takes_the_cuts_that_follow() {
    let mut wrong = Vec::new();
    // the first round tighter than the second, leaning over its end, and both
    for (first, second) in [
        ([4.0, 4.0], 8.0),
        ([3.0, 3.0], 3.5),
        ([4.0, 6.0], 4.0),
        ([4.0, 8.0], 3.0),
        ([3.0, 6.0], 5.0),
    ] {
        for inside in [true, false] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let b = corner(inside);
                let one = round(&b, [0.0, 20.0, 0.0], [0.0; 3], first, proofs);
                let start = [first[0], 0.0, 0.0];
                let two = round(&one, [20.0, 0.0, 0.0], start, [second; 2], proofs);
                // nothing, a slab along the first wall inside its round, one along the second, and both
                for off in [[0.0, 0.0], [2.0, 0.0], [0.0, 1.5], [2.0, 1.5], [6.0, 0.0]] {
                    let mut left = two.clone();
                    let far = LONG + 20.0;
                    if off[0] > 0.0 {
                        left = cut(
                            &left,
                            &block([-10.0, -10.0, -10.0], [off[0] + 10.0, far, 30.0]),
                        );
                    }
                    if off[1] > 0.0 {
                        left = cut(
                            &left,
                            &block([-10.0, -10.0, -10.0], [far, off[1] + 10.0, 30.0]),
                        );
                    }
                    let fill = filled(first, second, off);
                    let open = (LONG - off[0]) * (LONG - off[1]);
                    let bare = if inside {
                        // the block round the corner less what is cut off it, and its opening
                        let side = |o: f64| if o > 0.0 { LONG - o } else { LONG + 5.0 };
                        side(off[0]) * side(off[1]) * (TALL + 5.0) - open * TALL
                    } else {
                        open * TALL
                    };
                    let want = if inside { bare + fill } else { bare - fill };
                    let got = vol(&left);
                    let what =
                        format!("{first:?}, {second}, inside {inside}, {proofs:?}, cut {off:?}");
                    // the rounds' nets lie within 5e-6 of the ball's, over at most 13 by 35 each
                    if (got - want).abs() > 2.0 * 13.0 * 35.0 * 5e-6 {
                        wrong.push(format!("{what}: {got}, want {want}"));
                    }
                    let full = with(proofs, |cx| {
                        scx_check::check(&left, cx, scx_check::Scope::Full)
                    });
                    if !full.unwrap().is_clean() {
                        wrong.push(format!("{what}: not clean"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
