// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c45 range (f6b321b9ce), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - #40122: two bodies stacked a hair apart, of unlike outlines.
//! - #44039: a plain pin a hair clear of its hole, or a hair too thick for it.
//! - #38959: a cylinder sunk a hair into a flat face.
//! - #43947: a slab that takes a thin cap off a torus.
//!
//! scx built every one of these before the pin moved: tests alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Intersect, Subtract, Union};
use scx_brep::{Brep, Document};
use scx_num::fmath;
use scx_testkit::bodies::made;

use crate::sc::{cuboid, frame, mm, rod, run};
use crate::sc_repin_c41_booleans::holds;

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A round post on a round one, on a wider one and on a block, `gap` clear: one body where the gap
/// is no more than the resolution, two where it is wider.
#[test]
fn stacked_bodies_a_hair_apart_join_up_to_the_resolution() {
    let post = rod([0.0; 3], UP, 4.0, 9.0);
    let foot = cuboid([-5.0, -5.0, 0.0], [5.0, 5.0, 9.0]);
    for (gap, n) in [(2e-6, 1), (9e-6, 1), (1.9e-5, 2), (1e-4, 2)] {
        let above = |r| rod([0.0, 0.0, 9.0 + gap], UP, r, 6.0);
        let lid = cuboid([-2.0, -2.0, 9.0 + gap], [2.0, 2.0, 15.0 + gap]);
        for (what, below, top, want, touch) in [
            ("equal posts", &post, above(4.0), PI * 16.0 * 15.0, 51.0),
            ("a thin post", &post, above(2.5), PI * (144.0 + 37.5), 20.0),
            ("a block", &foot, lid, 996.0, 16.0),
        ] {
            let what = format!("{what}, {gap:e} apart");
            // a gap that closes may be filled or taken up by either body
            let within = touch * gap + 1e-6;
            holds(&run(below, &top, Union), n, want, within, &what);
            holds(&run(&top, below, Union), n, want, within, &what);
        }
    }
}

/// A plate 9 thick with a hole of radius `r + gap`, and a pin of radius `r` through it, its seam
/// turned. A gap wider than the zone stays; a pin too thick by more is cut by its own ring.
#[test]
fn a_pin_a_hair_clear_of_its_hole_or_too_thick_for_it() {
    let doc = Document::default();
    let (thick, r, long) = (9.0, 4.0, 20.0);
    let pin_volume = PI * r * r * long;
    for gap in [5e-6_f64, 1.3e-5, 2.2e-5, -1.05e-5, -1.9e-5, -3e-5] {
        let hole = r + gap;
        let plate = run(
            &rod([0.0; 3], UP, 3.0 * r, thick),
            &rod([0.0, 0.0, -5.0], UP, hole, thick + 10.0),
            Subtract,
        );
        let plate_volume = PI * (9.0 * r * r - hole * hole) * thick;
        let ring = PI * (r * r - hole * hole).max(0.0) * thick;
        // the ring between the two walls, which may go to either side while it is within the zone
        let within = if gap.abs() < 2e-5 {
            2.0 * PI * r * gap.abs() * thick * 1.01 + 1e-6
        } else {
            1e-6
        };
        for turn in [0.0_f64, 0.7] {
            let x = [fmath::cos(turn), fmath::sin(turn), 0.0];
            let pin = made::cylinder(&frame([0.0, 0.0, -3.0], UP, x), mm(r), mm(long), &doc)
                .unwrap()
                .body;
            let what = format!("gap {gap:e}, seam at {turn}");
            let volume_of = |a: &Brep, b: &Brep, op| crate::sc::volume(&run(a, b, op));
            for (op, a, b, want) in [
                (Union, &plate, &pin, plate_volume + pin_volume - ring),
                (Subtract, &plate, &pin, plate_volume - ring),
                (Subtract, &pin, &plate, pin_volume - ring),
            ] {
                let got = volume_of(a, b, op);
                assert!((got - want).abs() <= within, "{what} {op:?}: {got}, {want}");
            }
        }
    }
}

/// A cylinder lying in the top of a block, `deep` below it at its lowest line, inside the block's
/// length or past both of its ends.
#[test]
fn a_cylinder_sunk_a_hair_into_a_flat_joins() {
    let (wide, long, tall, r) = (36.0, 30.0, 10.0, 5.0_f64);
    let block = cuboid([0.0; 3], [wide, long, tall]);
    for deep in [1.1e-5, 1.95e-5, 2.1e-5, 4e-5, 1e-3] {
        let low = r - deep;
        let segment = r * r * fmath::acos(low / r) - low * (r * r - low * low).sqrt();
        for (from, length, over) in [(5.0, 20.0, 20.0), (-5.0, 40.0, long)] {
            let bar = rod([18.0, from, tall + r - deep], [0.0, 1.0, 0.0], r, length);
            let shared = segment * over;
            let what = format!("{deep:e} deep from {from}");
            let both = wide * long * tall + PI * r * r * length - shared;
            holds(&run(&block, &bar, Union), 1, both, shared + 1e-6, &what);
            holds(&run(&bar, &block, Union), 1, both, shared + 1e-6, &what);
        }
    }
}

/// What a plane at height `level` over the centre, its normal leaning by `lean` towards +x, takes
/// off the top of a torus of radii `big` and `small`: over each angle round the axis, the
/// segment of the tube's circle beyond a line, weighted by its distance from the axis.
fn cap(big: f64, small: f64, lean: f64, level: f64) -> f64 {
    let (sn, cs) = (fmath::sin(lean), fmath::cos(lean));
    let slice = |u: f64| {
        let across = sn * fmath::cos(u);
        let size = (across * across + cs * cs).sqrt();
        let h = (level - big * across) / size;
        if h >= small {
            return 0.0;
        }
        let half = (small * small - h * h).sqrt();
        let segment = small * small * fmath::acos(h / small) - h * half;
        let moment = 2.0 / 3.0 * half * half * half;
        big * segment + moment * across / size
    };
    // the half turn, up to where the plane leaves the tube
    let mut end = PI;
    if slice(PI) == 0.0 {
        let (mut on, mut off) = (0.0, PI);
        for _ in 0..80 {
            let mid = 0.5 * (on + off);
            if slice(mid) > 0.0 {
                on = mid;
            } else {
                off = mid;
            }
        }
        end = on;
    }
    let n = 20_000_u32;
    let step = end / f64::from(n);
    let inner: f64 = (0..n).map(|i| slice((f64::from(i) + 0.5) * step)).sum();
    2.0 * inner * step
}

/// A slab over a torus, leaning by a hundredth to either side, that reaches 0.001 into its top: the
/// cap lies over the ring's seam, or across from it.
#[test]
fn a_slab_takes_a_thin_cap_off_a_torus() {
    let doc = Document::default();
    let (big, small, lean, deep) = (12.0, 3.5, 1e-2, 1e-3);
    let whole = 2.0 * PI * PI * big * small * small;
    let level = big * fmath::sin(lean) + small - deep;
    let want = cap(big, small, lean, level);
    let ring = made::torus(
        &frame([0.0; 3], UP, [1.0, 0.0, 0.0]),
        mm(big),
        mm(small),
        &doc,
    )
    .unwrap()
    .body;
    for side in [1.0, -1.0] {
        let (sn, cs) = (side * fmath::sin(lean), fmath::cos(lean));
        let at = [sn * level - 40.0 * cs, -40.0, cs * level + 40.0 * sn];
        let slab = made::block(
            &frame(at, [sn, 0.0, cs], [cs, 0.0, -sn]),
            [mm(80.0), mm(80.0), mm(10.0)],
            &doc,
        )
        .unwrap()
        .body;
        let what = format!("lean {lean} to {side}");
        let within = 2e-3 * want;
        holds(&run(&ring, &slab, Subtract), 1, whole - want, within, &what);
        holds(&run(&ring, &slab, Intersect), 1, want, within, &what);
    }
}
