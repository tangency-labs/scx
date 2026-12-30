// Written for solidcorex. Apache-2.0.
//! #3558: a block of 100 x 80 x 20, its top edge at y = 80 rounded curvature-continuous, then the top
//! edge at x = 0 rounded with its tangent chain, over the first round's end. The second round touches
//! the plane of the top at one corner and leaves it by the third power of the way. A pad or a cover
//! over that corner, and the split by the top's plane, were refused with sampled geometry: the fit
//! crosses the plane there by a few 1e-7.

#![allow(clippy::unwrap_used, clippy::panic)]

use crate::sc::b3::{block, chain, edges_at, faces, frame, g2_ask, p3, round_ask, vol, with_cx};
use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface};

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn rounded(proofs: Proofs, big: f64, small: f64) -> Brep {
    let round = |b: &Brep, ask: BlendAsk| {
        with(proofs, |cx| {
            blend_with(b, &[ask], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body
    };
    let b = block([0.0, 0.0, 0.0], [100.0, 80.0, 20.0]);
    let b = round(&b, g2_ask(edges_at(&b, &[p3(50.0, 80.0, 20.0)]), big));
    let b = round(&b, round_ask(chain(&b, &[p3(0.0, 32.0, 20.0)]), small));
    assert_eq!(faces(&b), 10);
    b
}

/// A solid with no finding of the full check. What the check leaves undecided it leaves too for a pad
/// on the block with the first round alone: that round against the pad's underside.
fn no_finding(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert_eq!(found.class, scx_check::Class::Solid, "{what}");
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    if !found.undecided.is_empty() {
        eprintln!("OPEN {what}: {:?}", found.undecided);
    }
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() < 1e-3, "{what}: {got}, by hand {want}");
}

/// The operations over the corner of the block rounded `big` and `small`. The pad and the cover stand
/// on the plane of the top, so they add their own volume and take nothing.
fn over_the_corner(proofs: Proofs, big: f64, small: f64) {
    let b = rounded(proofs, big, small);
    let own = vol(&b);
    let run = |tool: &Brep, op: BooleanOp, want: f64, what: &str| {
        let what = format!("{what}, {proofs:?} {big} {small}");
        let made = with(proofs, |cx| boolean(&b, tool, op, cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .body;
        no_finding(&made, &what);
        near(vol(&made), want, &what);
    };
    let pad = block([0.0, 60.0, 20.0], [20.0, 80.0, 25.0]);
    let cover = block([0.0, 0.0, 20.0], [100.0, 80.0, 25.0]);
    // with proved geometry the joins are refused for another reason, as they were: not held here
    if proofs == Proofs::Sample {
        run(&pad, BooleanOp::Union, own + 2_000.0, "pad");
        run(&cover, BooleanOp::Union, own + 40_000.0, "cover");
    }
    run(&cover, BooleanOp::Subtract, own, "cover taken");
    let what = format!("split, {proofs:?} {big} {small}");
    let at = |z: f64| {
        let f = frame(
            p3(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let plane = Surface::from(Plane::new(f));
        with(proofs, |cx| split(&b, &Tool::Surface(&plane), cx))
            .unwrap_or_else(|e| panic!("{what} at {z}: {e}"))
    };
    let whole = at(20.0);
    assert_eq!((whole.front.len(), whole.back.len()), (0, 1), "{what}");
    no_finding(&whole.done.body, &what);
    near(vol(&whole.done.body), own, &what);
    // a near miss: 0.01 under the top the plane crosses the second round for good
    let two = at(19.99);
    assert_eq!((two.front.len(), two.back.len()), (1, 1), "{what}");
    // (the two solids share the cut between them, which the check names for each)
    let found = with_cx(|cx| scx_check::check(&two.done.body, cx, scx_check::Scope::Full)).unwrap();
    let shared = |f: &scx_check::Finding| matches!(f, scx_check::Finding::NotSolid { .. });
    assert!(found.list.iter().all(shared), "{what}: {:?}", found.list);
    near(vol(&two.done.body), own, &what);
}

#[test]
fn sampled_5_and_2() {
    over_the_corner(Proofs::Sample, 5.0, 2.0);
}

#[test]
fn sampled_3_and_1() {
    over_the_corner(Proofs::Sample, 3.0, 1.0);
}

#[test]
fn sampled_10_and_1() {
    over_the_corner(Proofs::Sample, 10.0, 1.0);
}

#[test]
fn sampled_12_and_5() {
    over_the_corner(Proofs::Sample, 12.0, 5.0);
}

#[test]
fn sampled_3_to_6_with_others() {
    for (big, small) in [
        (3.0, 0.5),
        (4.0, 2.0),
        (5.0, 0.5),
        (5.0, 1.0),
        (5.0, 2.5),
        (6.0, 2.0),
    ] {
        over_the_corner(Proofs::Sample, big, small);
    }
}

#[test]
fn sampled_8_and_10() {
    for (big, small) in [(8.0, 2.0), (8.0, 3.0), (10.0, 3.0)] {
        over_the_corner(Proofs::Sample, big, small);
    }
}

#[test]
fn proved_5_and_2() {
    over_the_corner(Proofs::Prove, 5.0, 2.0);
}

/// A pad whose own side runs through the stretch the second round stays near the top in, 0.05 from the
/// corner at (2, 75), on either side of it.
#[test]
fn a_pad_whose_side_runs_beside_the_corner() {
    let b = rounded(Proofs::Sample, 5.0, 2.0);
    let own = vol(&b);
    for [x0, y0, x1, y1] in [
        [0.0, 60.0, 2.05, 80.0],
        [2.05, 60.0, 20.0, 80.0],
        [0.0, 60.0, 20.0, 74.95],
        [0.0, 74.95, 20.0, 80.0],
        [2.05, 60.0, 20.0, 74.95],
        [0.0, 74.95, 2.05, 80.0],
        [0.0, 60.0, 1.95, 80.0],
        [0.0, 60.0, 20.0, 75.05],
    ] {
        let what = format!("pad {x0} {y0} to {x1} {y1}");
        let pad = block([x0, y0, 20.0], [x1, y1, 25.0]);
        match with(Proofs::Sample, |cx| boolean(&b, &pad, BooleanOp::Union, cx)) {
            Ok(made) => {
                eprintln!(
                    "PAD {what}: {}",
                    vol(&made.body) - own - 5.0 * (x1 - x0) * (y1 - y0)
                );
                no_finding(&made.body, &what);
                near(vol(&made.body), own + 5.0 * (x1 - x0) * (y1 - y0), &what);
            }
            Err(e) => eprintln!("PAD {what}: refused, {e}"),
        }
    }
}
