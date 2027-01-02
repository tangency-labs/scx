// Written for solidcorex. Apache-2.0.
//! #3558: a block of 100 x 80 x 20, its top edge at y = 80 rounded curvature-continuous, then the top
//! edge at x = 0 rounded with its tangent chain, over the first round's end. The second round touches
//! the plane of the top at one corner and leaves it by the third power of the way. A pad or a cover
//! over that corner, and the split by the top's plane, were refused with sampled geometry: the fit
//! crosses the plane there by a few 1e-7.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use crate::sc::b3::{
    block, chain, edges_at, extrude_on, faces, frame, g2_ask, p3, polygon, round_ask, vol, with_cx,
};
use scx_blend::{BlendAsk, BlendOptions, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Finding, Undecided};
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

fn round(proofs: Proofs, b: &Brep, ask: BlendAsk) -> Brep {
    with(proofs, |cx| {
        blend_with(b, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body
}

/// The block with the first round alone.
fn first(proofs: Proofs, big: f64) -> Brep {
    let b = block([0.0, 0.0, 0.0], [100.0, 80.0, 20.0]);
    round(
        proofs,
        &b,
        g2_ask(edges_at(&b, &[p3(50.0, 80.0, 20.0)]), big),
    )
}

fn rounded(proofs: Proofs, big: f64, small: f64) -> Brep {
    let b = first(proofs, big);
    let b = round(
        proofs,
        &b,
        round_ask(chain(&b, &[p3(0.0, 32.0, 20.0)]), small),
    );
    assert_eq!(faces(&b), 10);
    b
}

/// The first round against the underside of a part standing over it: not decided.
const UNDER: &str = "SsiRefused";
/// Two edges of the first round's far end, at x = 100, the work limit reached.
const FAR_END: &str = "LoopsCross";

/// A solid with no finding of the full check, which leaves `open` undecided and nothing else.
fn no_finding(b: &Brep, what: &str, open: &[&str]) {
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert_eq!(found.class, scx_check::Class::Solid, "{what}");
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    let got: Vec<&str> = found
        .undecided
        .iter()
        .map(|u| match u {
            Undecided::SsiRefused { .. } => UNDER,
            Undecided::LoopsCross { near, .. } if (near.x - 100.0).abs() < 1e-6 => FAR_END,
            _ => "another",
        })
        .collect();
    assert_eq!(got, open, "{what}: {:?}", found.undecided);
}

/// What the check leaves undecided of a pad and of a cover over the first round `big`, with or without
/// the second one ([`the_first_round_alone_leaves_the_same_open`]).
fn left_open(big: f64) -> [&'static [&'static str]; 2] {
    match big {
        3.0 => [&[], &[FAR_END]],
        4.0 => [&[UNDER], &[UNDER, FAR_END]],
        8.0 | 12.0 => [&[], &[]],
        _ => [&[UNDER], &[UNDER]],
    }
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() < 1e-3, "{what}: {got}, by hand {want}");
}

fn pad_and_cover() -> [Brep; 2] {
    [
        block([0.0, 60.0, 20.0], [20.0, 80.0, 25.0]),
        block([0.0, 0.0, 20.0], [100.0, 80.0, 25.0]),
    ]
}

/// The operations over the corner of the block rounded `big` and `small`. The pad and the cover stand
/// on the plane of the top, so they add their own volume and take nothing.
fn over_the_corner(proofs: Proofs, big: f64, small: f64) {
    let b = rounded(proofs, big, small);
    let own = vol(&b);
    let run = |tool: &Brep, op: BooleanOp, want: f64, what: &str, open: &[&str]| {
        let what = format!("{what}, {proofs:?} {big} {small}");
        let made = with(proofs, |cx| boolean(&b, tool, op, cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .body;
        no_finding(&made, &what, open);
        near(vol(&made), want, &what);
    };
    let [pad, cover] = pad_and_cover();
    let [on_pad, on_cover] = left_open(big);
    run(&pad, BooleanOp::Union, own + 2_000.0, "pad", on_pad);
    run(&cover, BooleanOp::Union, own + 40_000.0, "cover", on_cover);
    run(&cover, BooleanOp::Subtract, own, "cover taken", &[]);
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
    no_finding(&whole.done.body, &what, &[]);
    near(vol(&whole.done.body), own, &what);
    // a near miss: 0.01 under the top the plane crosses the second round for good
    let two = at(19.99);
    assert_eq!((two.front.len(), two.back.len()), (1, 1), "{what}");
    // (the two solids share the cut between them, which the check names for each)
    let found = with_cx(|cx| scx_check::check(&two.done.body, cx, scx_check::Scope::Full)).unwrap();
    let shared = |f: &Finding| matches!(f, Finding::NotSolid { .. });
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

/// With no second round, so no corner, the check leaves the same undecided.
#[test]
fn the_first_round_alone_leaves_the_same_open() {
    for big in [3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0] {
        let b = first(Proofs::Sample, big);
        for (tool, open) in pad_and_cover().iter().zip(left_open(big)) {
            let made = with(Proofs::Sample, |cx| boolean(&b, tool, BooleanOp::Union, cx)).unwrap();
            no_finding(&made.body, &format!("the first round alone, {big}"), open);
        }
    }
}

/// A pad whose own side runs through the stretch the second round stays near the top in, 0.05 from the
/// corner at (2, 75), on either side of it.
#[test]
fn a_pad_whose_side_runs_beside_the_corner() {
    let b = rounded(Proofs::Sample, 5.0, 2.0);
    let own = vol(&b);
    let join = |b: &Brep, [x0, y0, x1, y1]: [f64; 4]| {
        let pad = block([x0, y0, 20.0], [x1, y1, 25.0]);
        with(Proofs::Sample, |cx| boolean(b, &pad, BooleanOp::Union, cx))
    };
    for at in [
        [0.0, 60.0, 2.05, 80.0],
        [2.05, 60.0, 20.0, 80.0],
        [0.0, 60.0, 20.0, 74.95],
        [0.0, 74.95, 20.0, 80.0],
        [2.05, 60.0, 20.0, 74.95],
        [0.0, 74.95, 2.05, 80.0],
        [0.0, 60.0, 1.95, 80.0],
    ] {
        let what = format!("pad {at:?}");
        let made = join(&b, at).unwrap_or_else(|e| panic!("{what}: {e}")).body;
        let [x0, y0, x1, y1] = at;
        // only a pad that reaches over the first round leaves its question
        let over = x1 > 2.0 && y1 > 75.0;
        let open: &[&str] = if over { &[UNDER] } else { &[] };
        no_finding(&made, &what, open);
        near(vol(&made), own + 5.0 * (x1 - x0) * (y1 - y0), &what);
    }
    // the side at y = 75.05 lies on the first round to within the coincidence, all along it: neither
    // with nor without the second round is that built, and never as something else
    for b in [&b, &first(Proofs::Sample, 5.0)] {
        assert!(join(b, [0.0, 60.0, 20.0, 75.05]).is_err());
    }
}

/// The faces of `b` in the plane at height 20, each as its net.
fn top_as_net(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    for f in b.faces() {
        if let Surface::Plane(p) = f.surface()
            && p.frame().z().z.abs() > 0.99
            && (p.frame().origin().z - 20.0).abs() < 0.1
        {
            let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
        }
    }
    let done = draft.finish(&Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

/// The pad joined on at each corner of the block, with the operands in either order, and with the flat
/// of the block held as a net.
#[test]
fn every_corner_either_order_and_the_flat_as_a_net() {
    for (far, net) in [
        ([true, true], false),
        ([false, false], false),
        ([true, false], false),
        ([false, true], true),
    ] {
        let [x, y] = far.map(|far| if far { 1.0 } else { 0.0 });
        let b = block([0.0, 0.0, 0.0], [100.0, 80.0, 20.0]);
        let ask = g2_ask(edges_at(&b, &[p3(50.0, 80.0 * y, 20.0)]), 5.0);
        let b = round(Proofs::Sample, &b, ask);
        let ask = round_ask(chain(&b, &[p3(100.0 * x, 40.0, 20.0)]), 2.0);
        let b = round(Proofs::Sample, &b, ask);
        let own = vol(&b);
        let pad = block(
            [80.0 * x, 60.0 * y, 20.0],
            [80.0 * x + 20.0, 60.0 * y + 20.0, 25.0],
        );
        let b = if net { top_as_net(&b) } else { b };
        for (p, q) in [(&b, &pad), (&pad, &b)] {
            let what = format!("far {far:?}, net {net}");
            let made = with(Proofs::Sample, |cx| boolean(p, q, BooleanOp::Union, cx))
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .body;
            no_finding(&made, &what, &[UNDER]);
            near(vol(&made), own + 2_000.0, &what);
        }
    }
}

/// A pad whose side leaves the corner at (2, 75) along the second round, which is at the plane of the top
/// there, a little aslant: the side cuts the place where the two meet lengthwise. On either side of it, and
/// either way aslant, the pad is joined with its own volume, or the pair is refused. The second pad touches
/// the block at that corner alone: the one finding allowed is that point, with its warning.
#[test]
fn a_pad_whose_side_runs_along_the_contact() {
    let b = rounded(Proofs::Sample, 5.0, 2.0);
    let own = vol(&b);
    let top = frame(
        p3(0.0, 0.0, 20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    for slant in [1e-5, 1e-4, 1e-3, 1e-2, -1e-5, -1e-4, -1e-3, -1e-2] {
        // the side from the corner to y = 80
        let end = [2.0 + 5.0 * slant, 80.0];
        let pads = [
            [[2.0, 75.0], [20.0, 75.0], [20.0, 80.0], end],
            [[0.0, 75.0], [2.0, 75.0], end, [0.0, 80.0]],
        ];
        for (k, corners) in pads.iter().enumerate() {
            let what = format!("slant {slant}, side {k}");
            let pad = extrude_on(&top, polygon(corners), vec![], 0.0, 5.0);
            let Ok(made) = with(Proofs::Sample, |cx| boolean(&b, &pad, BooleanOp::Union, cx))
            else {
                continue;
            };
            let found =
                with_cx(|cx| scx_check::check(&made.body, cx, scx_check::Scope::Full)).unwrap();
            match &found.list[..] {
                [] => {}
                // by hand: its floor is z = 20 over y >= 75 and x <= 2 + slant (y - 75); the first round is
                // under 20 past y = 75, the second by 2 - sqrt(4 - (2 - x)^2) where x < 2. So the two
                // solids share the corner alone, and the result says so
                [Finding::VertexNotManifold { vertex, pieces: 2 }] if k == 1 => {
                    let at = made.body.vertex(*vertex).unwrap().point();
                    assert!(at.distance(p3(2.0, 75.0, 20.0)) < 1e-5, "{what}: {at:?}");
                    let said = |w: &Warning| {
                        w.entity == Entity::Vertex(*vertex)
                            && matches!(w.kind, WarningKind::Pinched { .. })
                    };
                    assert!(made.report.warnings.iter().any(said), "{what}");
                }
                list => panic!("{what}: {list:?}"),
            }
            if k == 1 {
                assert_eq!(made.body.lumps().count(), 2, "{what}");
            }
            near(vol(&made.body), own + vol(&pad), &what);
        }
    }
}
