// Written for solidcorex. Apache-2.0.
//! A round too large to reach the end of its edge, because its ball turns back before (#4037).
//!
//! A block 20 deep has its top at z 0 and its front at y -10. Its underside slopes up along the
//! front by 30 degrees, and the edge between the two is rounded by R, so that the front narrows to
//! nothing at x 0. The block ends shortly before that. The edge between top and front is then
//! rounded by r.
//!
//! Past the place where the front is as high as r, the ball rolls on inside the slope's round. Its
//! centre is R - r from that round's axis, and `x sin 30 + r cos 30` under it, measured square to
//! the slope. Where the two are equal the ball runs square to the edge and turns back. At
//! `x = (R - r - r cos 30) / sin 30` that is short of the end for every r over
//! `(R - end sin 30) / (1 + cos 30)`. The march of the ball crept toward this place in 65,536 steps
//! and the blend was refused without a size, where the sizes beside it name one at once.
//!
//! The volumes are worked out without the kernel: the body's by hand, the round's as the integral
//! along x of what the slice there loses, between the outline and the arcs of the balls that reach
//! it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{sin_cos, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body` with `edges` rounded by `r`, and the work it took.
fn rounded(
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    proofs: Proofs,
) -> (Result<Brep, InsertError>, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend(body, &[ask], cx).map(|b| b.done.body);
    (got, scratch.charged())
}

fn vol(body: &Brep) -> f64 {
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    volume(body, accuracy, &mut Scratch::new(), budget, &stop)
        .unwrap()
        .value
}

/// The edge of `body` whose ends' middle is `m`.
fn edge_at(body: &Brep, m: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let (a, b) = (e.start().point(), e.end().point());
            (a + (b - a) * 0.5 - m).length() < 1e-6
        })
        .unwrap()
        .id()
}

fn block(from: Point3, size: [f64; 3]) -> Brep {
    let at = Frame::new(from, Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let op = scx_boolean::BooleanOp::Subtract;
    scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The block with its slope's edge rounded by `big`, from 20 before the place where its front
/// narrows to nothing to `short` before it, along `way` (1 or -1) in x; and its top edge.
fn sloped(big: f64, short: f64, way: f64) -> (Brep, EdgeId) {
    let (sin, cos) = sin_cos(30_f64.to_radians());
    let long = 20.0 - short;
    let from = if way > 0.0 { -20.0 } else { short };
    let whole = block(Point3::new(from, -10.0, -30.0), [long, 20.0, 30.0]);
    // the slope's plane is `big` square to it under the round's axis, which meets z 0 at x 0
    let up = Vec3::new(way * cos, 0.0, sin);
    let down = Vec3::new(way * sin, 0.0, -cos);
    let corner = Point3::new(0.0, way * 30.0, 0.0) + up * -60.0 + down * big;
    let at = Frame::new(corner, down, up).unwrap();
    let doc = Document::default();
    let under = scx_make::block(
        &at,
        [120.0, 60.0, 60.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let body = less(&whole, &under);
    let x = -way * (short + 0.5 * long);
    let low = edge_at(&body, Point3::new(x, -10.0, (way * x * sin - big) / cos));
    let body = rounded(&body, vec![low], big, Proofs::Prove).0.unwrap();
    let top = edge_at(&body, Point3::new(x, -10.0, 0.0));
    (body, top)
}

/// The volume of [`sloped`], by hand.
fn sloped_volume(big: f64, short: f64) -> f64 {
    let (sin, cos) = sin_cos(30_f64.to_radians());
    let long = 20.0 - short;
    let height = (0.5 * (20.0 + short) * sin + big) / cos;
    long * (20.0 * height - (1.0 - PI / 4.0) * big * big / cos)
}

/// The size named for a round of `r` on `top` of `body`, and the work of the refusal.
fn named(body: &Brep, top: EdgeId, r: f64, proofs: Proofs) -> (f64, u64) {
    let (got, work) = rounded(body, vec![top], r, proofs);
    match got {
        Err(InsertError::TooLarge { edge, fits, .. }) if edge == top => (fits, work),
        got => panic!("r {r} {proofs:?}: {:?}", got.map(|b| vol(&b))),
    }
}

/// The size a round of the top edge fits its faces at: the front's height at the end, less the
/// margin of a hundredth every such size is named with.
fn fits_the_front(short: f64) -> f64 {
    short * tan(30_f64.to_radians()) - 0.01
}

/// The balls of 1.25, 1.1 and 1.4 turn back short of the end. They were refused after 267,000 units
/// each, 8 to 9 s, as a march that stalls. The sizes beside them take 14,900 to 24,700. Whether the ball
/// comes back onto the front is marched as well since #3416: 1.1 takes 40,283.
#[test]
fn a_round_whose_ball_turns_back_is_refused_as_the_sizes_beside_it_are() {
    for (big, short, sizes) in [
        (1.5, 0.8, &[1.1, 1.2, 1.25, 1.4][..]),
        (1.5, 0.3, &[1.0, 1.1, 1.25, 1.4]),
        (2.0, 0.3, &[1.25, 1.4]),
    ] {
        let (body, top) = sloped(big, short, 1.0);
        let whole = sloped_volume(big, short);
        assert!((vol(&body) - whole).abs() < 1e-6);
        let mut size = 0.0;
        for proofs in Proofs::ALL {
            for &r in sizes {
                let (fits, work) = named(&body, top, r, proofs);
                assert!(
                    (fits - fits_the_front(short)).abs() < 1e-6,
                    "{big} {short} {r} {proofs:?}: {fits}"
                );
                assert!(work < 45_000, "{big} {short} {r} {proofs:?}: {work}");
                size = fits;
            }
        }
        // the size named builds: the ball stays on the front all along
        let b = rounded(&body, vec![top], size, Proofs::Prove).0.unwrap();
        let by_hand = whole - (1.0 - PI / 4.0) * size * size * (20.0 - short);
        assert!((vol(&b) - by_hand).abs() < 1e-6, "{big} {short} {size}");
    }
}

/// Up to the size whose ball turns back at the end itself (1.01823 and 1.15218) the ball rolls on
/// inside the slope's round and comes to the end.
#[test]
fn a_round_whose_ball_turns_back_past_the_end_builds() {
    for (big, short, r, by_hand) in [
        (1.5, 0.8, 0.5, 2959.078453939),
        (1.5, 0.8, 1.0, 2955.935862827),
        (1.5, 0.8, 1.0172, 2955.784744553),
        (1.5, 0.3, 0.5, 2979.265683298),
        (2.0, 0.3, 1.0, 3194.930709412),
        (2.0, 0.3, 1.1, 3193.967599275),
    ] {
        let (body, top) = sloped(big, short, 1.0);
        let b = rounded(&body, vec![top], r, Proofs::Prove).0.unwrap();
        assert!((vol(&b) - by_hand).abs() < 1e-6, "{big} {short} {r}");
    }
}

/// The slope at the other end of the edge, and the whole block mirrored. The ball of 1.1 takes up to
/// 60,515 units here, 53,771 before the way back onto the front was marched too (#3416). It took up to 30,001 before a march's steps were also read
/// over shorter spans (#2399), and 267,000 as a stall.
#[test]
fn a_ball_turns_back_the_same_at_either_end_and_mirrored() {
    let (body, top) = sloped(1.5, 0.8, -1.0);
    let (plain, was) = sloped(1.5, 0.8, 1.0);
    let map = relations::mirrored();
    let before = relations::measure(&plain).unwrap();
    let (image, _) = relations::scales(&plain, &before, &map).unwrap();
    for (body, top) in [(&body, top), (&image, was)] {
        for r in [1.1, 1.25, 1.4] {
            let (fits, work) = named(body, top, r, Proofs::Prove);
            assert!((fits - fits_the_front(0.8)).abs() < 1e-6, "{r}: {fits}");
            let most = if r == 1.1 { 65_000 } else { 40_000 };
            assert!(work < most, "{r}: {work}");
        }
        let b = rounded(body, vec![top], 1.0, Proofs::Prove).0.unwrap();
        assert!((vol(&b) - 2955.935862827).abs() < 1e-6);
    }
}

/// The block turned, and a million off as well, and the block as a hollow in a larger one, where the round
/// fills its corner.
#[test]
fn a_ball_turns_back_the_same_turned_far_off_and_in_a_hollow() {
    let (body, top) = sloped(1.5, 0.8, 1.0);
    let mut parts: Vec<(Brep, EdgeId, f64)> = [relations::turned(), relations::far()]
        .iter()
        .map(|map| (relations::moved(&body, map).unwrap(), top, 2955.935862827))
        .collect();
    let around = block(Point3::new(-40.0, -40.0, -60.0), [80.0; 3]);
    let hollow = less(&around, &body);
    let x = -0.5 * (20.0 + 0.8);
    let edge = edge_at(&hollow, Point3::new(x, -10.0, 0.0));
    parts.push((hollow, edge, 80.0 * 80.0 * 80.0 - 2955.935862827));
    for (body, top, by_hand) in &parts {
        for r in [1.1, 1.25, 1.4] {
            let (fits, work) = named(body, *top, r, Proofs::Prove);
            assert!((fits - fits_the_front(0.8)).abs() < 1e-6, "{r}: {fits}");
            let most = if r == 1.1 { 65_000 } else { 40_000 };
            assert!(work < most, "{r}: {work}");
        }
        let b = rounded(body, vec![*top], 1.0, Proofs::Prove).0.unwrap();
        assert!(
            (vol(&b) - by_hand).abs() < 1e-5 + 1e-9 * by_hand,
            "{} by hand {by_hand}",
            vol(&b)
        );
    }
}

/// Which of the faces beside the top edge [`on_nets`] writes as nets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Beside {
    Top,
    Front,
    Round,
}

/// `body` with the faces of `which` as nets over their own boxes.
fn on_nets(body: &Brep, which: &[Beside]) -> Brep {
    let doc = Document::default();
    let mut draft = body.clone().into_draft();
    for f in body.faces() {
        let side = match f.surface() {
            Surface::Cylinder(_) => Beside::Round,
            Surface::Plane(p) if p.frame().z().as_vec().dot(Vec3::Z).abs() > 0.999 => Beside::Top,
            Surface::Plane(p)
                if p.frame().z().as_vec().dot(Vec3::Y).abs() > 0.999
                    && p.frame().origin().y < 0.0 =>
            {
                Beside::Front
            }
            _ => continue,
        };
        if !which.contains(&side) {
            continue;
        }
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, budget, &stop)
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// On nets the search for the size that fits takes most of the work, about 190,000 units where the
/// top is one, for the sizes beside it too. The march took 260,000 more.
#[test]
fn a_ball_turns_back_the_same_on_nets() {
    let (body, top) = sloped(1.5, 0.8, 1.0);
    for which in [
        &[Beside::Top][..],
        &[Beside::Front],
        &[Beside::Round],
        &[Beside::Top, Beside::Front, Beside::Round],
    ] {
        let nets = on_nets(&body, which);
        let [beside, turns] = [1.4, 1.25].map(|r| named(&nets, top, r, Proofs::Prove));
        for (fits, _) in [beside, turns] {
            assert!((fits - fits_the_front(0.8)).abs() < 1e-6, "{which:?}");
        }
        assert!(
            turns.1 < beside.1 + 40_000,
            "{which:?}: {turns:?} {beside:?}"
        );
        let b = rounded(&nets, vec![top], 1.0, Proofs::Prove).0.unwrap();
        assert!((vol(&b) - 2955.935862827).abs() < 1e-6, "{which:?}");
    }
}

/// A block 40 long whose underside is a bore of radius 10 across it, 2 under the top at its highest,
/// the front's edge there rounded by 1.5; and its top edge.
fn arched() -> (Brep, EdgeId) {
    let whole = block(Point3::new(-20.0, -10.0, -30.0), [40.0, 20.0, 30.0]);
    let (doc, axis) = (Document::default(), Point3::new(0.0, -20.0, -12.0));
    let at = Frame::new(axis, Vec3::Y, Vec3::X).unwrap();
    let bore = scx_make::cylinder(&at, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let body = less(&whole, &bore);
    let arcs = body
        .edges()
        .filter(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.y + 10.0).abs() < 1e-9 && p.x.abs() < 19.0
            })
        })
        .map(Edge::id)
        .collect();
    let body = rounded(&body, arcs, 1.5, Proofs::Prove).0.unwrap();
    let top = edge_at(&body, Point3::new(0.0, -10.0, 0.0));
    (body, top)
}

/// Over the bore a ball of r rolls onto the round and off it again. At the top its centre is
/// r - 1/2 under the round's axis, which it can't be past 3/2 - r: every ball over 1 is held up
/// there. That is told in the work of any other refusal (553,000 units before, and no size), with the
/// height of the front over the bore, 1/2, less the margin.
#[test]
fn a_ball_held_up_over_a_bore_is_refused_as_soon() {
    let (body, top) = arched();
    let (fits, work) = named(&body, top, 1.001, Proofs::Prove);
    assert!((fits - 0.49).abs() < 1e-6, "{fits}");
    assert!(work < 100_000, "{work}");
    assert!(rounded(&body, vec![top], fits, Proofs::Prove).0.is_ok());
}
