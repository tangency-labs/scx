// Written for solidcorex. Apache-2.0.
//! A step's tread raised past a post that stands on it, and one lowered past the floor of a pit in it,
//! far enough that the riser beside it is used up as well (row `PF11837`). The post or the pit has
//! many sides, and all of them are gone in the result: each is told at once, and no plane of theirs is
//! read. Every wanted volume is of two blocks side by side.
//!
//! These hold what a saved move does past an end ([`scx_local::PastEnd::AsBefore`]): what a hole holds goes along. By default it stays
//! (Brett's D211 and D212, `stops_at_an_end.rs`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces_with};
use scx_surface::{Plane, Surface};

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The block from the origin to `(x, 20, z)`.
fn block(x: f64, z: f64, cx: &mut Cx<'_>) -> Brep {
    let size = [x, 20.0, z].map(Length::from_mm);
    scx_make::block(&frame(0.0), size, cx).unwrap().body
}

/// The prism of `n` sides round `(15, 10)`, 3 to each corner, between two heights.
fn prism(n: usize, [low, high]: [f64; 2], cx: &mut Cx<'_>) -> Brep {
    let ring = |z: f64| {
        (0..n).map(move |i| {
            let (s, c) = sin_cos(std::f64::consts::TAU * i as f64 / n as f64);
            Point3::new(15.0 + 3.0 * c, 10.0 + 3.0 * s, z)
        })
    };
    let corners: Vec<Point3> = ring(low).chain(ring(high)).collect();
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

/// A tread at 5 from x 10 to 20 beside a block `beside` high. A post on it up to 7, or a pit in it down
/// to 4. The body and its tread.
fn stepped(n: usize, beside: f64, post: bool) -> (Brep, FaceId) {
    let body = with_cx(Proofs::Prove, |cx| {
        let (low, high) = if beside > 5.0 {
            (block(20.0, 5.0, cx), block(10.0, beside, cx))
        } else {
            let right = Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let size = [10.0, 20.0, 5.0].map(Length::from_mm);
            let right = scx_make::block(&right, size, cx).unwrap().body;
            (block(20.0, beside, cx), right)
        };
        let step = boolean(&low, &high, BooleanOp::Union, cx).unwrap().body;
        let (heights, op) = if post {
            ([5.0, 7.0], BooleanOp::Union)
        } else {
            ([4.0, 5.0], BooleanOp::Subtract)
        };
        let round = prism(n, heights, cx);
        boolean(&step, &round, op, cx).unwrap().body
    });
    let tread = |f: &scx_brep::Face<'_>| {
        let flat = f.outward_flat();
        flat.is_some_and(|(o, m)| m.z > 0.9 && (o.z - 5.0).abs() < 1e-9)
    };
    let tread = body.faces().find(tread).unwrap().id();
    (body, tread)
}

/// The tread moved by `by` along its normal, asked each way: the bodies and the work of each.
fn moved(body: &Brep, tread: FaceId, by: f64, proofs: Proofs) -> [(Brep, u64); 3] {
    let d = Length::from_mm(by);
    let offset = with_cx(proofs, |cx| {
        offset_faces_with(
            body,
            &[(tread, d)],
            Join::Extend,
            scx_local::PastEnd::AsBefore,
            cx,
        )
        .unwrap()
    });
    let shifted = with_cx(proofs, |cx| {
        direct::move_faces_with(
            body,
            &[tread],
            Motion::Translate(Vec3::Z * by),
            scx_local::PastEnd::AsBefore,
            cx,
        )
        .unwrap()
    });
    let to = Surface::Plane(Plane::new(frame(5.0 + by)));
    let replaced = with_cx(proofs, |cx| {
        direct::replace_faces_with(body, &[(tread, to)], scx_local::PastEnd::AsBefore, cx).unwrap()
    });
    [
        (offset.body, offset.report.work),
        (shifted.body, shifted.report.work),
        (replaced.body, replaced.report.work),
    ]
}

/// Raised by 2.5 the tread ends under the block beside it, by 6 over it; lowered by 1.5 over the ledge
/// beside it, by 4 under it. The post and the pit are gone each time.
#[test]
fn a_post_or_pit_is_gone_with_the_riser_beside_it() {
    for (n, proofs) in [
        (6, Proofs::Prove),
        (100, Proofs::Prove),
        (6, Proofs::Sample),
    ] {
        for (post, beside, by) in [
            (true, 8.0, 2.5),
            (true, 8.0, 6.0),
            (false, 3.0, -1.5),
            (false, 3.0, -4.0),
        ] {
            let (body, tread) = stepped(n, beside, post);
            let want = 200.0 * beside + 200.0 * (5.0 + by);
            for (made, _) in moved(&body, tread, by, proofs) {
                let checked = with_cx(Proofs::Prove, |cx| {
                    scx_check::check(&made, cx, Scope::Full).unwrap()
                });
                let clean = checked.is_clean() && checked.class == Class::Solid;
                assert!(clean, "{n} {by}");
                assert_eq!(made.faces().len(), 8, "{n} {by}");
                let (mut s, mut all) = (Scratch::new(), Budget::unlimited());
                let rel = RelAccuracy::new(1e-12).unwrap();
                let v = volume(&made, rel, &mut s, &mut all, &Stop::new()).unwrap();
                assert!((v.value - want).abs() < 1e-8, "{n} {by}: {}", v.value);
            }
        }
    }
}

/// With the riser used up the body as given is read as well. Its sides on planes of their own are told
/// without reading those, so the work stays under twice that of the riser staying, with 100 sides and with
/// 400 (up to 1.2 times for the post, 1.6 for the pit). With each plane read it was 7 to 8 times as much.
#[test]
fn the_sides_that_are_gone_cost_no_plane_each() {
    for n in [100, 400] {
        for (post, beside, less, more) in [(true, 8.0, 2.5, 6.0), (false, 3.0, -1.5, -4.0)] {
            let (body, tread) = stepped(n, beside, post);
            let stays = moved(&body, tread, less, Proofs::Prove);
            let gone = moved(&body, tread, more, Proofs::Prove);
            for (i, (s, g)) in stays.iter().zip(&gone).enumerate() {
                assert!(g.1 < 2 * s.1, "{n} {post} {i}: {} {}", s.1, g.1);
            }
        }
    }
}
