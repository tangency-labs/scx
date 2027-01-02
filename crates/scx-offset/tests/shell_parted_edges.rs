// Written for solidcorex. Apache-2.0.
//! Closed shells of two parts that meet in a concave edge, with a wall that pulls their moved sides
//! apart there (issue #4671): one hollow, its way from part to part rounded about the old edge.
//!
//! The volumes are by hand: the body less all its points at least the wall from the surface, an
//! integral over the section. Between the two normals at the edge those points are bounded by the
//! circle of the wall about the edge, elsewhere by the two moved sides.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces, shell};
use scx_surface::Surface;

use crate::sc_b11::{block, cylinder, shelled, sphere, torus, union, vol, with_cx};

/// `b` with every face on the net of its surface, every id kept.
fn on_nets(b: &Brep) -> Brep {
    some_on_nets(b, |_| true)
}

/// `b` with the faces whose surface is `picked` on its net, every id kept.
fn some_on_nets(b: &Brep, picked: impl Fn(&Surface) -> bool) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let faces: Vec<FaceId> = (b.faces())
        .filter(|f| picked(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    let mut d = b.edit();
    for &f in &faces {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in &faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The hollows of `b`: its regions without material but the outside.
fn hollows(b: &Brep) -> usize {
    let outside = b.outside().id();
    (b.regions())
        .filter(|r| !r.is_solid() && r.id() != outside)
        .count()
}

/// The closed shell of `b` by each wall has the volume beside it, one hollow and a clean full check.
fn holds(name: &str, b: &Brep, rows: &[(f64, f64)]) {
    holds_with(name, b, rows, 1);
}

fn holds_with(name: &str, b: &Brep, rows: &[(f64, f64)], count: usize) {
    let mut wrong = Vec::new();
    for &(wall, want) in rows {
        match shelled(b, &[], wall) {
            Ok(made) => {
                let got = vol(&made);
                let report =
                    with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full).unwrap());
                let hollows = hollows(&made);
                println!("{name} {wall}: {got:.6} for {want:.6}, {hollows} hollows");
                if (got - want).abs() > 1e-6 * want || !report.list.is_empty() || hollows != count {
                    wrong.push(format!(
                        "{wall}: {got} for {want}, {hollows} hollows, {:?}",
                        report.list
                    ));
                }
            }
            Err(e) => {
                println!("{name} {wall}: {e:?}");
                wrong.push(format!("{wall}: {e:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{name}: {wrong:#?}");
}

fn rings() -> [Brep; 2] {
    [0.0, 11.0].map(|z| torus([0.0, 0.0, z], 20.0, 7.0))
}

/// At 1.5 the moved rings only touch, from 4.33 on the way between them is closed.
const RINGS: [(f64, f64); 8] = [
    (1.2, 10_085.911_002),
    (1.4, 11_735.419_433),
    (1.5, 12_172.611_335),
    (1.6, 12_920.953_288),
    (2.0, 15_835.364_263),
    (2.5, 19_300.725_101),
    (4.5, 31_118.261_473),
    (5.0, 33_097.478_866),
];

#[test]
fn two_stacked_rings_have_one_hollow() {
    let [a, b] = rings();
    for (name, b) in [
        ("rings", union(&a, &b)),
        ("rings, the other first", union(&b, &a)),
    ] {
        holds(name, &b, &RINGS[..6]);
        holds_with(name, &b, &RINGS[6..], 2);
    }
}

#[test]
fn two_stacked_rings_on_splines_have_one_hollow() {
    let [a, b] = rings();
    holds(
        "rings on nets",
        &on_nets(&union(&a, &b)),
        &[RINGS[1], RINGS[2], RINGS[4]],
    );
}

#[test]
fn two_balls_have_one_hollow() {
    let b = union(&sphere([0.0; 3], 10.0), &sphere([0.0, 0.0, 14.0], 10.0));
    let rows = [
        (3.1, 5_028.656_465),
        (3.5, 5_465.850_079),
        (5.0, 6_734.126_348),
    ];
    holds("balls", &b, &rows);
    // the rounding about the circle where they meet, of radius 7.141, closes the way
    holds_with("balls", &b, &[(8.0, 7_798.501_979)], 2);
    // the axis beside the balls' own poles
    let b = union(&sphere([8.4, 0.0, 11.2], 10.0), &sphere([0.0; 3], 10.0));
    holds("balls on a slant", &b, &rows[1..3]);
}

/// At 3.9 the rounding about the circle where the balls meet, of radius 3.855, crosses their axis: what is left
/// of each ball is a hollow of its own, both rounded towards the other. The same however the axis lies.
#[test]
fn two_unlike_balls_are_rounded_wherever_their_axis_lies() {
    let rows = [(3.0, 2_903.145_184), (3.8, 3_353.053_112)];
    let closed = [(3.9, 3_401.166_033)];
    let d = 106.0_f64.sqrt();
    let big = sphere([0.0; 3], 10.0);
    for c in [
        [0.0, 0.0, d],
        [0.0, 0.0, -d],
        [d, 0.0, 0.0],
        [0.0, -d, 0.0],
        [9.0, 0.0, 5.0],
        [-9.0, 0.0, 5.0],
        [4.0, 9.0, 3.0],
    ] {
        let small = sphere(c, 4.0);
        let [b, turned] = [union(&big, &small), union(&small, &big)];
        holds(&format!("{c:?}"), &b, &rows);
        holds_with(&format!("{c:?}, closed"), &b, &closed, 2);
        holds_with(&format!("{c:?}, the small one first"), &turned, &closed, 2);
    }
}

#[test]
fn parts_of_two_sizes_have_one_hollow() {
    let b = union(&sphere([0.0; 3], 10.0), &sphere([0.0, 0.0, 12.0], 6.0));
    holds(
        "two balls",
        &b,
        &[(2.5, 2_938.096_315), (4.0, 3_962.730_356)],
    );
    let b = union(
        &torus([0.0; 3], 20.0, 7.0),
        &torus([0.0, 0.0, 9.0], 20.0, 5.0),
    );
    holds(
        "two rings",
        &b,
        &[(2.0, 13_085.615_076), (3.0, 18_444.070_068)],
    );
}

/// The plate is 60 x 60 x 10, its top at 0.
fn on_plate(part: &Brep) -> Brep {
    union(&block([-30.0, -30.0, -10.0], [60.0, 60.0, 10.0]), part)
}

#[test]
fn a_ring_and_a_ball_on_a_plate_have_one_hollow_with_it() {
    let rows = [
        (1.4, 16_417.234_086),
        (1.5, 16_841.707_058),
        (2.0, 21_963.609_412),
        (3.0, 31_505.414_123),
    ];
    // at 1.4 the moved ring still meets the moved top, in a sharp edge
    let ring = on_plate(&torus([0.0, 0.0, 4.0], 20.0, 7.0));
    holds("a ring on a plate", &ring, &rows);
    let rows = [(2.0, 18_095.386_283), (3.0, 25_590.225_389)];
    let ball = on_plate(&sphere([0.0, 0.0, 5.0], 8.0));
    holds("a ball on a plate", &ball, &rows);
}

/// A ball of radius 4 whose centre stands `over` the top of a block 60 x 40 x 25.
fn domed(over: f64) -> Brep {
    union(
        &block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
        &sphere([0.0, 0.0, 25.0 + over], 4.0),
    )
}

/// At 1.5 over its half, and at 2 for the half ball, the ball moved by the wall only touches the moved
/// top. solidcore keeps two hollows under a half ball and a cap in a closed shell (D218).
#[test]
fn a_dome_has_one_hollow_with_its_block() {
    let higher = [(1.5, 13_699.044_308), (2.4, 20_885.928_093)];
    holds("a dome over its half", &domed(1.0), &higher);
    let half = [
        (2.0, 17_742.956_835),
        (2.4, 20_840.162_411),
        (3.0, 25_218.254_656),
        (3.9, 31_203.551_753),
        (3.999, 31_820.573_884),
    ];
    holds("a half ball", &domed(0.0), &half);
    let lower = [(2.5, 21_553.113_368), (3.0, 25_175.518_649)];
    holds("a cap", &domed(-1.0), &lower);
    let open = [
        (1.0, 2.4, 16_222.632_093),
        (0.0, 2.0, 13_710.956_836),
        (0.0, 2.4, 16_176.866_412),
        (-1.0, 3.0, 19_667.518_649),
    ];
    for (over, wall, want) in open {
        let made = shelled(&domed(over), &[[20.0, 10.0, 0.0]], wall).unwrap();
        let got = vol(&made);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{over} {wall}: {got} for {want}"
        );
    }
}

/// The same with the block's flat faces on splines.
#[test]
fn a_dome_on_a_block_of_splines_is_as_on_the_plain_one() {
    for (over, want) in [(1.0, 20_885.928_093), (0.0, 20_840.162_411)] {
        let plain = domed(over);
        holds("a dome", &plain, &[(2.4, want)]);
        let nets = some_on_nets(&plain, |s| matches!(s, Surface::Plane(_)));
        holds("a dome on a block of nets", &nets, &[(2.4, want)]);
    }
}

/// The ball's poles and its seam in the top, along and across it, and at angles round boxes do not
/// have: one answer.
#[test]
fn a_half_balls_hollow_is_the_same_wherever_its_seam_lies() {
    let base = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let o = Point3::new(0.0, 0.0, 25.0);
    for (z, turn) in [
        (Vec3::X, 0.0),
        (Vec3::X, 0.613),
        (Vec3::Y, 1.226),
        (Vec3::Z, 0.613),
        (Vec3::new(0.0, 0.6, 0.8), 1.9),
        (-Vec3::Z, 0.0),
    ] {
        let hint = if z == Vec3::X { Vec3::Y } else { Vec3::X };
        let first = Frame::new(o, z, hint).unwrap();
        let (x, y) = (first.x().as_vec(), first.y().as_vec());
        let f = Frame::new(o, z, x * cos(turn) + y * sin(turn)).unwrap();
        let ball = with_cx(|cx| scx_make::sphere(&f, Length::from_mm(4.0), cx).unwrap().body);
        let name = format!("poles along {z:?}, turned {turn}");
        for b in [union(&base, &ball), union(&ball, &base)] {
            holds(&name, &b, &[(2.4, 20_840.162_411)]);
        }
    }
}

/// A post thinner than the wall beside the dome stays solid; the hollow under the dome is no other for it.
#[test]
fn a_thin_post_beside_a_dome_changes_nothing_under_it() {
    let post = cylinder([20.0, 0.0, 25.0], [0.0, 0.0, 1.0], 1.0, 6.0);
    let b = union(&domed(1.0), &post);
    let want = 20_885.928_093 + 6.0 * core::f64::consts::PI;
    holds("a dome and a thin post", &b, &[(2.4, want)]);
}

/// The area of the posts' section at least 2 from its outline.
const POSTS_AT_2: f64 = 61.547287;

/// The way ends flat at the moved ends of the posts.
#[test]
fn two_posts_side_by_side_have_one_hollow() {
    let post = |x| cylinder([x, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 60.0);
    let rows = [
        (1.0, 3_013.383_025),
        (1.5, 4_315.541_090),
        (2.0, 5_487.626_711),
    ];
    let b = union(&post(0.0), &post(8.0));
    holds("posts", &b, &rows);
    // open at one end: the hollow's section over two more of the height
    let made = shelled(&b, &[[0.0, 0.0, 60.0]], 2.0).unwrap();
    let want = 5_487.626_711 - 2.0 * POSTS_AT_2;
    assert!((vol(&made) - want).abs() < 1e-6 * want, "{}", vol(&made));
}

/// The edge is no circle and no line here: refused, where two hollows with solid between them came out.
#[test]
fn a_wall_that_parts_any_other_edge_is_refused() {
    let along_x = cylinder([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], 5.0, 60.0);
    let along_y = cylinder([0.0, -30.0, 8.0], [0.0, 1.0, 0.0], 5.0, 60.0);
    let post = cylinder([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], 10.0, 40.0);
    let bodies = [
        ("bars", union(&along_x, &along_y), 0.5, [1.5, 2.0]),
        (
            "a ball on a post",
            union(&post, &sphere([14.0, 0.0, 0.0], 8.0)),
            1.0,
            [2.5, 3.0],
        ),
        (
            "a ball on a ring",
            union(&torus([0.0; 3], 20.0, 7.0), &sphere([20.0, 0.0, 11.0], 7.0)),
            1.0,
            [2.0, 3.0],
        ),
    ];
    for (name, b, meets, parts) in bodies {
        assert!(shelled(&b, &[], meets).is_ok(), "{name} {meets}");
        for wall in parts {
            let made = shelled(&b, &[], wall);
            let got = made.as_ref().map(vol);
            assert!(
                made.as_ref().is_err_and(
                    |e| e.kind() == ErrorKind::Unsupported || e.kind() == ErrorKind::Refused
                ),
                "{name} {wall}: {got:?}"
            );
        }
    }
}

/// Moving every face in by the wall makes no parted body either.
#[test]
fn every_face_moved_in_leaves_no_parted_body() {
    let [a, b] = rings();
    let b = union(&a, &b);
    let moved = |wall: f64| {
        let asks: Vec<(FaceId, Length)> = b
            .faces()
            .map(|f| (f.id(), Length::from_mm(-wall)))
            .collect();
        with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)).map(|d| vol(&d.body))
    };
    assert!(moved(1.2).is_ok());
    for wall in [1.6, 2.5] {
        let got = moved(wall);
        assert!(got.is_err(), "{wall}: {got:?}");
    }
}

/// The shell of `b` by `wall` on a budget of `grant`, with its work.
fn on_grant(b: &Brep, wall: f64, grant: u64) -> Result<(f64, u64), ErrorKind> {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    (shell(b, &[], Length::from_mm(-wall), Join::Extend, &mut cx))
        .map(|d| (vol(&d.body), d.report.work))
        .map_err(|e| e.kind())
}

/// With a thin post the offset of what is left without it is refused before its terms are read: that
/// work and the post's removal are on the shell's one budget and in its report.
#[test]
fn a_dome_and_a_thin_post_are_paid_to_the_unit() {
    let post = cylinder([20.0, 0.0, 25.0], [0.0, 0.0, 1.0], 1.0, 6.0);
    let plain = on_grant(&domed(0.0), 2.4, u64::MAX).unwrap().1;
    let b = union(&domed(0.0), &post);
    let (made, work) = on_grant(&b, 2.4, u64::MAX).unwrap();
    println!("plain {plain}, with a post {work}");
    assert_eq!(on_grant(&b, 2.4, work), Ok((made, work)));
    for grant in [work - 1, work / 10 * 9, work / 2, work / 4, 0] {
        let short = on_grant(&b, 2.4, grant);
        assert_eq!(short, Err(ErrorKind::Exhausted), "{grant} of {work}");
    }
}
