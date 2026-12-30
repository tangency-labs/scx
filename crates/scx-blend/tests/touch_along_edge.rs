// Written for solidcorex. Apache-2.0.
//! An edge that ends where two parts of the body touch along a line, rounded or chamfered
//! (scx#1346). The two parts share the line, an edge of four faces. Each part is blended as if
//! it stood alone, so every volume is the blended part's own and the other part's, and the two
//! still share the line over the stretch both have left. The issue's own body, a swept triangle, is
//! in `scx-paths` (`tests/touch_on_bend_axis.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use crate::sc::b3::{
    block, chamfer, close, edge_at, edges_at, fillet, full_clean, p3, round_ask, union, vol,
};
use scx_blend::InsertError;
use scx_brep::{Brep, EdgeShape};
use scx_local::{FanRefusal, LocalError, LocalRefusal};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

const REL: f64 = 1e-9;

/// What a round of radius 1 takes off a square edge, a unit of its length.
const ROUND: f64 = 1.0 - PI / 4.0;

fn near() -> Brep {
    block([0.0; 3], [10.0; 3])
}

/// The block across the line `x = y = 10` from [`near`], from `lo` to `hi` along it.
fn far(lo: f64, hi: f64) -> Brep {
    block([10.0, 10.0, lo], [20.0, 20.0, hi])
}

/// The lengths of the edges of four faces, ascending.
fn touches(b: &Brep) -> Vec<f64> {
    let mut out: Vec<f64> = b
        .edges()
        .filter(|e| e.fins().len() == 4)
        .map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve
                .point(interval.min())
                .distance(curve.point(interval.max())),
            EdgeShape::Collapsed => 0.0,
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// `b` is a clean solid of volume `want` that touches itself along one line `touch` long.
fn holds(b: &Brep, want: f64, touch: f64, what: &str) {
    full_clean(b, what);
    close(vol(b), want, REL, what);
    let t = touches(b);
    assert!(t.len() == 1 && (t[0] - touch).abs() < 1e-7, "{what}: {t:?}");
}

/// The four edges round the top of [`near`]; the first two end on the line.
const TOP: [Point3; 4] = [
    Point3::new(5.0, 10.0, 10.0),
    Point3::new(10.0, 5.0, 10.0),
    Point3::new(5.0, 0.0, 10.0),
    Point3::new(0.0, 5.0, 10.0),
];

#[test]
fn a_block_is_blended_as_if_the_one_it_touches_were_not_there() {
    // blocks of one height, one past both ends of the line, one within it
    for (lo, hi, touch) in [(0.0, 10.0, 9.0), (-5.0, 15.0, 9.0), (2.0, 7.0, 5.0)] {
        let other = far(lo, hi);
        let body = union(&near(), &other);
        for n in [1, 2, 4] {
            let what = format!("{lo} to {hi}, {n} edges");
            let alone = vol(&fillet(&near(), &TOP[..n], 1.0).unwrap());
            let got = fillet(&body, &TOP[..n], 1.0).unwrap();
            holds(
                &got,
                alone + vol(&other),
                touch,
                &format!("{what}, rounded"),
            );
            let alone = vol(&chamfer(&near(), &TOP[..n], 1.0).unwrap());
            let got = chamfer(&body, &TOP[..n], 1.0).unwrap();
            holds(
                &got,
                alone + vol(&other),
                touch,
                &format!("{what}, chamfered"),
            );
        }
    }
}

#[test]
fn both_blocks_are_blended_where_they_touch() {
    let body = union(&near(), &far(0.0, 10.0));
    let picks = [TOP[0], p3(15.0, 10.0, 10.0)];
    let got = fillet(&body, &picks, 1.0).unwrap();
    holds(&got, 2000.0 - 20.0 * ROUND, 9.0, "one radius");
    // radii apart: the line is shared as far as the larger leaves it
    let ask = |at: usize, r| round_ask(edges_at(&body, &picks[at..=at]), r);
    let got = crate::sc::b3::blend(&body, &[ask(0, 1.0), ask(1, 2.0)]).unwrap();
    holds(&got, 2000.0 - 10.0 * (1.0 + 4.0) * ROUND, 8.0, "two radii");
}

#[test]
fn two_posts_on_one_plate_touch_along_a_line() {
    let plate = block([-5.0, -5.0, -4.0], [25.0, 25.0, 0.0]);
    let body = union(&union(&near(), &far(0.0, 10.0)), &plate);
    for n in [1, 2, 4] {
        let alone = vol(&fillet(&near(), &TOP[..n], 1.0).unwrap());
        let got = fillet(&body, &TOP[..n], 1.0).unwrap();
        holds(&got, alone + 4600.0, 9.0, &format!("{n} edges"));
    }
}

#[test]
fn an_edge_away_from_the_line_leaves_it_whole() {
    let body = union(&near(), &far(0.0, 10.0));
    let line = edge_at(&body, p3(10.0, 10.0, 5.0));
    let got = fillet(&body, &TOP[2..3], 1.0).unwrap();
    holds(&got, 2000.0 - 10.0 * ROUND, 10.0, "away");
    assert_eq!(got.edge(line).unwrap().fins().len(), 4);
}

#[test]
fn blocks_on_nets_are_blended_as_on_planes() {
    let body = union(&near(), &far(0.0, 10.0));
    let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let got = fillet(&nets, &TOP[..1], 1.0).unwrap();
    holds(&got, 2000.0 - 10.0 * ROUND, 9.0, "on nets");
}

/// The blocks sunk into a plate, two pockets that touch, and stood on one: the edges round a
/// pocket's mouth are convex and leave the material between whole, those at a foot are concave
/// and leave the space whole.
#[test]
fn pockets_and_feet_that_touch_are_blended() {
    let blocks = union(&near(), &far(0.0, 10.0));
    let sunk = crate::sc::b3::cut(&block([-5.0, -5.0, -4.0], [25.0, 25.0, 10.0]), &blocks);
    let got = fillet(&sunk, &TOP[..1], 1.0).unwrap();
    holds(&got, 10600.0 - 10.0 * ROUND, 9.0, "a mouth");
    let foot = [p3(5.0, 10.0, 0.0)];
    let got = fillet(&sunk, &foot, 1.0).unwrap();
    holds(&got, 10600.0 + 10.0 * ROUND, 9.0, "a pocket's foot");
    let posts = union(&blocks, &block([-5.0, -5.0, -4.0], [25.0, 25.0, 0.0]));
    let got = fillet(&posts, &foot, 1.0).unwrap();
    holds(&got, 5600.0 + 10.0 * ROUND, 9.0, "a post's foot");
}

/// Neither the split nor the join depends on how the body stands. The joined edge is the one it
/// was, by its name, whichever block is rounded and in whichever order the two are asked.
#[test]
fn a_turned_body_keeps_its_shared_edge() {
    let straight = union(&near(), &far(0.0, 10.0));
    let line = edge_at(&straight, p3(10.0, 10.0, 5.0));
    let tops = edges_at(&straight, &[TOP[0], p3(15.0, 10.0, 10.0)]);
    for (at, axis, angle) in [
        (Point3::ORIGIN, Vec3::X, 0.0),
        (Point3::ORIGIN, Vec3::X, 0.645_771_8),
        (p3(500.0, -300.0, 210.0), Vec3::new(-0.7, 0.2, 0.4), 1.234),
    ] {
        let turn = Affine::rotation(at, axis, angle).unwrap();
        let body = crate::sc::b5::moved(&straight, &turn);
        for picks in [vec![0], vec![1], vec![0, 1], vec![1, 0]] {
            let what = format!("turned by {angle}, picks {picks:?}");
            let asks: Vec<_> = (picks.iter().map(|&i| round_ask(vec![tops[i]], 1.0))).collect();
            let got = crate::sc::b3::blend(&body, &asks).unwrap();
            holds(&got, 2000.0 - 10.0 * picks.len() as f64 * ROUND, 9.0, &what);
            assert_eq!(got.edge(line).unwrap().fins().len(), 4, "{what}");
        }
    }
}

/// A convex edge of one post and a concave one of the other ask for the shared edge to be split
/// both ways: it is left whole, and the round that cannot be read there is refused.
#[test]
fn a_top_and_the_other_foot_leave_the_shared_edge_whole() {
    let posts = union(&near(), &far(0.0, 10.0));
    let posts = union(&posts, &block([-5.0, -5.0, -4.0], [25.0, 25.0, 0.0]));
    assert!(fillet(&posts, &[TOP[0], p3(15.0, 10.0, 0.0)], 1.0).is_err());
}

/// A round as high as the block comes level with the shared line at its foot: the parts would
/// stay within the resolution of one another over a stretch that is no edge. Just below that, it
/// builds; a chamfer leaves the line at an angle, and the blocks touch in one point.
#[test]
fn a_round_as_high_as_the_shared_edge_is_refused_by_name() {
    let body = union(&near(), &far(0.0, 10.0));
    let got = fillet(&body, &TOP[..1], 9.999).unwrap();
    holds(
        &got,
        2000.0 - 10.0 * 9.999 * 9.999 * ROUND,
        0.001,
        "just below",
    );
    for r in [9.99999, 10.0] {
        let e = fillet(&body, &TOP[..1], r).unwrap_err();
        let InsertError::Fans { cause, .. } = &e else {
            panic!("{e}");
        };
        assert_eq!(
            *cause,
            LocalError::Refused(LocalRefusal::Fans(FanRefusal::Grazes)),
            "{e}"
        );
    }
}

/// The split, the blend and the join share one grant: the work reported is what was charged, and on
/// less of it the blend runs out, wherever that falls, rather than refuse. (More than the work is
/// granted for the whole: some steps of a blend may spend only a share of what is left.)
#[test]
fn a_blend_at_a_touch_is_paid_for_as_one() {
    let body = union(&near(), &far(0.0, 10.0));
    let asks = [round_ask(edges_at(&body, &TOP[..1]), 1.0)];
    let doc = scx_brep::Document::default();
    let on = |grant: u64| {
        let mut plain = scx_brep::op::PlainCx::with_budget(grant);
        let opts = scx_blend::BlendOptions::default();
        let got = scx_blend::blend_with(&body, &asks, &opts, &mut plain.cx(&doc));
        (got, plain.charged())
    };
    let (got, charged) = on(u64::MAX);
    let work = got.unwrap().done.report.work;
    assert_eq!(charged, work);
    let got = on(2 * work).0.unwrap().done;
    holds(&got.body, 2000.0 - 10.0 * ROUND, 9.0, "granted");
    assert_eq!(got.report.work, work);
    for grant in (0..work).step_by(7) {
        let e = on(grant).0.unwrap_err();
        let kind = scx_num::error::ErrorKind::Exhausted;
        assert_eq!(e.kind(), kind, "{grant} of {work}: {e}");
    }
}
