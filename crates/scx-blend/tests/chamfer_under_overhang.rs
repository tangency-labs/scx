// Written for solidcorex. Apache-2.0.
//! A chamfer beside a wedge under an overhang (row `PF6516`, the pin's #34792): the overhang's
//! plane leans over the side face and meets it along a line leaving the chamfered edge at a
//! small angle. The chamfer is built as if the overhang were not there and cut off by its plane
//! carried on through the side: the overhang stays whole.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{Chamfer, InsertError, Size};
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use crate::sc::{
    blended_past, block, chamfer, chamfer_cut_under, cut, edge_at, mm, sound, union, vol,
};

/// A block x -30..60, y 0..30, z 0..20 with an overhang `out` deep (y -out..0) over x -30..40
/// above the plane P, `z = x t - y`: for x in 0..40 the side shows a wedge between the bottom
/// and P's foot.
fn overhung_block(t: f64, out: f64) -> Brep {
    let unit = |v: Vec3| v * (1.0 / v.length());
    let x = unit(Vec3::new(1.0, 0.0, t));
    let z = unit(Vec3::new(-t, 1.0, 1.0));
    let y = z.cross(x);
    let corner = Point3::ORIGIN - x * 200.0 - y * 200.0 - z * 400.0;
    let below = made::block(
        &Frame::new(corner, z, x).unwrap(),
        [mm(400.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body;
    let shelf = block([-30.0, -out, 0.0], [70.0, out, 20.0]);
    let overhang = cut(&shelf, &below);
    union(&block([-30.0, 0.0, 0.0], [90.0, 30.0, 20.0]), &overhang)
}

/// What the chamfer of 1 along the bottom under the overhang takes, by its slope `t`: for x in
/// 0..40 the triangle of legs `min(x t, 1)` under the overhang's plane carried on, for x in
/// 40..60 the whole of `1 / 2`.
const UNDER: [(f64, f64); 2] = [
    (0.005, 0.005 * 0.005 * 64000.0 / 6.0 + 10.0),
    (0.05, 1.0 / 0.3 + 10.0 + 10.0),
];

/// The points `q` with `(q - at) . out < 0`, within 60 of `at`.
pub fn half_space(at: [f64; 3], out: [f64; 3]) -> Brep {
    let out = Vec3::new(out[0], out[1], out[2]);
    let z = out * (1.0 / out.length());
    let x = Vec3::new(-z.y, z.x, 0.0);
    let x = x * (1.0 / x.length());
    let y = z.cross(x);
    let corner = Point3::new(at[0], at[1], at[2]) - x * 60.0 - y * 60.0 - z * 120.0;
    made::block(
        &Frame::new(corner, z, x).unwrap(),
        [mm(120.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// What `a` and `b` share.
pub fn intersect(a: &Brep, b: &Brep) -> Brep {
    cut(a, &cut(a, b))
}

/// Chamfers the edge through `at` by 1: clean, and `takes` less.
fn chamfer_takes(what: &str, body: &Brep, at: [f64; 3], takes: f64) {
    sound(what, body);
    let out = chamfer(body, &[edge_at(body, at)], 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(what, &out);
    let got = vol(body) - vol(&out);
    assert!((got - takes).abs() < 1e-7, "{what}: {got}, not {takes}");
}

/// A slab under a top 5 high standing on all of it but a gap at one corner: the gap's sides, at
/// x = 10 and y = 0.5 on the slab, lean in over it by `z / 4`. The run of their feet wraps
/// round the gap, so the top's material is either wall's, not both's. Carried down by `d` they
/// leave the chamfer the length `10 + d / 4` and the width `min(1 - d, 1 / 2 + d / 4)` where it is
/// rolled past the foot at y = 0.5. That foot runs along the whole edge, so by default it is kept
/// (row PF7858): the width is `(1 - d) / 2`, the end still on the wall at x = 10 carried down.
#[test]
fn a_chamfer_beside_leaning_walls_round_a_gap_stops_on_either() {
    let gap = intersect(
        &half_space([10.0, 0.0, 0.0], [1.0, 0.0, 0.25]),
        &half_space([0.0, 0.5, 0.0], [0.0, 1.0, 0.25]),
    );
    let top = cut(&block([0.0; 3], [20.0, 20.0, 5.0]), &gap);
    let body = union(&block([0.0, 0.0, -10.0], [20.0, 20.0, 10.0]), &top);
    // d from 0 to 0.4 under the wall at y = 0.5, then the whole triangle's width
    let under = 5.0 * 0.4 + 2.625 * 0.08 + 0.0625 * 0.064 / 3.0;
    let past = 6.0 - 9.75 * 0.42 - 0.25 * 0.312;
    let e = edge_at(&body, [5.0, 0.0, 0.0]);
    let size = Size::Chamfer(Chamfer::Equal(mm(1.0)));
    let out = blended_past(&body, &[e], size, Section::Chord).unwrap_or_else(|e| panic!("{e:?}"));
    sound("rolled past", &out);
    let got = vol(&body) - vol(&out);
    assert!((got - under - past).abs() < 1e-7, "rolled past: {got}");
    let kept = 0.5 * (10.0 / 2.0 + 0.25 / 6.0);
    chamfer_takes("round a gap", &body, [5.0, 0.0, 0.0], kept);
}

/// The bottom's edge with the side, chamfered by 1, loses [`UNDER`].
#[test]
fn a_chamfer_beside_a_wedge_under_an_overhang_stops_on_the_overhangs_plane() {
    for (t, takes) in UNDER {
        chamfer_takes(
            &format!("t {t}"),
            &overhung_block(t, 5.0),
            [30.0, 0.0, 0.0],
            takes,
        );
    }
}

/// Rows `PF6516` and `PF6714`: cut under the walls' feet it takes the same. The overhang ends the chamfered edge, and
/// a wall that does ends the blend in either setting, a leaning one on its own plane.
#[test]
fn a_chamfer_cut_under_walls_still_stops_on_the_overhang_that_ends_its_edge() {
    for (t, takes) in UNDER {
        let (what, body) = (format!("t {t}"), overhung_block(t, 5.0));
        let edge = edge_at(&body, [30.0, 0.0, 0.0]);
        let out =
            chamfer_cut_under(&body, &[edge], 1.0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&what, &out);
        let got = vol(&body) - vol(&out);
        assert!((got - takes).abs() < 1e-7, "{what}: {got}, not {takes}");
    }
}

/// `overhung_block` with an upright wedge on its other side: a rib y 30..35 over the same x,
/// its underside the plane `z = x t`, square to the side.
fn wedges_on_both_sides(t: f64) -> Brep {
    let p = crate::sc::p2;
    let ring = [
        p(-30.0, 0.0),
        p(0.0, 0.0),
        p(40.0, 40.0 * t),
        p(40.0, 20.0),
        p(-30.0, 20.0),
    ];
    let outer = (0..5)
        .map(|i| scx_planar::Segment::line(ring[i], ring[(i + 1) % 5]))
        .collect();
    // the frame's (x, y) are the part's (x, z), its z the part's -y
    let f = crate::sc::frame([0.0, 35.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let rib = crate::sc::extrude_in(&f, outer, Vec::new(), 0.0, 5.0);
    union(&overhung_block(t, 5.0), &rib)
}

/// What a chamfer of 1 of `body`'s edges through `picks` gives, in the order given and turned.
fn either_order(body: &Brep, picks: &[[f64; 3]]) -> [Result<Brep, InsertError>; 2] {
    let mut edges: Vec<_> = picks.iter().map(|&p| edge_at(body, p)).collect();
    let first = chamfer(body, &edges, 1.0);
    edges.reverse();
    [first, chamfer(body, &edges, 1.0)]
}

/// What the chamfer of 1 along the overhang's own lower outer edge takes, `out` out over the
/// slope `t`. Its legs in a plane of constant x are `a = (1 + t^2) / sqrt(1 + t^2 + (1 +
/// t^2)^2)` in from the edge, down the leaning plane (a unit square to the edge), and `h =
/// sqrt(1 + t^2)` up the front: the triangle `a h / 2` over the edge's 70. Less what of it
/// lies under z = 0, where the overhang ends: its lowest point is at `out - a + x t`, and `s`
/// under z = 0 it leaves `s^2 h / (h + a) / 2`, over x from -30.
fn outer_edge_takes(t: f64, out: f64) -> f64 {
    let q = 1.0 + t * t;
    let (a, h) = (q / (q + q * q).sqrt(), q.sqrt());
    let under = (30.0 * t - (out - a)).max(0.0);
    35.0 * a * h - under * under * under / (6.0 * t) * h / (h + a)
}

/// t2's 1221zzZX: the overhang's own lower outer edge, on the leaning plane P, chamfered with
/// the bottom's edge: both are cut, each as alone, clear of the band (10 and 5 out) and within
/// two sizes of the face (2 out, row PF6819: that edge is cut first, on the part as drawn).
#[test]
fn a_pick_on_the_leaning_wall_itself_is_cut() {
    for (t, takes) in UNDER {
        for out in [10.0, 5.0, 2.0] {
            let body = overhung_block(t, out);
            let takes = takes + outer_edge_takes(t, out);
            for made in either_order(&body, &[[30.0, 0.0, 0.0], [0.0, -out, out]]) {
                let made = made.unwrap_or_else(|e| panic!("t {t} out {out}: {e:?}"));
                sound(&format!("t {t} out {out}"), &made);
                let got = vol(&body) - vol(&made);
                assert!(
                    (got - takes).abs() < 1e-7,
                    "t {t} out {out}: {got}, not {takes}"
                );
            }
        }
    }
}

/// A leaning and an upright wedge in one call, in both orders: each edge is cut as alone. The
/// upright one's wall carried on leaves `y + z < 1`, `z < x t`: `h - h^2 / 2` for `h = min(x t,
/// 1)` over x in 0..40, then 1/2 over 40..60.
#[test]
fn wedges_on_both_sides_are_cut_in_either_order() {
    for ((t, leaning), upright) in UNDER.into_iter().zip([
        4.0 - 0.005 * 0.005 * 64000.0 / 6.0 + 10.0,
        10.0 - 1.0 / 0.3 + 10.0 + 10.0,
    ]) {
        let body = wedges_on_both_sides(t);
        for made in either_order(&body, &[[50.0, 0.0, 0.0], [50.0, 30.0, 0.0]]) {
            let made = made.unwrap_or_else(|e| panic!("t {t}: {e:?}"));
            sound(&format!("t {t}"), &made);
            let (got, takes) = (vol(&body) - vol(&made), leaning + upright);
            assert!((got - takes).abs() < 1e-7, "t {t}: {got}, not {takes}");
        }
    }
}

/// t2's 1221zzZX: an overhang 2 out on the other side, its own lower edge picked too, alone
/// and beside the one 5 out, in both orders: each edge is cut as alone (row PF6819).
#[test]
fn a_second_overhang_s_edges_are_cut_as_alone() {
    let t = 0.05;
    let rib = cut(
        &block([-30.0, 30.0, 0.0], [70.0, 2.0, 20.0]),
        &half_space([0.0, 30.0, 0.0], [-t, -1.0, 1.0]),
    );
    let body = union(&overhung_block(t, 5.0), &rib);
    chamfer_takes("the overhang alone", &body, [50.0, 0.0, 0.0], UNDER[1].1);
    let other = [[50.0, 30.0, 0.0], [0.0, 32.0, 2.0]];
    let with = [[50.0, 0.0, 0.0], other[0], other[1]];
    let both = UNDER[1].1 + outer_edge_takes(t, 2.0);
    for (picks, takes) in [(&other[..], both), (&with[..], both + UNDER[1].1)] {
        for made in either_order(&body, picks) {
            let made = made.unwrap_or_else(|e| panic!("{picks:?}: {e:?}"));
            sound("two overhangs", &made);
            let got = vol(&body) - vol(&made);
            assert!((got - takes).abs() < 1e-7, "{picks:?}: {got}, not {takes}");
        }
    }
}
