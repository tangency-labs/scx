// Written for solidcorex. Apache-2.0.
//! SolidCraft's engine round and chamfer tests (`crates/engine/src/tests.rs` and
//! `crates/engine/src/tests/robustness.rs`, row PF3018) as scx library tests, each against
//! its closed form. Each test names its SolidCraft test.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::{EdgeLaw, Size};
use scx_num::fmath;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::{
    blended, block, chain, chamfer, chamfer_chain, cut, cylinder, edge_at, edges_at, extrude_xy,
    frame, mm, p2, rect, rel, revolve_in, round, round_chain, sound, union, vertex_at, vol,
};

/// `tests.rs::a_chamfer_of_a_thin_frame_s_inside_corner_adds_its_prism` (#14965): a
/// rectangular frame with a 0.75 mm wall, 4.5 tall, its inside upright corner chamfered 1 mm:
/// a concave corner's chamfer adds a prism of legs 1 and 1 along the 4.5 mm edge, 2.25 mm^3,
/// and one face; the four inside corners add four.
#[test]
fn a_chamfer_of_a_thin_frame_s_inside_corner_adds_its_prism() {
    let b = extrude_xy(
        rect([-14.7, -10.55], [26.9, 12.05]),
        vec![rect([-13.95, -9.8], [26.15, 11.3])],
        1.0,
        5.5,
    );
    let ring = (41.6 * 22.6 - 40.1 * 21.1) * 4.5;
    assert!(rel(vol(&b), ring) < 1e-9, "{}", vol(&b));
    let corners = [
        [-13.95, 11.3, 3.25],
        [26.15, 11.3, 3.25],
        [26.15, -9.8, 3.25],
        [-13.95, -9.8, 3.25],
    ];
    for picked in [&corners[..1], &corners[..]] {
        let done = chamfer_chain(&b, picked, 1.0)
            .unwrap_or_else(|e| panic!("{} corners: {e:?}", picked.len()));
        sound("chamfered", &done);
        assert_eq!(done.faces().count(), 10 + picked.len());
        let want = ring + 2.25 * picked.len() as f64;
        assert!(
            rel(vol(&done), want) < 1e-9,
            "{} corners: {} vs {want}",
            picked.len(),
            vol(&done)
        );
    }
}

/// `tests.rs::a_chamfer_where_a_turned_waist_meets_the_end_of_a_disc_builds` (#15937): a disc
/// of radius 60 and height 20 with a waist turned 3 deep into its side (a circle of radius
/// 18 1/6 about r = 75 1/6, z = 10 revolved as a cut, meeting the side at z = 0 and z = 20),
/// its top edge and then its bottom edge chamfered 0.5. Pappus: each edge loses the section
/// between the end, the waist's arc and the chord joining the points 0.5 from the edge.
#[test]
fn a_chamfer_where_a_turned_waist_meets_the_end_of_a_disc_builds() {
    let (cx, cz, rr) = (451.0 / 6.0, 10.0, 109.0 / 6.0);
    let on_arc = |t: f64| [cx + rr * fmath::cos(t), cz + rr * fmath::sin(t)];
    // the volume swept by a closed (r, z) polygon: 2 pi times its area times its centroid's r
    let swept = |p: &[[f64; 2]]| {
        let mr: f64 = p
            .iter()
            .zip(p.iter().cycle().skip(1))
            .map(|(u, w)| (u[0] + w[0]) * (u[0] * w[1] - w[0] * u[1]))
            .sum();
        PI * mr.abs() / 3.0
    };
    let n = 20_000;
    let (t0, t1) = (
        fmath::atan2(-10.0, 60.0 - cx),
        fmath::atan2(10.0, 60.0 - cx),
    );
    let t0 = if t0 < 0.0 { t0 + 2.0 * PI } else { t0 };
    let waist: Vec<[f64; 2]> = (0..=n)
        .map(|i| on_arc(t1 + (t0 - t1) * f64::from(i) / f64::from(n)))
        .collect();
    let base = PI * 3600.0 * 20.0 - swept(&waist);
    let tb = t1 + 2.0 * fmath::asin(0.25 / rr);
    let mut top = vec![[60.0, 20.0], [59.5, 20.0]];
    top.extend((0..=n).map(|i| on_arc(tb + (t1 - tb) * f64::from(i) / f64::from(n))));
    let chamfer_off = swept(&top);

    let disc = extrude_xy(
        vec![scx_planar::Segment::circle(
            p2(0.0, 0.0),
            60.0,
            scx_planar::Sense::Forward,
        )],
        vec![],
        0.0,
        20.0,
    );
    // the waist's circle in (x, z), turned about world z (the frame's y)
    let xz = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let torus = revolve_in(
        &xz,
        vec![scx_planar::Segment::circle(
            p2(cx, cz),
            rr,
            scx_planar::Sense::Forward,
        )],
    );
    let mut b = cut(&disc, &torus);
    assert!(rel(vol(&b), base) < 1e-6, "{} vs {base}", vol(&b));
    for (i, z) in [20.0, 0.0].into_iter().enumerate() {
        b = chamfer_chain(&b, &[[-60.0, 0.0, z]], 0.5)
            .unwrap_or_else(|e| panic!("the edge at z = {z}: {e:?}"));
        sound("chamfered", &b);
        assert_eq!(b.faces().count(), 4 + i, "z = {z}");
        let removed = base - vol(&b);
        let want = chamfer_off * (i + 1) as f64;
        assert!(
            rel(removed, want) < 1e-4,
            "the edge at z = {z}: removed {removed} vs {want}"
        );
    }
}

/// `tests.rs::round_as_tall_as_a_disc_uses_up_its_wall` (#190): a disc of radius 13 and
/// height 2, its top edge rounded 2: Pappus with the spandrel's centroid.
#[test]
fn round_as_tall_as_a_disc_uses_up_its_wall() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 13.0, 2.0);
    let done = round_chain(&disc, &[[0.0, 13.0, 2.0], [0.0, -13.0, 2.0]], 2.0).unwrap();
    let (a, c) = (
        (1.0 - PI / 4.0) * 4.0,
        2.0 * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)),
    );
    let expect = PI * 169.0 * 2.0 - a * 2.0 * PI * (13.0 - c);
    assert!(rel(vol(&done), expect) < 2e-4, "{} vs {expect}", vol(&done));
    sound("round", &done);
}

/// `tests.rs::rounding_the_end_outline_of_a_block_with_rounded_chamfers_builds` (#15772): a
/// 70 x 48 x 45 block, its top long edges chamfered 4, the chamfers' edges with the top
/// rounded 2 and with the sides 5, then the end face's nine-edge outline rounded (or
/// chamfered) 2. Every face along the outline is square to the end face: a round takes the
/// spandrel swept along the outline, `c pi` shorter on the arcs; a chamfer `r^2 / 2`.
#[test]
fn rounding_the_end_outline_of_a_block_with_rounded_chamfers_builds() {
    let t = fmath::tan(PI / 8.0);
    let outline = 2.0 * 41.0 + 2.0 * 4.0 * 2.0f64.sqrt() + 40.0 - 2.0 * 2.0 * (5.0 + 2.0) * t
        + 2.0 * (5.0 + 2.0) * PI / 4.0;
    let base = 70.0 * 48.0 * 45.0 - 2.0 * 8.0 * 70.0 - 2.0 * 70.0 * (25.0 + 4.0) * (t - PI / 8.0);
    let ends = [
        [70.0, 0.0, 19.464_466_094_067_262],
        [70.0, 0.380_602_337_443_566, 40.842_349_349_959_974],
        [70.0, 2.439_339_828_220_174_6, 43.439_339_828_220_18],
        [70.0, 4.063_060_260_016_002, 44.847_759_065_022_57],
        [70.0, 24.0, 45.0],
        [70.0, 43.936_939_739_983_984, 44.847_759_065_022_586],
        [70.0, 45.560_660_171_779_82, 43.439_339_828_220_18],
        [70.0, 47.619_397_662_556_44, 40.842_349_349_959_96],
        [70.0, 48.0, 19.464_466_094_067_255],
    ];
    let r: f64 = 2.0;
    let fillet =
        r * r * (1.0 - PI / 4.0) * (outline - r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI) * PI);
    let chamfered = r * r / 2.0 * (outline - r / 3.0 * PI);
    let b = block([0.0; 3], [70.0, 48.0, 45.0]);
    let b = chamfer_chain(&b, &[[35.0, 0.0, 45.0], [35.0, 48.0, 45.0]], 4.0).unwrap();
    let b = round_chain(&b, &[[35.0, 4.0, 45.0], [35.0, 44.0, 45.0]], 2.0).unwrap();
    let b = round_chain(&b, &[[35.0, 0.0, 41.0], [35.0, 48.0, 41.0]], 5.0).unwrap();
    assert!(rel(vol(&b), base) < 1e-9, "{} vs {base}", vol(&b));
    let edges = chain(&b, &edges_at(&b, &ends));
    for (what, done, removed) in [
        ("round", round(&b, &edges, r), fillet),
        ("chamfer", chamfer(&b, &edges, r), chamfered),
    ] {
        let done = done.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(what, &done);
        assert_eq!(done.faces().count(), 12 + 9, "{what}");
        let v = vol(&done);
        assert!(
            rel(base - v, removed) < 1e-6,
            "{what}: removed {} vs {removed}",
            base - v
        );
    }
}

/// `tests.rs::spline_fillet_follows_a_rounded_corner_chain` (#6473): the top outline has a
/// line, an R10 quarter arc and another line; a B-spline radius law of equal values over the
/// chain is the same R2 round as a constant one.
#[test]
fn spline_fillet_follows_a_rounded_corner_chain() {
    let b = block([0.0; 3], [100.0, 60.0, 30.0]);
    let b = round_chain(&b, &[[100.0, 0.0, 15.0]], 10.0).unwrap();
    let edges = chain(&b, &[edge_at(&b, [50.0, 0.0, 30.0])]);
    let constant = round(&b, &edges, 2.0).unwrap();
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::CrossSection,
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
        &[mm(2.0); 5],
        vertex_at(&b, [0.0, 0.0, 30.0]),
    )
    .unwrap();
    let spline = blended(&b, &edges, Size::law(law), Section::Circle)
        .unwrap_or_else(|e| panic!("spline: {e:?}"));
    assert!(
        rel(vol(&spline), vol(&constant)) < 1e-9,
        "{} vs {}",
        vol(&spline),
        vol(&constant)
    );
}

/// `robustness.rs::chamfer_of_a_concave_edge_adds_material`: a chamfer of a concave edge fills
/// the corner. On a 20 mm box shelled 2 open at its top (here the box less its 16 x 16 x 18
/// inside), a 1 mm chamfer of an inside bottom edge adds its 16 mm half-square prism, and one
/// of an outside bottom edge takes 20 mm of it away. (The fuzz seed it closes is the app's.)
#[test]
fn chamfer_of_a_concave_edge_adds_material() {
    let shelled = cut(
        &block([0.0; 3], [20.0; 3]),
        &block([2.0, 2.0, 2.0], [16.0, 16.0, 19.0]),
    );
    let base = vol(&shelled);
    let inside = vol(&chamfer_chain(&shelled, &[[10.0, 2.0, 2.0]], 1.0).unwrap());
    let outside = vol(&chamfer_chain(&shelled, &[[10.0, 0.0, 0.0]], 1.0).unwrap());
    assert!(
        (inside - (base + 16.0 * 0.5)).abs() < 1e-6,
        "inside edge: {base} -> {inside}"
    );
    assert!(
        (outside - (base - 20.0 * 0.5)).abs() < 1e-6,
        "outside edge: {base} -> {outside}"
    );
}

/// `robustness.rs::fillet_into_an_earlier_round`: a box's edges rounded one at a time; an
/// upright running into the top edge's round takes off about what it would alone, and with
/// the tangent chain it runs on over the first round's end arc into the top right edge too.
#[test]
fn fillet_into_an_earlier_round() {
    let lost = |r: f64, len: f64| (1.0 - PI / 4.0) * r * r * len;
    let b = block([0.0; 3], [60.0, 40.0, 15.0]);
    let first = round(&b, &[edge_at(&b, [30.0, 0.0, 15.0])], 2.0).unwrap();
    for r2 in [2.0, 3.0] {
        let done = round(&first, &[edge_at(&first, [60.0, 0.0, 7.0])], r2)
            .unwrap_or_else(|e| panic!("{r2}: {e:?}"));
        let want = 36000.0 - lost(2.0, 60.0) - lost(r2, 15.0);
        assert!(
            (vol(&done) - want).abs() < 2.0,
            "r2 {r2}: {} vs {want}",
            vol(&done)
        );
    }
    let first = round_chain(&b, &[[30.0, 0.0, 15.0]], 2.0).unwrap();
    let done =
        round_chain(&first, &[[60.0, 0.0, 7.0]], 2.0).unwrap_or_else(|e| panic!("chain: {e:?}"));
    let want = 36000.0 - lost(2.0, 60.0) - lost(2.0, 15.0) - lost(2.0, 38.0);
    assert!(
        (vol(&done) - want).abs() < 2.0,
        "the upright's tangent chain: {} vs {want}",
        vol(&done)
    );
}

/// `robustness.rs::hinge_barrel_joins_a_filleted_lid` (#827): a hinge barrel joined to a
/// laptop lid through its mounting leaf; the barrel's top lies tangent to the lid's underside
/// where the leaf ends. The barrel adds three quarters of its cylinder (the quarter inside the
/// leaf was there already).
#[test]
fn hinge_barrel_joins_a_filleted_lid() {
    let lid = block([-160.0, 4.0, 21.0], [320.0, 220.0, 6.0]);
    let lid = round_chain(
        &lid,
        &[
            [-160.0, 4.0, 24.0],
            [160.0, 4.0, 24.0],
            [-160.0, 224.0, 24.0],
            [160.0, 224.0, 24.0],
        ],
        5.0,
    )
    .unwrap();
    let lid = round_chain(
        &lid,
        &[
            [0.0, 4.0, 27.0],
            [0.0, 224.0, 27.0],
            [-160.0, 114.0, 27.0],
            [160.0, 114.0, 27.0],
        ],
        1.0,
    )
    .unwrap();
    let lid = cut(&lid, &block([-148.0, 17.0, 20.9], [296.0, 190.0, 1.1]));
    let before = union(&lid, &block([-123.5, 214.0, 16.0], [14.0, 10.0, 6.0]));
    let done = union(
        &before,
        &cylinder([-123.5, 224.0, 16.0], [1.0, 0.0, 0.0], 5.0, 14.0),
    );
    sound("joined", &done);
    let added = vol(&done) - vol(&before);
    let want = 0.75 * PI * 5.0 * 5.0 * 14.0;
    assert!(
        (added - want).abs() < want * 1e-3,
        "the barrel added {added}, not {want}"
    );
}
