// Written for solidcorex. Apache-2.0.
//! `hex_nut`'s corner rounds (row `PF5535`, a SolidCraft user design in plain values): a cylinder
//! r10 h20 cut to a nut by the centred box 18 x 18 x 20, a torus 10/5 at the origin and a cone
//! r16 -> 0 over h40, the torus face's 10 edges rounded r1, then the edges at the box corners
//! rounded r0.8.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (mut settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    settings.proofs = proofs;
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge passing nearest `q` (sampled along each edge), within 1e-3.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let (lo, hi) = (interval.min(), interval.max());
            let at = |t: f64| (curve.point(t) - q).length();
            let n = 400;
            let w = (hi - lo) / f64::from(n);
            let i = (0..=n)
                .min_by(|&a, &b| at(lo + w * f64::from(a)).total_cmp(&at(lo + w * f64::from(b))))
                .unwrap();
            // refine the nearest sample by thirds over its two neighbouring spans
            let (mut a, mut b) = (
                (lo + w * (f64::from(i) - 1.0)).max(lo),
                (lo + w * (f64::from(i) + 1.0)).min(hi),
            );
            for _ in 0..100 {
                let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
                if at(m1) < at(m2) {
                    b = m2;
                } else {
                    a = m1;
                }
            }
            let d = at(0.5 * (a + b));
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-3, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    round_in(Proofs::Prove, body, edges, r)
}

fn round_in(
    proofs: Proofs,
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_proofs(proofs, |cx| blend(body, &asks, cx))
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The nut before its rounds.
fn nut() -> Brep {
    let doc = Document::default();
    let cyl = made::cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-9.0, -9.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = made::block(&at, [mm(18.0), mm(18.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let torus = made::torus(&Frame::WORLD, mm(10.0), mm(5.0), &doc)
        .unwrap()
        .body;
    let cone = made::cone(&Frame::WORLD, [mm(16.0), mm(0.0)], mm(40.0), &doc)
        .unwrap()
        .body;
    let b = op(&cyl, &block, BooleanOp::Intersect);
    let b = op(&b, &torus, BooleanOp::Subtract);
    op(&b, &cone, BooleanOp::Intersect)
}

/// Fillet2's picks: the torus face's 10 edges.
const TORUS_EDGES: [[f64; 3]; 10] = [
    [7.071067811865475, -7.071067811865479, 5.0],
    [0.0, -9.0, 4.898979488534405],
    [-7.071067811865483, -7.071067811865482, 5.0],
    [9.0, 2.1795544386879375, 4.944960561820545],
    [9.0, -2.179554438687933, 4.944960561820544],
    [8.61762114015044, 5.0731258494967655, 5.0],
    [6.475474613018828, 7.620251212141809, 5.0],
    [0.0, 9.0, 4.898979488534405],
    [-7.0710678118654835, 7.071067811865479, 5.0],
    [-9.0, 0.0, 4.898979488534405],
];

/// Fillet1's picks: at each of the 8 corners, the vertical edge, its edge with the torus round
/// and the seam between the two rounds.
const CORNER_EDGES: [[f64; 3]; 24] = [
    [-4.358898943540653, -9.0, 10.466844771086194],
    [-4.359058614632039, -8.99992266426371, 5.924884662635489],
    [-4.327551234886362, -8.748756028541885, 5.266993478485644],
    [-9.0, -4.358898943540658, 10.466844771086196],
    [-8.999922664263668, -4.359058614631997, 5.9248846626360026],
    [-8.748756016184599, -4.327551271888716, 5.266993484599929],
    [4.358898943540667, -9.0, 10.466844771086196],
    [4.359058614631993, -8.999922664263668, 5.924884662636002],
    [4.3275512718887255, -8.748756016184592, 5.26699348459993],
    [9.0, -4.358898943540674, 10.466844771086196],
    [8.999922664263668, -4.359058614631997, 5.924884662636002],
    [8.748756016184593, -4.327551271888713, 5.266993484599925],
    [9.0, 4.358898943540677, 10.46684477108619],
    [8.999922664263726, 4.35905861463181, 5.92488466263625],
    [8.748756026394929, 4.327551234332245, 5.266993479620247],
    [4.358898943540681, 9.0, 10.46684477108619],
    [4.359058614631977, 8.999922664263735, 5.924884662635739],
    [4.3275512345923115, 8.748756027402784, 5.266993479087418],
    [-4.358898943540668, 9.0, 10.46684477108619],
    [-4.359058614631909, 8.999922664263671, 5.92488466263625],
    [-4.327551271888609, 8.748756016184753, 5.266993484600097],
    [-9.0, 4.358898943540668, 10.466844771086194],
    [-8.999922664263735, 4.359058614631968, 5.9248846626357405],
    [-8.748756028542058, 4.327551234886264, 5.266993478485833],
];

fn rounded_nut() -> Brep {
    let b = nut();
    let edges = TORUS_EDGES.iter().map(|&q| edge_at(&b, q)).collect();
    round(&b, edges, 1.0).unwrap().done.body
}

/// Fillet2 (r1 on the torus face's 10 edges) builds as the pin's does: V 4750.822541812 on
/// the pin probe (23 faces there, 21 here: scx keeps the split cylinder side whole).
const FILLET2_PIN: f64 = 4_750.822_541_812;

/// Fillet1 (r0.8 on the 24 corner edges) on the pin probe: 47 faces, V 4750.612388017.
/// A cross-check only.
const FILLET1_PIN: f64 = 4_750.612_388_017;

/// What Fillet1 removes at one corner (row PF5535), derived from the rolling ball's definition:
/// the round is the opening of the Fillet2 body by the r0.8 ball there, the body less the
/// points farther than 0.8 from every centre the ball may take. Those centres are the body
/// eroded by 0.8: inside the cylinder r9.2 and the plane y = -8.2, outside the torus tube 5.8,
/// with the two r1 rounds' edges rounded r0.2 (each r1 round's own centres offset by 0.2).
/// - the vertical stretch, z 4.95 to 15: the closed-form section of the r0.8 round between the
///   cylinder r10 and the plane y = -9, 0.0027208363667 per unit length;
/// - the cone end, z 15 to 17.5: that section cut by the cone's circle r(z) = 16 - 0.4 z,
///   1.1119664e-4 (quadrature to 1e-13);
/// - the end on the r1 rounds, z 4.95 to 6: the slices' areas less the section's, from exact
///   membership of each point (its distance to the centres' crease, traced to 1e-12, and to
///   their faces), -1.1888331e-3 (triangle areas at h 1e-3, 5e-4, 2.5e-4 extrapolated in
///   h^1.5, the contact tangencies' order; the two extrapolations agree to 1.3e-7).
///
/// The pin probe removes 0.0262692 per corner (V 4750.612388017 for all 24 picks).
const CORNER_TRUTH: f64 = 0.026_266_77;

/// How far a corner's removed volume may read from [`CORNER_TRUTH`]: the derivation's 1.3e-7,
/// and the corner's fitted round pieces (on the r1 rounds and across the join, under 1 mm^2)
/// held to the body's resolution 1e-5 (the vertical stretch is the exact cylinder r0.8).
const CORNER_TRUTH_BOUND: f64 = 1e-5;

#[test]
fn the_torus_edges_round_as_on_the_pin() {
    let b = rounded_nut();
    assert!((vol(&b) - FILLET2_PIN).abs() < 1e-6, "{}", vol(&b));
}

/// Fillet1 under Sample on `picks` of [`CORNER_EDGES`]: its face count and what it removes at
/// each of its `corners`, the body checked Full clean where `full`.
fn removed_per_corner(picks: &[[f64; 3]], corners: f64, full: bool) -> (usize, f64) {
    let b = rounded_nut();
    let edges: Vec<EdgeId> = picks.iter().map(|&q| edge_at(&b, q)).collect();
    let done = round_in(Proofs::Sample, &b, edges, 0.8)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    if full {
        crate::sc::b5::full_clean_sampled(&done, "hex_nut's corner rounds");
    }
    (done.faces().count(), (vol(&b) - vol(&done)) / corners)
}

/// Row PF5535: under Sample (SolidCraft's default) one corner's three picks build and remove what the rolling ball removes there ([`CORNER_TRUTH`]). At the join of the seam
/// between the two r1 rounds (121) and the short edge on the cylinder (122) the ball rolls on
/// from the rounds onto the cylinder and then onto the box's plane, both seams before the
/// join; those pieces run on their own supports' centre curves (the seam's station planes
/// fold about the ball's path there). The two links' edges run opposite ways into that join.
/// 26 faces, as on the pin probe. Row PF5581: the seam is a polyline turning 1.2e-3 to
/// 1.8e-3 at each vertex, so the round runs on its centre curve (on the edge's planes the
/// stations jumped at each vertex: a crease, folds and rail kinks), and the body is Full
/// clean (removed 0.0262669 against the truth's 0.0262668; 0.0262629 on the edge's planes).
/// Row PF6150: 25 faces. With the r 1 rounds' ribs C1 cubics, the piece across both seams ends
/// on the short cylinder/plane link's own station at the join (the one Join section, row
/// PF5769), its ball that link's, and the two (one pair of supports, a Join between them) form
/// one net group (row PF2489): the group's joined march now holds, so insert merges them
/// across their Join rib into one face, where on polyline ribs the joined march declined and
/// they stayed two (26, the pin probe's count). The removed volume is unchanged to 1e-10.
/// Row PF7705: 24 faces, a group's net now taking a member that ends at a corner; the volume
/// is the same to the last bit.
#[test]
fn one_corner_rounds_under_sample() {
    let (faces, removed) = removed_per_corner(&CORNER_EDGES[..3], 1.0, true);
    assert_eq!(faces, 24);
    assert!(
        (removed - CORNER_TRUTH).abs() <= CORNER_TRUTH_BOUND,
        "{removed}, truth {CORNER_TRUTH}"
    );
}

/// Row PF5535: all 24 picks (SolidCraft's `hex_nut` Fillet1) under Sample: each of the 8
/// corners as [`one_corner_rounds_under_sample`], the body Full clean. Row PF5581: the seam
/// 119 is a polyline too, on its centre curve; its closing piece at the vanishing end held
/// once the centre march started there along the chord (the pin's `c3_trace_start`), where
/// it refused (`TangentEnd` at t 1.42616) on a spine reaching the touching ball unchecked.
#[test]
#[ignore = "over 15 min in a debug build (the blend and its Full check): CI's slow tier"]
fn the_corner_rounds_build_under_sample() {
    let (_, removed) = removed_per_corner(&CORNER_EDGES, 8.0, true);
    assert!(
        (removed - CORNER_TRUTH).abs() <= CORNER_TRUTH_BOUND,
        "{removed} per corner, truth {CORNER_TRUTH}"
    );
}

/// Rows PF5546, PF5547 (open): under Prove the certified march along the seam between the two
/// r1 rounds stalls (`trace_stalled`) and, at the +x +y corner, the spine's knot on the short
/// cylinder/round edge kinks (`trace_rail`).
#[test]
#[ignore = "scx gaps PF5546 (trace_stalled) and PF5547 (trace_rail): hex_nut's corner rounds under Prove"]
fn the_corner_rounds_build_under_prove() {
    let b = rounded_nut();
    let edges: Vec<EdgeId> = CORNER_EDGES.iter().map(|&q| edge_at(&b, q)).collect();
    let done = round_in(Proofs::Prove, &b, edges, 0.8)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let v = vol(&done);
    assert!((v - FILLET1_PIN).abs() < 1e-4, "{v}");
}
