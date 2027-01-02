// Written for solidcorex. Apache-2.0.
//! A face moved past the chamfers beside it (the pin's #24440, tangency-labs/solidcore#3451;
//! row `PF70`): the chamfers close on the way and are consumed, and a move that reaches a face
//! that stays never carries it on. The pin's seven tests from `offset/tests.rs`, each checked
//! against its closed-form volume and counts.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::in_plane::offset_faces;
use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::block(&at, s.map(mm), cx))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The edge whose midpoint is nearest `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// Whether `q`'s x and y lie in the bounds of `f`'s vertices.
fn within(f: scx_brep::Face<'_>, q: [f64; 3]) -> bool {
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for u in f.uses() {
        let p = u.start().point();
        lo = [lo[0].min(p.x), lo[1].min(p.y)];
        hi = [hi[0].max(p.x), hi[1].max(p.y)];
    }
    (lo[0]..=hi[0]).contains(&q[0]) && (lo[1]..=hi[1]).contains(&q[1])
}

/// The plane face through `q` whose normal is along z.
fn flat_through(b: &Brep, q: [f64; 3]) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - q[2]).abs() < 1e-9
                    && within(*f, q)
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn chamfered(b: &Brep, edges: &[([f64; 3], f64)]) -> Brep {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .map(|&(p, c)| BlendAsk {
            edges: vec![edge_at(b, p)],
            size: Size::Chamfer(Chamfer::Equal(mm(c))),
            section: Section::Chord,
        })
        .collect();
    with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// A block 400 x 300 x 150 with a pocket 340 x 240 open at its top and its floor at z = 30,
/// the floor edges through `edges` chamfered by their sizes.
fn chamfered_pocket(edges: &[([f64; 3], f64)]) -> Brep {
    let b = cut(
        &block([0.0; 3], [400.0, 300.0, 150.0]),
        &block([30.0, 30.0, 30.0], [340.0, 240.0, 200.0]),
    );
    chamfered(&b, edges)
}

const FLOOR_EDGES: [[f64; 3]; 4] = [
    [200.0, 30.0, 30.0],
    [200.0, 270.0, 30.0],
    [30.0, 150.0, 30.0],
    [370.0, 150.0, 30.0],
];

fn four_tens() -> Vec<([f64; 3], f64)> {
    FLOOR_EDGES.iter().map(|&p| (p, 10.0)).collect()
}

/// The pocket's floor raised 20 to z = 50, past every chamfer: V = 400 300 150 - 340 240 100,
/// the plain pocket's 11 faces, 24 edges and 16 vertices.
const RAISED_POCKET: f64 = 400.0 * 300.0 * 150.0 - 340.0 * 240.0 * 100.0;

fn moved(b: &Brep, faces: &[[f64; 3]], d: f64) -> Result<Brep, String> {
    let asks: Vec<(FaceId, Length)> = faces.iter().map(|&q| (flat_through(b, q), mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .map(|m| m.body)
        .map_err(|e| format!("{e:?}"))
}

fn moved_to(b: &Brep, faces: &[[f64; 3]], d: f64, want: f64, want_counts: [usize; 3]) {
    let m = moved(b, faces, d).unwrap_or_else(|e| panic!("{d}: {e}"));
    let v = vol(&m);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(counts(&m), want_counts);
}

/// tangency-labs/solidcore#3451: the four floor edges chamfered 10 and the floor raised 20.
#[test]
fn a_pocket_floor_raised_past_its_chamfers_consumes_them() {
    let b = chamfered_pocket(&four_tens());
    moved_to(
        &b,
        &[[200.0, 150.0, 30.0]],
        20.0,
        RAISED_POCKET,
        [11, 24, 16],
    );
}

/// One floor edge chamfered 10, and the floor raised 20.
#[test]
fn a_pocket_floor_raised_past_one_chamfered_edge_consumes_the_chamfer() {
    let b = chamfered_pocket(&[([200.0, 30.0, 30.0], 10.0)]);
    moved_to(
        &b,
        &[[200.0, 150.0, 30.0]],
        20.0,
        RAISED_POCKET,
        [11, 24, 16],
    );
}

/// Two opposite floor edges chamfered 5 and 10 and the floor raised 20: both are consumed.
#[test]
fn a_pocket_floor_raised_past_two_chamfers_of_different_sizes_consumes_both() {
    let b = chamfered_pocket(&[([200.0, 30.0, 30.0], 5.0), ([200.0, 270.0, 30.0], 10.0)]);
    moved_to(
        &b,
        &[[200.0, 150.0, 30.0]],
        20.0,
        RAISED_POCKET,
        [11, 24, 16],
    );
}

/// A block 30 x 20 x 20 with its four top edges chamfered 5 and its top lowered 10: the
/// chamfers lie above the lowered top, so the move cuts them away: the plain block
/// 30 x 20 x 10, V = 6000, 6 faces, 12 edges, 8 vertices.
#[test]
fn a_block_top_lowered_past_its_chamfers_cuts_them_away() {
    let top = [
        ([15.0, 0.0, 20.0], 5.0),
        ([15.0, 20.0, 20.0], 5.0),
        ([0.0, 10.0, 20.0], 5.0),
        ([30.0, 10.0, 20.0], 5.0),
    ];
    let b = chamfered(&block([0.0; 3], [30.0, 20.0, 20.0]), &top);
    moved_to(&b, &[[15.0, 10.0, 20.0]], -10.0, 6000.0, [6, 12, 8]);
}

/// The block 30 x 20 x 20 with its half x < 15 cut down to z = 10, and the lower top raised
/// 15, past the upper top at z = 20: V = 15 20 25 + 15 20 20 = 13500, the step's 8 faces, 18
/// edges and 12 vertices; refused is allowed, another body never.
#[test]
fn a_step_raised_past_its_upper_top_never_carries_the_upper_top() {
    let b = cut(
        &block([0.0; 3], [30.0, 20.0, 20.0]),
        &block([-1.0, -1.0, 10.0], [16.0, 22.0, 20.0]),
    );
    if let Ok(m) = moved(&b, &[[7.0, 10.0, 10.0]], 15.0) {
        let v = vol(&m);
        assert!((v - 13500.0).abs() <= 1e-9 * 13500.0, "{v}");
        assert_eq!(counts(&m), [8, 18, 12]);
    }
}

/// The chamfered pocket's floor raised 130, past its chamfers and past the block's top:
/// V = 400 300 150 + 340 240 10, 11 faces, 24 edges, 16 vertices; refused is allowed.
#[test]
fn a_pocket_floor_raised_past_its_chamfers_and_its_rim_never_carries_the_top() {
    let b = chamfered_pocket(&four_tens());
    if let Ok(m) = moved(&b, &[[200.0, 150.0, 30.0]], 130.0) {
        let v = vol(&m);
        let want = 400.0 * 300.0 * 150.0 + 340.0 * 240.0 * 10.0;
        assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
        assert_eq!(counts(&m), [11, 24, 16]);
    }
}

/// The chamfered pocket in a block whose strip x < 15 is cut down to z = 140, the floor and
/// the strip's top raised 15 together: V = 385 300 150 + 15 300 155 - 340 240 105, 13 faces,
/// 30 edges, 20 vertices; refused is allowed.
#[test]
fn a_pocket_floor_and_a_step_raised_together_never_carry_the_upper_top() {
    let stepped = cut(
        &block([0.0; 3], [400.0, 300.0, 150.0]),
        &block([-1.0, -1.0, 140.0], [16.0, 302.0, 20.0]),
    );
    let b = chamfered(
        &cut(&stepped, &block([30.0, 30.0, 30.0], [340.0, 240.0, 200.0])),
        &four_tens(),
    );
    if let Ok(m) = moved(&b, &[[200.0, 150.0, 30.0], [7.0, 150.0, 140.0]], 15.0) {
        let v = vol(&m);
        let want = 385.0 * 300.0 * 150.0 + 15.0 * 300.0 * 155.0 - 340.0 * 240.0 * 105.0;
        assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
        assert_eq!(counts(&m), [13, 30, 20]);
    }
}

/// The four chamfers of 10 with the floor raised 6, short of where they close: legs of
/// t = 4 mitred at the corners, a ring of (t^2 / 2)(2 (340 + 240) - 8 t / 3) on the pocket of
/// floor z = 36; the chamfered pocket's 15 faces, 32 edges, 20 vertices stay.
#[test]
fn a_pocket_floor_raised_short_of_its_chamfers_keeps_them_shorter() {
    let b = chamfered_pocket(&four_tens());
    let t = 4.0;
    let ring = t * t / 2.0 * (2.0 * (340.0 + 240.0) - 8.0 * t / 3.0);
    let v = 400.0 * 300.0 * 150.0 - 340.0 * 240.0 * 114.0 + ring;
    moved_to(&b, &[[200.0, 150.0, 30.0]], 6.0, v, [15, 32, 20]);
}

/// A block's top lowered by the block's whole height lands on the bottom, which faces it:
/// the solid between closes, and no landing deletes the walls. The pin refuses it `NoRoom`
/// (its room test, the `offset_pin` record `block-top-moves-in-10-no-room`), and so does scx
/// since PF4533 (`Collapses` before).
#[test]
fn a_block_top_lowered_onto_its_bottom_has_no_room() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let top = flat_through(&b, [15.0, 10.0, 10.0]);
    let got = with_cx(|cx| offset_faces(&b, &[(top, mm(-10.0))], Join::Extend, cx));
    assert!(
        matches!(got, Err(scx_offset::OffsetError::NoRoom { .. })),
        "{got:?}"
    );
}

/// The same moves as a new feature makes them: the chamfers go along at their size (row `PF13486`). Equal setbacks `t`
/// at the foot of a pocket `a` by `b` hold `(t^2 / 2)(2 (a + b) - 8 t / 3)`, the corners mitred, and the same is cut
/// off round a block's top.
#[test]
fn chamfers_go_along_with_a_floor_or_a_top_at_their_size() {
    let ring = |t: f64, a: f64, b: f64| t * t / 2.0 * (2.0 * (a + b) - 8.0 * t / 3.0);
    let pocket = |h: f64| 400.0 * 300.0 * 150.0 - 340.0 * 240.0 * (150.0 - h);
    let floor = [200.0, 150.0, 30.0];
    let front = [200.0, 30.0, 30.0];
    let all = four_tens();
    let uneven = [(front, 5.0), ([200.0, 270.0, 30.0], 10.0)];
    let stepped = cut(
        &block([0.0; 3], [400.0, 300.0, 150.0]),
        &block([-1.0, -1.0, 140.0], [16.0, 302.0, 20.0]),
    );
    let stepped = cut(&stepped, &block([30.0; 3], [340.0, 240.0, 200.0]));
    let top = [
        [15.0, 0.0, 20.0],
        [15.0, 20.0, 20.0],
        [0.0, 10.0, 20.0],
        [30.0, 10.0, 20.0],
    ];
    let lid = chamfered(&block([0.0; 3], [30.0, 20.0, 20.0]), &top.map(|p| (p, 5.0)));
    let foot = ring(10.0, 340.0, 240.0);
    let on_step = 385.0 * 300.0 * 150.0 + 15.0 * 300.0 * 155.0 - 340.0 * 240.0 * 105.0;
    for (b, faces, d, want) in [
        (
            chamfered_pocket(&all),
            vec![floor],
            20.0,
            pocket(50.0) + foot,
        ),
        (
            chamfered_pocket(&all),
            vec![floor],
            6.0,
            pocket(36.0) + foot,
        ),
        (
            chamfered_pocket(&[(front, 10.0)]),
            vec![floor],
            20.0,
            pocket(50.0) + 50.0 * 340.0,
        ),
        (
            chamfered_pocket(&uneven),
            vec![floor],
            20.0,
            pocket(50.0) + 62.5 * 340.0,
        ),
        (
            chamfered(&stepped, &all),
            vec![floor, [7.0, 150.0, 140.0]],
            15.0,
            on_step + foot,
        ),
        (
            lid,
            vec![[15.0, 10.0, 20.0]],
            -10.0,
            6000.0 - ring(5.0, 30.0, 20.0),
        ),
    ] {
        let asks: Vec<_> = faces
            .iter()
            .map(|&q| (flat_through(&b, q), mm(d)))
            .collect();
        let m = with_cx(|cx| scx_offset::offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
        let v = vol(&m.body);
        assert!((v - want).abs() <= 1e-9 * want, "{d}: {v} != {want}");
        assert_eq!(counts(&m.body), counts(&b), "{d}");
    }
}
