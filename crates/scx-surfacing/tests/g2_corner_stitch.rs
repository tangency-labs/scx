// Written for solidcorex. Apache-2.0.
//! A G2 box corner (SolidCraft's `fillet_g2_corners`, rows PF2024, PF2025): a block rounded on
//! the three edges at one corner, the corner set back and left open (`blend_open`), its hole
//! patched G2 by `patch_loop`.
//!
//! - `patch_loop`'s closed body is the sheet edited in place: every face, edge and vertex of
//!   the sheet keeps its id, the patch's face is the one created entity of its kind, nothing
//!   is removed, and the hole's edges stay whole (the matched fill keeps them).
//! - The patch's face taken alone (`remove_faces` of the sheet's faces) shares the sheet's
//!   rim curves bit for bit; `stitch(&[sheet, patch face], Closed)` joins them in seconds
//!   on a small budget and gives the same closed body `patch_loop` gives: ten faces, every
//!   edge used twice, the check clean, and the same volume.
//! - Every edge of the block rounded and all eight corners patched G2 the same way, then
//!   stitched: the eight 128 x 128 span patches' volume sign is decided within the
//!   enclosure's cell cap (row PF2039).
//! - Row PF2026: set back just past the open corner's least (r 3 at 3.57), the G2 fill
//!   misses only the normal angle, as the pin's does; set back 3.8 it builds.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_repair::{Continuity, Fill, patch_loop};
use scx_stitch::{Want, open_edges, stitch};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A `size` block from the origin, its three edges at the far corner rounded at `r` and
/// set back there by `setback`, along x, y and z, left open: the sheet and its hole's edges.
fn open_corner(size: [f64; 3], r: f64, setback: [f64; 3]) -> (Brep, Vec<EdgeId>) {
    open_corner_at(size, r, setback, false)
}

/// [`open_corner`] with the rounds' `section`.
fn open_corner_of(
    size: [f64; 3],
    r: f64,
    setback: [f64; 3],
    section: Section,
) -> (Brep, Vec<EdgeId>) {
    open_corner_with(size, r, setback, false, section)
}

/// [`open_corner`], each setback named at the far corner's vertex where `at_vertex` (as
/// SolidCraft names a G2 corner's setback).
fn open_corner_at(
    size: [f64; 3],
    r: f64,
    setback: [f64; 3],
    at_vertex: bool,
) -> (Brep, Vec<EdgeId>) {
    open_corner_with(size, r, setback, at_vertex, Section::Circle)
}

/// [`open_corner_at`] with the rounds' `section`.
fn open_corner_with(
    size: [f64; 3],
    r: f64,
    setback: [f64; 3],
    at_vertex: bool,
    section: Section,
) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = scx_make::block(&Frame::WORLD, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let at = |p: Point3| {
        b.edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - p).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let [x, y, z] = size;
    let corner = b
        .vertices()
        .find(|v| (v.point() - Point3::new(x, y, z)).length() < 1e-9)
        .map(scx_brep::Vertex::id);
    let es = vec![
        at(Point3::new(x / 2.0, y, z)),
        at(Point3::new(x, y / 2.0, z)),
        at(Point3::new(x, y, z / 2.0)),
    ];
    let ask = scx_blend::BlendAsk {
        edges: es.clone(),
        size: scx_blend::Size::Radius(mm(r)),
        section,
    };
    let opts = scx_blend::BlendOptions {
        setbacks: es
            .iter()
            .zip(setback)
            .map(|(&edge, s)| scx_blend::SetBack {
                edge,
                vertex: at_vertex.then_some(corner).flatten(),
                distance: mm(s),
            })
            .collect(),
        ..scx_blend::BlendOptions::default()
    };
    let o = scx_blend::blend_open(&b, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(o.holes.len(), 1);
    let edges = o.holes[0].edges.iter().map(|x| x.edge).collect();
    (o.done.body, edges)
}

/// The corner patched G2, its sheet's ids checked kept; then the patch's face stitched onto
/// the sheet, checked to be the same closed body.
fn patched_then_stitched(size: [f64; 3], r: f64, setback: [f64; 3]) {
    let doc = Document::default();
    let (sheet, hole) = open_corner(size, r, setback);
    let p = patch_loop(
        &sheet,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let body = &p.done.body;
    assert!(open_edges(body).is_empty());
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Matched, 1));
    // PF2024: the sheet's entities keep their ids; the patch's face is the one new face.
    let ch = &p.done.changes;
    for f in sheet.faces() {
        assert!(body.face(f.id()).is_some(), "face {} lost", f.id());
    }
    for e in sheet.edges() {
        assert!(body.edge(e.id()).is_some(), "edge {} lost", e.id());
    }
    for v in sheet.vertices() {
        assert!(body.vertex(v.id()).is_some(), "vertex {} lost", v.id());
    }
    let made: Vec<FaceId> = ch.faces.created.iter().map(|c| c.0).collect();
    assert_eq!(made, h.faces);
    assert!(ch.faces.removed.is_empty() && ch.edges.removed.is_empty());
    assert!(ch.edges.split.is_empty() && ch.edges.created.is_empty());
    assert_eq!(body.faces().count(), sheet.faces().count() + 1);

    // PF2025: the patch's face alone, stitched back onto the sheet.
    let kept: Vec<FaceId> = sheet.faces().map(scx_brep::Face::id).collect();
    let face = scx_local::remove_faces(body, &kept, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!(face.faces().count(), 1);
    // A small budget: the joins keep the patch's own uses, so nothing is fitted again.
    let st = stitch(
        &[&sheet, &face],
        Want::Closed,
        &mut PlainCx::with_budget(1 << 22).cx(&doc),
    )
    .unwrap();
    let s = &st.done.body;
    assert_eq!(s.faces().count(), body.faces().count());
    assert!(open_edges(s).is_empty());
    assert_eq!(st.report.joined.len(), hole.len());
    let clean =
        scx_check::check(s, &mut PlainCx::new().cx(&doc), scx_check::Scope::Import).unwrap();
    assert!(clean.list.is_empty(), "{clean:?}");
    let (vs, vb) = (vol(s), vol(body));
    assert!((vs - vb).abs() <= 1e-9 * vb, "{vs} {vb}");
}

/// SolidCraft's corner: 60 x 40 x 20, r 5, set back 7.5 (1.5 r).
#[test]
fn the_r5_corner_set_back_7_5_stitches_to_the_patched_body() {
    patched_then_stitched([60.0, 40.0, 20.0], 5.0, [7.5; 3]);
}

/// The same corner set back 11 along its long edges and 8 up its short one.
#[test]
fn the_r5_corner_set_back_11_stitches_to_the_patched_body() {
    patched_then_stitched([60.0, 40.0, 20.0], 5.0, [11.0, 11.0, 8.0]);
}

/// A 20 mm cube's corner, r 3, set back 4.5.
#[test]
fn the_r3_cube_corner_stitches_to_the_patched_body() {
    patched_then_stitched([20.0, 20.0, 20.0], 3.0, [4.5; 3]);
}

/// A `size` block with every edge rounded at `r`, its eight corners set back `setback` and
/// left open, each hole patched G2 on the body the last patch returned: the open sheet and
/// the closed body.
fn eight_corners(size: [f64; 3], r: f64, setback: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let b = scx_make::block(&Frame::WORLD, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let es: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let ask = scx_blend::BlendAsk {
        edges: es.clone(),
        size: scx_blend::Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = scx_blend::BlendOptions {
        setbacks: es
            .iter()
            .map(|&edge| scx_blend::SetBack {
                edge,
                vertex: None,
                distance: mm(setback),
            })
            .collect(),
        ..scx_blend::BlendOptions::default()
    };
    let o = scx_blend::blend_open(&b, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(o.holes.len(), 8);
    let sheet = o.done.body;
    let mut body = sheet.clone();
    for h in &o.holes {
        let edges: Vec<EdgeId> = h.edges.iter().map(|x| x.edge).collect();
        body = patch_loop(
            &body,
            &edges,
            Continuity::G2,
            &[],
            0.0,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .done
        .body;
    }
    (sheet, body)
}

/// Every edge of a 60 x 40 x 20 block rounded at 5, its eight corners set back 7.5 and left
/// open, each patched G2; the eight patches' faces stitched back onto the sheet. Before
/// PF2039 the last patch's closing stitch refused the volume sign undecided: each patch's
/// columns were laid as their span cells, past the enclosure's cell cap.
#[test]
fn eight_corners_patched_then_stitched() {
    let doc = Document::default();
    let (sheet, body) = eight_corners([60.0, 40.0, 20.0], 5.0, 7.5);
    assert!(open_edges(&body).is_empty());
    let kept: Vec<FaceId> = sheet.faces().map(scx_brep::Face::id).collect();
    let faces = scx_local::remove_faces(&body, &kept, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!(faces.faces().count(), 8);
    let st = stitch(
        &[&sheet, &faces],
        Want::Closed,
        &mut PlainCx::with_budget(1 << 24).cx(&doc),
    )
    .unwrap();
    let s = &st.done.body;
    assert_eq!(s.faces().count(), body.faces().count());
    assert!(open_edges(s).is_empty());
    let (vs, vb) = (vol(s), vol(&body));
    assert!((vs - vb).abs() <= 1e-9 * vb, "{vs} {vb}");
}

/// PF2026: the 40 x 30 x 20 block's corner rounded r 3, set back 3.57 (just past the 3.5595
/// the open corner's own fill needs): the hole opens, and the G2 fill refuses `MatchShort`
/// on the normal angle alone (0.0555 degrees against the 0.05 asked; its distance and
/// curvature are within theirs), the pin's `fillet_g2_corners` refusing the same numbers;
/// set back 3.8, as the pin, the patch builds.
#[test]
fn the_r3_corner_set_back_3_57_refuses_on_the_angle_and_3_8_builds() {
    let doc = Document::default();
    let (sheet, hole) = open_corner([40.0, 30.0, 20.0], 3.0, [3.57; 3]);
    let e = patch_loop(
        &sheet,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut PlainCx::new().cx(&doc),
    )
    .err()
    .unwrap();
    let scx_repair::RepairError::Cause(scx_repair::RepairCause::Patch(
        scx_repair::PatchCause::Patch {
            cause:
                scx_make::PatchError::Unsupported(scx_make::PatchUnsupported::MatchShort {
                    deviation,
                    angle,
                    curvature,
                }),
            ..
        },
    )) = e
    else {
        panic!("{e:?}")
    };
    let tol = 0.05f64.to_radians();
    assert!(
        angle > tol && angle < 1.2 * tol && deviation < 5e-5 && curvature < 5e-3 / 3.0,
        "{deviation} {angle} {curvature}"
    );
    patched_then_stitched([40.0, 30.0, 20.0], 3.0, [3.8; 3]);
}

/// PF2210: a 30 x 20 x 10 block, every edge rounded at 2, its eight corners set back 3,
/// each patched G2 on the body the last patch returned. The eighth patch closes the body and
/// its orienting stitch decides the volume sign: a closed solid of 12 + 6 + 8 faces. It
/// differs from the rolling ball's rounded block (closed form below) only inside the eight
/// corners' 3 mm cubes, so its volume lies within 8 x 27 of that block's. This is also
/// SolidCraft's `a_box_with_every_edge_rounded_has_eight_g2_corners`
/// (`crates/kernel-solidcore/src/corner_g2_tests.rs`, PF3018 batch B1), whose Full check is
/// [`g2_corner_patches_check_full_clean`].
#[test]
fn eight_small_corners_patched_close_a_solid() {
    let (_, body) = eight_corners([30.0, 20.0, 10.0], 2.0, 3.0);
    assert!(open_edges(&body).is_empty());
    assert!(body.regions().any(scx_brep::Region::is_solid));
    assert_eq!(body.faces().count(), 12 + 6 + 8);
    let (r, [a, b, c]) = (2.0f64, [26.0f64, 16.0, 6.0]);
    let pi = std::f64::consts::PI;
    let ball = a * b * c
        + 2.0 * r * (a * b + b * c + a * c)
        + pi * r * r * (a + b + c)
        + 4.0 / 3.0 * pi * r * r * r;
    let v = vol(&body);
    assert!((v - ball).abs() < 8.0 * 27.0, "{v} {ball}");
}

/// Row PF2211 (`bug:g2-fill-bulges-past-planes`): the body is convex and the patch meets each
/// of the box's planes tangentially, so inside its trim it reaches past none of them, up to
/// rounding. Read on the patch's exact surface over a 400 x 400 grid of its uv box, points
/// inside the trim only. The pin's fill (303f928276) fails this by the same amounts as scx's
/// (up to 1.3e-3 at setback 12): ignored until PF2211 (tier L) keeps the fill inside.
#[test]
#[ignore = "PF2211: the matched G2 fill bulges past the box planes, as the pin's does"]
fn a_long_setback_keeps_the_g2_patch_inside_the_box_planes() {
    let mut wrong = Vec::new();
    for s in [7.5, 11.0, 12.0, 13.0, 14.0, 15.0] {
        let doc = Document::default();
        let (sheet, hole) = open_corner_at([60.0, 40.0, 20.0], 5.0, [s; 3], true);
        let p = patch_loop(
            &sheet,
            &hole,
            Continuity::G2,
            &[],
            0.0,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let f = p.done.body.face(p.holes[0].faces[0]).unwrap();
        let bx = f.uv_extent().unwrap();
        let (a, b) = (bx.min(), bx.max());
        let n = 400;
        let mut past = f64::NEG_INFINITY;
        for i in 0..=n {
            for j in 0..=n {
                let uv = scx_num::vector2d::Point2::new(
                    a.x + (b.x - a.x) * f64::from(i) / f64::from(n),
                    a.y + (b.y - a.y) * f64::from(j) / f64::from(n),
                );
                if f.contains_uv(uv) != Some(scx_brep::UvSide::Inside) {
                    continue;
                }
                let q = f.surface().point(uv);
                past = past.max((q.x - 60.0).max(q.y - 40.0).max(q.z - 20.0));
            }
        }
        if past > 1e-9 {
            wrong.push((s, past));
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// PF2314 (SolidCraft's `curvature_rounds_meet_at_a_g2_corner`): SolidCraft's 60 x 40 x 20
/// corner with curvature-continuous (G2, equal-area) rounds r 5, set back 7.5 and patched G2,
/// closes a solid. Before PF2314 the closing stitch refused the volume sign: the fill's trim
/// runs along one of its net's knot lines, and the enclosure split its cells across that
/// line along the trim alone, never down its 39 crossed rows, until the cell cap. The
/// equal-area section takes off what the circle takes off along each edge, so the two bodies
/// differ only inside the corner's setback cube (7.5^3); the check finds nothing.
#[test]
fn curvature_rounds_patched_g2_close_a_solid() {
    let doc = Document::default();
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let solid = |section| {
        let (sheet, hole) = open_corner_of([60.0, 40.0, 20.0], 5.0, [7.5; 3], section);
        let p = patch_loop(
            &sheet,
            &hole,
            Continuity::G2,
            &[],
            0.0,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        assert_eq!(p.holes[0].fill, Fill::Matched);
        p.done.body
    };
    let body = solid(g2);
    assert!(open_edges(&body).is_empty());
    assert!(body.regions().any(scx_brep::Region::is_solid));
    assert_eq!(body.faces().count(), 10);
    let full =
        scx_check::check(&body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{full:?}");
    let (v, round) = (vol(&body), vol(&solid(Section::Circle)));
    assert!(v < 60.0 * 40.0 * 20.0, "{v}");
    assert!((v - round).abs() < 7.5 * 7.5 * 7.5, "{v} {round}");
}

/// The import check finds `body` a solid.
fn solid(body: &Brep) {
    let doc = Document::default();
    let found =
        scx_check::check(body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Import).unwrap();
    assert_eq!(found.class, scx_check::Class::Solid, "{found:?}");
}

/// The Full check finds nothing in `body`, a solid.
fn full_clean(body: &Brep) {
    let doc = Document::default();
    let full =
        scx_check::check(body, &mut PlainCx::new().cx(&doc), scx_check::Scope::Full).unwrap();
    assert_eq!(full.class, scx_check::Class::Solid, "{full:?}");
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{full:?}"
    );
}

/// SolidCraft's `the_box_corner_g2_patch_is_a_closed_solid_curvature_continuous_to_its_neighbours`
/// (`crates/kernel-solidcore/src/corner_g2_tests.rs`, PF3018 batch B1): the 60 x 40 x 20
/// block's corner rounded r 5, set back the default 7.5 (1.5 r) at the corner's vertex and
/// patched G2: one closed solid of the block's six faces, the three rounds and the patch
/// (10; its Full check is [`g2_corner_patches_check_full_clean`]; that it stays within the
/// block is [`the_box_corner_g2_patch_stays_inside_the_box`]). The app test's curvature-jump
/// survey of the patch's seams clear of the hole's corners is the pin's own station
/// sampling; scx-blend's `g2_corner_truth` proves its corner fills' seams G2 instead.
#[test]
fn the_box_corner_g2_patch_is_a_closed_solid_curvature_continuous_to_its_neighbours() {
    let doc = Document::default();
    let (sheet, hole) = open_corner_at([60.0, 40.0, 20.0], 5.0, [7.5; 3], true);
    let p = patch_loop(
        &sheet,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let body = &p.done.body;
    assert!(open_edges(body).is_empty());
    assert_eq!(body.faces().count(), 10);
    solid(body);
}

/// SolidCraft's `a_concave_corner_takes_the_g2_patch_too` (`crates/kernel-solidcore/src/
/// corner_g2_tests.rs`, PF3018 batch B1): the 60 x 40 x 20 block less the block from
/// `(40, 20, 10)` to `(70, 50, 30)`, its notch's three concave edges at `(40, 20, 10)` rounded
/// r 5, set back 7.5 at that vertex and patched G2: one closed solid (its Full check is
/// [`g2_corner_patches_check_full_clean`]) with the faces the rolling ball's corner has (the
/// same blend, not set back).
#[test]
fn a_concave_corner_takes_the_g2_patch_too() {
    let doc = Document::default();
    let cx = || PlainCx::new();
    let a = scx_make::block(
        &Frame::WORLD,
        [60.0, 40.0, 20.0].map(mm),
        &mut cx().cx(&doc),
    )
    .unwrap()
    .body;
    let at = Frame::new(
        Point3::new(40.0, 20.0, 10.0),
        scx_num::vector3d::Vec3::Z,
        scx_num::vector3d::Vec3::X,
    )
    .unwrap();
    let b = scx_make::block(&at, [30.0, 30.0, 20.0].map(mm), &mut cx().cx(&doc))
        .unwrap()
        .body;
    let notched =
        scx_boolean::boolean(&a, &b, scx_boolean::BooleanOp::Subtract, &mut cx().cx(&doc))
            .unwrap()
            .body;
    let edge_at = |p: Point3| {
        notched
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - p).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let es = vec![
        edge_at(Point3::new(50.0, 20.0, 10.0)),
        edge_at(Point3::new(40.0, 30.0, 10.0)),
        edge_at(Point3::new(40.0, 20.0, 15.0)),
    ];
    let corner = notched
        .vertices()
        .find(|v| (v.point() - Point3::new(40.0, 20.0, 10.0)).length() < 1e-9)
        .map(scx_brep::Vertex::id);
    let ask = scx_blend::BlendAsk {
        edges: es.clone(),
        size: scx_blend::Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let ball = scx_blend::blend_with(
        &notched,
        std::slice::from_ref(&ask),
        &scx_blend::BlendOptions::default(),
        &mut cx().cx(&doc),
    )
    .unwrap()
    .done
    .body;
    let opts = scx_blend::BlendOptions {
        setbacks: es
            .iter()
            .map(|&edge| scx_blend::SetBack {
                edge,
                vertex: corner,
                distance: mm(7.5),
            })
            .collect(),
        ..scx_blend::BlendOptions::default()
    };
    let o = scx_blend::blend_open(&notched, &[ask], &opts, &mut cx().cx(&doc)).unwrap();
    assert_eq!(o.holes.len(), 1);
    let hole: Vec<EdgeId> = o.holes[0].edges.iter().map(|x| x.edge).collect();
    let p = patch_loop(
        &o.done.body,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut cx().cx(&doc),
    )
    .unwrap();
    let g2 = &p.done.body;
    assert!(open_edges(g2).is_empty());
    solid(g2);
    assert_eq!(g2.faces().count(), ball.faces().count());
}

/// The Full check of SolidCraft's G2 corner bodies (PF3018 batch B1: the eight corners of
/// [`eight_small_corners_patched_close_a_solid`] and the box corner; the concave corner's
/// patch is left the same way), which the pin finds clean: scx leaves the patch's pairs with the rounds it meets undecided
/// (`SsiRefused` `Unresolved` along the shared, G2 edges).
#[test]
#[ignore = "PF2861: Full leaves a G2 corner patch's pairs with its rounds undecided"]
fn g2_corner_patches_check_full_clean() {
    let (_, eight) = eight_corners([30.0, 20.0, 10.0], 2.0, 3.0);
    full_clean(&eight);
    let doc = Document::default();
    let (sheet, hole) = open_corner_at([60.0, 40.0, 20.0], 5.0, [7.5; 3], true);
    let p = patch_loop(
        &sheet,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    full_clean(&p.done.body);
}

/// The box corner of [`the_box_corner_g2_patch_is_a_closed_solid_curvature_continuous_to_its_neighbours`]
/// stays within the block (SolidCraft's bound, 1e-6): the body is convex and the patch meets
/// each plane tangentially, so the box of its points is the block's. scx's patch reaches
/// about 7e-6 past `z = 20` (2.3e-6 past `y = 40`) inside its trim, as at the long setbacks.
#[test]
#[ignore = "PF2211: the matched G2 fill bulges past the box planes (7e-6 at setback 7.5)"]
fn the_box_corner_g2_patch_stays_inside_the_box() {
    let doc = Document::default();
    let (sheet, hole) = open_corner_at([60.0, 40.0, 20.0], 5.0, [7.5; 3], true);
    let p = patch_loop(
        &sheet,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let body = &p.done.body;
    let region = body.regions().find(|r| r.is_solid()).unwrap().id();
    let b = scx_bodyq::tight_boxes(
        body,
        scx_brep::Entity::Region(region),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .inner;
    let (lo, hi) = (b.min(), b.max());
    assert!(
        (lo - Point3::ORIGIN).length() < 1e-6
            && (hi - Point3::new(60.0, 40.0, 20.0)).length() < 1e-6,
        "{b:?}"
    );
}
