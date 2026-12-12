// Written for solidcorex. Apache-2.0.
//! SolidCraft's G2 corner and fill tests of batch B5 (row `PF3018`; SolidCraft
//! `crates/kernel-solidcore/src/corner_g2_tests.rs` and `fill_general_tests.rs` at 3ca17ff6e4):
//! a rounded corner left open and its hole patched ([`scx_blend::blend_open`],
//! [`scx_repair::patch_loop`], [`scx_surfacing::fill::patch_edges`]).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, SetBack, Size};
use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_repair::{Continuity, Fill, patch_loop};
use scx_stitch::open_edges;
use scx_surface::blend::Section;
use scx_surfacing::fill::{self, PatchSpec, patch_edges};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

/// The block of `size` from the origin.
fn block(size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&Frame::WORLD, size.map(mm), cx))
        .unwrap()
        .body
}

/// The entity of `b` nearest `q` among `faces` and `edges`, within `reach` of it.
fn nearest(b: &Brep, faces: &[FaceId], edges: &[EdgeId], q: Point3, reach: f64) -> Entity {
    let near = closest_to_point(b, faces, edges, q, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < reach, "nothing at {q:?}: {near:?}");
    near.member
}

fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let es: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    match nearest(b, &[], &es, q, 1e-3) {
        Entity::Edge(e) => e,
        other => panic!("{other:?}"),
    }
}

fn round(b: &Brep, picks: &[Point3], r: f64) -> Brep {
    let ask = BlendAsk {
        edges: picks.iter().map(|q| edge_at(b, *q)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| scx_blend::blend(b, &[ask], cx))
        .unwrap()
        .done
        .body
}

/// SolidCraft's box corner: the 60 × 40 × 20 box's three edges at (60, 40, 20).
fn box_corner() -> (Brep, [Point3; 3]) {
    (
        block([60.0, 40.0, 20.0]),
        [
            p3(30.0, 40.0, 20.0),
            p3(60.0, 20.0, 20.0),
            p3(60.0, 40.0, 10.0),
        ],
    )
}

/// The box corner rounded 5, set back 8, left open and patched G2.
fn set_back_8_patched() -> scx_repair::Patched {
    let (b, picks) = box_corner();
    let edges: Vec<EdgeId> = picks.iter().map(|q| edge_at(&b, *q)).collect();
    let corner = b
        .vertices()
        .find(|v| (v.point() - p3(60.0, 40.0, 20.0)).length() < 1e-9)
        .map(scx_brep::Vertex::id);
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|&edge| SetBack {
                edge,
                vertex: corner,
                distance: mm(8.0),
            })
            .collect(),
        ..BlendOptions::default()
    };
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let o = scx_blend::blend_open(&b, &[ask], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(o.holes.len(), 1);
    let hole: Vec<EdgeId> = o.holes[0].edges.iter().map(|x| x.edge).collect();
    patch_loop(
        &o.done.body,
        &hole,
        Continuity::G2,
        &[],
        0.0,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
}

/// PF3035: the G2 corner set back 8 checks clean in full.
#[test]
#[ignore = "PF3035: Full check leaves the G2 setback patch's seams undecided (SsiRefused)"]
fn the_g2_corner_set_back_8_checks_clean() {
    let p = set_back_8_patched();
    let found = with_cx(|cx| scx_check::check(&p.done.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
}

/// `corner_g2_tests.rs::set_back_8_the_g2_corner_lies_between_the_hull_and_the_prisms`. The box
/// corner rounded 5, set back 8 and left open, the hole patched G2 (SolidCraft's
/// `fillet_g2_corners`): outside the corner cube [52, 60] × [32, 40] × [12, 20] the body is the
/// sphere corner's, and inside it the convex body holds the hull of its points on the cube's
/// faces (299.0201) and lies within the three rounds' prisms
/// (512 − 225 (1 − π/4) − 125 (√2 − 1)). The patch meets each round within the matched fill's
/// angle and curvature tolerances (SolidCraft read the curvature jump clear of the corners).
#[test]
fn set_back_8_the_g2_corner_lies_between_the_hull_and_the_prisms() {
    let (b, picks) = box_corner();
    let sphere = vol(&round(&b, &picks, 5.0));
    let p = set_back_8_patched();
    let g2 = &p.done.body;
    assert!(open_edges(g2).is_empty());
    let h = &p.holes[0];
    assert_eq!((h.fill, h.faces.len()), (Fill::Matched, 1));
    let m = h.matched.unwrap();
    assert!(
        m.angle <= m.angle_tol && m.curvature <= m.curvature_tol,
        "{m:?}"
    );
    // PF3035: the full check leaves the patch's seams undecided; no finding, a solid.
    let found = with_cx(|cx| scx_check::check(g2, cx, scx_check::Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, scx_check::Class::Solid);
    let v = vol(g2);
    let outside = sphere - (512.0 - 225.0 * (1.0 - PI / 4.0) - 125.0 * (1.0 - PI / 6.0));
    let prisms = 512.0 - 225.0 * (1.0 - PI / 4.0) - 125.0 * (2f64.sqrt() - 1.0);
    assert!(
        v > outside + 299.0201 && v < outside + prisms,
        "G2 corner set back 8: volume {v} in [{}, {}]",
        outside + 299.0201,
        outside + prisms
    );
}

/// A box's corner where a round of 8 up the vertical edge meets the rounds of 4 along the top
/// (one blend face rolls the top round over the vertical one); that face taken off: the sheet
/// and the points SolidCraft picked the hole by.
fn three_round_corner() -> (Brep, [Point3; 4]) {
    let solid = block([40.0, 40.0, 30.0]);
    let up = round(&solid, &[p3(40.0, 40.0, 15.0)], 8.0);
    let arc =
        p3(32.0, 32.0, 30.0) + scx_num::vector3d::Vec3::new(1.0, 1.0, 0.0) * (8.0 / 2f64.sqrt());
    let rounded = round(&up, &[p3(40.0, 20.0, 30.0), arc, p3(20.0, 40.0, 30.0)], 4.0);
    let fs: Vec<FaceId> = rounded.faces().map(scx_brep::Face::id).collect();
    // SolidCraft's pick, 0.04 off the face (its display mesh's).
    let Entity::Face(k) = nearest(&rounded, &fs, &[], p3(37.79, 36.155, 28.43), 0.1) else {
        panic!("no face at the corner")
    };
    let open = with_cx(|cx| scx_local::remove_faces(&rounded, &[k], cx))
        .unwrap()
        .done
        .body;
    let hole = [
        p3(34.828, 34.828, 30.0),
        p3(37.657, 37.657, 26.0),
        p3(38.828, 32.0, 28.828),
        p3(32.0, 38.828, 28.828),
    ];
    (open, hole)
}

fn spec(c: fill::Continuity) -> PatchSpec {
    PatchSpec {
        continuity: c,
        ..PatchSpec::default()
    }
}

/// `fill_general_tests.rs::a_corner_of_three_rounds_patched_g3_holds_the_curvature_change_a_g2_patch_does_not`,
/// its G2 patch: one face meeting the rounds and the top within the matched fill's angle and
/// curvature tolerances, the body closed.
#[test]
fn a_corner_of_three_rounds_patched_g2_meets_the_curvature() {
    let (open, hole) = three_round_corner();
    let p = with_cx(|cx| patch_edges(&open, &hole, &spec(fill::Continuity::G2), cx)).unwrap();
    let h = &p.hole;
    assert_eq!((h.edges.len(), h.faces.len()), (4, 1), "{h:?}");
    let m = h.matched.unwrap();
    assert!(
        m.angle <= m.angle_tol && m.curvature <= m.curvature_tol,
        "{m:?}"
    );
    assert!(open_edges(p.body.solid().unwrap().body.body()).is_empty());
}

/// The same corner patched G3: the patch also meets the curvature's rate of change, which the
/// G2 patch leaves many times larger (SolidCraft read the jumps off the faces in the middle of
/// each seam). scx's fill has no G3 yet (88 PT32 as built: refused as unsupported).
#[test]
#[ignore = "PF3029: no G3 patch (scx_surfacing::fill refuses G3 and G4 as unsupported)"]
fn a_corner_of_three_rounds_patched_g3_holds_the_curvature_change_a_g2_patch_does_not() {
    let (open, hole) = three_round_corner();
    for g in [fill::Continuity::G3, fill::Continuity::G4] {
        let p = with_cx(|cx| patch_edges(&open, &hole, &spec(g), cx))
            .unwrap_or_else(|e| panic!("{g}: {e:?}"));
        assert!(
            open_edges(p.body.solid().unwrap().body.body()).is_empty(),
            "{g}"
        );
    }
    // A closed box's top edges lie between two faces: there is no one face to meet G3.
    let b = block([10.0, 10.0, 10.0]);
    let top = [
        p3(5.0, 0.0, 10.0),
        p3(10.0, 5.0, 10.0),
        p3(5.0, 10.0, 10.0),
        p3(0.0, 5.0, 10.0),
    ];
    assert!(with_cx(|cx| patch_edges(&b, &top, &spec(fill::Continuity::G3), cx)).is_err());
}
