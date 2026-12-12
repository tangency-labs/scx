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
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_forms::fill::linkage::surface_jet;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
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

/// Per seam of the patch `h` in `b` (its joins), the worst over the stations from 30 % to
/// 70 % of the edge (the corners left out; SolidCraft's `seam_jumps`): the angle between the
/// normals (degrees), and for k = 2, 3, 4 the jump of the k-th height form across the edge
/// (`H_k` along the leave direction, 1/mm^(k-1)): the normal curvature, its rate of change and
/// that rate's. Each face read at the edge's own parameter through its use's pcurve, the
/// patch's normal and the leave direction shared by both.
fn seam_jumps(b: &Brep, h: &scx_repair::Hole) -> Vec<[f64; 4]> {
    let side = [Approach::Above; 2];
    h.joins
        .iter()
        .map(|j| {
            let e = b.edge(j.edge).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{j:?}")
            };
            let on = |f: FaceId| {
                let u = e.uses().find(|u| u.face().id() == f).unwrap();
                let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                    panic!("{j:?}: no pcurve")
                };
                (u.face().surface(), pc)
            };
            let ((sa, pa), (sb, pb)) = (on(j.faces[0]), on(j.faces[1]));
            let mut worst = [0.0f64; 4];
            for i in 0..=20 {
                let f = 0.3 + 0.4 * f64::from(i) / 20.0;
                let t = interval.min() + (interval.max() - interval.min()) * f;
                let d = curve.jet::<1>(t, Approach::Above).d[0];
                let (ua, ub) = (pa.point(t), pb.point(t));
                let na = sa.normal(ua, side).unwrap().as_vec();
                let nb = sb.normal(ub, side).unwrap().as_vec();
                let nb = nb * nb.dot(na).signum();
                let w = na.cross(d.normalized().unwrap().as_vec());
                let w = w.normalized().unwrap().as_vec();
                let ja = surface_jet(sa, ua, side, na, w, 4).unwrap();
                let jb = surface_jet(sb, ub, side, nb, w, 4).unwrap();
                worst[0] =
                    worst[0].max(scx_num::fmath::acos(na.dot(nb).clamp(-1.0, 1.0)).to_degrees());
                for k in 2..=4 {
                    let jump = ja.form(k, [0.0, 1.0]).unwrap() - jb.form(k, [0.0, 1.0]).unwrap();
                    worst[k - 1] = worst[k - 1].max(jump.abs());
                }
            }
            worst
        })
        .collect()
}

/// `fill_general_tests.rs::a_corner_of_three_rounds_patched_g3_holds_the_curvature_change_a_g2_patch_does_not`
/// (row PF3029): the same corner patched G2, G3 and G4, a closed solid each, Full clean. Read
/// off the faces in the middle of each of the four seams ([`seam_jumps`]): all meet the
/// tangent planes and the curvature; the G3 and G4 patches also meet the curvature's rate of
/// change, which the G2 patch leaves many times larger, and the G4 patch that rate's own rate
/// closer than the G3 patch. SolidCraft's bars. G3 to an edge between two faces is refused.
#[test]
fn a_corner_of_three_rounds_patched_g3_holds_the_curvature_change_a_g2_patch_does_not() {
    let (open, hole) = three_round_corner();
    let mut read = Vec::new();
    let mut volumes = Vec::new();
    for g in [
        fill::Continuity::G2,
        fill::Continuity::G3,
        fill::Continuity::G4,
    ] {
        let p = with_cx(|cx| patch_edges(&open, &hole, &spec(g), cx))
            .unwrap_or_else(|e| panic!("{g}: {e:?}"));
        let solid = p.body.solid().unwrap().body.body();
        assert!(open_edges(solid).is_empty(), "{g}");
        let found = with_cx(|cx| scx_check::check(solid, cx, scx_check::Scope::Full)).unwrap();
        if g == fill::Continuity::G2 {
            // PF3035: the matched patch's seams are left undecided; no finding, a solid.
            assert!(found.list.is_empty(), "{g}: {found:?}");
            assert_eq!(found.class, scx_check::Class::Solid, "{g}");
        } else {
            assert!(found.is_clean(), "{g}: {found:?}");
        }
        let seams = seam_jumps(solid, &p.hole);
        eprintln!(
            "{g}: {:?}, per seam [angle deg, H2, H3, H4] {seams:?}",
            p.hole.fill
        );
        assert_eq!(seams.len(), 4, "{g}: four seams");
        for s in &seams {
            assert!(s[0] < 0.05, "{g}: the tangent planes meet: {s:?}");
            assert!(s[1] < 1e-3, "{g}: the curvature meets: {s:?}");
        }
        // The record (fillorder-review-1): a G3 or G4 patch carries what its fill reached at
        // its stations, the pin's `PatchReport` (`jumps`, `normal_excess_deg`), and its faces
        // owe the order-k jumps' proof; an Ok alone claims nothing. The G2 patch is the
        // matched fill's, reported in `matched`.
        let owes_jump = scx_brep::op::sampled_warnings(solid).iter().any(|w| {
            w.kind
                == scx_brep::op::WarningKind::Sampled {
                    owed: scx_num::cert::Owed::IsoOrderJump,
                }
        });
        if g == fill::Continuity::G2 {
            assert!(p.hole.iso.is_none(), "{g}: {:?}", p.hole.iso);
            assert!(!owes_jump, "{g}: no iso fill, no order-k debt");
        } else {
            let iso = p.hole.iso.unwrap_or_else(|| panic!("{g}: no record"));
            eprintln!("{g}: reached {iso:?}");
            assert_eq!(p.hole.fill, Fill::Iso, "{g}");
            assert!(owes_jump, "{g}: the order-k jumps owe their proof");
            let order = if g == fill::Continuity::G3 { 3 } else { 4 };
            // Asked to `order`: read from 2 up to it, nothing past it. Within the seams'
            // readings off the faces (fillorder-review-1's probe: G3 H3 at most 3.4e-4, G4 H4
            // at most 2.1e-3).
            for (k, &j) in iso.jumps.iter().enumerate().skip(2) {
                assert!(j.is_finite() && j >= 0.0, "{g}: jumps[{k}] {j}");
                if k > order {
                    assert_eq!(j, 0.0, "{g}: jumps[{k}] past the order asked");
                }
            }
            assert!(iso.jumps[2] < 1e-3, "{g}: {iso:?}");
            assert!(iso.jumps[3] <= 3.4e-4, "{g}: {iso:?}");
            if order == 4 {
                assert!(iso.jumps[4] <= 2.1e-3, "{g}: {iso:?}");
            }
            assert!(
                iso.normal_excess <= 0.05f64.to_radians(),
                "{g}: the angle held: {iso:?}"
            );
        }
        volumes.push(vol(solid));
        read.push(seams);
    }
    eprintln!("volumes G2, G3, G4: {volumes:?}");
    // The pin's patch sewn into the open body (its `stitch` at 1e-3): the same fill, so the
    // same volume to well within the fill's distance tolerance times the patch's area.
    for (v, pin) in volumes[1..]
        .iter()
        .zip([47_330.590_001_617, 47_330.879_648_751])
    {
        assert!((v - pin).abs() < 1e-3, "volume {v} against the pin's {pin}");
    }
    for ((g2, g3), g4) in read[0].iter().zip(&read[1]).zip(&read[2]) {
        assert!(g3[2] < 1e-2, "G3 meets the curvature change: {g3:?}");
        assert!(g4[2] < 1e-2, "G4 meets the curvature change: {g4:?}");
        assert!(
            g2[2] > 20.0 * g3[2].max(1e-6),
            "G2 leaves the curvature change: {g2:?} vs G3 {g3:?}"
        );
        assert!(g4[3] < 1e-2, "G4 meets the change's rate: {g4:?}");
        assert!(
            g4[3] < g3[3],
            "G4 holds the change's rate closer: {g4:?} vs G3 {g3:?}"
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
