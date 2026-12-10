// Written for solidcorex. Apache-2.0.
//! Delete Face on chamfers and rounds the pin's fillet removal learnt to take at pin
//! 303f928276 (#17292 and its follow-ups): scx takes them by [`delete_faces`], the gap closed by
//! the supports with no chamfer sides decided first, and [`scx_local::blend::remove`] for
//! rounds. Each result is held to a closed-form volume and the check's solid class.
//!
//! The pin's tests ported here (solidcore-ops `tests/blend.rs`, SolidCraft's kernel
//! `delete_face.rs`):
//!
//! - `delete_fillet_chain_takes_a_box_edge_chamfer_off`;
//! - `delete_fillet_chain_takes_a_hole_chamfer_off`, `deleting_a_hole_chamfer_gives_the_plain_hole`;
//! - `deleting_a_wide_hole_chamfer_gives_the_plain_hole`;
//! - `deleting_a_post_chamfer_gives_the_plain_post_and_its_wall_is_refused` (the chamfer half);
//! - `deleting_a_ridge_chamfer_that_is_a_cylinder_gives_the_sharp_ridge`;
//! - `delete_fillet_chain_takes_a_round_off_where_its_end_is_tangent_to_the_cylinder`;
//! - `delete_fillet_chain_takes_separate_rounds_off_together`;
//! - `a_plane_bevel_on_a_ridge_is_a_ring_chamfer` and the ring removal half of
//!   `a_cylinder_bevel_on_a_dovetail_edge_is_taken_off_only_by_the_ring_removal_itself`
//!   (`fillet_removal/ring.rs`);
//! - the #26102 bracket's defeaturing (`trim_neighbours`), and
//!   `trim_neighbours_batch_defeature_translates_pending_feature_ids` (solidcore-ops
//!   `offset/tests.rs`).
//!
//! Faces the pin's Delete Face refuses by its chamfer heuristics are closed by their
//! neighbours here, each to its closed form
//! ([`faces_the_pin_refuses_beside_a_chamfer_are_closed_by_their_neighbours`]).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::blend::{FilletChain, Recognised, identify, remove};
use scx_local::delete_faces;
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{got} != {want} ({:e})",
        (got - want).abs() / want.abs()
    );
}

fn frame_at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(
        &frame_at(lo[0], lo[1], lo[2]),
        size.map(mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn cylinder(at: [f64; 3], radius: f64, height: f64) -> Brep {
    made::cylinder(
        &frame_at(at[0], at[1], at[2]),
        mm(radius),
        mm(height),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// The half-section `(rho, z)` turned a whole turn about z.
fn turned(section: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let pts: Vec<Point2> = section.iter().map(|p| Point2::new(p[0], p[1])).collect();
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge whose middle is nearest `q`.
fn nearest_edge(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    b.edges()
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

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let out = with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body;
    assert_eq!(class(&out), Class::Solid);
    out
}

/// The circle edge of radius `r` about the vertical line through `centre`, at height `z`.
fn rim(b: &Brep, centre: [f64; 2], r: f64, z: f64) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (fmath::hypot(q.x - centre[0], q.y - centre[1]) - r).abs() < 1e-9
                    && (q.z - z).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "rim r {r} at z {z}: {found:?}");
    found[0]
}

fn chamfered(b: &Brep, e: EdgeId, d: f64) -> Brep {
    blended(
        b,
        vec![e],
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    )
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// `faces` deleted: a solid, its volume `want`, `count` faces.
fn deleted(b: &Brep, faces: &[FaceId], want: f64, count: usize) -> Brep {
    let done =
        with_cx(|cx| delete_faces(b, faces, cx)).unwrap_or_else(|e| panic!("{faces:?}: {e:?}"));
    assert_eq!(class(&done.body), Class::Solid);
    close(vol(&done.body), want);
    assert_eq!(done.body.faces().count(), count);
    done.body
}

/// The pin's `delete_fillet_chain_takes_a_box_edge_chamfer_off`: a chamfer on a 20 mm cube's
/// edge has no tangent edge; taking it off gives the sharp cube back.
#[test]
fn a_box_edge_chamfer_deleted_gives_the_sharp_cube() {
    let sharp = block([0.0; 3], [20.0; 3]);
    let cube = chamfered(&sharp, nearest_edge(&sharp, [10.0, 20.0, 20.0]), 2.0);
    let slanted = faces_where(&cube, |s| match s {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            [n.x, n.y, n.z].iter().filter(|c| c.abs() > 1e-9).count() > 1
        }
        _ => false,
    });
    assert_eq!(slanted.len(), 1, "{slanted:?}");
    let back = deleted(&cube, &slanted, 8000.0, 6);
    assert_eq!(back.edges().count(), 12);
}

/// The pin's `delete_fillet_chain_takes_a_hole_chamfer_off`: a hole's chamfer is a ring
/// chamfer between the plate's top and the hole's wall; taking it off gives the plain hole.
#[test]
fn a_hole_chamfer_deleted_gives_the_plain_hole() {
    for (radius, d) in [(3.0, 1.0), (10.0, 1.0)] {
        let holed = op(
            &block([0.0; 3], [40.0, 30.0, 5.0]),
            &cylinder([20.0, 15.0, -1.0], radius, 7.0),
            BooleanOp::Subtract,
        );
        let cham = chamfered(&holed, rim(&holed, [20.0, 15.0], radius, 5.0), d);
        let cone = faces_where(&cham, |s| matches!(s, Surface::Cone(_)));
        assert_eq!(cone.len(), 1, "{cone:?}");
        deleted(
            &cham,
            &cone,
            6000.0 - 5.0 * PI * radius * radius,
            holed.faces().count(),
        );
    }
}

/// The pin's `deleting_a_post_chamfer_gives_the_plain_post_and_its_wall_is_refused`, the
/// chamfer half: a post (r 10, 30 high) with a 2 mm top chamfer; the chamfer deleted gives the
/// plain post, three faces.
#[test]
fn a_post_chamfer_deleted_gives_the_plain_post() {
    let plain = cylinder([0.0; 3], 10.0, 30.0);
    let post = chamfered(&plain, rim(&plain, [0.0, 0.0], 10.0, 30.0), 2.0);
    let cone = faces_where(&post, |s| matches!(s, Surface::Cone(_)));
    assert_eq!(cone.len(), 1, "{cone:?}");
    deleted(&post, &cone, 3000.0 * PI, 3);
}

/// The pin's `deleting_a_ridge_chamfer_that_is_a_cylinder_gives_the_sharp_ridge`: a ridge
/// between the cones `r = 10 - |z|`, chamfered to a cylinder (r 9.5); the bevel deleted gives
/// the sharp ridge, `1750 pi / 3`.
#[test]
fn a_ridge_bevel_that_is_a_cylinder_deleted_gives_the_sharp_ridge() {
    let ridge = turned(&[
        [0.0, -5.0],
        [5.0, -5.0],
        [9.5, -0.5],
        [9.5, 0.5],
        [5.0, 5.0],
        [0.0, 5.0],
    ]);
    let bevel = faces_where(&ridge, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(bevel.len(), 1, "{bevel:?}");
    deleted(&ridge, &bevel, 1750.0 * PI / 3.0, ridge.faces().count() - 1);
}

/// The pin's `a_plane_bevel_on_a_ridge_is_a_ring_chamfer` (`fillet_removal/ring.rs`): a ridge
/// between the cones `r = 10 - z` and `r = z + 2` over `z = 0`, flat at `z = 3.5`; the flat
/// deleted gives the sharp ridge, apex `(6, 4)`: the triangle `(2, 0), (10, 0), (6, 4)` turned,
/// `2 pi 6 16`.
#[test]
fn a_plane_bevel_on_a_ridge_deleted_gives_the_sharp_ridge() {
    let ridge = turned(&[[2.0, 0.0], [10.0, 0.0], [6.5, 3.5], [5.5, 3.5]]);
    let flat = faces_where(&ridge, |s| match s {
        Surface::Plane(p) => (p.frame().origin().z - 3.5).abs() < 1e-9,
        _ => false,
    });
    assert_eq!(flat.len(), 1, "{flat:?}");
    deleted(&ridge, &flat, 192.0 * PI, ridge.faces().count() - 1);
}

/// The pin's `a_cylinder_bevel_on_a_dovetail_edge_is_taken_off_only_by_the_ring_removal_itself`
/// (`fillet_removal/ring.rs`): a dovetail post, the cone `r = 4 + z / 2` up to `z = 4`, its top
/// edge cut back to a cylinder of radius 5.5; the bevel deleted gives the sharp frustum, apex
/// `(6, 4)`, `pi 4 (16 + 24 + 36) / 3`. The pin's Delete Face leaves this bevel to the
/// four-sided removal's refusal (a cylinder beside a cone is taken for the wall); its ring
/// removal asked for directly takes it off, as here.
#[test]
fn a_cylinder_bevel_on_a_dovetail_edge_deleted_gives_the_sharp_frustum() {
    let dovetail = turned(&[[0.0, 0.0], [4.0, 0.0], [5.5, 3.0], [5.5, 4.0], [0.0, 4.0]]);
    let bevel = faces_where(&dovetail, |s| matches!(s, Surface::Cylinder(_)));
    assert_eq!(bevel.len(), 1, "{bevel:?}");
    deleted(
        &dovetail,
        &bevel,
        304.0 * PI / 3.0,
        dovetail.faces().count() - 1,
    );
}

/// The volume of the pin's `TangentBox` (solidcore-ops `tests/blend.rs`,
/// `tangent_box_round_volume_of`): a cylinder of radius `big` and height `height` on the
/// origin, joined to a box `length` along -x from the axis... (see the pin) with a round of
/// radius `r` on the edge between the box's top and the cylinder; `r = 0` is the sharp body.
/// The round's spandrel is summed by Gauss-Legendre's 5-point rule on 400 panels.
fn tangent_box_round(big: f64, r: f64, height: f64, top: f64, length: f64) -> f64 {
    let lo = big;
    let cylinder = PI * big * big * height;
    let block = length * 2.0 * big * top;
    let shared = PI * big * big / 2.0 * top;
    let spandrel = |phi: f64| {
        let rho = big + r - r * fmath::sin(phi);
        let angles = fmath::asin(big / rho) + fmath::asin((lo / rho).min(1.0));
        angles * rho * r * (1.0 - fmath::cos(phi)) * r * fmath::cos(phi)
    };
    let nodes = [
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let panels = 400_u32;
    let h = PI / 2.0 / f64::from(panels);
    let round: f64 = (0..panels)
        .map(|i| {
            let mid = (f64::from(i) + 0.5) * h;
            nodes
                .iter()
                .map(|&(x, w)| w * spandrel(mid + 0.5 * h * x))
                .sum::<f64>()
        })
        .sum::<f64>()
        * 0.5
        * h;
    cylinder + block - shared + round
}

/// The round chain through `f` by [`identify`] (SolidCraft's Delete Face on rounds: the pin's
/// `delete_fillet_chain`).
fn found(b: &Brep, f: FaceId) -> FilletChain {
    match with_cx(|cx| identify(b, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("face {f:?} not a round: {why:?}"),
    }
}

/// `chains` taken off by [`remove`].
fn removed(b: &Brep, chains: &[FilletChain]) -> Brep {
    with_cx(|cx| remove(b, chains, cx)).unwrap().body
}

/// The same bytes.
fn same(a: &Brep, b: &Brep) {
    assert_eq!(
        scx_record::encode(a).unwrap(),
        scx_record::encode(b).unwrap()
    );
}

/// The rounds of a body made of planes, cylinders and its rounds.
fn rounds(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |s| {
        !matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
    })
}

/// The pin's `delete_fillet_chain_takes_a_round_off_where_its_end_is_tangent_to_the_cylinder`
/// (SolidCraft's Delete Face): a cylinder R 12.5 about z from -5 to 25 joined to a box from
/// x = -50 to the axis, 25 wide and 18 high, its sides in the cylinder's tangent planes, the
/// half circles where its top and bottom meet the cylinder rounded 3. Each round ends where a
/// side touches the cylinder, so the new corner is where two of its three surfaces are
/// tangent. Each round deleted alone gives a solid: the sharp body plus the other round's
/// spandrel.
#[test]
fn a_round_whose_end_touches_its_cylinder_deleted_gives_the_sharp_corner() {
    let (big, r, top) = (12.5, 3.0, 18.0);
    let b = op(
        &cylinder([0.0, 0.0, -5.0], big, 30.0),
        &block([-50.0, -big, 0.0], [50.0, 2.0 * big, top]),
        BooleanOp::Union,
    );
    let edges = vec![
        nearest_edge(&b, [-big, 0.0, top]),
        nearest_edge(&b, [-big, 0.0, 0.0]),
    ];
    assert_ne!(edges[0], edges[1]);
    let rounded = blended(&b, edges, Size::Radius(mm(r)), Section::Circle);
    let sharp = tangent_box_round(big, 0.0, 30.0, top, 50.0);
    let one = tangent_box_round(big, r, 30.0, top, 50.0) - sharp;
    close(vol(&rounded), sharp + 2.0 * one);
    let picks = rounds(&rounded);
    assert_eq!(picks.len(), 2, "{picks:?}");
    for pick in picks {
        let back = deleted(&rounded, &[pick], sharp + one, rounded.faces().count() - 1);
        let chain = found(&rounded, pick);
        assert_eq!(chain.faces(), [pick]);
        same(&removed(&rounded, &[chain]), &back);
    }
}

/// The pin's `delete_fillet_chain_takes_separate_rounds_off_together` (SolidCraft's Delete
/// Face): as above with the box 24 wide, its sides cutting the cylinder; the two rounds share
/// no edge and are deleted in one pick. The sharp body's volume: the cylinder and the box less
/// what they share, `a sqrt(R² - a²) + R² asin(a / R)` for the half width `a` = 12 over the
/// box's height.
#[test]
fn separate_rounds_picked_together_are_deleted_together() {
    let (big, half, r, top) = (12.5_f64, 12.0_f64, 3.0, 18.0);
    let b = op(
        &cylinder([0.0, 0.0, -5.0], big, 30.0),
        &block([-50.0, -half, 0.0], [50.0, 2.0 * half, top]),
        BooleanOp::Union,
    );
    let edges = vec![
        nearest_edge(&b, [-big, 0.0, top]),
        nearest_edge(&b, [-big, 0.0, 0.0]),
    ];
    assert_ne!(edges[0], edges[1]);
    let rounded = blended(&b, edges, Size::Radius(mm(r)), Section::Circle);
    let shared = half * (big * big - half * half).sqrt() + big * big * fmath::asin(half / big);
    let sharp = PI * big * big * 30.0 + 50.0 * 2.0 * half * top - shared * top;
    let picks = rounds(&rounded);
    assert_eq!(picks.len(), 2, "{picks:?}");
    let back = deleted(&rounded, &picks, sharp, b.faces().count());
    let chains: Vec<FilletChain> = picks.iter().map(|&f| found(&rounded, f)).collect();
    assert_ne!(chains[0].faces(), chains[1].faces());
    same(&removed(&rounded, &chains), &back);
}

/// The pin's #26102 bracket (solidcore-ops `offset/tests.rs`): a base 120 x 80 x 10, an end
/// wall 10 thick and 80 high on it at x = -60, and a triangular gusset 8 thick between them,
/// its slope at 45 degrees from (20, 10) up to (-50, 80) in (x, z). Sharp, it is
/// `96000 + 64000 + 2450 * 8`.
fn bracket() -> Brep {
    let base = block([-60.0, -40.0, 0.0], [120.0, 80.0, 10.0]);
    let wall = block([-60.0, -40.0, 10.0], [10.0, 80.0, 80.0]);
    let doc = Document::default();
    let tri = [[-50.0, 10.0], [20.0, 10.0], [-50.0, 80.0]];
    let segs = (0..3)
        .map(|i| {
            let (a, b) = (tri[i], tri[(i + 1) % 3]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the section's plane: x along x, y up z, extruded along -y from y = 4 to y = -4
    let xz = Frame::new(
        Point3::new(0.0, 4.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let gusset = made::extrude(&region, &xz, made::Span::new(mm(0.0), mm(8.0)), &doc)
        .unwrap()
        .body;
    op(
        &op(&base, &wall, BooleanOp::Union),
        &gusset,
        BooleanOp::Union,
    )
}

/// The bracket's root rounds: its only curved faces, cylinders of radius 4.
fn root_rounds(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |s| !matches!(s, Surface::Plane(_)))
}

const BRACKET: f64 = 96_000.0 + 64_000.0 + 2450.0 * 8.0;

/// The pin's `trim_neighbours` route (#26102): the R 4 root round where the gusset meets the
/// base, and with the round where it meets the wall, deleted give the sharp bracket back. The
/// gusset's slope is flared by the base's round and shrinks as it is taken off (the pin's
/// `has_shrinking_neighbour`).
#[test]
fn gusset_root_rounds_deleted_give_the_sharp_bracket() {
    let sharp = bracket();
    close(vol(&sharp), BRACKET);
    let base_root = nearest_edge(&sharp, [-15.0, 4.0, 10.0]);
    let wall_root = nearest_edge(&sharp, [-50.0, 4.0, 45.0]);
    for edges in [vec![base_root], vec![base_root, wall_root]] {
        let rounded = blended(
            &sharp,
            edges.clone(),
            Size::Radius(mm(4.0)),
            Section::Circle,
        );
        let picks = root_rounds(&rounded);
        assert_eq!(picks.len(), edges.len(), "{picks:?}");
        deleted(&rounded, &picks, BRACKET, sharp.faces().count());
    }
}

/// The pin's `trim_neighbours` route at #26102's draft (row `PF2680`): the base's R 4 root
/// round alone deleted beside the wall's, which it is mitred with, gives the bracket with the
/// wall's root round only. The round's end at the wall's foot is a kept junction (the base's
/// top, the wall and the wall round meet there): the wall round runs down onto the base's top
/// from it, and the gusset's side meets the top in the side edge.
#[test]
fn a_gusset_base_root_round_deleted_beside_the_wall_root_round_leaves_that_round() {
    let sharp = bracket();
    let base_root = nearest_edge(&sharp, [-15.0, 4.0, 10.0]);
    let wall_root = nearest_edge(&sharp, [-50.0, 4.0, 45.0]);
    let both = blended(
        &sharp,
        vec![base_root, wall_root],
        Size::Radius(mm(4.0)),
        Section::Circle,
    );
    let walled = blended(
        &sharp,
        vec![wall_root],
        Size::Radius(mm(4.0)),
        Section::Circle,
    );
    // the base's round: the curved face that reaches no higher than its radius over the top
    let base_round: Vec<FaceId> = root_rounds(&both)
        .into_iter()
        .filter(|&f| {
            both.face(f).unwrap().uses().all(|u| {
                match both.edge(u.record().edge).unwrap().shape() {
                    EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).z < 14.5,
                    EdgeShape::Collapsed => true,
                }
            })
        })
        .collect();
    assert_eq!(base_round.len(), 1, "{base_round:?}");
    let back = deleted(&both, &base_round, vol(&walled), walled.faces().count());
    assert_eq!(back.edges().count(), walled.edges().count());
}

/// The pin's `trim_neighbours_batch_defeature_translates_pending_feature_ids`: the bracket
/// with a blind pocket 10 x 10 x 4 cut up from its underside and the base's root round, both
/// taken off in one call, gives the sharp bracket.
#[test]
fn a_gusset_root_round_and_a_pocket_deleted_together_give_the_sharp_bracket() {
    let sharp = bracket();
    let pocketed = op(
        &sharp,
        &block([40.0, 20.0, -1.0], [10.0, 10.0, 5.0]),
        BooleanOp::Subtract,
    );
    close(vol(&pocketed), BRACKET - 400.0);
    let base_root = nearest_edge(&pocketed, [-15.0, 4.0, 10.0]);
    let rounded = blended(
        &pocketed,
        vec![base_root],
        Size::Radius(mm(4.0)),
        Section::Circle,
    );
    let mut picks = root_rounds(&rounded);
    assert_eq!(picks.len(), 1, "{picks:?}");
    let pocket: Vec<FaceId> = rounded
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| {
                    let e = rounded.edge(u.record().edge).unwrap();
                    match e.shape() {
                        EdgeShape::Curve { curve, interval } => {
                            let q = curve.point(interval.mid());
                            (39.5..=50.5).contains(&q.x)
                                && (19.5..=30.5).contains(&q.y)
                                && (-0.1..=4.5).contains(&q.z)
                        }
                        EdgeShape::Collapsed => true,
                    }
                })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(pocket.len(), 5, "{pocket:?}");
    picks.extend(pocket);
    deleted(&rounded, &picks, BRACKET, sharp.faces().count());
}

/// The cone faces of `b` leaning less (`drafted`) or more than 5 degrees from their axis.
fn cones(b: &Brep, drafted: bool) -> Vec<FaceId> {
    faces_where(b, |s| match s {
        Surface::Cone(c) => (c.half_angle().abs() < 5f64.to_radians()) == drafted,
        _ => false,
    })
}

/// The frustum of radii `r0` and `r1`, `h` apart.
fn frustum(r0: f64, r1: f64, h: f64) -> f64 {
    PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)
}

/// Faces the pin's Delete Face refuses by its chamfer heuristics (wider than the chamfer
/// beside them, or a kind read as the wall: SolidCraft's kernel `delete_face.rs` tests
/// `delete_fillet_chain_refuses_the_faces_under_a_box_edge_chamfer`,
/// `deleting_a_drafted_post_wall_under_its_chamfer_is_still_refused`,
/// `deleting_a_short_drafted_boss_wall_under_its_chamfer_is_still_refused`,
/// `deleting_a_hole_chamfer_wider_than_the_wall_left_is_refused`,
/// `deleting_the_wall_left_under_a_wider_hole_chamfer_is_refused`,
/// `deleting_a_drafted_chamfer_over_a_drafted_wall_is_refused`,
/// `deleting_a_cone_wall_or_the_cylinder_bevel_on_it_is_refused` and the wall half of
/// `deleting_a_post_chamfer_gives_the_plain_post_and_its_wall_is_refused`). scx decides no
/// chamfer: each face deleted is closed by its neighbours where they meet, the truth for Delete
/// Face, and each volume here is that closed form (by design; truth over pin).
#[test]
fn faces_the_pin_refuses_beside_a_chamfer_are_closed_by_their_neighbours() {
    // the top and the back of a 20 cube under a 2 chamfer: the chamfer's plane y + z = 38
    // closes on the face across, the prism of section (0, 0), (20, 0), (20, 18), (0, 38)
    let sharp = block([0.0; 3], [20.0; 3]);
    let cube = chamfered(&sharp, nearest_edge(&sharp, [10.0, 20.0, 20.0]), 2.0);
    let under = faces_where(&cube, |s| match s {
        Surface::Plane(p) => {
            let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
            (n.y.abs() > 1.0 - 1e-9 && (o.y - 20.0).abs() < 1e-9)
                || (n.z.abs() > 1.0 - 1e-9 && (o.z - 20.0).abs() < 1e-9)
        }
        _ => false,
    });
    assert_eq!(under.len(), 2, "{under:?}");
    for f in under {
        deleted(&cube, &[f], 11_200.0, 6);
    }

    // a post r 10, 30 high, chamfered 2: its wall deleted, the chamfer's cone r = 38 - z
    // closes on the bottom
    let plain = cylinder([0.0; 3], 10.0, 30.0);
    let post = chamfered(&plain, rim(&plain, [0.0, 0.0], 10.0, 30.0), 2.0);
    let wall = faces_where(&post, |s| matches!(s, Surface::Cylinder(_)));
    deleted(&post, &wall, frustum(38.0, 8.0, 30.0), 3);

    // a drafted post: its wall (to the chamfer's cone r = 13.8 - z) or its chamfer (to the
    // wall's cone r = 5 - z / 45 up to the top)
    let dpost = turned(&[[0.0, 0.0], [5.0, 0.0], [4.8, 9.0], [3.8, 10.0], [0.0, 10.0]]);
    deleted(&dpost, &cones(&dpost, true), frustum(13.8, 3.8, 10.0), 3);
    deleted(
        &dpost,
        &cones(&dpost, false),
        frustum(5.0, 5.0 - 10.0 / 45.0, 10.0),
        3,
    );

    // the dovetail's cone wall under its cylinder bevel: the cylinder r 5.5 down to the bottom
    let dove = turned(&[[0.0, 0.0], [4.0, 0.0], [5.5, 3.0], [5.5, 4.0], [0.0, 4.0]]);
    deleted(&dove, &cones(&dove, false), PI * 5.5 * 5.5 * 4.0, 3);

    // a boss's short drafted wall: the chamfer's cone r = 10.48 - z down to the plate's top
    let bossed = turned(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 5.0],
        [5.0, 5.0],
        [4.98, 5.5],
        [2.0, 8.48],
        [0.0, 8.48],
    ]);
    let want = PI * 400.0 * 5.0 + frustum(5.48, 2.0, 3.48);
    deleted(&bossed, &cones(&bossed, true), want, 5);

    // a hole r 3 in a 5 plate chamfered 3: the chamfer (the plain hole back) or the wall under
    // it (the chamfer's cone r = z + 1 down to the bottom)
    let holed = op(
        &block([0.0; 3], [40.0, 30.0, 5.0]),
        &cylinder([20.0, 15.0, -1.0], 3.0, 7.0),
        BooleanOp::Subtract,
    );
    let wide = chamfered(&holed, rim(&holed, [20.0, 15.0], 3.0, 5.0), 3.0);
    let cone = faces_where(&wide, |s| matches!(s, Surface::Cone(_)));
    deleted(&wide, &cone, 6000.0 - 45.0 * PI, 7);
    let wall = faces_where(&wide, |s| matches!(s, Surface::Cylinder(_)));
    deleted(&wide, &wall, 6000.0 - frustum(1.0, 6.0, 5.0), 7);
}
