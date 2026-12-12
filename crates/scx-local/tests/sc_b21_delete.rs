// Written for solidcorex. Apache-2.0.
//! SolidCraft's Delete Face tests on boolean-built parts (row PF3018, batch B21), restated on
//! [`delete_faces`] with no app session: each result held to the closed form the test states
//! (volume, area, face count) and to the check, each refusal to its typed cause. The
//! SolidCraft test each one restates is named in its doc comment with its path; the kernel
//! file `crates/kernel-solidcore/src/delete_face.rs` is "kernel `delete_face.rs`" below.
//!
//! Where SolidCraft refuses by its own planar-neighbour rule and the neighbours do close
//! the gap, the result is held to the closed form of the healed part (truth over pin), as
//! `scx-blend/tests/delete_chamfer.rs` does for the chamfer heuristics.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::PI;

use common::{class, doc, mm, total_area, with_cx};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Done, PlainCx};
use scx_brep::{
    Brep, EdgeGeom, EdgeShape, EdgeUse, Entity, FaceId, LoopRecord, UseGeom, VertexRecord,
};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, Deleted, LocalError, LocalRefusal, delete_faces, replace_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use scx_surface::Surface;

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

/// `got` within `1e-9` of `want`, relatively.
fn close(what: &str, got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got} != {want}"
    );
}

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// The full check finds nothing and the body is one solid (SolidCraft's `sound`).
fn sound(what: &str, b: &Brep) {
    let r = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(r.is_clean() && r.class == Class::Solid, "{what}: {r:?}");
}

/// Deletes `faces`, then holds the result to the full check and to `want`'s volume.
fn healed(what: &str, b: &Brep, faces: &[FaceId], want: f64) -> Brep {
    let done = match delete(b, faces) {
        Ok(d) => d,
        Err(e) => panic!("{what}: {e:?}"),
    };
    close(what, vol(&done.body), want);
    sound(what, &done.body);
    done.body
}

/// The refusal of a delete that must not build.
fn refused(what: &str, b: &Brep, faces: &[FaceId]) -> LocalError {
    match delete(b, faces) {
        Ok(d) => panic!("{what}: built, volume {}", vol(&d.body)),
        Err(e) => e,
    }
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p3(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// SolidCraft's primitive cylinders' seam angle from their frame's x axis.
const SEAM_ANGLE: f64 = 0.6131;

/// SolidCraft's `box_solid(lo, hi)`.
fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// SolidCraft's `cylinder(base, axis, r, h)`, its seam where SolidCraft's primitive puts it.
fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x0 = if axis[0].abs() > 0.5 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let z = Vec3::new(axis[0], axis[1], axis[2]);
    let y0 = z.cross(x0);
    let x = x0 * fmath::cos(SEAM_ANGLE) + y0 * fmath::sin(SEAM_ANGLE);
    let f = Frame::new(p3(base), z, x).unwrap();
    scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
        })
        .collect()
}

/// The region `outer` in `f`'s plane extruded along its normal from `from` to `to`.
fn prism(f: &Frame, outer: Vec<Segment>, from: f64, to: f64) -> Brep {
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        f,
        scx_make::Span::new(mm(from), mm(to)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The closed `(rho, z)` profile turned a full turn about the z axis (SolidCraft's `turned`).
fn turned(pts: &[[f64; 2]]) -> Brep {
    let region = Region::new(polygon(pts), vec![], doc().resolution()).unwrap();
    let up = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn plus(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
}

/// The face SolidCraft's pick at `p` names: the face `p` lies on.
fn picked(b: &Brep, p: [f64; 3]) -> FaceId {
    match scx_bodyq::classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap() {
        scx_bodyq::PointClass::On(Entity::Face(f)) => f,
        other => panic!("{p:?} is not on one face: {other:?}"),
    }
}

/// Whether `p` is inside the solid, away from its boundary.
fn inside(b: &Brep, p: [f64; 3]) -> bool {
    matches!(
        scx_bodyq::classify_point(b, p3(p), &mut Budget::unlimited(), &Stop::new()).unwrap(),
        scx_bodyq::PointClass::In(r) if r != b.outside().id()
    )
}

/// The faces whose surface passes `keep`.
fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

/// The plane faces whose plane is `n . p = d` (unit `n`, either way round).
fn on_plane(b: &Brep, n: [f64; 3], d: f64) -> Vec<FaceId> {
    let n = Vec3::new(n[0], n[1], n[2]);
    faces_where(b, |s| match s {
        Surface::Plane(pl) => {
            let (o, m) = (pl.frame().origin(), pl.frame().z().as_vec());
            m.cross(n).length() < 1e-9 && ((o - Point3::ORIGIN).dot(n) - d).abs() < 1e-9
        }
        _ => false,
    })
}

/// The cones, drafted (half angle under 5 degrees) or not.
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

/// `delete_face_keeps_a_vertex_loop_when_healing_a_through_hole` (kernel `delete_face.rs`): a
/// 40 x 30 x 10 plate with a through hole of radius 4 and a vertex loop on its bottom at
/// (10, 10, 0). The hole's wall deleted gives the plate, 12000, six faces, and the vertex
/// loop is still on the bottom.
#[test]
fn a_vertex_loop_on_a_plate_survives_healing_its_through_hole() {
    let holed = minus(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 4.0, 12.0),
    );
    let point = [10.0, 10.0, 0.0];
    let bottom = picked(&holed, point);
    let uv = {
        let s = holed.face(bottom).unwrap().surface().clone();
        s.invert(
            p3(point),
            None,
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .foot()
        .at
    };
    let input = {
        let mut d = holed.edit();
        let v = d.add_vertex(VertexRecord::new(p3(point))).unwrap();
        let e = d
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap();
        let lone = EdgeUse::new(e, Sense::Forward, UseGeom::Point(uv));
        // the face taken out and put back with the vertex loop, so its fins are written
        let mut face = d.remove_face(bottom).unwrap();
        face.loops.push(LoopRecord::new(vec![lone]));
        d.add_face(face).unwrap();
        d.finish(&doc()).map_err(|u| u.cause).unwrap().0
    };
    let wall = picked(&input, [24.0, 15.0, 5.0]);
    let back = healed("vertex loop", &input, &[wall], 12_000.0);
    assert_eq!(back.faces().len(), 6);
    assert!(
        back.faces().flat_map(scx_brep::Face::uses).any(|u| {
            matches!(u.edge().geometry().shape, EdgeShape::Collapsed)
                && u.start().point() == p3(point)
        }),
        "the vertex loop is still on the plate"
    );
}

/// `a_wall_side_left_standing_is_named_in_the_refusal` (kernel `delete_face.rs`): a wall
/// 40 x 120 x 80 on a 400 x 200 x 40 plate, its top, both ends and one side deleted, leaves
/// the other side standing with nothing to close it: refused, the gap not closing. All five
/// deleted give the plate, 3,200,000. (SolidCraft's wording of the face's point is app text.)
#[test]
fn a_wall_with_one_side_left_standing_is_refused_and_with_both_gives_the_plate() {
    let body = plus(
        &block([0.0; 3], [400.0, 200.0, 40.0]),
        &block([180.0, 40.0, 40.0], [220.0, 160.0, 120.0]),
    );
    let picks: Vec<FaceId> = [
        [200.0, 100.0, 120.0],
        [220.0, 100.0, 80.0],
        [200.0, 40.0, 80.0],
        [200.0, 160.0, 80.0],
    ]
    .iter()
    .map(|&p| picked(&body, p))
    .collect();
    let e = refused("one side left", &body, &picks);
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose { .. }))
        ),
        "{e:?}"
    );
    let mut all = picks;
    all.push(picked(&body, [180.0, 100.0, 80.0]));
    healed("both sides", &body, &all, 3_200_000.0);
}

/// An obround boss (a 20 x 10 x 5 block with half-round ends of radius 5) on a 40 x 30 x 5
/// plate.
fn obround_boss() -> Brep {
    let mut part = plus(
        &block([0.0; 3], [40.0, 30.0, 5.0]),
        &block([10.0, 10.0, 5.0], [30.0, 20.0, 10.0]),
    );
    for x in [10.0, 30.0] {
        part = plus(&part, &cylinder([x, 15.0, 5.0], [0.0, 0.0, 1.0], 5.0, 5.0));
    }
    part
}

/// `a_flat_side_of_an_obround_boss_keeps_the_planar_refusal` (kernel `delete_face.rs`): one
/// flat side of the obround boss deleted. Its neighbours, the two end rounds (apart by 10 at
/// the side), never meet: the gap does not close, refused.
#[test]
fn a_flat_side_of_an_obround_boss_is_refused() {
    let part = obround_boss();
    let side = on_plane(&part, [0.0, 1.0, 0.0], 10.0);
    assert_eq!(side.len(), 1, "{side:?}");
    let e = refused("obround side", &part, &side);
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose { .. }))
        ),
        "{e:?}"
    );
}

/// A rod of radius 10, 40 long, with a cross hole of radius 2 along x at z = 20.
fn cross_holed_rod() -> Brep {
    minus(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 40.0),
        &cylinder([-11.0, 0.0, 20.0], [1.0, 0.0, 0.0], 2.0, 22.0),
    )
}

/// `deleting_a_cross_hole_wall_gives_the_whole_rod` (kernel `delete_face.rs`): the cross
/// hole's wall deleted gives the rod, `pi 10^2 40`, three faces.
#[test]
fn a_cross_hole_wall_deleted_gives_the_whole_rod() {
    let holed = cross_holed_rod();
    let wall = faces_where(&holed, |s| match s {
        Surface::Cylinder(c) => (c.radius().mm() - 2.0).abs() < 1e-9,
        _ => false,
    });
    assert!(!wall.is_empty());
    let back = healed("cross hole", &holed, &wall, 4000.0 * PI);
    assert_eq!(back.faces().len(), 3);
}

/// A shaft of radius 10, 40 high, less the box `x0 <= x <= x1` across it.
fn flatted_shaft(x0: f64, x1: f64) -> Brep {
    minus(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 40.0),
        &block([x0, -11.0, -1.0], [x1, 11.0, 41.0]),
    )
}

/// The shaft back: `pi 10^2 40`, its area the side `2 pi 10 40` and two caps `2 pi 10^2`,
/// three faces, sound.
fn round_shaft_back(what: &str, flatted: &Brep, flat_x: f64) {
    let flat = on_plane(flatted, [1.0, 0.0, 0.0], flat_x);
    assert_eq!(flat.len(), 1, "{what}: {flat:?}");
    let back = healed(what, flatted, &flat, 4000.0 * PI);
    close(what, total_area(&back), 1000.0 * PI);
    assert_eq!(back.faces().len(), 3, "{what}");
}

/// `deleting_a_flat_on_a_shaft_gives_the_round_shaft` (kernel `delete_face.rs`): a flat at
/// x = 8 deleted.
#[test]
fn a_flat_on_a_shaft_deleted_gives_the_round_shaft() {
    round_shaft_back("flat at 8", &flatted_shaft(8.0, 13.0), 8.0);
}

/// `deleting_a_flat_past_the_axis_gives_the_round_shaft` (kernel `delete_face.rs`): the flat
/// at x = -3, past the axis, deleted: the cylinder grows back round more than half a turn.
#[test]
#[ignore = "PF3099: the flat past the axis is refused, GapDoesNotClose NoMeet"]
fn a_flat_past_the_axis_deleted_gives_the_round_shaft() {
    round_shaft_back("flat at -3", &flatted_shaft(-3.0, 11.0), -3.0);
}

/// `deleting_a_flat_away_from_the_seam_gives_the_round_shaft` (kernel `delete_face.rs`): the
/// flat at x = -8, on the side away from SolidCraft's seam.
#[test]
fn a_flat_away_from_the_seam_deleted_gives_the_round_shaft() {
    round_shaft_back("flat at -8", &flatted_shaft(-11.0, -8.0), -8.0);
}

/// `deleting_a_flat_on_a_boss_gives_the_round_boss` (kernel `delete_face.rs`): a boss of
/// radius 5, 8 high, on a 40 x 30 x 5 plate, flatted at x = 23, its flat deleted: the
/// bossed plate, `6000 + pi 5^2 8`, its area the plate's 3100 and the boss's side `2 pi 5 8`,
/// eight faces.
#[test]
fn a_flat_on_a_boss_deleted_gives_the_round_boss() {
    let bossed = plus(
        &block([0.0; 3], [40.0, 30.0, 5.0]),
        &cylinder([20.0, 15.0, 5.0], [0.0, 0.0, 1.0], 5.0, 8.0),
    );
    let flatted = minus(&bossed, &block([23.0, 9.0, 5.0], [26.0, 21.0, 14.0]));
    let flat = on_plane(&flatted, [1.0, 0.0, 0.0], 23.0);
    assert_eq!(flat.len(), 1, "{flat:?}");
    let back = healed("boss flat", &flatted, &flat, 6000.0 + 200.0 * PI);
    close("boss flat area", total_area(&back), 3100.0 + 80.0 * PI);
    assert_eq!(back.faces().len(), 8);
}

/// `a_split_on_the_shaft_stays_through_deleting_its_flat` (kernel `delete_face.rs`): the
/// flatted shaft's side split at z = 20, then the flat deleted: the shaft, `pi 10^2 40`, its
/// side still in two pieces, four faces.
#[test]
#[ignore = "PF3200: a split shaft's flat is Unsupported, NeighbourCount 6"]
fn a_split_on_a_shaft_stays_through_deleting_its_flat() {
    let flatted = flatted_shaft(8.0, 13.0);
    let round = |b: &Brep| {
        faces_where(b, |s| match s {
            Surface::Cylinder(c) => (c.radius().mm() - 10.0).abs() < 1e-9,
            _ => false,
        })
    };
    let side = round(&flatted);
    assert_eq!(side.len(), 1, "{side:?}");
    let level = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 20.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let split = with_cx(|cx| split_faces(&flatted, &side, &[Tool::Surface(&level)], cx))
        .unwrap()
        .body;
    assert_eq!(round(&split).len(), 2);
    let flat = on_plane(&split, [1.0, 0.0, 0.0], 8.0);
    assert_eq!(flat.len(), 1, "{flat:?}");
    let back = healed("split shaft", &split, &flat, 4000.0 * PI);
    assert_eq!(back.faces().len(), 4);
    assert_eq!(round(&back).len(), 2);
}

/// `x (100 - x^2)^(1/2)`'s and the circle segment's antiderivative over the shaft's section:
/// the area of the disc of radius 10 beyond `x = d`, integrated, as SolidCraft's test writes
/// it.
fn beyond(d: f64) -> f64 {
    100.0 * (d * fmath::acos(d / 10.0) - (100.0 - d * d).sqrt())
        + fmath::powf(100.0 - d * d, 1.5) / 3.0
}

/// `a_cut_across_a_shaft_notch_heals_back_to_the_notched_shaft` (kernel `delete_face.rs`): a
/// shaft of radius 10, 40 high, notched above z = 30 beyond a wall from x = 5 at the floor to
/// x = 8 at the top (`x >= 0.3 z - 4`), then cut by `y + z / 2 >= 22` across the top, the wall,
/// the floor and the shaft below. The cut's face deleted gives the notched shaft,
/// `pi 10^2 40 - (F(8) - F(5)) / 0.3`, five faces, with (0, 9.7, 25) inside again.
#[test]
fn a_cut_across_a_shaft_notch_deleted_gives_the_notched_shaft() {
    let shaft = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 40.0);
    // the notch: the (x, z) section run along y over [-11, 11]
    let xz = frame([0.0, 11.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let notch = prism(
        &xz,
        polygon(&[[5.0, 30.0], [13.0, 30.0], [13.0, 41.0], [8.3, 41.0]]),
        0.0,
        22.0,
    );
    let notched = minus(&shaft, &notch);
    // the chunk: the (y, z) section run along x over [-11, 11]
    let yz = frame([-11.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let chunk = prism(
        &yz,
        polygon(&[[11.0, 22.0], [11.0, 41.0], [1.5, 41.0]]),
        0.0,
        22.0,
    );
    let cut = minus(&notched, &chunk);
    let across = faces_where(&cut, |s| match s {
        Surface::Plane(p) => p.frame().z().as_vec().y.abs() > 0.5,
        _ => false,
    });
    assert_eq!(across.len(), 1, "{across:?}");
    let want = 4000.0 * PI - (beyond(8.0) - beyond(5.0)) / 0.3;
    close("notched", vol(&notched), want);
    let back = healed("notch cut", &cut, &across, want);
    assert_eq!(back.faces().len(), 5);
    assert!(inside(&back, [0.0, 9.7, 25.0]));
}

/// The V groove `z >= 14 + |x|` (up to z = 21) across `body`'s top at z = 20, and the top's
/// piece at `x > 6`.
fn grooved_top(body: &Brep) -> (Brep, Vec<FaceId>) {
    let xz = frame([0.0, 21.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let cutter = prism(
        &xz,
        polygon(&[[0.0, 14.0], [7.0, 21.0], [-7.0, 21.0]]),
        0.0,
        42.0,
    );
    let grooved = minus(body, &cutter);
    let top = picked(&grooved, [8.0, 0.0, 20.0]);
    (grooved, vec![top])
}

/// `deleting_a_flat_top_beside_a_groove_raises_its_wall_to_a_round_side` (kernel
/// `delete_face.rs`): a post of radius 10, 20 high, V-grooved across its top; the top's piece
/// at `x > 6` deleted, the groove's wall `z = x + 14` rises to meet the side. The grooved
/// post is `2000 pi - 1200 asin 0.6 + 224 / 3`, the healed one
/// `1700 pi - 600 asin 0.6 + 704`; the wall and the side each run on as the same face, one
/// face fewer; (9, 0, 22) is under the risen wall, (-2, 0, 19) still in the groove.
#[test]
fn a_flat_top_beside_a_groove_deleted_raises_its_wall_to_the_round_side() {
    let post = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 20.0);
    let (grooved, top) = grooved_top(&post);
    let asin = fmath::asin(0.6);
    close(
        "grooved",
        vol(&grooved),
        2000.0 * PI - 1200.0 * asin + 224.0 / 3.0,
    );
    let back = healed(
        "groove beside a round side",
        &grooved,
        &top,
        1700.0 * PI - 600.0 * asin + 704.0,
    );
    assert_eq!(back.faces().len(), grooved.faces().len() - 1);
    assert!(inside(&back, [9.0, 0.0, 22.0]));
    assert!(!inside(&back, [-2.0, 0.0, 19.0]));
}

/// `deleting_a_flat_top_beside_a_groove_raises_its_wall_to_a_spline_side` (kernel
/// `delete_face.rs`): a block 20 high over the square `[-10, 10]^2` whose `+x` side bows out
/// as the cubic (10, -10), (16, -10/3), (16, 10/3), (10, 10), V-grooved across its top. The
/// grooved block is 8480, the top's piece at `x > 6` deleted 8988 (the wall rises to
/// z = 26 at x = 12, under it (12, 0, 22) is inside; (-2, 0, 19) is still in the groove).
/// SolidCraft's face count (its spline extension a face of its own) is the pin's
/// tolerance limit, not asserted.
#[test]
fn a_flat_top_beside_a_groove_deleted_raises_its_wall_to_the_spline_side() {
    let outer = vec![
        Segment::line(p2(-10.0, -10.0), p2(10.0, -10.0)),
        Segment::cubic(
            p2(10.0, -10.0),
            p2(16.0, -10.0 / 3.0),
            p2(16.0, 10.0 / 3.0),
            p2(10.0, 10.0),
        ),
        Segment::line(p2(10.0, 10.0), p2(-10.0, 10.0)),
        Segment::line(p2(-10.0, 10.0), p2(-10.0, -10.0)),
    ];
    let xy = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let block = prism(&xy, outer, 0.0, 20.0);
    let (grooved, top) = grooved_top(&block);
    close("grooved", vol(&grooved), 8480.0);
    healed("groove beside a spline side", &grooved, &top, 8988.0);
    let back = delete(&grooved, &top).unwrap().body;
    assert!(inside(&back, [12.0, 0.0, 22.0]));
    assert!(!inside(&back, [-2.0, 0.0, 19.0]));
}

/// `deleting_a_drafted_wide_hole_wall_under_its_chamfer_is_still_refused` (kernel
/// `delete_face.rs`): a 40 x 30 x 5 plate holed by the turned profile (0, -1), (9.9, -1),
/// (10, 4), (12, 6), (0, 6): a drafted wall under a chamfer cone `r = z + 6`. SolidCraft
/// refuses the wall by its chamfer rule; its neighbours close the gap, the chamfer's cone
/// carried down to the bottom: the plate less the frustum of radii 6 and 11, 5 high.
#[test]
fn a_drafted_wide_hole_wall_under_its_chamfer_deleted_takes_the_chamfers_cone_down() {
    let holed = minus(
        &block([-20.0, -15.0, 0.0], [20.0, 15.0, 5.0]),
        &turned(&[
            [0.0, -1.0],
            [9.9, -1.0],
            [10.0, 4.0],
            [12.0, 6.0],
            [0.0, 6.0],
        ]),
    );
    let wall = cones(&holed, true);
    assert_eq!(wall.len(), 1, "{wall:?}");
    healed(
        "drafted wide hole wall",
        &holed,
        &wall,
        6000.0 - frustum(6.0, 11.0, 5.0),
    );
}

/// `deleting_a_blind_holes_wall_alone_closes_the_hole` (kernel `delete_face.rs`), the kernel's
/// part (SolidCraft's `delete_faces_grown`, which adds the floor itself, is app): a blind hole
/// of radius 3, 5 deep, in a 60 x 40 x 10 plate. Its wall alone does not close (the floor
/// and the top never meet round it): refused. Wall and floor deleted give the plate, 24000,
/// six faces. A hole of radius 1 down a pin of radius 2.5 lying on a 160 x 100 x 10 plate,
/// its wall and floor deleted, gives the pinned plate back.
#[test]
fn a_blind_holes_wall_alone_is_refused_and_with_its_floor_gives_the_plate() {
    let holed = minus(
        &block([0.0; 3], [60.0, 40.0, 10.0]),
        &cylinder([30.0, 20.0, 5.0], [0.0, 0.0, 1.0], 3.0, 6.0),
    );
    let wall = picked(&holed, [33.0, 20.0, 7.0]);
    let floor = picked(&holed, [30.0, 20.0, 5.0]);
    let e = refused("blind wall alone", &holed, &[wall]);
    assert!(
        matches!(
            e,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose { .. }))
        ),
        "{e:?}"
    );
    let back = healed("blind hole", &holed, &[wall, floor], 24_000.0);
    assert_eq!(back.faces().len(), 6);

    let pinned = plus(
        &block([0.0; 3], [160.0, 100.0, 10.0]),
        &cylinder([80.0, 30.0, 10.0], [0.0, 1.0, 0.0], 2.5, 40.0),
    );
    let want = vol(&pinned);
    let holed = minus(
        &pinned,
        &cylinder([80.0, 50.0, 10.0], [0.0, 0.0, 1.0], 1.0, 4.0),
    );
    let wall = picked(&holed, [81.0, 50.0, 11.0]);
    let floor = picked(&holed, [80.0, 50.0, 10.0]);
    let back = healed("hole down a pin", &holed, &[wall, floor], want);
    assert_eq!(back.faces().len(), pinned.faces().len());
}

/// `delete_a_hole_through_the_selection` (SolidCraft `crates/engine/tests/unit/
/// delete_face_tests.rs`): a 50 x 30 x 10 plate with a through hole of radius 4, its wall
/// deleted: the plate, 15000.
#[test]
fn a_through_holes_wall_deleted_gives_the_plate() {
    let holed = minus(
        &block([0.0; 3], [50.0, 30.0, 10.0]),
        &cylinder([25.0, 15.0, -1.0], [0.0, 0.0, 1.0], 4.0, 12.0),
    );
    assert!(vol(&holed) < 15_000.0 - 100.0);
    let wall = picked(&holed, [29.0, 15.0, 5.0]);
    healed("through hole", &holed, &[wall], 15_000.0);
}

/// `replace_face_ignores_a_face_of_another_body_near_the_target_plane` (SolidCraft
/// `crates/engine/src/cmd/face_tests.rs`), the kernel's part: the top of a 30 x 20 x 10 box
/// replaced by the plane z = 10.02 gives 30 x 20 x 10.02, 6012. (Which body a pick names
/// beside another body a hair away is the app's.)
#[test]
fn a_box_top_replaced_by_a_plane_just_above_moves_to_it() {
    let b = block([0.0; 3], [30.0, 20.0, 10.0]);
    let top = picked(&b, [15.0, 10.0, 10.0]);
    let target = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 10.02],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let done = with_cx(|cx| replace_faces(&b, &[(top, target)], cx)).unwrap();
    close("replaced top", vol(&done.body), 6012.0);
    sound("replaced top", &done.body);
    assert_eq!(class(&done.body), Class::Solid);
}
