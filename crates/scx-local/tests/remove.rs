// Written for solidcorex. Apache-2.0.
//! `remove_faces` (research 78 LO2; the pin's `remove_faces_leaves_the_gap_open`,
//! `A/surfaces.rs:2355`) judged against truth:
//!
//! - the sheet's area is the solid's less the removed faces';
//! - the open edges are exactly the removed faces' boundary with the faces left;
//! - the faces left keep their surfaces, loops and edge ids; the sheet passes the check as
//!   class `Sheet`;
//! - every face, none, an unknown face and another document's body are typed refusals;
//! - the regions a removed face parted are one (the pin's `DeleteFace` nesting): a solid
//!   opened joins the outside, a wall between two solid cells goes and they are one solid, a
//!   solid no removed face bounds stays; shells split into their pieces, and a wire kept
//!   joins them.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use scx_brep::op::PlainCx;
use std::collections::BTreeSet;

use common::{class, doc, mm, one_area, plain, rel, total_area, with_cx};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::Class;
use scx_local::{LocalCause, LocalError, LocalRefusal, remove_faces, remove_faces_keeping};
use scx_make::{block, cylinder};
use scx_num::units::Resolution;

fn cube() -> (Brep, scx_make::BlockFaces) {
    let m = block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    (m.body, m.faces)
}

/// The edges that bound a face of `gone` and a face not in it.
fn boundary(b: &Brep, gone: &[FaceId]) -> Vec<EdgeId> {
    let gone: BTreeSet<FaceId> = gone.iter().copied().collect();
    b.edges()
        .filter(|e| {
            e.fins().any(|f| gone.contains(&f.face)) && e.fins().any(|f| !gone.contains(&f.face))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[track_caller]
fn truths(b: &Brep, gone: &[FaceId], r: &scx_local::Removal) {
    let sheet = &r.done.body;
    assert_eq!(class(sheet), Class::Sheet);
    let want = total_area(b) - gone.iter().map(|&f| one_area(b, f)).sum::<f64>();
    let got = total_area(sheet);
    assert!(rel(got, want) < 1e-12, "area {got} vs {want}");
    assert_eq!(r.open, boundary(b, gone), "the open edges");
    // Each open edge is used by one face now, and no other edge is that was not before.
    for e in sheet.edges() {
        let was = b.edge(e.id()).unwrap().fins().len() == 1;
        assert_eq!(
            e.fins().len() == 1,
            was || r.open.contains(&e.id()),
            "{:?}",
            e.id()
        );
    }
    // The faces left are the input's, unchanged but for their sides.
    assert_eq!(sheet.faces().len(), b.faces().len() - gone.len());
    for f in sheet.faces() {
        let was = b.face(f.id()).unwrap();
        assert_eq!(f.record().surface, was.record().surface);
        assert_eq!(f.record().loops, was.record().loops);
        assert_eq!(f.record().sides[0], f.record().sides[1]);
    }
}

#[test]
fn a_box_without_its_top_is_five_faces_and_four_open_edges() {
    let (b, f) = cube();
    let r = with_cx(|cx| remove_faces(&b, &[f.top], cx)).unwrap();
    truths(&b, &[f.top], &r);
    assert!(rel(total_area(&r.done.body), 500.0) < 1e-12);
    assert_eq!(r.open.len(), 4);
    assert_eq!(r.done.body.faces().len(), 5);
    // The input was not touched.
    assert_eq!(class(&b), Class::Solid);
    assert_eq!(b.faces().len(), 6);
}

#[test]
fn two_adjacent_faces_share_an_edge_that_goes() {
    let (b, f) = cube();
    let gone = [f.top, f.sides[1]];
    let r = with_cx(|cx| remove_faces(&b, &gone, cx)).unwrap();
    truths(&b, &gone, &r);
    // 12 edges, the shared one gone; 6 around the union of the two faces.
    assert_eq!(r.done.body.edges().len(), 11);
    assert_eq!(r.open.len(), 6);
    assert!(rel(total_area(&r.done.body), 400.0) < 1e-12);
}

#[test]
fn a_face_with_every_edge_open_takes_its_vertices_with_it_when_alone() {
    // Taking the five faces round the bottom leaves the bottom alone: the 4 vertices of the
    // top, the 4 edges of the top and the 4 sides' vertical edges go.
    let (b, f) = cube();
    let gone = [f.top, f.sides[0], f.sides[1], f.sides[2], f.sides[3]];
    let r = with_cx(|cx| remove_faces(&b, &gone, cx)).unwrap();
    truths(&b, &gone, &r);
    assert_eq!(
        (
            r.done.body.faces().len(),
            r.done.body.edges().len(),
            r.done.body.vertices().len()
        ),
        (1, 4, 4)
    );
    assert!(rel(total_area(&r.done.body), 100.0) < 1e-12);
}

#[test]
fn faces_left_in_two_pieces_are_two_shells() {
    let (b, f) = cube();
    let gone = f.sides;
    let r = with_cx(|cx| remove_faces(&b, &gone, cx)).unwrap();
    truths(&b, &gone, &r);
    assert_eq!(r.open.len(), 8);
    assert_eq!(r.done.body.shells().len(), 2);
    assert_eq!(r.done.body.regions().len(), 1);
    assert!(rel(total_area(&r.done.body), 200.0) < 1e-12);
}

#[test]
fn a_sheet_loses_a_face_in_place() {
    let (b, f) = cube();
    let open = with_cx(|cx| remove_faces(&b, &[f.top], cx))
        .unwrap()
        .done
        .body;
    let r = with_cx(|cx| remove_faces(&open, &[f.sides[0]], cx)).unwrap();
    truths(&open, &[f.sides[0]], &r);
    // The sheet's one shell stays one shell: no face is written but the faces it never had to.
    assert!(
        r.done.changes.faces.replaced.is_empty(),
        "{:?}",
        r.done.changes.faces.replaced
    );
    assert_eq!(r.done.changes.faces.removed, vec![f.sides[0]]);
}

#[test]
fn a_cylinders_cap_comes_away() {
    let m = cylinder(&plain(), mm(3.0), mm(7.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, f) = (m.body, m.faces);
    let r = with_cx(|cx| remove_faces(&b, &[f.top], cx)).unwrap();
    truths(&b, &[f.top], &r);
    assert_eq!(r.open.len(), 1, "the rim circle");
    let want = 2.0 * core::f64::consts::PI * 3.0 * 7.0 + core::f64::consts::PI * 9.0;
    assert!(rel(total_area(&r.done.body), want) < 1e-10);
}

#[test]
fn the_order_of_the_faces_does_not_matter() {
    let (b, f) = cube();
    let a = with_cx(|cx| remove_faces(&b, &[f.top, f.sides[2], f.sides[0]], cx)).unwrap();
    let c = with_cx(|cx| remove_faces(&b, &[f.sides[0], f.top, f.sides[2], f.top], cx)).unwrap();
    assert_eq!(a.open, c.open);
    assert_eq!(a.done.changes, c.done.changes);
    assert_eq!(
        scx_record_bytes(&a.done.body),
        scx_record_bytes(&c.done.body)
    );
}

fn scx_record_bytes(b: &Brep) -> Vec<u8> {
    format!(
        "{:?}",
        b.faces()
            .map(|f| (f.id(), f.record().clone()))
            .collect::<Vec<_>>()
    )
    .into_bytes()
}

#[test]
fn bad_asks_are_refused() {
    let (b, f) = cube();
    let refused = |faces: &[FaceId]| with_cx(|cx| remove_faces(&b, faces, cx)).unwrap_err();
    assert_eq!(refused(&[]), LocalError::Refused(LocalRefusal::NoFaces));
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    assert_eq!(refused(&all), LocalError::Refused(LocalRefusal::EveryFace));
    let nine = FaceId::from_raw(99);
    assert_eq!(
        refused(&[f.top, nine]),
        LocalError::Refused(LocalRefusal::NoFace(nine))
    );
    // Another document's body.
    let fine = scx_brep::Document::with_resolution(Resolution::new(mm(1e-3)).unwrap());
    let other = block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&fine),
    )
    .unwrap()
    .body;
    assert_eq!(
        with_cx(|cx| remove_faces(&other, &[f.top], cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::OtherDocument)
    );
    let _ = LocalCause::WireOrVertex;
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::new(lo[0], lo[1], lo[2]),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn coord(p: scx_num::vector3d::Point3, axis: usize) -> f64 {
    [p.x, p.y, p.z][axis]
}

/// The face of `b` whose corners lie in the plane `axis = at`.
fn face_on(b: &Brep, axis: usize, at: f64) -> FaceId {
    let on: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (coord(u.start().point(), axis) - at).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(on.len(), 1, "faces on {axis} = {at}: {on:?}");
    on[0]
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn volume_of(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn four_sides_away_leave_two_sheets_or_one_kept_wire() {
    // The pin's `delete_faces_batch_splits_shell_into_disconnected_components` and
    // `..._keep_wires_preserves_requested_wire_edge`: the top and bottom are two shells of
    // the outside, their four uprights gone; one upright kept as a wire joins them in one.
    let (b, f) = cube();
    let r = with_cx(|cx| remove_faces(&b, &f.sides, cx)).unwrap();
    let out = &r.done.body;
    assert_eq!(out.faces().len(), 2);
    assert_eq!(out.edges().len(), 8);
    assert_eq!(out.vertices().len(), 8);
    assert_eq!(out.regions().count(), 1);
    assert_eq!(out.shells().count(), 2);
    assert_eq!(class(out), Class::Sheet);

    let upright = b
        .edges()
        .find(|e| e.fins().all(|fin| f.sides.contains(&fin.face)))
        .unwrap()
        .id();
    let r = with_cx(|cx| remove_faces_keeping(&b, &f.sides, &[upright], cx)).unwrap();
    let out = &r.done.body;
    assert_eq!(out.edges().len(), 9);
    assert_eq!(out.shells().count(), 1);
    let shell = out.shells().next().unwrap();
    assert_eq!(shell.record().wires, vec![upright]);
    assert_eq!(out.edge(upright).unwrap().fins().len(), 0);
    let ghost = EdgeId::from_raw(999);
    assert_eq!(
        with_cx(|cx| remove_faces_keeping(&b, &f.sides, &[ghost], cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoEdge(ghost))
    );
}

#[test]
fn a_hollow_box_opened_keeps_its_cavity_as_a_closed_sheet() {
    // The 20 cube less the 10 cube at (5, 5, 5): the outside, the solid and the cavity.
    let hollow = with_cx(|cx| {
        scx_boolean::boolean(
            &block_at([0.0; 3], [20.0; 3]),
            &block_at([5.0; 3], [10.0; 3]),
            scx_boolean::BooleanOp::Subtract,
            cx,
        )
        .unwrap()
        .body
    });
    assert_eq!(hollow.regions().count(), 3);
    let outer = face_on(&hollow, 0, 20.0);
    let inner = face_on(&hollow, 0, 15.0);
    // One outer face away: the solid joins the outside, and so does the cavity, which is
    // now parted from it by faces alone.
    let r = with_cx(|cx| remove_faces(&hollow, &[outer], cx)).unwrap();
    let out = &r.done.body;
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.regions().count(), 1);
    assert_eq!(out.shells().count(), 2);
    assert_eq!(class(out), Class::Sheet);
    assert!(rel(total_area(out), 5.0 * 400.0 + 6.0 * 100.0) < 1e-12);
    // The pin's `delete_faces_batch_merges_multiple_regions_in_one_batch`: an outer and a
    // cavity face away, one region and two open shells.
    let r = with_cx(|cx| remove_faces(&hollow, &[outer, inner], cx)).unwrap();
    let out = &r.done.body;
    assert_eq!(out.faces().len(), 10);
    assert_eq!(out.regions().count(), 1);
    assert_eq!(out.shells().count(), 2);
    assert_eq!(r.open.len(), 8);
}

#[test]
fn a_wall_between_two_solid_cells_goes_and_the_cells_are_one() {
    // The cellular merge of the 10 cubes at x = 0 and x = 5: three solid cells, walls at
    // x = 5 and x = 10.
    let (a, b) = (
        block_at([0.0; 3], [10.0; 3]),
        block_at([5.0, 0.0, 0.0], [10.0; 3]),
    );
    let cells = with_cx(|cx| {
        scx_boolean::merge(&[&a, &b], cx)
            .unwrap()
            .select(
                &scx_boolean::Rule::with(scx_boolean::BooleanOp::Union, scx_boolean::Faces::Walls),
                cx,
            )
            .unwrap()
            .body
    });
    assert_eq!(solid_regions(&cells), 3);
    let (w5, w10) = (face_on(&cells, 0, 5.0), face_on(&cells, 0, 10.0));
    let r = with_cx(|cx| remove_faces(&cells, &[w5], cx)).unwrap();
    assert_eq!(solid_regions(&r.done.body), 2);
    // The wall's four edges stay, each between the faces on the two cells' sides.
    assert_eq!(r.open, boundary(&cells, &[w5]));
    assert_eq!(r.open.len(), 4);
    let r = with_cx(|cx| remove_faces(&cells, &[w10, w5], cx)).unwrap();
    let one = &r.done.body;
    assert_eq!(solid_regions(one), 1);
    assert_eq!(class(one), Class::Solid);
    assert!(rel(volume_of(one), 1500.0) < 1e-12);
    assert!(rel(total_area(one), 800.0) < 1e-12);
}

#[test]
fn a_solid_no_removed_face_bounds_stays() {
    // Two cubes apart, united: opening one leaves the other a solid.
    let two = with_cx(|cx| {
        scx_boolean::boolean(
            &block_at([0.0; 3], [10.0; 3]),
            &block_at([20.0, 0.0, 0.0], [10.0; 3]),
            scx_boolean::BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    });
    assert_eq!(solid_regions(&two), 2);
    let top = two
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| u.start().point().z > 9.0 && u.start().point().x < 11.0)
        })
        .unwrap()
        .id();
    let r = with_cx(|cx| remove_faces(&two, &[top], cx)).unwrap();
    let out = &r.done.body;
    assert_eq!(solid_regions(out), 1);
    assert_eq!(class(out), Class::Mixed);
    assert!(rel(volume_of(out), 1000.0) < 1e-12);
}

/// Two cubes apart, the far one a sheet closed on itself with a lone vertex in its void. With a
/// face of the near cube off, the voids a face left parts are one, the far cube's too: this
/// operation leaves sheets, and its faces are sheets of the outside with the vertex among them.
/// The stitch keeps such a void (`stitch_onto_solid`).
#[test]
fn a_closed_sheet_far_from_the_removed_face_is_a_sheet_of_the_outside() {
    let two = with_cx(|cx| {
        scx_boolean::boolean(
            &block_at([0.0; 3], [10.0; 3]),
            &block_at([20.0, 0.0, 0.0], [10.0; 3]),
            scx_boolean::BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    });
    let (near, far) = (face_on(&two, 0, 0.0), face_on(&two, 0, 30.0));
    let within = two.face(far).unwrap().record().sides;
    let within = within
        .map(|s| two.shell(s).unwrap().record().region)
        .into_iter()
        .find(|&r| r != scx_brep::RegionId::OUTSIDE)
        .unwrap();
    let mut d = two.edit();
    d.region_mut(within).unwrap().solid = false;
    let v = d
        .add_vertex(scx_brep::VertexRecord::new(scx_num::vector3d::Point3::new(
            24.0, 4.0, 4.0,
        )))
        .unwrap();
    let mut shell = scx_brep::ShellRecord::new(within);
    shell.lone_vertices.push(v);
    d.add_shell(shell).unwrap();
    let two = d.finish(&doc()).unwrap().0;
    let r = with_cx(|cx| remove_faces(&two, &[near], cx)).unwrap();
    let out = &r.done.body;
    assert_eq!(out.faces().len(), 11);
    assert_eq!(out.regions().count(), 1);
    let [front, back] = out.face(far).unwrap().record().sides;
    assert_eq!(front, back);
    let lone: Vec<_> = out
        .shells()
        .filter(|s| s.record().lone_vertices == [v])
        .map(|s| s.record().region)
        .collect();
    assert_eq!(lone, [scx_brep::RegionId::OUTSIDE]);
}

/// SolidCraft's `a_free_edge_across_the_contour_is_refused_with_its_cause` (PF4910): the ball
/// of radius 6 about the origin on the boss of radius 5 from z = -20 to 0, united, with every
/// face but the ball's taken away (SolidCraft's copy of the sphere face as a sheet). The
/// sheet's rim is the circle z = -sqrt 11, r = 5, now a free edge: no face lies across it.
/// The front contour, the circle of radius 6 in y = 0, crosses it at (+-5, 0, -sqrt 11), and
/// there nothing says which way the faces go on, so `outline_cuts` refuses as `OneSided`
/// naming a rim edge (the pin's "a rim edge without exactly one face across it"), never the
/// whole turn as if the contour lay on the faces all round. scx's ball face also keeps the
/// collapsed edge at its pole (0, 0, 6), which the face uses once, so it is on the rim too.
#[test]
fn a_sphere_face_taken_out_as_a_sheet_refuses_its_contour_at_the_free_rim() {
    use scx_bodyq::{BodyqError, BodyqRefusal, outline_cuts, rim_edges};
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;
    let ball = scx_make::sphere(&plain(), mm(6.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let boss = cylinder(
        &Frame::new(
            Point3::new(0.0, 0.0, -20.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(5.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let solid = with_cx(|cx| {
        scx_boolean::boolean(&ball, &boss, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let on_ball = |b: &Brep| -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let kept = on_ball(&solid);
    assert!(!kept.is_empty());
    let rest: Vec<FaceId> = solid
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !kept.contains(f))
        .collect();
    let sheet = with_cx(|cx| remove_faces(&solid, &rest, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(class(&sheet), Class::Sheet);
    let faces = on_ball(&sheet);
    let rim = rim_edges(&sheet, &faces).unwrap();
    // The rim is the free circle z = -sqrt 11 and the collapsed edge at the pole (0, 0, 6)
    // the ball's face keeps; each is used by the one face of the sheet.
    let low = 11.0_f64.sqrt();
    let pole = Point3::new(0.0, 0.0, 6.0);
    let (mut circle, mut poles) = (Vec::new(), Vec::new());
    for &id in &rim {
        let e = sheet.edge(id).unwrap();
        let (a, b) = (e.start().point(), e.end().point());
        assert_eq!(e.fins().len(), 1, "{id:?} is a free edge");
        if (a.z + low).abs() < 1e-9 && (b.z + low).abs() < 1e-9 {
            circle.push(id);
        } else if (a - pole).length() < 1e-9 && (b - pole).length() < 1e-9 {
            poles.push(id);
        } else {
            panic!("{id:?} from {a:?} to {b:?} is neither the rim circle nor the pole");
        }
    }
    assert!(!circle.is_empty(), "the free circle is on the rim: {rim:?}");
    assert!(poles.len() <= 1, "{rim:?}");
    let front = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let contour = Curve::Circle(Circle::new(front, mm(6.0), Sense::Forward).unwrap());
    let got = outline_cuts(
        &sheet,
        &faces,
        &contour,
        &Extent1d::new(0.0, core::f64::consts::TAU).unwrap(),
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(&got, Err(BodyqError::Refused(BodyqRefusal::OneSided { edge })) if rim.contains(edge)),
        "{got:?}"
    );
}
