// Written for solidcorex. Apache-2.0.
//! Unit tests of the draft's rules: sharing, the cell resets, pending curves, the checks
//! `finish` runs, removal and compaction. The bodies here are structural (a plane face
//! with a lone vertex); the integration tests walk a block and a cylinder.

use scx_curve::{Curve, Line};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::*;

fn plane() -> Surface {
    Surface::Plane(Plane::new(Frame::WORLD))
}

/// A sheet: one plane face in the outside region's shell, its one loop a lone vertex on a
/// collapsed edge.
struct Sheet {
    draft: Draft,
    shell: ShellId,
    face: FaceId,
    edge: EdgeId,
    vertex: VertexId,
}

fn sheet() -> Sheet {
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let vertex = draft
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let edge = draft
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [vertex, vertex]))
        .unwrap();
    let lone = EdgeUse::new(edge, Sense::Forward, UseGeom::Point(Point2::new(0.0, 0.0)));
    let face = draft
        .add_face(FaceRecord::new(
            plane(),
            [shell, shell],
            vec![LoopRecord::new(vec![lone])],
        ))
        .unwrap();
    Sheet {
        draft,
        shell,
        face,
        edge,
        vertex,
    }
}

fn line(len: f64) -> (Curve, Extent1d) {
    let l = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    (Curve::Line(l), Extent1d::new(0.0, len).unwrap())
}

#[test]
fn an_empty_draft_finishes_to_the_outside_alone() {
    let (body, changes) = Draft::new().finish(&Document::default()).unwrap();
    assert_eq!(changes, Changes::default());
    assert_eq!(body.regions().len(), 1);
    assert!(body.outside().is_outside());
    assert!(!body.outside().is_solid());
    assert_eq!(
        (body.shells().len(), body.faces().len(), body.edges().len()),
        (0, 0, 0)
    );
    assert_eq!(body.resolution(), Document::default().resolution());
}

#[test]
fn an_empty_edit_keeps_slots_notes_and_origins() {
    use scx_num::cert::{Basis, Owed};
    let doc = Document::default();
    let mut s = sheet();
    let gone = s
        .draft
        .add_vertex(VertexRecord::new(Point3::new(1.0, 2.0, 3.0)))
        .unwrap();
    s.draft.remove_vertex(gone).unwrap();
    s.draft.note_removed(op::Removed {
        how: op::Removal::Rounded,
        area: 1.0,
        bound: 0.0,
        owed: None,
    });
    s.draft.note(Basis::Sampled {
        owed: Owed::CrossPairs,
    });
    let (body, _) = s.draft.finish(&doc).unwrap();
    let mut old = body.edit();
    old.remove_face(s.face).unwrap();
    old.remove_edge(s.edge).unwrap();
    old.remove_vertex(s.vertex).unwrap();
    old.remove_shell(s.shell).unwrap();
    let (empty, log) = body.edit_empty().finish(&doc).unwrap();
    let (expected, changes) = old.clone().finish(&doc).unwrap();
    assert!(empty.same_content(&expected));
    assert_eq!(log, changes);
    assert_eq!(empty.removed(), body.removed());
    assert_eq!(empty.noted(), body.noted());
    let rebuild = |mut draft: Draft| {
        let shell = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        let v = draft
            .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
            .unwrap();
        let e = draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap();
        let lone = EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::new(0.0, 0.0)));
        let f = draft
            .add_face(FaceRecord::new(
                plane(),
                [shell, shell],
                vec![LoopRecord::new(vec![lone])],
            ))
            .unwrap();
        draft.derive(f, Origin::Face(s.face)).unwrap();
        draft.derive(e, Origin::Edge(s.edge)).unwrap();
        draft.derive(v, Origin::Vertex(s.vertex)).unwrap();
        assert_eq!(v.index(), body.vertex_slots());
        draft.finish(&doc).unwrap()
    };
    let (a, ac) = rebuild(old);
    let (b, bc) = rebuild(body.edit_empty());
    assert!(a.same_content(&b));
    assert_eq!(ac, bc);
    assert!(body.face(s.face).is_some());
}

#[test]
fn add_face_appends_its_fins() {
    let s = sheet();
    let adj = s.draft.edge(s.edge).unwrap().adjacency();
    assert_eq!(adj.fins, [Fin::new(s.face, Sense::Forward)]);
    let (body, _) = s.draft.finish(&Document::default()).unwrap();
    let edge = body.edge(s.edge).unwrap();
    assert_eq!(edge.shape(), &EdgeShape::Collapsed);
    let u = edge.uses().next().unwrap();
    assert_eq!(
        (u.face().id(), u.position(), u.lp().index()),
        (s.face, 0, 0)
    );
    assert_eq!(u.start().id(), s.vertex);
    // A one-use loop steps to itself.
    assert_eq!(u.next().position(), 0);
    assert_eq!(u.prev().position(), 0);
    // A sheet face has both sides in one shell: the shell lists it twice.
    let sides: Vec<_> = body
        .shell(s.shell)
        .unwrap()
        .faces()
        .map(|(f, side)| (f.id(), side))
        .collect();
    assert_eq!(sides, [(s.face, FaceSide::Front), (s.face, FaceSide::Back)]);
}

#[test]
fn an_edit_shares_until_written_and_writes_one_face() {
    let s = sheet();
    let (body, _) = s.draft.finish(&Document::default()).unwrap();
    let mut d = body.edit();
    assert!(d.tables().faces.shares(&body.tables().faces));
    assert!(d.tables().vertices.shares(&body.tables().vertices));
    let f = d.face_mut(s.face).unwrap();
    f.sides = [s.shell, s.shell];
    // The face table is copied (its slots are `Arc`s), and the one face record with it;
    // the other tables stay shared.
    assert!(!d.tables().faces.shares(&body.tables().faces));
    assert!(d.tables().edges.shares(&body.tables().edges));
    let before = body.tables().faces.get(s.face).unwrap();
    let after = d.tables().faces.get(s.face).unwrap();
    assert!(!std::sync::Arc::ptr_eq(before, after));
}

#[test]
fn into_draft_writes_in_place_when_unshared() {
    let s = sheet();
    let (body, _) = s.draft.finish(&Document::default()).unwrap();
    let before: *const EdgeGeom = body.tables().edges.get(s.edge).unwrap();
    let mut d = body.into_draft();
    let after: *const EdgeGeom = d.edge_mut(s.edge).unwrap();
    assert_eq!(before, after);
    // A face the draft started with is copied once on its first write, since `Changes`
    // keeps it as it was (BR3); a face the draft made is written in place.
    let f = d
        .add_face(d.face(s.face).unwrap().record().clone())
        .unwrap();
    let made: *const FaceRecord = &raw const **d.tables().faces.get(f).unwrap();
    let written: *const FaceRecord = &raw const *d.face_mut(f).unwrap();
    assert_eq!(made, written);
}

/// The sheet's ids, kept once its draft is finished.
struct Ids {
    face: FaceId,
    edge: EdgeId,
    vertex: VertexId,
}

fn ids(s: &Sheet) -> Ids {
    Ids {
        face: s.face,
        edge: s.edge,
        vertex: s.vertex,
    }
}

/// Fills every cell of `body`: the sheet's face cells, its edge's curve box, the body cells.
fn fill(body: &Brep, s: &Ids) {
    let f = body.face(s.face).unwrap();
    assert_eq!(f.contains_uv(Point2::new(1.0, 1.0)), Some(UvSide::Inside));
    assert_eq!(f.bounding_box(), None);
    // The uv extent's cell, filled by the first read, answers what the record's own search
    // finds, every read.
    let found = f
        .record()
        .find_uv_extent(
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
    assert_eq!((f.uv_extent(), f.uv_extent()), (found, found));
    // The enclosure holds the extent and lies within the uv box, where there is one.
    if let (Some(e), Some(loose)) = (found, f.uv_box()) {
        let held = f.uv_enclosure().unwrap();
        assert!(e.is_contained_by(&held, 0.0) && held.is_contained_by(&loose, 0.0));
    } else {
        assert_eq!(f.uv_enclosure(), None);
    }
    let _ = cells::curve_box(body.tables().edges.get(s.edge).unwrap());
    assert_eq!(body.vertex(s.vertex).unwrap().edges().count(), 1);
    assert_eq!(body.bounding_box(), None);
    assert!(!face_cells_empty(body.tables(), s.face));
    assert!(!body.tables().edges.get(s.edge).unwrap().cells.is_empty());
    assert!(!body.body_cells().is_empty());
}

fn face_cells_empty(t: &tables::Tables, f: FaceId) -> bool {
    t.faces.get(f).unwrap().cells.is_empty()
}

#[test]
fn a_closed_form_extent_does_not_charge_on_a_warm_read() {
    use scx_num::budget::{Budget, Stop};

    let sh = sheet();
    let (body, _) = sh.draft.finish(&Document::default()).unwrap();
    let face = body.face(sh.face).unwrap();
    let mut spent = Budget::new(0);
    assert!(spent.charge(1).is_err());
    let stop = Stop::new();
    let cold = face.uv_enclosure_within(&mut spent, &stop).unwrap();
    assert_eq!(face.uv_enclosure_within(&mut spent, &stop).unwrap(), cold);
    assert_eq!(spent.used(), 1);
}

#[test]
fn a_vertex_or_edge_write_copies_no_face() {
    let sh = sheet();
    let s = ids(&sh);
    let (body, _) = sh.draft.finish(&Document::default()).unwrap();
    fill(&body, &s);
    let mut d = body.edit();
    d.vertex_mut(s.vertex).unwrap().point = Point3::new(1.0, 0.0, 0.0);
    d.edge_mut(s.edge).unwrap().accuracy = None;
    // No face cell reads an edge or a vertex, so no face record is copied, and the shared
    // face keeps its cells.
    assert!(d.tables().faces.shares(&body.tables().faces));
    assert!(!face_cells_empty(d.tables(), s.face));
    // The edge write resets the draft's edge, not the body's.
    assert!(d.tables().edges.get(s.edge).unwrap().cells.is_empty());
    assert!(!body.tables().edges.get(s.edge).unwrap().cells.is_empty());
    // The adjacency write copies only the adjacency table.
    d.adjacency_mut(s.edge).unwrap().fins.reverse();
    assert!(d.tables().faces.shares(&body.tables().faces));
    assert!(!d.tables().adjacency.shares(&body.tables().adjacency));
}

#[test]
fn every_write_path_resets_what_it_hands_out() {
    let sh = sheet();
    let s = ids(&sh);
    let (body, _) = sh.draft.finish(&Document::default()).unwrap();
    fill(&body, &s);
    // `edit`: the draft's copy is reset, the body's kept.
    let mut d = body.edit();
    d.face_mut(s.face).unwrap();
    assert!(face_cells_empty(d.tables(), s.face));
    assert!(!face_cells_empty(body.tables(), s.face));
    // A record cloned with its cells goes back in reset.
    let copy = body.face(s.face).unwrap().record().clone();
    assert!(!copy.cells.is_empty());
    let added = d.add_face(copy).unwrap();
    assert!(face_cells_empty(d.tables(), added));
    let mut geom = body.edge(s.edge).unwrap().geometry().clone();
    assert!(!geom.cells.is_empty());
    geom.ends = [s.vertex, s.vertex];
    let e = d.add_edge(geom).unwrap();
    assert!(d.tables().edges.get(e).unwrap().cells.is_empty());
    // A finished draft starts with empty body cells.
    drop(d);
    let (again, _) = body.edit().finish(&Document::default()).unwrap();
    assert!(again.body_cells().is_empty());
    // `into_draft`, unshared: written in place, and reset.
    let (mut body, _) = sheet().draft.finish(&Document::default()).unwrap();
    fill(&body, &s);
    let mut d = body.clone().into_draft();
    d.edge_mut(s.edge).unwrap();
    assert!(d.tables().edges.get(s.edge).unwrap().cells.is_empty());
    drop(d);
    let mut d = body.clone().into_draft();
    d.face_mut(s.face).unwrap();
    assert!(face_cells_empty(d.tables(), s.face));
    // Shedding empties what the body alone holds.
    drop(d);
    body.shed_cells();
    assert!(face_cells_empty(body.tables(), s.face));
    assert!(body.tables().edges.get(s.edge).unwrap().cells.is_empty());
    assert!(body.body_cells().is_empty());
    // A copy-on-write of the edge table keeps the other edges' cells: a copy keeps fields.
    fill(&body, &s);
    let mut d = body.edit();
    d.add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 1.0)))
        .unwrap();
    let v = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 2.0)))
        .unwrap();
    d.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
        .unwrap();
    assert!(!d.tables().edges.shares(&body.tables().edges));
    assert!(!d.tables().edges.get(s.edge).unwrap().cells.is_empty());
}

#[test]
fn edit_face_carries_the_cells_it_can() {
    use crate::boundary::Boundary;
    use crate::cells::{FaceCell, SurfaceBox};
    use scx_curve::{Circle2, Curve2};
    use scx_num::frame::Frame2;
    use scx_num::units::Length;
    let sh = sheet();
    let s = ids(&sh);
    let (body, _) = sh.draft.finish(&Document::default()).unwrap();
    // A face no read has boxed: nothing to carry.
    let mut d = body.edit();
    d.edit_face(s.face, |_| ()).unwrap();
    assert!(face_cells_empty(d.tables(), s.face));
    // A boxed face whose only loop is a point: no loop bounds an area, nothing carries.
    fill(&body, &s);
    let mut d = body.edit();
    d.edit_face(s.face, |_| ()).unwrap();
    assert!(face_cells_empty(d.tables(), s.face));
    // A boxed face with a loop the edit keeps: its cells are seeded, nothing filled, and a
    // read fills them as from nothing.
    let disc = |r: f64, sense: Sense| {
        let c = Circle2::new(Frame2::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
        LoopRecord::new(vec![EdgeUse::new(
            s.edge,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Circle(c),
                interval: Extent1d::new(0.0, std::f64::consts::TAU).unwrap(),
            },
        )])
    };
    d.edit_face(s.face, |r| r.loops = vec![disc(2.0, Sense::Forward)])
        .unwrap();
    let _ = SurfaceBox::of(d.tables().faces.get(s.face).unwrap());
    d.edit_face(s.face, |r| r.loops.push(disc(1.0, Sense::Reversed)))
        .unwrap();
    assert!(d.tables().faces.get(s.face).unwrap().cells.is_seeded());
    // An edit of a seeded face no read reached seeds it again, from the seed.
    d.edit_face(s.face, |_| ()).unwrap();
    let now = d.tables().faces.get(s.face).unwrap();
    assert!(now.cells.is_seeded());
    let mut cold = FaceRecord::clone(now);
    cold.cells.reset();
    let read = |f: &FaceRecord| format!("{:?} {:?}", SurfaceBox::of(f), Boundary::of(f));
    assert_eq!(read(now), read(&cold));
    // `face_mut` still hands out a reset record.
    d.face_mut(s.face).unwrap();
    assert!(face_cells_empty(d.tables(), s.face));
}

#[test]
fn body_cells_stay_small() {
    let sh = sheet();
    let s = ids(&sh);
    let (body, _) = sh.draft.finish(&Document::default()).unwrap();
    fill(&body, &s);
    let t = body.tables();
    // One star, one shell row of two sides, the region rows: offsets and ids only.
    let adjacency = body.body_cells().adjacency(t).bytes();
    assert!(adjacency <= 128, "{adjacency} bytes");
    // The plane face has no box, so the boxes hold one unboxed id and no tree.
    let boxes = body.body_cells().boxes(t, body.resolution()).bytes();
    assert!(boxes <= 16, "{boxes} bytes");
}

#[test]
fn a_pending_edge_has_no_shape_until_attached() {
    let mut s = sheet();
    let v = s.vertex;
    // The wire runs from the lone vertex to a second one, where its line will end.
    let w = s
        .draft
        .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 0.0)))
        .unwrap();
    let e = s.draft.add_edge_pending([v, w]).unwrap();
    assert_eq!(s.draft.edge(e).unwrap().shape(), None);
    assert_eq!(
        s.draft.edge(s.edge).unwrap().shape(),
        Some(&EdgeShape::Collapsed)
    );
    let shell = s.draft.shell_mut(s.shell).unwrap();
    shell.wires.push(e);
    let refused = s.draft.finish(&Document::default()).unwrap_err();
    assert_eq!(refused.cause, FinishCause::MissingCurve { edge: e });
    assert_eq!(
        (refused.kind(), refused.name()),
        (ErrorKind::Defect, "missing_curve")
    );
    let mut d = refused.draft;
    let (curve, interval) = line(1.0);
    d.attach_curve(e, curve, interval).unwrap();
    assert!(matches!(
        d.edge(e).unwrap().shape(),
        Some(EdgeShape::Curve { .. })
    ));
    let absent = d
        .attach_curve(EdgeId::from_raw(99), line(1.0).0, line(1.0).1)
        .unwrap_err();
    assert_eq!(absent.entity, Entity::Edge(EdgeId::from_raw(99)));
    let (body, _) = d.finish(&Document::default()).unwrap();
    let wire = body.shell(s.shell).unwrap().wires().next().unwrap();
    assert!(wire.is_wire());
    assert_eq!(wire.id(), e);
}

#[test]
fn finish_refuses_dangling_references_lowest_first() {
    let mut s = sheet();
    s.draft.remove_vertex(s.vertex).unwrap();
    let refused = s.draft.finish(&Document::default()).unwrap_err();
    assert_eq!(
        refused.cause,
        FinishCause::Structure(StructureCause::Dangling {
            from: Entity::Edge(s.edge),
            to: Entity::Vertex(s.vertex),
        })
    );
    assert_eq!(refused.kind(), ErrorKind::Refused);
    assert_eq!(refused.name(), "dangling_reference");
    assert_eq!(
        refused.to_string(),
        "the draft is not a body: e0 names v0, which is not there"
    );
}

#[test]
fn finish_refuses_a_fin_without_its_use() {
    let mut s = sheet();
    s.draft.adjacency_mut(s.edge).unwrap().fins[0].sense = Sense::Reversed;
    let refused = s.draft.finish(&Document::default()).unwrap_err();
    assert_eq!(refused.name(), "fin_without_use");
}

#[test]
fn finish_refuses_a_solid_outside() {
    let mut d = Draft::new();
    d.region_mut(RegionId::OUTSIDE).unwrap().solid = true;
    let refused = d.finish(&Document::default()).unwrap_err();
    assert_eq!(
        refused.cause,
        FinishCause::Structure(StructureCause::Outside)
    );
    let mut d = refused.draft;
    assert_eq!(d.remove_region(RegionId::OUTSIDE), None);
}

#[test]
fn draft_views_answer_options_for_what_is_missing() {
    let mut s = sheet();
    s.draft.remove_shell(s.shell).unwrap();
    let face = s.draft.face(s.face).unwrap();
    assert!(face.shell(FaceSide::Front).is_none());
    s.draft.remove_edge(s.edge).unwrap();
    let face = s.draft.face(s.face).unwrap();
    assert!(face.uses().next().unwrap().edge().is_none());
    assert!(face.uses().next().unwrap().start().is_none());
}

#[test]
fn remove_face_drops_its_fins() {
    let mut s = sheet();
    let face = s.draft.remove_face(s.face).unwrap();
    assert_eq!(face.loops.len(), 1);
    assert!(s.draft.edge(s.edge).unwrap().is_wire());
    assert!(s.draft.face(s.face).is_none());
    assert_eq!(s.draft.faces().len(), 0);
}

#[test]
fn compact_preserves_every_live_id_that_fits() {
    let mut d = Draft::new();
    let mut ids = Vec::new();
    for x in 0..7 {
        let v = d
            .add_vertex(VertexRecord::new(Point3::new(f64::from(x), 0., 0.)))
            .unwrap();
        let e = d
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let u = EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Point(Point2::new(f64::from(x), 0.)),
        );
        let f = d
            .add_face(FaceRecord::new(
                plane(),
                [shell, shell],
                vec![LoopRecord::new(vec![u])],
            ))
            .unwrap();
        ids.push((v, e, shell, f));
    }
    for i in [1, 3, 6] {
        let (v, e, s, f) = ids[i];
        d.remove_face(f).unwrap();
        d.remove_shell(s).unwrap();
        d.remove_edge(e).unwrap();
        d.remove_vertex(v).unwrap();
    }
    let doc = Document::default();
    let (b, _) = d.finish(&doc).unwrap();
    let (out, map) = b.compact_preserving_ids();
    for (old, new) in [(0, 0), (2, 2), (4, 1), (5, 3)] {
        let (v, e, s, f) = ids[old];
        assert_eq!(map.vertex(v).unwrap().index(), new);
        assert_eq!(map.edge(e).unwrap().index(), new);
        assert_eq!(map.shell(s).unwrap().index(), new);
        assert_eq!(map.face(f).unwrap().index(), new);
        let edge = out.edge(map.edge(e).unwrap()).unwrap();
        assert_eq!(edge.start().point(), b.vertex(v).unwrap().point());
        assert_eq!(edge.fins().next().unwrap().face, map.face(f).unwrap());
    }
    assert!(out.compact_preserving_ids().1.is_identity());
    out.edit().finish_checking_all(&doc).unwrap();
}

/// The contact a removed feature names ([`Brep::removed_on`], PF6251) stays as it was read, and
/// its edges are the body's own that lie along it, after each way their ids change: a
/// renumbering, a removed edge, a move, an operand's edge built anew in another body, by its
/// origin, and a merge into a longer edge. An edge beside the contact on its line is not its.
#[test]
fn a_removed_feature_s_contact_follows_the_body() {
    let neck = op::Removed {
        how: op::Removal::Collapsed,
        area: 1.0,
        bound: 1e-5,
        owed: None,
    };
    let doc = Document::default();
    let named = |b: &Brep, i| b.removed_along(i).collect::<Vec<_>>();
    let line = |d: &mut Draft, from: f64, to: f64| {
        let l = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let ends = [from, to].map(|x| {
            let at = VertexRecord::new(Point3::new(x, 0.0, 0.0));
            d.add_vertex(at).unwrap()
        });
        let shape = EdgeShape::Curve {
            curve: Curve::Line(l),
            interval: Extent1d::new(from, to).unwrap(),
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let piece =
        |from: f64, to: f64| LinePiece::new([from, to].map(|x| Point3::new(x, 0.0, 0.0))).unwrap();
    let mut d = Draft::new();
    let edges = [(0.0, 1.0), (1.0, 2.0), (2.0, 3.0)].map(|(p, q)| line(&mut d, p, q));
    d.remove_edge(edges[0]).unwrap();
    d.note_removed(neck);
    d.note_removed_along(neck, piece(1.0, 3.0), [edges[2], edges[1]]);
    d.note_removed_along(neck, piece(1.0, 2.0), [edges[2], edges[1]]);
    d.note_removed_along(neck, piece(5.0, 6.0), [edges[2]]);
    let (body, _) = d.finish_references_only(doc).unwrap();
    assert_eq!(body.removed_on(0), None);
    assert_eq!(body.removed_on(1), Some(piece(1.0, 3.0)));
    assert_eq!(named(&body, 1), [edges[1], edges[2]]);
    assert_eq!(named(&body, 2), [edges[1]]);
    assert_eq!(body.removed_on(3), None);
    let (dense, map) = body.compact();
    assert_eq!(dense.removed_on(1), Some(piece(1.0, 3.0)));
    assert_eq!(
        named(&dense, 1),
        [edges[1], edges[2]].map(|e| map.edge(e).unwrap())
    );

    let mut d = body.edit();
    let up = scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, 4.0));
    d.transform(&up, &doc).unwrap();
    let (moved, _) = d.finish_references_only(doc).unwrap();
    let ends = moved.removed_on(1).unwrap().ends();
    assert_eq!(ends, [1.0, 3.0].map(|x| Point3::new(x, 0.0, 4.0)));
    assert_eq!(named(&moved, 1), [edges[1], edges[2]]);

    let mut d = body.edit();
    d.remove_edge(edges[1]).unwrap();
    d.retain_removed(|i| i == 1 || i == 2);
    let (cut, _) = d.finish_references_only(doc).unwrap();
    assert_eq!(cut.removed().len(), 2);
    assert_eq!(cut.removed_on(0), Some(piece(1.0, 3.0)));
    assert_eq!(named(&cut, 0), [edges[2]]);
    assert_eq!(cut.removed_on(1), None);

    // An operand's edges built anew as one, twice as long: the contact stays its own length.
    let mut d = Draft::new();
    let new = line(&mut d, 1.0, 5.0);
    let one = Operand::from_raw(1);
    for e in [edges[1], edges[2]] {
        d.derive(new, Origin::Operand(one, Entity::Edge(e)))
            .unwrap();
    }
    d.note_removed(neck);
    d.carry_operand(&body, one);
    let (made, _) = d.finish_references_only(doc).unwrap();
    assert_eq!(made.removed().len(), 5);
    assert_eq!(made.removed_on(2), Some(piece(1.0, 3.0)));
    assert_eq!(named(&made, 2), [new]);
    assert_eq!(made.removed_on(3), Some(piece(1.0, 2.0)));
    assert!([0, 1, 4].iter().all(|&i| made.removed_on(i).is_none()));
}

#[test]
fn compact_renumbers_densely_in_order() {
    let mut s = sheet();
    // Leave empty slots: a dead vertex, edge, face and shell before the live ones.
    let dead_v = s
        .draft
        .add_vertex(VertexRecord::new(Point3::new(5.0, 0.0, 0.0)))
        .unwrap();
    s.draft.remove_vertex(dead_v).unwrap();
    let (body, _) = s.draft.finish(&Document::default()).unwrap();
    let (same, map) = body.compact();
    assert!(map.is_identity() || same.vertex_slots() == 1);

    let mut d = Draft::new();
    let dead_shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let v0 = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let v1 = d
        .add_vertex(VertexRecord::new(Point3::new(1.0, 0.0, 0.0)))
        .unwrap();
    let dead_edge = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v0, v0]))
        .unwrap();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let e = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v1, v1]))
        .unwrap();
    let lone = EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::new(1.0, 0.0)));
    let f = d
        .add_face(FaceRecord::new(
            plane(),
            [shell, shell],
            vec![LoopRecord::new(vec![lone])],
        ))
        .unwrap();
    d.remove_shell(dead_shell).unwrap();
    d.remove_edge(dead_edge).unwrap();
    d.remove_vertex(v0).unwrap();
    let (body, _) = d.finish(&Document::default()).unwrap();
    let (compact, map) = body.compact();
    assert!(!map.is_identity());
    assert_eq!(map.shell(shell), Some(ShellId::from_raw(0)));
    assert_eq!(map.shell(dead_shell), None);
    assert_eq!(map.edge(e), Some(EdgeId::from_raw(0)));
    assert_eq!(map.vertex(v1), Some(VertexId::from_raw(0)));
    assert_eq!(map.face(f), Some(f));
    assert_eq!((compact.edge_slots(), compact.vertex_slots()), (1, 1));
    let face = compact.face(f).unwrap();
    assert_eq!(face.shell(FaceSide::Front).id(), ShellId::from_raw(0));
    let u = face.uses().next().unwrap();
    assert_eq!(u.edge().id(), EdgeId::from_raw(0));
    assert_eq!(u.start().point(), Point3::new(1.0, 0.0, 0.0));
    assert_eq!(
        compact.edge(EdgeId::from_raw(0)).unwrap().fins().next(),
        Some(Fin::new(f, Sense::Forward))
    );
}

#[test]
fn record_sizes_stay_small() {
    use core::mem::size_of;
    // A face record is its surface by value plus sides and loops; a use its pcurve plus
    // 16 bytes; a vertex its point plus 8.
    // The cells add a once-flag and a pointer per cell: 16 bytes each (research 63 §6.9;
    // three now: boundary, surface box, uv extent), and a pointer to an edit's seed: 8. The
    // content hash's cell (research 84 RB5) is a once-flag and a u64: 16 more on a face and
    // on an edge. Where the face was made (`made_over`, PF4971) is one optional pointer: 8.
    assert!(size_of::<FaceRecord>() <= size_of::<Surface>() + 32 + 48 + 8 + 16 + 8);
    assert!(size_of::<EdgeUse>() <= size_of::<UseGeom>() + 24);
    assert!(size_of::<VertexRecord>() <= 32);
    assert!(size_of::<EdgeGeom>() <= size_of::<EdgeShape>() + 24 + 16 + 16);
    assert_eq!(size_of::<Fin>(), 8);
    assert_eq!(size_of::<EdgeAdj>(), 24);
}

/// PF6251: a contact is an edge's while both its walls are at it. Noted between two surfaces, it
/// goes where one of them is replaced, and the body owes the feature's figure; another face's
/// surface is nothing to it. A move of the whole body in the same draft, before that edit or after
/// it, hides none of it, and one of a body whose contact edge took another in, which may be how it
/// grew or may not, leaves the contact and owes the figure. A third face at the edge is no wall of it,
/// through a move and after it. Noted at an edge of three surfaces it names none, for which two are
/// its walls is not known, and none once an edit leaves two of them, moved or not.
#[test]
fn a_contact_needs_the_two_walls_it_was_noted_at() {
    use scx_num::cert::{Basis, Owed};
    let doc = Document::default();
    let neck = op::Removed {
        how: op::Removal::Collapsed,
        area: 1.0,
        bound: 1e-5,
        owed: None,
    };
    let at = |z: f64| {
        let on = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        Surface::Plane(Plane::new(on.unwrap()))
    };
    // `n` faces at one straight edge, each on its own plane, and one more at a second edge.
    let made = |n: u32, then: &dyn Fn(&mut Draft, &[FaceId])| {
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let ends = [0.0, 4.0].map(|x| {
            let p = VertexRecord::new(Point3::new(x, 0.0, 0.0));
            d.add_vertex(p).unwrap()
        });
        let (curve, interval) = line(4.0);
        let shape = EdgeShape::Curve { curve, interval };
        let e = [(); 2].map(|()| d.add_edge(EdgeGeom::new(shape.clone(), ends)).unwrap());
        let faces: Vec<FaceId> = (0..=n)
            .map(|i| {
                let geom = UseGeom::Point(Point2::new(0.0, 0.0));
                let on = EdgeUse::new(e[usize::from(i == n)], Sense::Forward, geom);
                let loops = vec![LoopRecord::new(vec![on])];
                let face = FaceRecord::new(at(f64::from(i)), [shell, shell], loops);
                d.add_face(face).unwrap()
            })
            .collect();
        let piece = LinePiece::new([0.0, 4.0].map(|x| Point3::new(x, 0.0, 0.0))).unwrap();
        d.note_removed_along(neck, piece, [e[0]]);
        then(&mut d, &faces);
        (d.finish_references_only(doc).unwrap().0, piece, faces)
    };
    let owed = Basis::Sampled {
        owed: Owed::LensBound,
    };
    let (body, piece, faces) = made(2, &|_, _| ());
    assert_eq!(body.removed_on(0), Some(piece));
    let up = Vec3::new(0.0, 0.0, 20.0);
    let raised = LinePiece::new(piece.ends().map(|p| p + up)).unwrap();
    let up = scx_num::math::Affine::translation(up);
    for (i, kept) in [(0, false), (1, false), (2, true)] {
        // The body moved: not at all, before the edit, after it.
        for (before, after) in [(false, false), (true, false), (false, true)] {
            let mut d = body.edit();
            if before {
                d.transform(&up, &doc).unwrap();
            }
            d.face_mut(faces[i]).unwrap().surface = at(9.0);
            if after {
                d.transform(&up, &doc).unwrap();
            }
            let (got, _) = d.finish_references_only(doc).unwrap();
            let named = format!("{i} {before} {after}");
            let on = if before || after { raised } else { piece };
            assert_eq!(got.removed(), [neck], "{named}");
            assert_eq!(got.removed_on(0), kept.then_some(on), "{named}");
            assert_eq!(got.noted().contains(&owed), !kept, "{named}");
        }
    }
    let [along, beside] = [0, 2].map(|i| body.face(faces[i]).unwrap().uses().next().unwrap());
    let [along, beside] = [along, beside].map(|u| u.edge().id());
    for whole in [false, true] {
        let mut d = body.edit();
        d.remove_face(faces[2]).unwrap();
        d.merge_edge(beside, along).unwrap();
        if whole {
            d.transform(&up, &doc).unwrap();
        }
        let (got, _) = d.finish_references_only(doc).unwrap();
        assert_eq!(got.removed_on(0), (!whole).then_some(piece));
        assert_eq!(got.noted().contains(&owed), whole);
    }
    // A third face at the contact's edge, then a move, then a wall or that face gone, then a move.
    for (gone, kept) in [(None, true), (Some(0), false), (Some(3), true)] {
        let mut d = body.edit();
        let beside = d.face(faces[0]).unwrap().record().clone();
        let third = FaceRecord::new(at(7.0), beside.sides, beside.loops.clone());
        let mut faces = faces.clone();
        faces.push(d.add_face(third).unwrap());
        d.transform(&up, &doc).unwrap();
        if let Some(i) = gone {
            d.remove_face(faces[i]).unwrap();
        }
        d.transform(&up.inverse().unwrap(), &doc).unwrap();
        let (got, _) = d.finish_references_only(doc).unwrap();
        assert_eq!(got.removed(), [neck], "{gone:?}");
        assert_eq!(got.removed_on(0), kept.then_some(piece), "{gone:?}");
        assert_eq!(got.noted().contains(&owed), !kept, "{gone:?}");
    }
    for (gone, moved) in [(false, false), (false, true), (true, false), (true, true)] {
        let (body, _, _) = made(3, &|d, faces| {
            if gone {
                d.remove_face(faces[2]).unwrap();
            }
            if moved {
                d.transform(&up, &doc).unwrap();
            }
        });
        assert_eq!(body.removed(), [neck], "{gone} {moved}");
        assert_eq!(body.removed_on(0), None, "{gone} {moved}");
        assert!(body.noted().is_empty(), "{gone} {moved}");
    }
}
