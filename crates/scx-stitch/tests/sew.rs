// Written for solidcorex. Apache-2.0.
//! ST5: the single-body operations, judged against closed forms.
//!
//! - `open_edges`, `gather` and `sew`: bodies exploded to sheets, gathered and sewn are the
//!   stitched solid (counts, closed-form volume and area, `contract`), whatever the order.
//! - `merge_faces`: the pin's two boxes merged into one box, a subdivided block merged back
//!   to six faces, the faces of a partition left alone, only the faces asked for merged, and
//!   two stacked bars whose walls lie on cylinders of different frames (row `PT65b`).
//! - The pin's `edges_of_three_faces_the_body_came_with_do_not_refuse_the_stitch`, restated
//!   for a body that comes with a partition: its edges of three faces stay as they are.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, FaceSide, Operand,
    Origin, PcurveWriteError, ShellRecord, VertexRecord,
};
use scx_check::{Contacts, contract};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, area, outward};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{
    SolidFault, StitchError, StitchRefusal, StitchUnsupported, Want, gather, merge_faces,
    open_edges, sew, stitch,
};
use scx_surface::Plane;
use scx_surface::Surface;
use scx_testkit::bodies::Kind;

mod common;
use common::*;

fn counts(b: &Brep) -> [usize; 4] {
    [
        b.shells().count(),
        b.faces().count(),
        b.edges().count(),
        b.vertices().count(),
    ]
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got}, want {want}"
    );
}

/// Runs `f` with a context over the default document.
fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn assert_contract(b: &Brep, what: &str) {
    with_cx(|cx| {
        contract(b, &mut *cx, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    });
}

/// The unit block moved `x` along x.
fn block_at(x: f64) -> Brep {
    let mut d = scx_testkit::bodies::generate(Kind::Block, 0, 1)
        .unwrap()
        .draft;
    d.transform(
        &scx_num::math::Affine::translation(Vec3::new(x, 0.0, 0.0)),
        &Document::default(),
    )
    .unwrap();
    finish(d)
}

/// The plane of face `i` of `b` (in face order): its normal and origin.
fn plane(b: &Brep, i: usize) -> (Vec3, Point3) {
    match &b.faces().nth(i).unwrap().record().surface {
        Surface::Plane(p) => (Vec3::from(p.frame().z()), p.frame().origin()),
        s => panic!("not a plane: {s:?}"),
    }
}

/// The index of the face of `b` on the plane `axis = at` with its normal along `+axis`
/// when `plus` (else `-axis`).
fn wall(b: &Brep, axis: usize, at: f64, plus: bool) -> usize {
    (0..b.faces().count())
        .find(|&i| {
            let (n, o) = plane(b, i);
            let (n, o) = ([n.x, n.y, n.z][axis], [o.x, o.y, o.z][axis]);
            (n - if plus { 1.0 } else { -1.0 }).abs() < 1e-12 && (o - at).abs() < 1e-12
        })
        .unwrap()
}

/// Two unit blocks side by side as one closed body of ten faces: the pin's
/// `two_boxes_side_by_side_merge_into_one_box`, built by stitching the five outer faces of
/// each block (the walls at x = 1 left out) so that each pair of walls is split in two.
fn two_boxes() -> Brep {
    let (a, b) = (block_at(0.0), block_at(1.0));
    let (sa, sb) = (explode(&a, |_| false), explode(&b, |_| false));
    let (ia, ib) = (wall(&a, 0, 1.0, true), wall(&b, 0, 1.0, false));
    let sheets: Vec<&Brep> = sa
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != ia)
        .map(|(_, s)| s)
        .chain(
            sb.iter()
                .enumerate()
                .filter(|&(i, _)| i != ib)
                .map(|(_, s)| s),
        )
        .collect();
    let out = run(&sheets).unwrap();
    assert!(out.report.left.is_empty());
    out.done.body
}

fn all_faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

fn merged(b: &Brep, faces: &[FaceId]) -> scx_stitch::Merged {
    with_cx(|cx| merge_faces(b, faces, cx)).unwrap()
}

type Key = Vec<String>;
/// A closed-form volume and area, where one is known.
type Truth = Option<(f64, f64)>;

/// The body's geometry as sorted text (every float to its bits; no id).
fn geometry(b: &Brep) -> (Key, Key, Key) {
    let pt = |v: scx_brep::VertexId| format!("{:?}", b.vertex(v).unwrap().record());
    let mut vs: Key = b.vertices().map(|v| format!("{:?}", v.record())).collect();
    let edge = |e: EdgeId| {
        let g = b.edge(e).unwrap().geometry().clone();
        format!(
            "{:?} {:?} {}|{}",
            g.shape,
            g.accuracy,
            pt(g.ends[0]),
            pt(g.ends[1])
        )
    };
    let mut es: Key = b.edges().map(|e| edge(e.id())).collect();
    let mut fs: Key = b
        .faces()
        .map(|f| {
            let mut uses: Vec<String> = f
                .uses()
                .map(|u| format!("{} {:?}", edge(u.edge().id()), u.sense()))
                .collect();
            uses.sort();
            let side = |s| f.shell(s).region().is_solid();
            format!(
                "{:?} {} {}{} {uses:?}",
                f.record().surface,
                f.record().loops.len(),
                u8::from(side(FaceSide::Back)),
                u8::from(side(FaceSide::Front)),
            )
        })
        .collect();
    vs.sort();
    es.sort();
    fs.sort();
    (vs, es, fs)
}

/// A deterministic shuffle of `0..n`.
fn shuffled(n: usize, mut seed: u64) -> Vec<usize> {
    let mut v: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        let j = usize::try_from(seed >> 33).unwrap() % (i + 1);
        v.swap(i, j);
    }
    v
}

/// `body`'s faces as one gathered body of loose sheets, in the order `order` gives.
fn loose(body: &Brep, order: &[usize]) -> Brep {
    let sheets = explode(body, |_| false);
    let refs: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
    with_cx(|cx| gather(&refs, cx)).unwrap().body
}

#[test]
fn open_edges_are_the_edges_of_one_face_use() {
    // A closed solid has none, nor has a cylinder, whose wall uses its seam twice; each
    // face alone has its whole loop; a body of its faces but one has the rim.
    let block = solid(Kind::Block, 0, 1);
    assert!(open_edges(&block).is_empty());
    assert!(open_edges(&solid(Kind::Cylinder, 0, 3)).is_empty());
    let sheets = explode(&block, |_| false);
    for s in &sheets {
        assert_eq!(open_edges(s).len(), 4);
    }
    let top = wall(&block, 2, 1.0, true);
    let rest: Vec<&Brep> = sheets
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != top)
        .map(|(_, s)| s)
        .collect();
    let open = with_cx(|cx| stitch(&rest, Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    let rim = open_edges(&open);
    assert_eq!(rim.len(), 4);
    assert!(rim.windows(2).all(|w| w[0] < w[1]), "id order");
    for e in rim {
        for v in open.edge(e).unwrap().geometry().ends {
            assert!((open.vertex(v).unwrap().point().z - 1.0).abs() < 1e-12);
        }
    }
}

#[test]
fn gather_puts_bodies_side_by_side_unsewn() {
    let (a, b) = (block_at(0.0), block_at(1.0));
    let got = with_cx(|cx| gather(&[&a, &b], cx)).unwrap();
    // Two solids that touch along a wall: both bodies' entities, none identified.
    assert_eq!(counts(&got.body), [4, 12, 24, 16]);
    assert_eq!(got.body.regions().filter(|r| r.is_solid()).count(), 2);
    close(vol(&got.body), 2.0, "gathered volume");
    // Body 0 keeps its ids and its entities have no origin; each face of body 1 is
    // derived from it.
    for f in a.faces() {
        assert!(got.body.face(f.id()).is_some());
        assert!(got.changes.faces.origins(f.id()).is_none());
    }
    let from_b = got
        .body
        .faces()
        .filter_map(|f| got.changes.faces.origins(f.id()))
        .filter(|o| {
            o.iter()
                .all(|o| matches!(o, Origin::Operand(op, Entity::Face(_)) if *op == Operand::from_raw(1)))
        })
        .count();
    assert_eq!(from_b, 6);
    assert!(open_edges(&got.body).is_empty());
    // No bodies is the empty body, one body is itself.
    let none = with_cx(|cx| gather(&[], cx)).unwrap();
    assert_eq!(none.body.faces().count() + none.body.vertices().count(), 0);
    let one = with_cx(|cx| gather(&[&a], cx)).unwrap();
    assert_eq!(geometry(&one.body), geometry(&a));
    assert!(one.changes.is_empty());
}

#[test]
fn gather_refuses_another_documents_body() {
    let a = block_at(0.0);
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        gather(&[&a], &mut cx).unwrap_err(),
        StitchError::Refused(StitchRefusal::OtherDocument {
            operand: Operand::from_raw(0)
        })
    );
    assert!(matches!(
        sew(&a, Want::Sheets, &mut cx),
        Err(StitchError::Refused(StitchRefusal::OtherDocument { .. }))
    ));
    assert!(matches!(
        merge_faces(&a, &[], &mut cx),
        Err(StitchError::Refused(StitchRefusal::OtherDocument { .. }))
    ));
}

/// A body of loose sheets, sewn, is the stitch of the sheets: the same solid by closed form
/// (volume, area, `contract`) and the same bits, whatever the order the sheets were
/// gathered in.
#[test]
fn sewn_loose_sheets_are_the_stitched_solid() {
    let cases: [(Kind, usize, Truth); 9] = [
        (Kind::Block, 1, Some((1.0, 6.0))),
        (Kind::Block, 3, Some((1.0, 6.0))),
        (Kind::Prism, 2, None),
        (Kind::Cylinder, 3, Some((2.0 * PI, 6.0 * PI))),
        (Kind::Cone, 4, Some((PI / 3.0, PI * (1.0 + 2f64.sqrt())))),
        (Kind::Sphere, 4, Some((4.0 / 3.0 * PI, 4.0 * PI))),
        (Kind::Torus, 3, Some((4.0 * PI * PI, 8.0 * PI * PI))),
        (Kind::Holed, 2, None),
        (Kind::Cavity, 1, Some((26.0, 60.0))),
    ];
    for (kind, n, truth) in cases {
        let what = format!("{kind:?} {n}");
        let body = solid(kind, 0, n);
        let faces = body.faces().count();
        let order: Vec<usize> = (0..faces).collect();
        let g = loose(&body, &order);
        assert!(!open_edges(&g).is_empty(), "{what}");
        let sewn =
            with_cx(|cx| sew(&g, Want::Solid, cx)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let b = &sewn.done.body;
        assert_eq!(counts(b), counts(&body), "{what}: counts");
        assert_eq!(
            b.regions().count(),
            body.regions().count(),
            "{what}: regions"
        );
        assert!(sewn.open.is_empty(), "{what}: {:?}", sewn.open);
        assert!(sewn.report.left.is_empty(), "{what}");
        assert_eq!(sewn.pieces.len(), faces, "{what}: one piece a face");
        close(vol(b), vol(&body), &what);
        close(surface_area(b), surface_area(&body), &what);
        if let Some((v, a)) = truth {
            close(vol(b), v, &what);
            close(surface_area(b), a, &what);
        }
        outward(
            b,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_contract(b, &what);
        // The same bits as the stitch of the sheets, and of any order of them.
        let sheets = explode(&body, |_| false);
        let stitched = run(&refs(&sheets)).unwrap().done.body;
        assert_eq!(geometry(b), geometry(&stitched), "{what}: stitch");
        for seed in 1..4 {
            let g = loose(&body, &shuffled(faces, seed));
            let again = with_cx(|cx| sew(&g, Want::Solid, cx)).unwrap();
            assert_eq!(
                geometry(&again.done.body),
                geometry(b),
                "{what}: seed {seed}"
            );
        }
    }
}

#[test]
fn a_body_with_no_open_edge_is_returned_as_it_is() {
    let block = solid(Kind::Block, 0, 2);
    for want in [Want::Sheets, Want::Solid] {
        let s = with_cx(|cx| sew(&block, want, cx)).unwrap();
        assert_eq!(geometry(&s.done.body), geometry(&block));
        assert!(s.done.changes.is_empty());
        assert!(s.open.is_empty());
        assert_eq!(s.pieces, vec![all_faces(&block)]);
    }
    // A closed sheet with no material is oriented by `Want::Solid`, not left.
    let sheets = explode(&block, |_| false);
    let closed = with_cx(|cx| stitch(&refs(&sheets), Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert!(closed.regions().all(|r| !r.is_solid()));
    let s = with_cx(|cx| sew(&closed, Want::Solid, cx)).unwrap();
    close(vol(&s.done.body), vol(&block), "oriented");
    // `Want::Sheets` leaves it a sheet.
    let s = with_cx(|cx| sew(&closed, Want::Sheets, cx)).unwrap();
    assert!(s.done.body.regions().all(|r| !r.is_solid()));
}

/// An open edge left open is reported, and `Want::Solid` refuses it.
#[test]
fn what_does_not_close_stays_open() {
    let block = cube(0.0, 1.0);
    let sheets = explode(&block, |_| false);
    let top = wall(&block, 2, 1.0, true);
    let rest: Vec<usize> = (0..sheets.len()).filter(|&i| i != top).collect();
    let g = loose(&block, &rest);
    let s = with_cx(|cx| sew(&g, Want::Sheets, cx)).unwrap();
    assert_eq!(s.open.len(), 4);
    assert_eq!(s.done.body.faces().count(), 5);
    assert_eq!(s.report.joined.len(), 8);
    assert!(matches!(
        with_cx(|cx| sew(&g, Want::Solid, cx)),
        Err(StitchError::Refused(StitchRefusal::NotSolid { .. }))
    ));
}

#[test]
fn a_wire_or_a_lone_vertex_is_not_lost() {
    let block = solid(Kind::Block, 0, 1);
    let sheets = explode(&block, |_| false);
    let g = with_cx(|cx| gather(&refs(&sheets), cx)).unwrap().body;
    let mut d = g.edit();
    let a = d
        .add_vertex(VertexRecord::new(Point3::new(5.0, 0.0, 0.0)))
        .unwrap();
    let b = d
        .add_vertex(VertexRecord::new(Point3::new(6.0, 0.0, 0.0)))
        .unwrap();
    let line = Line::through(Point3::new(5.0, 0.0, 0.0), Point3::new(6.0, 0.0, 0.0)).unwrap();
    let wire = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
            [a, b],
        ))
        .unwrap();
    let mut rec = ShellRecord::new(scx_brep::RegionId::OUTSIDE);
    rec.wires.push(wire);
    d.add_shell(rec).unwrap();
    let with_wire = finish(d);
    assert_eq!(
        with_cx(|cx| sew(&with_wire, Want::Sheets, cx)).unwrap_err(),
        StitchError::Unsupported(StitchUnsupported::Loose {
            at: Entity::Edge(wire)
        })
    );
}

/// Two unit blocks side by side as one closed body with their wall a partition: two solid
/// regions, the wall one face between them, and each of the wall's four edges used by
/// three faces (the wall and the two faces on each side that meet there). Built from
/// `two_boxes`: the faces are given to the block they lie in, and the wall is added.
fn partitioned() -> Brep {
    let two = two_boxes();
    let doc = Document::default();
    let mut d = two.edit();
    let inner = two
        .regions()
        .find(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .unwrap();
    let a_shell = two
        .shells()
        .find(|s| s.region().id() == inner)
        .map(scx_brep::Shell::id)
        .unwrap();
    let r_b = d.add_region(true).unwrap();
    let b_shell = d.add_shell(ShellRecord::new(r_b)).unwrap();
    for f in two.faces() {
        if f.bounding_box().unwrap().mid().x > 1.0 {
            let id = f.id();
            d.edit_face(id, |rec| {
                for side in &mut rec.sides {
                    if *side == a_shell {
                        *side = b_shell;
                    }
                }
            })
            .unwrap();
        }
    }
    // The wall: the plane x = 1 facing +x, whose front is block B's.
    let frame = Frame::new(
        Point3::new(1.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let surface = Surface::Plane(Plane::new(frame));
    let at_wall = |v: scx_brep::VertexId| (two.vertex(v).unwrap().point().x - 1.0).abs() < 1e-12;
    let rim: Vec<EdgeId> = two
        .edges()
        .filter(|e| e.geometry().ends.iter().all(|&v| at_wall(v)))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 4);
    // Walk (y, z) = (0,0) (1,0) (1,1) (0,1): counter-clockwise about +x.
    let corner = |y: f64, z: f64| {
        two.vertices()
            .find(|v| {
                at_wall(v.id())
                    && (v.point().y - y).abs() < 1e-12
                    && (v.point().z - z).abs() < 1e-12
            })
            .unwrap()
            .id()
    };
    let ring = [
        corner(0.0, 0.0),
        corner(1.0, 0.0),
        corner(1.0, 1.0),
        corner(0.0, 1.0),
    ];
    let uses: Vec<(EdgeId, Sense)> = (0..4)
        .map(|i| {
            let (p, q) = (ring[i], ring[(i + 1) % 4]);
            let e = rim
                .iter()
                .copied()
                .find(|&e| {
                    let ends = two.edge(e).unwrap().geometry().ends;
                    ends == [p, q] || ends == [q, p]
                })
                .unwrap();
            let sense = if two.edge(e).unwrap().geometry().ends[0] == p {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            (e, sense)
        })
        .collect();
    let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
    d.add_face(FaceRecord::new(surface, [b_shell, a_shell], loops))
        .unwrap();
    // The partition is the only face between two material regions; its edges have three
    // fins. About each, the wall goes between the faces of the two blocks, in the order
    // that is counter-clockwise about the edge: found by trying the two on each edge.
    let wall_face = d.faces().last().unwrap().id();
    for mask in 0..(1_u32 << rim.len()) {
        let mut d = d.clone();
        for (i, &e) in rim.iter().enumerate() {
            let fins = d.edge(e).unwrap().fins().collect::<Vec<_>>();
            assert_eq!(fins.len(), 3);
            let (mid, others): (Vec<_>, Vec<_>) =
                fins.into_iter().partition(|f| f.face == wall_face);
            let ordered = if mask >> i & 1 == 0 {
                vec![others[0], mid[0], others[1]]
            } else {
                vec![others[1], mid[0], others[0]]
            };
            d.adjacency_mut(e).unwrap().fins = ordered;
        }
        if let Ok((b, _)) = d.finish(&doc) {
            return b;
        }
    }
    panic!("no radial order of the partition's edges finishes");
}

#[test]
fn a_partition_gives_edges_of_three_faces() {
    let p = partitioned();
    assert_eq!(counts(&p), [3, 11, 20, 12]);
}

#[test]
fn a_partitions_three_face_edges_are_not_merged_across() {
    let p = partitioned();
    for e in p.edges() {
        let wall = e
            .geometry()
            .ends
            .iter()
            .all(|&v| (p.vertex(v).unwrap().point().x - 1.0).abs() < 1e-12);
        if wall {
            assert_eq!(e.fins().len(), 3, "{:?}", e.id());
        }
    }
    // Nothing to sew: the body is returned as it is, its edges of three faces intact.
    let s = with_cx(|cx| sew(&p, Want::Sheets, cx)).unwrap();
    assert_eq!(geometry(&s.done.body), geometry(&p));
    assert!(s.done.changes.is_empty() && s.open.is_empty());
    // Nothing to merge across them either, whatever faces are asked for: the faces on each
    // side lie on one plane but across an edge of three faces, bound by two shells.
    let m = merged(&p, &all_faces(&p));
    assert_eq!(counts(&m.done.body), counts(&p));
    assert!(m.report.faces.is_empty() && m.report.edges.is_empty());
    assert!(m.done.changes.is_empty());
}

/// The pin's `edges_of_three_faces_the_body_came_with_do_not_refuse_the_stitch`, restated:
/// loose sheets of a cube gathered beside a body that comes with a partition are sewn
/// into a cube, and the partition's edges of three faces are neither refused nor changed.
/// (The pin lays a cap onto the partitioned body's own edges, which would give those edges a
/// fourth fin: that join is `Unsupported` here, and a solid operand with it.)
#[test]
fn a_body_with_a_partition_sews_with_loose_sheets_and_keeps_it() {
    let p = partitioned();
    let cube_sheets = explode(&cube(5.0, 1.0), |_| false);
    let mut bodies: Vec<&Brep> = vec![&p];
    bodies.extend(cube_sheets.iter());
    let g = with_cx(|cx| gather(&bodies, cx)).unwrap().body;
    let s = with_cx(|cx| sew(&g, Want::Sheets, cx)).unwrap();
    let b = &s.done.body;
    assert_eq!(
        s.pieces.len(),
        1 + 6,
        "the partitioned body is one piece, each sheet its own"
    );
    assert_eq!(s.pieces[0].len(), 11);
    assert_eq!(s.report.joined.len(), 12);
    assert!(s.open.is_empty());
    // 11 faces and 6, edges 20 + 12, vertices 12 + 8.
    assert_eq!(counts(b)[1], 17);
    assert_eq!(counts(b)[2], p.edges().count() + 12);
    assert_eq!(counts(b)[3], p.vertices().count() + 8);
    assert_eq!(b.edges().filter(|e| e.fins().len() == 3).count(), 4);
    assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 2);
    // For a solid, the sheets' cube is the fault, joined to no solid: a face of it is named, not
    // the partitioned body.
    let got = with_cx(|cx| sew(&g, Want::Solid, cx));
    let Err(StitchError::Refused(StitchRefusal::NotSolid {
        at: Entity::Face(f),
        why: SolidFault::Sheet,
        ..
    })) = got
    else {
        panic!("{got:?}");
    };
    let [front, back] = g.face(f).unwrap().record().sides;
    assert_eq!(front, back, "a sheet's face");
}

/// The pin's `edges_of_three_faces_the_body_came_with_do_not_refuse_the_stitch` (row PF6547): a
/// cap over the first of the two boxes with a wall between them. The box's top goes, the wall
/// stays, and the wall's top edge, of three faces before, has three: 11 + 5 - 1 faces.
#[test]
fn a_cap_beside_a_partition_leaves_it() {
    let doc = Document::default();
    let p = partitioned();
    let mut cap = cube(0.0, 1.0).edit();
    let up = scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, 1.0));
    cap.transform(&up, &doc).unwrap();
    let cap = finish(cap);
    let low = cap
        .faces()
        .position(|f| f.bounding_box().unwrap().max().z < 1.0 + 1e-3)
        .unwrap();
    let mut sheets = explode(&cap, |_| false);
    sheets.remove(low);
    let mut bodies: Vec<&Brep> = vec![&p];
    bodies.extend(sheets.iter());
    let g = with_cx(|cx| gather(&bodies, cx)).unwrap().body;
    for want in [Want::Solid, Want::Closed] {
        let s = with_cx(|cx| sew(&g, want, cx)).unwrap();
        let b = &s.done.body;
        assert_eq!(b.faces().count(), 15);
        assert_eq!(b.edges().filter(|e| e.fins().len() == 3).count(), 4);
        assert_eq!(b.regions().filter(|r| r.is_solid()).count(), 2);
        // the face taken out is named in the gathered body's ids
        assert_eq!(s.report.inside.len(), 1);
        let (_, f) = s.report.inside[0];
        let top = g.face(f).unwrap().bounding_box().unwrap();
        assert!(top.min().z > 1.0 - 1e-3 && top.max().x < 1.0 + 1e-3);
        assert!((vol(b) - 3.0).abs() < 1e-9, "{}", vol(b));
        // the wall has material on both sides, which the check names for each of its two shells,
        // before the stitch and after it; nothing else is found
        for b in [&p, b] {
            let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
            assert!(found.undecided.is_empty(), "{found:?}");
            assert_eq!(found.list.len(), 2, "{found:?}");
            assert!(
                found
                    .list
                    .iter()
                    .all(|f| matches!(f, scx_check::Finding::NotSolid { .. })),
                "{found:?}"
            );
        }
    }
}

/// The pin's `two_boxes_side_by_side_merge_into_one_box`: ten faces, two on each of the
/// four walls that run along both boxes, merge into one box of six faces, volume 2.
#[test]
fn two_boxes_merge_into_one_box() {
    let two = two_boxes();
    assert_eq!(counts(&two), [2, 10, 20, 12]);
    close(vol(&two), 2.0, "before");
    let m = merged(&two, &all_faces(&two));
    let b = &m.done.body;
    assert_eq!(counts(b), [2, 6, 12, 8]);
    close(vol(b), 2.0, "volume");
    close(surface_area(b), 10.0, "area");
    outward(
        b,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_contract(b, "merged");
    assert_eq!(m.report.faces.len(), 4);
    assert_eq!(m.report.edges.len(), 4);
    assert!(m.report.left.is_empty(), "{:?}", m.report.left);
    // Merging again changes nothing.
    let again = merged(b, &all_faces(b));
    assert_eq!(geometry(&again.done.body), geometry(b));
    assert!(again.done.changes.is_empty());
    // Only the faces asked for: all but the top of the second box leaves the top split.
    let top_b = two
        .faces()
        .find(|f| {
            f.bounding_box().unwrap().mid().x > 1.0
                && (plane(&two, f.id().index()).0.z - 1.0).abs() < 1e-12
        })
        .map(scx_brep::Face::id)
        .unwrap();
    let rest: Vec<FaceId> = all_faces(&two)
        .into_iter()
        .filter(|&f| f != top_b)
        .collect();
    let part = merged(&two, &rest);
    assert_eq!(counts(&part.done.body), [2, 7, 15, 10]);
    close(vol(&part.done.body), 2.0, "partial");
    assert_contract(&part.done.body, "partial");
    // Nothing asked for, nothing merged.
    let none = merged(&two, &[]);
    assert_eq!(geometry(&none.done.body), geometry(&two));
    assert!(none.done.changes.is_empty());
}

/// A round bar of radius 2 on the z axis from `z = 0` to `z = h`, its frame at `z = z0`
/// (the bar is the made cylinder of height `h` moved up by `z0`, so its wall's frame is not
/// another bar's).
fn bar(z0: f64, h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_testkit::bodies::made::cylinder(
        &f,
        Length::from_mm(2.0),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// Row `PT65b`, past planes and equal surfaces: two bars stacked (heights 1 and 1.5) and
/// stitched without the caps between them are one body whose wall is two faces on
/// cylinders with different frames. Merged, the wall is one face on the lower bar's
/// cylinder, the body the bar of height 2.5: volume `pi r^2 h` and area
/// `2 pi r h + 2 pi r^2` (r = 2), and the move reported Sampled, owed `SurfaceCover`.
#[test]
fn two_stacked_bars_merge_into_one_bar() {
    let (a, b) = (bar(0.0, 1.0), bar(1.0, 1.5));
    let top = |x: &Brep, z: f64| {
        x.faces()
            .position(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && (f.bounding_box().unwrap().mid().z - z).abs() < 1e-9
            })
            .unwrap()
    };
    let (ia, ib) = (top(&a, 1.0), top(&b, 1.0));
    let (sa, sb) = (explode(&a, |_| false), explode(&b, |_| false));
    let sheets: Vec<&Brep> = sa
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != ia)
        .map(|(_, s)| s)
        .chain(
            sb.iter()
                .enumerate()
                .filter(|&(i, _)| i != ib)
                .map(|(_, s)| s),
        )
        .collect();
    let two = run(&sheets).unwrap().done.body;
    assert_eq!(two.faces().count(), 4);
    let (r, h) = (2.0, 2.5);
    close(vol(&two), PI * r * r * h, "before");
    let m = merged(&two, &all_faces(&two));
    let out = &m.done.body;
    assert_eq!(out.faces().count(), 3, "{:?}", m.report);
    close(vol(out), PI * r * r * h, "volume");
    close(
        surface_area(out),
        2.0 * PI * r * h + 2.0 * PI * r * r,
        "area",
    );
    assert_contract(out, "merged");
    assert_eq!(m.report.faces.len(), 1);
    assert_eq!(m.report.covered.len(), 1, "{:?}", m.report);
    let c = m.report.covered[0];
    assert!(c.max.mm() <= 1e-12, "{c:?}");
    assert_eq!(c.basis.owed(), Some(scx_num::cert::Owed::SurfaceCover));
}

/// Two stacked bars whose cylinder axes point along `-z`, so their collinear seam edges run
/// downward (against lexicographic order). Merging their walls must reverse each seam edge's
/// uses on the wall face once, not once per fin (which cancelled the flip out).
#[test]
fn two_stacked_bars_with_downward_seams_merge_into_one_bar() {
    let down = |z0: f64, h: f64| {
        let f = Frame::new(
            Point3::new(0.0, 0.0, z0),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        scx_testkit::bodies::made::cylinder(
            &f,
            Length::from_mm(2.0),
            Length::from_mm(h),
            &Document::default(),
        )
        .unwrap()
        .body
    };
    let (a, b) = (down(1.0, 1.0), down(2.5, 1.5));
    let cap_at = |x: &Brep, z: f64| {
        x.faces()
            .position(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && (f.bounding_box().unwrap().mid().z - z).abs() < 1e-9
            })
            .unwrap()
    };
    let (ia, ib) = (cap_at(&a, 1.0), cap_at(&b, 1.0));
    let (sa, sb) = (explode(&a, |_| false), explode(&b, |_| false));
    let sheets: Vec<&Brep> = sa
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != ia)
        .map(|(_, s)| s)
        .chain(
            sb.iter()
                .enumerate()
                .filter(|&(i, _)| i != ib)
                .map(|(_, s)| s),
        )
        .collect();
    let two = run(&sheets).unwrap().done.body;
    assert_eq!(two.faces().count(), 4);
    let m = merged(&two, &all_faces(&two));
    let out = &m.done.body;
    assert_eq!(counts(out), [2, 3, 3, 2], "{:?}", m.report);
    let (r, h) = (2.0, 2.5);
    close(vol(out), PI * r * r * h, "volume");
    close(
        surface_area(out),
        2.0 * PI * r * h + 2.0 * PI * r * r,
        "area",
    );
    assert_contract(out, "merged downward seams");
}

/// A piece of a stacked bar or cone between the heights `z`, of the radii `r` there, its axis
/// up, or `down`: its wall's seam then runs down too.
fn piece(z: [f64; 2], r: [f64; 2], down: bool) -> Brep {
    let (from, r, up) = if down {
        (z[1], [r[1], r[0]], -1.0)
    } else {
        (z[0], r, 1.0)
    };
    let f = Frame::new(
        Point3::new(0.0, 0.0, from),
        Vec3::new(0.0, 0.0, up),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (h, doc) = (Length::from_mm(z[1] - z[0]), Document::default());
    if r[0] == r[1] {
        scx_testkit::bodies::made::cylinder(&f, Length::from_mm(r[0]), h, &doc)
            .unwrap()
            .body
    } else {
        scx_testkit::bodies::made::cone(&f, r.map(Length::from_mm), h, &doc)
            .unwrap()
            .body
    }
}

/// The pieces between the heights `z`, stitched without the caps between them.
fn stacked(z: &[f64], pieces: &[Brep]) -> Brep {
    let between = &z[1..z.len() - 1];
    let sheets: Vec<Brep> = pieces
        .iter()
        .flat_map(|b| {
            b.faces()
                .zip(explode(b, |_| false))
                .filter(|(f, _)| {
                    let at = f.bounding_box().unwrap().mid().z;
                    !(matches!(f.surface(), Surface::Plane(_))
                        && between.iter().any(|c| (c - at).abs() < 1e-9))
                })
                .map(|(_, s)| s)
                .collect::<Vec<_>>()
        })
        .collect();
    run(&sheets.iter().collect::<Vec<_>>()).unwrap().done.body
}

/// Bars and cones of two to four pieces, each piece's seam running up or down, every way
/// there is: merged, one wall with one seam, volume and area in closed form. So a run of
/// seams turns over none, some or all of its edges, each once.
#[test]
fn a_run_of_seams_joins_whichever_way_each_runs() {
    let z = [0.0, 1.0, 2.5, 3.25, 5.0];
    for (r0, slope) in [(2.0, 0.0), (3.0, -0.25), (2.0, 0.5)] {
        for n in 2..=4 {
            let r = |z: f64| r0 + slope * z;
            for down in 0..1_u32 << n {
                let pieces: Vec<Brep> = (0..n)
                    .map(|i| {
                        let z = [z[i], z[i + 1]];
                        piece(z, z.map(r), down >> i & 1 == 1)
                    })
                    .collect();
                let what = format!("slope {slope}, {n} pieces, down {down:b}");
                let body = stacked(&z[..=n], &pieces);
                assert_eq!(counts(&body), [2, n + 2, 2 * n + 1, n + 1], "{what}");
                let m = merged(&body, &all_faces(&body));
                let out = &m.done.body;
                assert_eq!(counts(out), [2, 3, 3, 2], "{what}: {:?}", m.report);
                let (h, a, b) = (z[n], r(0.0), r(z[n]));
                close(vol(out), PI * h * (a * a + a * b + b * b) / 3.0, &what);
                let wall = PI * (a + b) * (h * h + (b - a) * (b - a)).sqrt();
                close(surface_area(out), wall + PI * (a * a + b * b), &what);
                assert_contract(out, &what);
            }
        }
    }
}

/// Every record of the body with its id, and every edge's fins in their order.
fn records(b: &Brep) -> String {
    let vertices: Vec<_> = b.vertices().map(|v| (v.id(), v.record())).collect();
    let edges: Vec<_> = b
        .edges()
        .map(|e| (e.id(), e.geometry(), e.fins().collect::<Vec<_>>()))
        .collect();
    let faces: Vec<_> = b
        .faces()
        .map(|f| {
            let r = f.record();
            (f.id(), &r.surface, r.sides, &r.loops)
        })
        .collect();
    format!("{vertices:?} {edges:?} {faces:?}")
}

/// A bar in `n` wall sectors, the first wall face (`last`: the last one) a NURBS image of its
/// cylinder, every line edge of that face cut in two at its middle, turned over about the x axis
/// where `turned`.
fn cut_net_bar(n: usize, last: bool, turned: bool) -> (Brep, usize) {
    let b = if n == 1 {
        bar(0.0, 1.0)
    } else {
        solid(Kind::Cylinder, 0, n)
    };
    let mut d = b.edit();
    let mut walls = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)));
    let wall = if last {
        walls.next_back()
    } else {
        walls.next()
    }
    .unwrap();
    let over = wall.uv_box().unwrap();
    let mut net = wall.surface().to_nurbs(&over).unwrap();
    if n == 1 {
        net = net.with_periods();
    }
    d.edit_face(wall.id(), |rec| {
        rec.surface = Surface::Nurbs(std::sync::Arc::new(net));
    });
    let lines: std::collections::BTreeSet<EdgeId> = wall
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .map(scx_brep::Edge::id)
        .collect();
    for &e in &lines {
        let EdgeShape::Curve { interval, .. } = &b.edge(e).unwrap().geometry().shape else {
            panic!("no curve");
        };
        d.split_edge(e, interval.mid()).unwrap();
    }
    if turned {
        d.transform(
            &scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0), PI).unwrap(),
            &Document::default(),
        )
        .unwrap();
    }
    (finish(d), lines.len())
}

/// A run whose faces' pcurves cannot be written leaves the body as it was, to the bit: every
/// record, id and order of fins. The wall's circles have no exact pcurve on a NURBS wall
/// (`NeedsFit`), and the turned bar's lines run down, so their run turns them over first. The
/// run is a seam (one face twice), or lies between the net and a face written without fault. The
/// faces are written in the order of their ids: with the net on the last wall the good face is
/// written before the net's refusal, and is put back.
#[test]
fn a_run_that_cannot_be_written_leaves_the_body_as_it_was() {
    for (n, last, lines) in [(1, false, 1), (3, false, 2), (3, true, 2)] {
        let (b, cut) = cut_net_bar(n, last, true);
        assert_eq!(cut, lines);
        let was = records(&b);
        let m = with_cx(|cx| scx_stitch::join_lines(&b, cx)).unwrap();
        let left = &m.report.left;
        assert_eq!(left.len(), lines, "{n}: {left:?}");
        assert!(
            left.iter().all(|l| matches!(
                l,
                scx_stitch::MergeLeft::Lines {
                    why: scx_stitch::NotOneLine::Pcurves(PcurveWriteError::NeedsFit { .. }),
                    ..
                }
            )),
            "{n}: {left:?}"
        );
        assert!(m.report.edges.is_empty(), "{n}");
        assert_eq!(records(&m.done.body), was, "{n}");
        assert_contract(&m.done.body, "left as it was");
    }
}

/// A bar whose wall is the exact NURBS image of its cylinder over the wall's own box: a
/// surface whose domain ends where the face does.
fn nurbs_bar(z0: f64, h: f64) -> Brep {
    let b = bar(z0, h);
    let mut d = b.edit();
    for f in b.faces() {
        if let Surface::Cylinder(_) = f.surface() {
            // u is arc length on the radius 2 (the box's ends are a rounding past a turn)
            let v = f.uv_box().unwrap().y_interval();
            let over =
                scx_num::extent2d::Extent2d::from_bounds(0.0, v.min(), 4.0 * PI, v.max()).unwrap();
            // the wall closes round: its u periodic, as the cylinder's
            let n = f.surface().to_nurbs(&over).unwrap().with_periods();
            d.edit_face(f.id(), |rec| {
                rec.surface = Surface::Nurbs(std::sync::Arc::new(n));
            });
        }
    }
    d.finish(&Document::default()).unwrap().0
}

/// Row `PT64b`, the pin's domain growth: the stacked bars with NURBS walls, each wall's
/// surface ending at its own face. The upper wall lies past the lower wall's surface, which
/// grows along the axis to hold it (degree 1 there: 100 heights each way) and is proved not
/// to fold: the pair is proved one surface (before the growth it was left `Outside`). The
/// move itself waits on the pcurve writer: the upper wall's circles have no exact pcurve on
/// a NURBS wall, and fitting one is the fitted writer's (`NeedsFit`), so the face is left
/// with that reason and the body is unchanged (the lower wall keeps its own surface).
#[test]
fn two_stacked_nurbs_bars_are_proved_one_surface_by_growing_the_lower_wall() {
    let (a, b) = (nurbs_bar(0.0, 1.0), nurbs_bar(1.0, 1.5));
    let top = |x: &Brep, z: f64| {
        x.faces()
            .position(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && (f.bounding_box().unwrap().mid().z - z).abs() < 1e-9
            })
            .unwrap()
    };
    let (ia, ib) = (top(&a, 1.0), top(&b, 1.0));
    let (sa, sb) = (explode(&a, |_| false), explode(&b, |_| false));
    let sheets: Vec<&Brep> = sa
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != ia)
        .map(|(_, s)| s)
        .chain(
            sb.iter()
                .enumerate()
                .filter(|&(i, _)| i != ib)
                .map(|(_, s)| s),
        )
        .collect();
    let two = run(&sheets).unwrap().done.body;
    assert_eq!(two.faces().count(), 4);
    let m = merged(&two, &all_faces(&two));
    let [scx_stitch::MergeLeft::Surfaces { why, .. }] = m.report.left.as_slice() else {
        panic!("{:?}", m.report);
    };
    assert!(
        matches!(
            why,
            scx_stitch::NotOneSurface::Pcurves(PcurveWriteError::NeedsFit { .. })
        ),
        "{why:?}"
    );
    assert!(m.report.covered.is_empty());
    let walls = |x: &Brep| -> Vec<Surface> {
        x.faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .map(|f| f.surface().clone())
            .collect()
    };
    assert_eq!(walls(&m.done.body), walls(&two));
}

/// A block of n steps is a body of 6 n^2 faces on six planes, each face on its own frame:
/// merged, it is the six-faced block, whatever the sizes.
#[test]
fn a_subdivided_block_merges_back_to_six_faces() {
    for (seed, n) in [(0, 2), (0, 3), (0, 5), (1, 3), (2, 3), (3, 2)] {
        let b = solid(Kind::Block, seed, n);
        let m = merged(&b, &all_faces(&b));
        let out = &m.done.body;
        let what = format!("block seed {seed} steps {n}");
        assert_eq!(counts(out), [2, 6, 12, 8], "{what} {:?}", m.report);
        close(vol(out), vol(&b), &what);
        close(surface_area(out), surface_area(&b), &what);
        outward(
            out,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_contract(out, &what);
        if seed == 0 {
            close(vol(out), 1.0, &what);
            close(surface_area(out), 6.0, &what);
        }
    }
}

/// Merging keeps every recipe the same solid: the volume and area of the source, the
/// outward certificate, the contract, and no more faces than it had.
#[test]
fn merging_keeps_every_recipe_the_same_solid() {
    for (kind, n) in [
        (Kind::Prism, 2),
        (Kind::Cylinder, 3),
        (Kind::Cylinder, 7),
        (Kind::Cone, 4),
        (Kind::Sphere, 4),
        (Kind::Torus, 3),
        (Kind::Holed, 2),
        (Kind::Cavity, 1),
        (Kind::Cavity, 3),
    ] {
        let b = solid(kind, 0, n);
        let what = format!("{kind:?} {n}");
        let m = merged(&b, &all_faces(&b));
        let out = &m.done.body;
        assert!(out.faces().count() <= b.faces().count(), "{what}");
        assert_eq!(out.regions().count(), b.regions().count(), "{what}");
        close(vol(out), vol(&b), &what);
        close(surface_area(out), surface_area(&b), &what);
        outward(
            out,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_contract(out, &what);
    }
}

/// The two boxes built from their sheets in any order merge to the same bits.
#[test]
fn merging_is_the_same_whatever_the_order() {
    let (a, b) = (block_at(0.0), block_at(1.0));
    let (ia, ib) = (wall(&a, 0, 1.0, true), wall(&b, 0, 1.0, false));
    let mut sheets = explode(&a, |_| false);
    sheets.remove(ia);
    let mut sb = explode(&b, |_| false);
    sb.remove(ib);
    sheets.extend(sb);
    let build = |order: &[usize]| {
        let refs: Vec<&Brep> = order.iter().map(|&i| &sheets[i]).collect();
        let two = run(&refs).unwrap().done.body;
        merged(&two, &all_faces(&two)).done.body
    };
    let n = sheets.len();
    let first = geometry(&build(&(0..n).collect::<Vec<_>>()));
    for seed in 1..6 {
        assert_eq!(geometry(&build(&shuffled(n, seed))), first, "seed {seed}");
    }
}

#[test]
fn a_face_the_body_does_not_hold_is_refused() {
    let b = block_at(0.0);
    let f = FaceId::from_raw(99);
    assert_eq!(
        with_cx(|cx| merge_faces(&b, &[f], cx)).unwrap_err(),
        StitchError::Refused(StitchRefusal::NoSuchFace { face: f })
    );
}

/// The plane ring `r0 < r < r1` in `z = 0` cut along the +x ray: one face whose loop runs
/// the outer arc from angle 0 to `2 pi - cut`, the cut's line in, the inner arc back, and the
/// cut's line out (the 12-06 PF1467 case, its ruled strip continuing a cylinder's top).
fn cut_ring(r0: f64, r1: f64, cut: f64) -> Brep {
    use scx_brep::{Draft, EdgeUse, LoopRecord, RegionId, UseGeom};
    use scx_curve::Circle;
    use scx_num::vector2d::Point2;
    let doc = Document::default();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let circle =
        |r: f64| Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
    let end = 2.0 * PI - cut;
    let at = |r: f64, t: f64| circle(r).point(t);
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let [p0, p1, q0, q1] = [at(r1, 0.0), at(r1, end), at(r0, 0.0), at(r0, end)]
        .map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let mut edge = |curve: Curve, hi: f64, ends| {
        d.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve,
                interval: Extent1d::new(0.0, hi).unwrap(),
            },
            ends,
        ))
        .unwrap()
    };
    let line = |p: Point3, q: Point3| Curve::Line(Line::new(p, q - p).unwrap());
    let outer = edge(circle(r1), end, [p0, p1]);
    let inward = edge(line(at(r1, end), at(r0, end)), 1.0, [p1, q1]);
    let inner = edge(circle(r0), end, [q0, q1]);
    let outward = edge(line(at(r0, 0.0), at(r1, 0.0)), 1.0, [q0, p0]);
    let uses = [
        (outer, Sense::Forward),
        (inward, Sense::Forward),
        (inner, Sense::Reversed),
        (outward, Sense::Forward),
    ]
    .map(|(e, s)| EdgeUse::new(e, s, UseGeom::Point(Point2::ORIGIN)))
    .to_vec();
    let f = d
        .add_face(FaceRecord::new(
            Surface::Plane(Plane::new(frame)),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    finish(d)
}

/// The ring cut along a line is sewn into one face (PF1467, the pin's `StitchFaces` within
/// one face): its two cut vertex pairs are one vertex each, and its two cut edges, joined, are
/// a slit the one face uses twice at one place of the plane, so the join is taken out (PF3689)
/// and the face runs on across the cut: its loops are the two circles, area pi (r1^2 - r0^2),
/// closed form.
#[test]
fn a_ring_cut_along_a_line_is_sewn_into_one_face_across_the_cut() {
    let zone = 1.0e-5;
    // A cut exactly closed, one within coincidence, and one within the rig case's gap only.
    for (cut, gap) in [
        (0.0, None),
        (0.3 * zone / 15.0, None),
        (1.0e-4 / 15.0, Some(3.12e-4)),
    ] {
        let ring = cut_ring(10.0, 15.0, cut);
        assert_eq!(open_edges(&ring).len(), 4);
        let s = with_cx(|cx| match gap {
            None => sew(&ring, Want::Closed, cx),
            Some(g) => scx_stitch::sew_within(&ring, Length::from_mm(g), Want::Closed, cx),
        })
        .unwrap_or_else(|e| panic!("cut {cut}: {e:?}"));
        let b = &s.done.body;
        assert_eq!(counts(b), [1, 1, 2, 2], "cut {cut}");
        assert_eq!(s.open.len(), 2, "cut {cut}: the two circles");
        assert!(b.edges().all(|e| e.fins().len() == 1), "cut {cut}");
        assert!(
            b.edges().all(|e| matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )),
            "cut {cut}"
        );
        let f = b.faces().next().unwrap();
        assert_eq!(f.loops().count(), 2, "cut {cut}: the outside and the hole");
        assert_eq!(s.report.identified.len(), 2, "cut {cut}");
        assert!(
            s.report.joined.is_empty(),
            "cut {cut}: the join is taken out"
        );
        close(surface_area(b), PI * (225.0 - 100.0), "ring area");
        // A sheet: the check's stitched scope (the contract is a solid's).
        let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Stitched)).unwrap();
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "cut {cut}: {found:?}"
        );
    }
}

/// A sheet whose own cut is beyond coincidence is left as it is: nothing of one sheet is
/// identified past its reach.
#[test]
fn a_ring_cut_wider_than_coincidence_is_left_open() {
    let ring = cut_ring(10.0, 15.0, 1.0e-3);
    let s = with_cx(|cx| sew(&ring, Want::Sheets, cx)).unwrap();
    assert_eq!(counts(&s.done.body), [1, 1, 4, 4]);
    assert_eq!(s.open.len(), 4);
    assert!(s.report.identified.is_empty() && s.report.joined.is_empty());
}

/// Each sheet's own pass runs before the sheets are stitched, the second sheet's too: its
/// merged vertices are named in the result's ids, under its operand, and its cut is taken out
/// (PF3689): each ring one face bounded by its two circles.
#[test]
fn each_sheets_own_cut_is_sewn_and_named_in_the_result() {
    let (a, b) = (cut_ring(10.0, 15.0, 0.0), cut_ring(20.0, 25.0, 0.0));
    let s = with_cx(|cx| stitch(&[&a, &b], Want::Sheets, cx)).unwrap();
    let body = &s.done.body;
    assert_eq!(counts(body), [2, 2, 4, 4]);
    assert_eq!(s.report.identified.len(), 4);
    for (k, id) in s.report.identified.iter().enumerate() {
        let operand = Operand::from_raw(u32::from(k >= 2));
        assert!(id.members.iter().all(|m| m.0 == operand), "{id:?}");
        assert_eq!(id.members.len(), 2);
        assert!(body.vertex(id.vertex).is_some());
    }
    assert!(s.report.joined.is_empty());
    assert!(body.faces().all(|f| f.loops().count() == 2));
    close(
        surface_area(body),
        PI * (225.0 - 100.0 + 625.0 - 400.0),
        "two rings",
    );
}

/// The square `[0, 10]²` in `z = 0` slit from the middle of its right side, `(10, 5)`, to
/// its centre `(5, 5)` and back along the same line: the side's two halves end at two
/// vertices at `(10, 5)`, and the slit's two edges meet at one vertex at the centre, its tip.
fn slit_square() -> Brep {
    use scx_brep::{Draft, EdgeUse, LoopRecord, RegionId, UseGeom};
    use scx_num::vector2d::Point2;
    let doc = Document::default();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    // the loop's corners in order: the side's upper half, round the square, the lower half,
    // in along the slit to its tip, and out again
    let pts = [
        p(10.0, 5.0),
        p(10.0, 10.0),
        p(0.0, 10.0),
        p(0.0, 0.0),
        p(10.0, 0.0),
    ];
    let mut vs: Vec<_> = pts
        .iter()
        .map(|&q| d.add_vertex(VertexRecord::new(q)).unwrap())
        .collect();
    let lower = d.add_vertex(VertexRecord::new(p(10.0, 5.0))).unwrap();
    let tip = d.add_vertex(VertexRecord::new(p(5.0, 5.0))).unwrap();
    vs.extend([lower, tip]);
    let at = [
        pts[0],
        pts[1],
        pts[2],
        pts[3],
        pts[4],
        p(10.0, 5.0),
        p(5.0, 5.0),
    ];
    let uses = (0..7)
        .map(|i| {
            let (a, b) = (at[i], at[(i + 1) % 7]);
            let e = d
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(Line::new(a, b - a).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [vs[i], vs[(i + 1) % 7]],
                ))
                .unwrap();
            EdgeUse::new(e, Sense::Forward, UseGeom::Point(Point2::ORIGIN))
        })
        .collect();
    let f = d
        .add_face(FaceRecord::new(
            Surface::Plane(Plane::new(frame)),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    finish(d)
}

/// A slit cut into a sheet to an inner tip and sewn back (a review finding on PR 13): the
/// join is taken out of the face, and the tip, then on no edge, goes with it, so the sheet
/// finishes as the whole square, its loop the five edges round it, area 100.
#[test]
fn a_slit_sewn_back_to_its_tip_leaves_no_loose_vertex() {
    let sheet = slit_square();
    assert_eq!(open_edges(&sheet).len(), 7);
    let s = with_cx(|cx| sew(&sheet, Want::Sheets, cx)).unwrap_or_else(|e| panic!("{e:?}"));
    let b = &s.done.body;
    assert_eq!(counts(b), [1, 1, 5, 5]);
    assert!(s.report.joined.is_empty());
    assert_eq!(s.report.identified.len(), 1);
    assert!(b.vertex(s.report.identified[0].vertex).is_some());
    assert!(
        b.vertices()
            .all(|v| v.point().distance(Point3::new(5.0, 5.0, 0.0)) > 1.0)
    );
    close(surface_area(b), 100.0, "square area");
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Stitched)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

/// The square `[0, 10]²` in `z = 0` with its corner at `(10, 0)` cut by a short edge from
/// `(10, 0)` to `(10, d)`, a 200-degree arc bulging out of the square: `1.77 d` long, its
/// farthest point `d / sin(100 deg)` from either end. (A line that short is no edge a
/// finished body holds: shorter than the zone.)
fn notched_square(d: f64) -> Brep {
    use scx_brep::{Draft, EdgeUse, LoopRecord, RegionId, UseGeom};
    use scx_curve::Circle;
    use scx_num::vector2d::Point2;
    let doc = Document::default();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, d, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let mut dr = Draft::new();
    let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs = pts.map(|p| dr.add_vertex(VertexRecord::new(p)).unwrap());
    let line = |p: Point3, q: Point3| (Curve::Line(Line::new(p, q - p).unwrap()), 1.0);
    let half = 100.0_f64.to_radians();
    // Centre off the chord's middle, out of the square, so the arc runs -100..100 degrees.
    let r = 0.5 * d / scx_num::fmath::sin(half);
    let c = Point3::new(10.0 - r * scx_num::fmath::cos(half), 0.5 * d, 0.0);
    let circle = Circle::new(
        Frame::new(c, z, x).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    );
    let arc = Curve::Circle(circle.unwrap());
    let mut uses = Vec::new();
    for k in 0..5 {
        let (curve, interval) = if k == 1 {
            (arc.clone(), Extent1d::new(-half, half).unwrap())
        } else {
            let (c, hi) = line(pts[k], pts[(k + 1) % 5]);
            (c, Extent1d::new(0.0, hi).unwrap())
        };
        let e = dr
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve { curve, interval },
                [vs[k], vs[(k + 1) % 5]],
            ))
            .unwrap();
        uses.push(EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Point(Point2::ORIGIN),
        ));
    }
    let f = dr
        .add_face(FaceRecord::new(
            Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap())),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    dr.write_pcurves(f, &doc).unwrap();
    finish(dr)
}

/// A sheet's own open edge shorter than twice the distance of its ends, which lie within
/// coincidence, is squeezed away (the pin's `glue_or_squeeze`, squeeze on in
/// `StitchIntoSolid` and `StitchFaces`; before, scx glued it into a loop at one vertex):
/// its ends are one vertex, the square keeps four edges and its area 100 (closed form), and
/// the check finds nothing.
#[test]
fn a_sheets_own_short_open_edge_is_squeezed_into_one_vertex() {
    let zone = 1.0e-5;
    let sq = notched_square(0.9 * zone);
    assert_eq!(counts(&sq), [1, 1, 5, 5]);
    let s = with_cx(|cx| sew(&sq, Want::Sheets, cx)).unwrap();
    let b = &s.done.body;
    assert_eq!(counts(b), [1, 1, 4, 4]);
    assert_eq!(s.open.len(), 4);
    assert_eq!(s.report.identified.len(), 1);
    assert!(s.report.joined.is_empty());
    close(surface_area(b), 100.0, "square area");
    // The arc lies within the zone of either end: no raise.
    assert!(b.vertices().all(|v| v.accuracy().is_none()));
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Stitched)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

/// A squeezed arc that bulges past its ends' distance grows the merged vertex's accuracy to
/// its farthest point, the arc's diameter `d / sin(100 deg)` from either end (closed form;
/// the certified enclosure is at least that and a little more).
#[test]
fn a_squeezed_arc_grows_the_vertex_to_its_farthest_point() {
    let zone = 1.0e-5;
    let d = 0.995 * zone;
    let far = d / scx_num::fmath::sin(100.0_f64.to_radians());
    assert!(far > zone);
    let sq = notched_square(d);
    let s = with_cx(|cx| sew(&sq, Want::Sheets, cx)).unwrap();
    let b = &s.done.body;
    assert_eq!(counts(b), [1, 1, 4, 4]);
    let raised: Vec<f64> = b
        .vertices()
        .filter_map(|v| v.accuracy().map(|r| r.acc.length().mm()))
        .collect();
    assert_eq!(raised.len(), 1, "{raised:?}");
    assert!(
        (far..=1.3 * far).contains(&raised[0]),
        "{raised:?} vs {far}"
    );
    close(surface_area(b), 100.0, "square area");
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Stitched)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}

/// A body of loose sheets, one piece a face and each piece's ids above the last's, sewn: every
/// name the lineage, the report and `inputs` give of a piece's entity is the input body's
/// entity of that piece.
#[test]
fn a_sewn_pieces_names_are_the_input_bodys_entities_of_that_piece() {
    for (kind, n) in [(Kind::Torus, 3), (Kind::Holed, 2), (Kind::Cylinder, 3)] {
        let what = format!("{kind:?} {n}");
        let body = solid(kind, 0, n);
        let order: Vec<usize> = (0..body.faces().count()).collect();
        let g = loose(&body, &order);
        let sewn =
            with_cx(|cx| sew(&g, Want::Solid, cx)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!(sewn.pieces.len() > 2, "{what}");
        // Each piece's faces, edges and vertices in the input body.
        let of = |op: Operand| {
            let faces = &sewn.pieces[usize::try_from(op.raw()).unwrap()];
            let edges: Vec<EdgeId> = faces
                .iter()
                .flat_map(|&f| g.face(f).unwrap().uses().map(|u| u.record().edge))
                .collect();
            let vertices: Vec<_> = edges
                .iter()
                .flat_map(|&e| g.edge(e).unwrap().geometry().ends)
                .collect();
            (faces.clone(), edges, vertices)
        };
        let holds = |op: Operand, e: Entity| {
            let (faces, edges, vertices) = of(op);
            match e {
                Entity::Face(f) => faces.contains(&f),
                Entity::Edge(x) => edges.contains(&x),
                Entity::Vertex(v) => vertices.contains(&v),
                Entity::Shell(_) | Entity::Region(_) => true,
            }
        };
        let c = &sewn.done.changes;
        let origins = c
            .faces
            .created
            .iter()
            .map(|(_, o)| o)
            .chain(c.edges.created.iter().map(|(_, o)| o))
            .chain(c.vertices.created.iter().map(|(_, o)| o))
            .flat_map(|o| o.iter().copied());
        let mut named = 0;
        for o in origins {
            if let Origin::Operand(op, e) = o {
                assert!(holds(op, e), "{what}: {op:?} {e:?}");
                named += 1;
            }
        }
        assert!(named > 0, "{what}");
        for i in &sewn.report.identified {
            for &(op, v) in &i.members {
                assert!(holds(op, Entity::Vertex(v)), "{what}: member {op:?} {v:?}");
            }
        }
        for &e in sewn.inputs.values() {
            assert!(g.edge(e).is_some(), "{what}: input {e:?}");
        }
    }
}

/// A 10 mm square beside a lens of two half circles 0.05 mm across, one body of two pieces
/// with the ids of their vertices and edges mixed: the lens's are vertices 1 and 4 and edges 2
/// and 5 of the body, the second piece's first and second.
fn square_and_lens() -> Brep {
    use scx_brep::{Draft, EdgeUse, LoopRecord, RegionId, UseGeom};
    use scx_curve::Circle;
    use scx_num::vector2d::Point2;
    let doc = Document::default();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let r = 0.025;
    let c = Point3::new(50.0, 0.0, 0.0);
    let mut dr = Draft::new();
    let vs = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(c.x + r, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(c.x - r, 0.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let ids = vs.map(|p| dr.add_vertex(VertexRecord::new(p)).unwrap());
    let circle = Circle::new(
        Frame::new(c, z, x).unwrap(),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let line = |a: usize, b: usize| {
        let curve = Curve::Line(Line::new(vs[a], vs[b] - vs[a]).unwrap());
        (curve, Extent1d::new(0.0, 1.0).unwrap(), [ids[a], ids[b]])
    };
    let arc = |from: f64, a: usize, b: usize| {
        let turn = Extent1d::new(from, from + PI).unwrap();
        (Curve::Circle(circle), turn, [ids[a], ids[b]])
    };
    let edges = [
        line(0, 2),
        line(2, 3),
        arc(0.0, 1, 4),
        line(3, 5),
        line(5, 0),
        arc(PI, 4, 1),
    ]
    .map(|(curve, interval, ends)| {
        dr.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    });
    for around in [&[0, 1, 3, 4][..], &[2, 5]] {
        let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let uses = around
            .iter()
            .map(|&k| EdgeUse::new(edges[k], Sense::Forward, UseGeom::Point(Point2::ORIGIN)))
            .collect();
        let f = dr
            .add_face(FaceRecord::new(
                Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap())),
                [shell, shell],
                vec![LoopRecord::new(uses)],
            ))
            .unwrap();
        dr.write_pcurves(f, &doc).unwrap();
    }
    finish(dr)
}

/// A refusal on a piece after the first names the input body's vertices, and that piece: the
/// lens's two ends lie within the gap and both its edges are short, so neither can be squeezed
/// away. The piece numbers the two 0 and 1, which in the body are the square's first corner and
/// one end of the lens.
#[test]
fn a_refusal_on_a_later_piece_names_the_input_bodys_vertices() {
    let body = square_and_lens();
    let e = with_cx(|cx| scx_stitch::sew_within(&body, Length::from_mm(0.1), Want::Sheets, cx))
        .unwrap_err();
    let StitchError::Refused(StitchRefusal::VerticesWithinCoincidence { operand, vertices }) = e
    else {
        panic!("{e:?}");
    };
    assert_eq!(operand, Operand::from_raw(1));
    assert_eq!(
        vertices.map(|v| body.vertex(v).unwrap().point()),
        [Point3::new(50.025, 0.0, 0.0), Point3::new(49.975, 0.0, 0.0)]
    );
}
