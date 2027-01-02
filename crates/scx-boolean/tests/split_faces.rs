// Written for solidcorex. Apache-2.0.
//! [`split_faces`] (`BO15b`) judged against closed forms: each asked face's pieces cover it
//! (their areas add to the face's, each against its closed form), the body's volume is
//! unchanged, a tool that ends inside a face is refused as stopping short when nothing is
//! split, and one pass of several tools gives the faces that one tool at a time gives
//! (the pin's way, `O/split.rs:282`), with the work of both counted. Each new edge names
//! the tools that made it (`BO15c`), and tools whose cuts are one stretch make one edge,
//! while a part-way overlap is refused. No answer is read
//! from the pin; its `faces_by_a_plane`, `faces_by_two_planes_in_turn`,
//! `faces_missed_by_the_tool`, `bad_asks_are_refused`, `the_body_stays_as_it_was` and
//! `a_tool_that_ends_inside_a_face_stops_short` are ported.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{BooleanError, BooleanRefusal, SplitRefusal, Tool, split, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceId, FaceRecord, Operand,
    Origin, RegionId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, Torus};
use scx_testkit::bodies::made::{block, cone, cylinder};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &doc).unwrap().body
}

fn rod(doc: Document) -> Brep {
    cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

type Res = Result<Done<scx_boolean::NoItems>, BooleanError>;

fn cut(body: &Brep, faces: &[FaceId], tools: &[Tool<'_>]) -> Res {
    run(|cx| split_faces(body, faces, tools, cx))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-6 * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

fn all_faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The face of `b` whose every vertex has coordinate `axis` at `at`.
fn face_at(b: &Brep, axis: usize, at: f64) -> FaceId {
    b.faces()
        .find(|f| {
            f.loops().all(|l| {
                l.uses().all(|u| {
                    let p = u.start().point();
                    ([p.x, p.y, p.z][axis] - at).abs() < 1e-9
                })
            })
        })
        .unwrap()
        .id()
}

/// The pieces of `f` in the result: its split's pieces, or itself.
fn pieces(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<FaceId> {
    done.changes
        .faces
        .split_of(f)
        .map_or_else(|| vec![f], |s| s.pieces.clone())
}

/// The areas of `f`'s pieces, ascending.
fn piece_areas(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<f64> {
    let mut a: Vec<f64> = pieces(done, f)
        .into_iter()
        .map(|p| area(&done.body, p))
        .collect();
    a.sort_by(f64::total_cmp);
    a
}

/// Each asked face's pieces cover it: their areas add to the face's in `body`; the
/// result's volume is the body's.
fn covers(body: &Brep, faces: &[FaceId], done: &Done<scx_boolean::NoItems>) {
    for &f in faces {
        let sum: f64 = piece_areas(done, f).iter().sum();
        close(sum, area(body, f));
    }
    close(volume(&done.body), volume(body));
}

fn want(areas: &mut [f64]) -> &[f64] {
    areas.sort_by(f64::total_cmp);
    areas
}

fn same(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "pieces {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        close(*g, *w);
    }
}

#[test]
fn a_top_face_by_two_crossing_planes() {
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let top = face_at(&body, 2, 10.0);
    let (x, y) = (
        plane([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 4.0, 0.0], [0.0, 1.0, 0.0]),
    );
    let done = cut(&body, &[top], &[Tool::Surface(&x), Tool::Surface(&y)]).unwrap();
    covers(&body, &[top], &done);
    same(
        &piece_areas(&done, top),
        want(&mut [12.0, 28.0, 18.0, 42.0]),
    );
    assert_eq!(done.body.faces().len(), 9);
}

#[test]
fn every_face_by_two_parallel_planes() {
    // The pin's `faces_by_two_planes_in_turn`: the cube's faces cut at x = 3 and x = 7.
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let all = all_faces(&body);
    let (p, q) = (
        plane([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([7.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    );
    let done = cut(&body, &all, &[Tool::Surface(&p), Tool::Surface(&q)]).unwrap();
    covers(&body, &all, &done);
    assert_eq!(done.body.faces().len(), 14);
    for f in [face_at(&body, 2, 0.0), face_at(&body, 1, 10.0)] {
        same(&piece_areas(&done, f), want(&mut [30.0, 40.0, 30.0]));
    }
    for f in [face_at(&body, 0, 0.0), face_at(&body, 0, 10.0)] {
        same(&piece_areas(&done, f), &[100.0]);
    }
}

#[test]
fn a_cylinder_by_planes_across_and_along() {
    let body = rod(Document::default());
    let all = all_faces(&body);
    // Across: two circles on the side, apart, each tool wholly to one side of the other.
    let (p, q) = (
        plane([0.0, 0.0, 3.0], [0.0, 0.0, 1.0]),
        plane([0.0, 0.0, 7.0], [0.0, 0.0, 1.0]),
    );
    let done = cut(&body, &all, &[Tool::Surface(&p), Tool::Surface(&q)]).unwrap();
    covers(&body, &all, &done);
    let side: f64 = 2.0 * PI * 5.0;
    let mut got: Vec<f64> = all.iter().flat_map(|&f| piece_areas(&done, f)).collect();
    got.sort_by(f64::total_cmp);
    same(
        &got,
        want(&mut [25.0 * PI, 25.0 * PI, 3.0 * side, 4.0 * side, 3.0 * side]),
    );
    // Along: two axial planes crossing on the caps' centres; the side's lines are apart.
    let (x, y) = (
        plane([0.0; 3], [1.0, 0.0, 0.0]),
        plane([0.0; 3], [0.0, 1.0, 0.0]),
    );
    let done = cut(&body, &all, &[Tool::Surface(&x), Tool::Surface(&y)]).unwrap();
    covers(&body, &all, &done);
    for cap in [face_at(&body, 2, 0.0), face_at(&body, 2, 10.0)] {
        same(&piece_areas(&done, cap), &[25.0 * PI / 4.0; 4]);
    }
}

#[test]
fn a_tool_that_misses_leaves_the_body_as_it_was() {
    // The pin's `faces_missed_by_the_tool` (it answers `None`).
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let far = plane([20.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = cut(&body, &all_faces(&body), &[Tool::Surface(&far)]).unwrap();
    assert!(done.changes.is_empty());
    assert_eq!(done.body.faces().len(), 6);
}

#[test]
fn the_body_stays_as_it_was() {
    let body = cuboid([0.0; 3], [10.0; 3], Document::default());
    let before = (body.faces().len(), body.edges().len(), volume(&body));
    let x = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let _ = cut(&body, &all_faces(&body), &[Tool::Surface(&x)]).unwrap();
    assert_eq!(
        (body.faces().len(), body.edges().len(), volume(&body)),
        before
    );
}

// ---------------------------------------------------------------------------------------
// Sheets.

/// A sheet of planar polygons, each listed anticlockwise about its normal; corners at the
/// same point are one vertex and sides between the same corners one edge.
fn sheet(polys: &[(&[[f64; 3]], [f64; 3])], doc: Document) -> (Brep, Vec<FaceId>) {
    let mut draft = Draft::new();
    let mut vertices: BTreeMap<[u64; 3], VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<([u64; 3], [u64; 3]), EdgeId> = BTreeMap::new();
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let mut faces = Vec::new();
    for &(corners, n) in polys {
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            for c in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(key(c)) {
                    let v = draft
                        .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                        .unwrap();
                    slot.insert(v);
                }
            }
            if let Some(&e) = edges.get(&(key(q), key(p))) {
                uses.push((e, Sense::Reversed));
                continue;
            }
            let (a, b) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = draft
                .add_edge(EdgeGeom::new(shape, [vertices[&key(p)], vertices[&key(q)]]))
                .unwrap();
            edges.insert((key(p), key(q)), e);
            uses.push((e, Sense::Forward));
        }
        let surface = plane(corners[0], n);
        let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        let f = draft
            .add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
        faces.push(f);
    }
    let (body, _) = draft.finish(&doc).unwrap();
    (body, faces)
}

/// The pin's strip: the plane x = 5 over y in [-1, 5], z in [-1, 11]. It runs into the
/// top and the bottom faces and ends half way across them, and crosses the face y = 0.
const STRIP: [[f64; 3]; 4] = [
    [5.0, -1.0, -1.0],
    [5.0, 5.0, -1.0],
    [5.0, 5.0, 11.0],
    [5.0, -1.0, 11.0],
];

#[test]
fn a_tool_that_ends_inside_a_face_stops_short() {
    // The pin's `a_tool_that_ends_inside_a_face_stops_short`.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let top = face_at(&body, 2, 10.0);
    let (strip, sf) = sheet(&[(&STRIP, [1.0, 0.0, 0.0])], doc);
    let tool = Tool::Sheet {
        sheet: &strip,
        facing: sf[0],
    };
    assert_eq!(
        cut(&body, &[top], &[tool]).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolStopsShort {
            tool: 0,
            face: top
        }))
    );
    // The tool is named by its place in the list: a plane that misses comes first.
    let far = plane([20.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    assert_eq!(
        cut(&body, &[top], &[Tool::Surface(&far), tool]).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolStopsShort {
            tool: 1,
            face: top
        }))
    );
    // Where it also crosses a face, that face is split, and its ends inside the top and
    // the bottom cut nothing.
    let all = all_faces(&body);
    let done = cut(&body, &all, &[tool]).unwrap();
    covers(&body, &all, &done);
    assert_eq!(done.body.faces().len(), 7);
    same(&piece_areas(&done, face_at(&body, 1, 0.0)), &[50.0, 50.0]);
    same(&piece_areas(&done, top), &[100.0]);
    // A cut it ends on is reached: the strip ends on the plane y = 5's cut of the top.
    let y = plane([0.0, 5.0, 0.0], [0.0, 1.0, 0.0]);
    let done = cut(&body, &[top], &[tool, Tool::Surface(&y)]).unwrap();
    covers(&body, &[top], &done);
    same(&piece_areas(&done, top), want(&mut [25.0, 25.0, 50.0]));
}

#[test]
fn refusals() {
    // The pin's `bad_asks_are_refused`.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let x = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let one = [Tool::Surface(&x)];
    let top = face_at(&body, 2, 10.0);
    let refused = |c| BooleanError::Refused(BooleanRefusal::Split(c));
    assert_eq!(
        cut(&body, &[], &one).unwrap_err(),
        refused(SplitRefusal::NoFaces)
    );
    assert_eq!(
        cut(&body, &[top], &[]).unwrap_err(),
        refused(SplitRefusal::NoTools)
    );
    assert_eq!(
        cut(&body, &[top, top], &one).unwrap_err(),
        refused(SplitRefusal::FaceTwice(top))
    );
    let missing = FaceId::from_raw(999);
    assert_eq!(
        cut(&body, &[missing], &one).unwrap_err(),
        refused(SplitRefusal::NotBodyFace(missing))
    );
    let other = cuboid([20.0; 3], [30.0; 3], doc);
    let of = all_faces(&other)[0];
    assert_eq!(
        cut(
            &body,
            &[top],
            &[Tool::Sheet {
                sheet: &other,
                facing: of
            }]
        )
        .unwrap_err(),
        refused(SplitRefusal::NotSheet)
    );
}

#[test]
fn a_top_face_by_a_ring_torus() {
    // A ring torus R 5, r 1 about z, centred on the top z = 0 of a box: it cuts the top along
    // its two equators, radii 4 and 6: a disc, an annulus and the rest. The pin's `cut_face`
    // takes a torus tool through its one surface/surface intersection.
    let doc = Document::default();
    let body = cuboid([-10.0, -10.0, -10.0], [10.0, 10.0, 0.0], doc);
    let top = face_at(&body, 2, 0.0);
    let ring = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(5.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let done = cut(&body, &[top], &[Tool::Surface(&ring)]).unwrap();
    covers(&body, &[top], &done);
    same(
        &piece_areas(&done, top),
        want(&mut [16.0 * PI, 20.0 * PI, 400.0 - 36.0 * PI]),
    );
}

#[test]
fn crossings_on_a_curved_face() {
    // The side of the cylinder by the plane z = 5 (a circle) and the plane x = 0 (two
    // lines): they cross at (0, +-5, 5), in closed form, the side in four quarters of
    // 25 pi, each cap in halves of 25 pi / 2.
    let body = rod(Document::default());
    let all = all_faces(&body);
    let (z, x) = (
        plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]),
        plane([0.0; 3], [1.0, 0.0, 0.0]),
    );
    let done = cut(&body, &all, &[Tool::Surface(&z), Tool::Surface(&x)]).unwrap();
    covers(&body, &all, &done);
    for cap in [face_at(&body, 2, 0.0), face_at(&body, 2, 10.0)] {
        same(&piece_areas(&done, cap), &[12.5 * PI; 2]);
    }
    // Each piece of the side lies in one quarter: z wholly at or below 5 or at or above,
    // x wholly at or left of 0 or at or right. (Stage 5 may leave a quarter that runs over
    // the side's seam as two faces; their areas still add up.)
    let side = all
        .iter()
        .copied()
        .find(|&f| !matches!(body.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    for p in pieces(&done, side) {
        let corners: Vec<Point3> = done
            .body
            .face(p)
            .unwrap()
            .loops()
            .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
            .collect();
        let one = |v: &dyn Fn(&Point3) -> f64| {
            corners.iter().all(|c| v(c) <= 1e-9) || corners.iter().all(|c| v(c) >= -1e-9)
        };
        assert!(one(&|c| c.z - 5.0) && one(&|c| c.x), "{corners:?}");
    }
}

/// The tools (by operand: tool `i` is `i + 1`) a new edge's origins name, ascending.
fn tools_of(done: &Done<scx_boolean::NoItems>, e: EdgeId) -> Vec<u32> {
    let Some(origins) = done.changes.edges.origins(e) else {
        return Vec::new();
    };
    let mut out: Vec<u32> = origins
        .iter()
        .filter_map(|o| match *o {
            Origin::Operand(op, Entity::Face(_)) => Some(op.raw()),
            _ => None,
        })
        .collect();
    out.dedup();
    out
}

/// The point half way along an edge of the result.
fn mid_of(done: &Done<scx_boolean::NoItems>, e: EdgeId) -> Point3 {
    let edge = done.body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
        panic!("a cut is a curve");
    };
    curve.point(0.5 * (interval.min() + interval.max()))
}

/// Each edge of the result some tool made, with the tools it names.
fn made(done: &Done<scx_boolean::NoItems>) -> Vec<(EdgeId, Vec<u32>)> {
    done.body
        .edges()
        .map(|e| (e.id(), tools_of(done, e.id())))
        .filter(|(_, t)| !t.is_empty())
        .collect()
}

#[test]
fn each_cut_names_the_tool_that_made_it() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let top = face_at(&body, 2, 10.0);
    let (x, y) = (
        plane([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 4.0, 0.0], [0.0, 1.0, 0.0]),
    );
    let done = cut(&body, &[top], &[Tool::Surface(&x), Tool::Surface(&y)]).unwrap();
    let cuts = made(&done);
    // Each plane's cut, parted where the other crosses it: two edges each.
    assert_eq!(cuts.len(), 4, "{cuts:?}");
    for (e, tools) in &cuts {
        let m = mid_of(&done, *e);
        match tools.as_slice() {
            [1] => close(m.x, 3.0),
            [2] => close(m.y, 4.0),
            other => panic!("edge {e:?} names {other:?}"),
        }
        // Each is also a part of the top face.
        let origins = done.changes.edges.origins(*e).unwrap();
        assert!(origins.contains(Origin::Face(top)), "{origins:?}");
    }
    // The vertex where they cross is made by both; those on the top's edges by one, and
    // pieces of the edge besides.
    let mut crossing = 0;
    for v in done.body.vertices() {
        let Some(origins) = done.changes.vertices.origins(v.id()) else {
            continue;
        };
        let ops: Vec<u32> = origins
            .iter()
            .filter_map(|o| match *o {
                Origin::Operand(op, _) => Some(op.raw()),
                _ => None,
            })
            .collect();
        if ops == [1, 2] {
            crossing += 1;
            let p = v.point();
            close(p.x, 3.0);
            close(p.y, 4.0);
        } else {
            assert_eq!(ops.len(), 1, "{origins:?}");
            assert!(
                origins.iter().any(|o| matches!(o, Origin::Edge(_))),
                "{origins:?}"
            );
        }
    }
    assert_eq!(crossing, 1);
    // A sheet's cut names the sheet's face it lies on.
    let (strip, sf) = sheet(&[(&STRIP, [1.0, 0.0, 0.0])], doc);
    let tool = Tool::Sheet {
        sheet: &strip,
        facing: sf[0],
    };
    let y5 = plane([0.0, 5.0, 0.0], [0.0, 1.0, 0.0]);
    let done = cut(&body, &[top], &[Tool::Surface(&y5), tool]).unwrap();
    let from_strip: Vec<EdgeId> = made(&done)
        .into_iter()
        .filter(|(_, t)| t == &[2])
        .map(|(e, _)| e)
        .collect();
    assert_eq!(from_strip.len(), 1);
    let origins = done.changes.edges.origins(from_strip[0]).unwrap();
    assert!(
        origins.contains(Origin::Operand(Operand::from_raw(2), Entity::Face(sf[0]))),
        "{origins:?}"
    );
    close(mid_of(&done, from_strip[0]).x, 5.0);
}

#[test]
fn tools_on_one_stretch_make_one_edge_of_both() {
    // x = 3 and y = 4 both cut the side along the line (3, 4, z): one edge, made by both.
    let doc = Document::default();
    let body = rod(doc);
    let side = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let (x, y) = (
        plane([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 4.0, 0.0], [0.0, 1.0, 0.0]),
    );
    let tools = [Tool::Surface(&x), Tool::Surface(&y)];
    let done = cut(&body, &[side], &tools).unwrap();
    covers(&body, &[side], &done);
    // The side parted at the angles of (3, 4), (3, -4) and (-3, 4); the piece across the
    // seam (angle 0) is two faces, as stage 5 leaves it (75 §13.70b).
    let a = |x: f64, y: f64| scx_num::fmath::atan2(y, x);
    let turns = [
        a(3.0, 4.0),
        -a(3.0, -4.0),
        a(-3.0, 4.0) - a(3.0, 4.0),
        2.0 * PI - (a(-3.0, 4.0) - a(3.0, -4.0)),
    ];
    let mut w: Vec<f64> = turns.iter().map(|t| t * 5.0 * 10.0).collect();
    same(&piece_areas(&done, side), want(&mut w));
    let cuts = made(&done);
    assert_eq!(cuts.len(), 3, "{cuts:?}");
    let both: Vec<_> = cuts.iter().filter(|(_, t)| t == &[1, 2]).collect();
    assert_eq!(both.len(), 1, "{cuts:?}");
    let m = mid_of(&done, both[0].0);
    close(m.x, 3.0);
    close(m.y, 4.0);
    // As one tool at a time gives it.
    let (seq, groups, _) = in_turn(&body, &[side], &tools);
    assert_eq!(done.body.faces().len(), seq.faces().len());
    let mut g: Vec<f64> = groups[0].iter().map(|&p| area(&seq, p)).collect();
    g.sort_by(f64::total_cmp);
    same(&piece_areas(&done, side), &g);
    // The same plane twice: one cut, made by both.
    let done = cut(&body, &[side], &[Tool::Surface(&x), Tool::Surface(&x)]).unwrap();
    covers(&body, &[side], &done);
    // Two regions, the one across the seam two faces.
    assert_eq!(pieces(&done, side).len(), 3);
    let cuts = made(&done);
    assert!(cuts.iter().all(|(_, t)| t == &[1, 2]), "{cuts:?}");
    assert_eq!(cuts.len(), 2);
}

/// PF2456: two tools whose cuts of a face share part of a stretch are merged as the pin's
/// `merge_curves_on_surface` merges a later curve onto the edge an earlier one made: each cut
/// is parted where the other ends inside it, and the shared stretch is one edge made by both.
#[test]
fn tools_sharing_part_of_a_stretch_share_one_edge() {
    // The strip's cut of the top runs from y = 0 to 5 along the plane x = 5's, which runs on
    // to y = 10; the inner strip's from y = 2 to 5, both its ends inside the plane's.
    const INNER: [[f64; 3]; 4] = [
        [5.0, 2.0, -1.0],
        [5.0, 5.0, -1.0],
        [5.0, 5.0, 11.0],
        [5.0, 2.0, 11.0],
    ];
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let top = face_at(&body, 2, 10.0);
    let x5 = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for (poly, spans) in [
        (&STRIP, [[0.0, 5.0], [5.0, 10.0]].as_slice()),
        (&INNER, &[[0.0, 2.0], [2.0, 5.0], [5.0, 10.0]]),
    ] {
        // The shared stretch is the piece before y = 5.
        let shared = spans.len() - 2;
        let (strip, sf) = sheet(&[(poly, [1.0, 0.0, 0.0])], doc);
        let tool = Tool::Sheet {
            sheet: &strip,
            facing: sf[0],
        };
        // Either order: the plane first, or the strip.
        for (tools, plane_op) in [
            ([Tool::Surface(&x5), tool], 1),
            ([tool, Tool::Surface(&x5)], 2),
        ] {
            let done = cut(&body, &[top], &tools).unwrap();
            covers(&body, &[top], &done);
            same(&piece_areas(&done, top), &[50.0, 50.0]);
            let mut cuts: Vec<(f64, f64, Vec<u32>)> = made(&done)
                .into_iter()
                .filter(|&(e, _)| (mid_of(&done, e).z - 10.0).abs() < 1e-9)
                .map(|(e, mut t)| {
                    t.sort_unstable();
                    let edge = done.body.edge(e).unwrap();
                    let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                        panic!("a cut is a curve");
                    };
                    let (p, q) = (curve.point(interval.min()).y, curve.point(interval.max()).y);
                    (p.min(q), p.max(q), t)
                })
                .collect();
            cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
            assert_eq!(cuts.len(), spans.len(), "{cuts:?}");
            for (n, (c, s)) in cuts.iter().zip(spans).enumerate() {
                close(c.0, s[0]);
                close(c.1, s[1]);
                let by = if n == shared {
                    vec![1, 2]
                } else {
                    vec![plane_op]
                };
                assert_eq!(c.2, by, "{cuts:?}");
            }
        }
    }
}

/// PF2809: tools stacked more than two deep on one stretch. The plane x = 5 crosses the top
/// from y = 0 to 10; three strips in it cut y in [2, 8], [4, 9] and [2, 4] (the last inside
/// the first from their shared end, its middle off the first's). Every stretch any of them
/// share is one edge naming each tool on it: [0, 2] the plane's, [2, 4] the plane's, the
/// first's and the third's, [4, 8] the plane's, the first's and the second's, [8, 9] the
/// plane's and the second's, [9, 10] the plane's. In every order of the tools.
#[test]
fn tools_stacked_on_one_stretch_share_one_edge_each() {
    let strip = |y0: f64, y1: f64| {
        [
            [5.0, y0, -1.0],
            [5.0, y1, -1.0],
            [5.0, y1, 11.0],
            [5.0, y0, 11.0],
        ]
    };
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let top = face_at(&body, 2, 10.0);
    let x5 = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let sheets: Vec<(Brep, Vec<FaceId>)> = [(2.0, 8.0), (4.0, 9.0), (2.0, 4.0)]
        .iter()
        .map(|&(a, b)| sheet(&[(&strip(a, b), [1.0, 0.0, 0.0])], doc))
        .collect();
    // By name: 0 the plane, 1..3 the strips; each span with the names on it.
    let spans: [([f64; 2], &[usize]); 5] = [
        ([0.0, 2.0], &[0]),
        ([2.0, 4.0], &[0, 1, 3]),
        ([4.0, 8.0], &[0, 1, 2]),
        ([8.0, 9.0], &[0, 2]),
        ([9.0, 10.0], &[0]),
    ];
    let named = |n: usize| -> Tool<'_> {
        if n == 0 {
            Tool::Surface(&x5)
        } else {
            let (b, f) = &sheets[n - 1];
            Tool::Sheet {
                sheet: b,
                facing: f[0],
            }
        }
    };
    for order in [
        [0, 1, 2, 3],
        [3, 2, 1, 0],
        [1, 3, 0, 2],
        [2, 0, 3, 1],
        [1, 2, 3, 0],
    ] {
        let tools: Vec<Tool<'_>> = order.iter().map(|&n| named(n)).collect();
        let done = cut(&body, &[top], &tools).unwrap();
        covers(&body, &[top], &done);
        same(&piece_areas(&done, top), &[50.0, 50.0]);
        let mut cuts: Vec<(f64, f64, Vec<u32>)> = made(&done)
            .into_iter()
            .filter(|&(e, _)| (mid_of(&done, e).z - 10.0).abs() < 1e-9)
            .map(|(e, mut t)| {
                t.sort_unstable();
                let edge = done.body.edge(e).unwrap();
                let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                    panic!("a cut is a curve");
                };
                let (p, q) = (curve.point(interval.min()).y, curve.point(interval.max()).y);
                (p.min(q), p.max(q), t)
            })
            .collect();
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(cuts.len(), spans.len(), "{order:?}: {cuts:?}");
        for (c, (s, names)) in cuts.iter().zip(&spans) {
            close(c.0, s[0]);
            close(c.1, s[1]);
            // Tool `order[k]` is operand k + 1.
            let mut by: Vec<u32> = names
                .iter()
                .map(|n| u32::try_from(order.iter().position(|o| o == n).unwrap() + 1).unwrap())
                .collect();
            by.sort_unstable();
            assert_eq!(c.2, by, "{order:?}: {cuts:?}");
        }
    }
}

// ---------------------------------------------------------------------------------------
// One pass against one tool at a time.

/// The pin's way: each tool in turn cuts the pieces the earlier ones left.
fn in_turn(body: &Brep, faces: &[FaceId], tools: &[Tool<'_>]) -> (Brep, Vec<Vec<FaceId>>, u64) {
    let mut now = body.clone();
    let mut groups: Vec<Vec<FaceId>> = faces.iter().map(|&f| vec![f]).collect();
    let mut work = 0;
    for t in tools {
        let asked: Vec<FaceId> = groups.iter().flatten().copied().collect();
        let done = cut(&now, &asked, std::slice::from_ref(t)).unwrap();
        work += done.report.work;
        for g in &mut groups {
            *g = g.iter().flat_map(|&f| pieces(&done, f)).collect();
        }
        now = done.body;
    }
    (now, groups, work)
}

#[test]
fn one_pass_matches_one_tool_at_a_time() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let rodb = rod(doc);
    let planes = [
        plane([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 4.0, 0.0], [0.0, 1.0, 0.0]),
        plane([7.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]),
        plane([0.0, 8.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    let off = [
        plane([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 2.0, 0.0], [0.0, 1.0, 0.0]),
        plane([0.0, 0.0, 6.0], [0.0, 0.0, 1.0]),
    ];
    let top = vec![face_at(&body, 2, 10.0)];
    let cases: [(&str, &Brep, Vec<FaceId>, &[Surface]); 6] = [
        ("cube top, x=3 y=4", &body, top.clone(), &planes[..2]),
        ("cube top, x=3 y=4 x=7", &body, top, &planes[..3]),
        (
            "cube all, x=3 y=4 x=7",
            &body,
            all_faces(&body),
            &planes[..3],
        ),
        ("cube all, five planes", &body, all_faces(&body), &planes),
        ("cylinder all, x=1 y=2", &rodb, all_faces(&rodb), &off[..2]),
        ("cylinder all, x=1 y=2 z=6", &rodb, all_faces(&rodb), &off),
    ];
    for (name, b, faces, ps) in cases {
        let tools: Vec<Tool<'_>> = ps.iter().map(Tool::Surface).collect();
        let one = cut(b, &faces, &tools).unwrap();
        covers(b, &faces, &one);
        let (seq, groups, seq_work) = in_turn(b, &faces, &tools);
        assert_eq!(one.body.faces().len(), seq.faces().len(), "{name}");
        for (f, g) in faces.iter().zip(&groups) {
            let mut a: Vec<f64> = g.iter().map(|&p| area(&seq, p)).collect();
            a.sort_by(f64::total_cmp);
            same(&piece_areas(&one, *f), &a);
        }
        // A sequence of BO15 splits cannot run (a split's walls body is not solids): each
        // tool's split of the body as it is, summed, is the least it would cost.
        let bo15: u64 = if b.regions().any(scx_brep::Region::is_solid) {
            tools
                .iter()
                .map(|t| run(|cx| split(b, t, cx)).map_or(0, |s| s.done.report.work))
                .sum()
        } else {
            0
        };
        eprintln!(
            "work {name}: one pass {}, one tool at a time {seq_work}, BO15 per tool {bo15}",
            one.report.work
        );
        assert!(one.report.work <= seq_work, "{name}");
    }
}

/// The vertical degree-1 NURBS patch in x = 4 over y, z in -5..15 (a NURBS tool, the
/// pin's `cut_face` on any surface's `sheet_on`), and the same patch stopping at y = 5.
fn upright_patch(y1: f64) -> Surface {
    let k = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = scx_nurbs_surface::Net::new(
        2,
        2,
        vec![
            [4.0, -5.0, -5.0],
            [4.0, -5.0, 15.0],
            [4.0, y1, -5.0],
            [4.0, y1, 15.0],
        ],
    )
    .unwrap();
    Surface::Nurbs(std::sync::Arc::new(
        scx_nurbs_surface::NurbsSurface::new(k.clone(), k, net, None).unwrap(),
    ))
}

#[test]
fn a_top_face_by_a_nurbs_patch() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let top = face_at(&body, 2, 10.0);
    let tool = upright_patch(15.0);
    let done = cut(&body, &[top], &[Tool::Surface(&tool)]).unwrap();
    covers(&body, &[top], &done);
    same(&piece_areas(&done, top), want(&mut [40.0, 60.0]));
    close(volume(&done.body), 1000.0);
    // Stopping at y = 5 inside the face, it cuts nothing off, as the pin refuses.
    let short = upright_patch(5.0);
    assert!(matches!(
        cut(&body, &[top], &[Tool::Surface(&short)]).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolStopsShort {
            tool: 0,
            ..
        }))
    ));
}

/// PF2456: a NURBS tool whose cut of the top runs along the plane x = 5's from y = 3 to 7
/// and leaves it at both ends (a degree-1 patch through (2, -5), (5, 3), (5, 7), (8, 15)):
/// neither cut ends inside the other, so both are parted where the curves part, and the
/// shared stretch is one edge made by both. The two triangles between the cuts are
/// (3.875, 0), (5, 0), (5, 3) and (5, 7), (5, 10), (6.125, 10), each 1.6875.
#[test]
fn a_nurbs_cut_running_along_a_plane_s_for_a_stretch() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let top = face_at(&body, 2, 10.0);
    let u = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
    let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut rows = Vec::new();
    for [x, y] in [[2.0, -5.0], [5.0, 3.0], [5.0, 7.0], [8.0, 15.0]] {
        rows.extend([[x, y, -5.0], [x, y, 15.0]]);
    }
    let net = scx_nurbs_surface::Net::new(4, 2, rows).unwrap();
    let bent = Surface::Nurbs(std::sync::Arc::new(
        scx_nurbs_surface::NurbsSurface::new(u, v, net, None).unwrap(),
    ));
    let x5 = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for tools in [
        [Tool::Surface(&x5), Tool::Surface(&bent)],
        [Tool::Surface(&bent), Tool::Surface(&x5)],
    ] {
        let done = cut(&body, &[top], &tools).unwrap();
        covers(&body, &[top], &done);
        same(
            &piece_areas(&done, top),
            want(&mut [1.6875, 1.6875, 48.3125, 48.3125]),
        );
        let both: Vec<_> = made(&done)
            .into_iter()
            .filter(|(_, t)| t.len() == 2)
            .collect();
        assert_eq!(both.len(), 1, "{both:?}");
        let m = mid_of(&done, both[0].0);
        close(m.x, 5.0);
        close(m.y, 5.0);
    }
}

#[test]
fn faces_by_a_closed_nurbs_tube() {
    // The pin's `faces_by_a_cylinder` with the tool a NURBS tube: the r3 cylinder about the
    // vertical through (5, 5) as its exact image over a whole turn (u is arc length, 6 pi)
    // and z in -1..11, closed round its seam. It meets the top and the bottom in a circle
    // each: a disc and a holed face on each, the body's volume unchanged.
    let doc = Document::default();
    let body = cuboid([0.0; 3], [10.0; 3], doc);
    let c = scx_surface::Cylinder::new(
        frame([5.0, 5.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, -1.0, 6.0 * PI, 11.0).unwrap();
    let tube = Surface::Nurbs(std::sync::Arc::new(c.to_nurbs(&over).unwrap()));
    let faces = all_faces(&body);
    let done = cut(&body, &faces, &[Tool::Surface(&tube)]).unwrap();
    covers(&body, &faces, &done);
    close(volume(&done.body), 1000.0);
    for at in [0.0, 10.0] {
        let f = face_at(&body, 2, at);
        same(
            &piece_areas(&done, f),
            want(&mut [9.0 * PI, 100.0 - 9.0 * PI]),
        );
    }
}

#[test]
fn a_top_face_by_a_horn_torus() {
    // The horn torus of radius 5 about z through the origin (its pole there), tool as its
    // exact image over the whole domain: the box's top at z = 1 is cut along the circles of
    // radius 5 -+ sqrt 24 where the tube crosses z = 1: a disc, an annulus and the rest.
    let doc = Document::default();
    let body = cuboid([-20.0, -20.0, -20.0], [20.0, 20.0, 1.0], doc);
    let top = face_at(&body, 2, 1.0);
    let horn = Surface::Torus(
        Torus::horn(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let done = cut(&body, &[top], &[Tool::Surface(&horn)]).unwrap();
    covers(&body, &[top], &done);
    let (r0, r1) = (5.0 - 24f64.sqrt(), 5.0 + 24f64.sqrt());
    same(
        &piece_areas(&done, top),
        want(&mut [
            PI * r0 * r0,
            PI * (r1 * r1 - r0 * r0),
            1600.0 - PI * r1 * r1,
        ]),
    );
}

fn upright(x: f64, y: f64, r: f64) -> Surface {
    Surface::Cylinder(
        scx_surface::Cylinder::new(
            frame([x, y, 0.0], [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

#[test]
fn a_top_face_by_two_cylinders_touching() {
    // PF1453: two upright cylinders whose circles on the top z = 10 of a box touch at one
    // point, outside (radii 2 and 3, centres 5 apart) and inside (radii 4 and 1, centres 3
    // apart). The pin's `cut_face` cuts with one tool, then merges the second's circle into the
    // face, which meets the first at the touch: the top in three pieces, each against its
    // closed form, at several turns of the pair about the face.
    let doc = Document::default();
    let body = cuboid([-10.0, -10.0, 0.0], [10.0, 10.0, 10.0], doc);
    let top = face_at(&body, 2, 10.0);
    for deg in [0.0_f64, 17.0, 45.0, 90.0, 200.0] {
        let (c, s) = (
            scx_num::fmath::cos(deg.to_radians()),
            scx_num::fmath::sin(deg.to_radians()),
        );
        let outside = [
            upright(-2.0 * c, -2.0 * s, 2.0),
            upright(3.0 * c, 3.0 * s, 3.0),
        ];
        let done = cut(
            &body,
            &[top],
            &[Tool::Surface(&outside[0]), Tool::Surface(&outside[1])],
        )
        .unwrap_or_else(|e| panic!("outside at {deg}: {e:?}"));
        covers(&body, &[top], &done);
        same(
            &piece_areas(&done, top),
            want(&mut [4.0 * PI, 9.0 * PI, 400.0 - 13.0 * PI]),
        );
        let inside = [upright(0.0, 0.0, 4.0), upright(3.0 * c, 3.0 * s, 1.0)];
        let done = cut(
            &body,
            &[top],
            &[Tool::Surface(&inside[0]), Tool::Surface(&inside[1])],
        )
        .unwrap_or_else(|e| panic!("inside at {deg}: {e:?}"));
        covers(&body, &[top], &done);
        same(
            &piece_areas(&done, top),
            want(&mut [PI, 15.0 * PI, 400.0 - 16.0 * PI]),
        );
    }
}

/// A sheet of one procedural face: the cubic Bezier wall through (-10, 0) and (10, 0) in the
/// plane z = 0, bowing to y = +-0.9, extruded 10 up. Its generator is a NURBS curve, so the
/// face has no closed-form pcurve: a cut on it is met in uv by its traced one.
fn procedural_wall_sheet(doc: Document) -> (Brep, FaceId) {
    let k = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [-10.0, 0.0, 0.0],
        [-3.0, 2.0, 0.0],
        [3.0, -2.0, 0.0],
        [10.0, 0.0, 0.0],
    ];
    let n = scx_nurbs::NurbsCurve::new(k, pts, None).unwrap();
    let e = scx_surface::Extrusion::new(
        &Curve::Nurbs(std::sync::Arc::new(n)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Vec3::new(0.0, 0.0, 1.0),
        Extent1d::new(0.0, 10.0).unwrap(),
    )
    .unwrap();
    let s = Surface::Procedural(std::sync::Arc::new(
        scx_surface::Procedural::new(e).unwrap(),
    ));
    let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 10.0).unwrap();
    let net = s.to_nurbs(&over).unwrap();
    let loops = scx_brep::iso_face::box_loops(&over).unwrap();
    scx_brep::iso_face::iso_sheet(&s, &net, loops, true, &mut Budget::unlimited(), doc).unwrap()
}

fn ball(o: [f64; 3], r: f64) -> Surface {
    Surface::Sphere(
        scx_surface::Sphere::new(
            frame(o, [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

#[test]
fn crossings_on_a_procedural_face() {
    // PF1454: two spheres of radius 3 about points 3 apart on the wall's centre line cut its
    // procedural face along two closed curves that cross twice: the pin's merge meets the
    // second curve with the first on the face's surface. The face goes in four pieces (each
    // sphere's alone, both, neither) whose areas add up to the face's, and match the pieces
    // the pin's way gives, one sphere at a time (each a single closed cut, no crossing).
    let doc = Document::default();
    let (sheet, wall) = procedural_wall_sheet(doc);
    assert!(matches!(
        sheet.face(wall).unwrap().surface(),
        Surface::Procedural(_)
    ));
    let (a, b) = (ball([-1.5, 0.0, 5.0], 3.0), ball([1.5, 0.0, 5.0], 3.0));
    let done = cut(&sheet, &[wall], &[Tool::Surface(&a), Tool::Surface(&b)])
        .unwrap_or_else(|e| panic!("{e:?}"));
    let got = piece_areas(&done, wall);
    assert_eq!(got.len(), 4, "{got:?}");
    let sum: f64 = got.iter().sum();
    close(sum, area(&sheet, wall));
    let (seq, groups, _) = in_turn(&sheet, &[wall], &[Tool::Surface(&a), Tool::Surface(&b)]);
    let mut each: Vec<f64> = groups[0].iter().map(|&p| area(&seq, p)).collect();
    each.sort_by(f64::total_cmp);
    same(&got, &each);
}

/// A ball of radius 5 about the origin, its poles on z (testkit's `made::sphere`): its face
/// holds each pole on a collapsed edge's vertex.
fn solid_ball(doc: Document) -> (Brep, FaceId) {
    let m = scx_testkit::bodies::made::sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap();
    (m.body, m.faces.face)
}

#[test]
fn crossings_through_a_pole() {
    // The pin's `merge_curves_on_surface` splits a curve at the pole and meets each part.
    // Here the face holds its pole on a vertex, so a tool's section through the pole ends
    // there and the cut comes in parts either side of it, each with its pcurve: no
    // `SplitUnsupported::Crossing`. A ball of radius 5 by a sphere tool about (4, 0, 5) of
    // radius 4, whose circle (in the plane 4x + 5z = 25) runs through the north pole:
    // - with an upright cylinder of radius 2 (latitude circles z = +-sqrt 21), it crosses
    //   the upper one twice, at x = (25 - 5 sqrt 21) / 4, off the pole;
    // - with a sphere tool about (0, 4, 5) of radius 4 (plane 4y + 5z = 25, also through the
    //   pole) it crosses at the pole and at x = y = 200 / 66.
    let doc = Document::default();
    let (body, face) = solid_ball(doc);
    let east = ball([4.0, 0.0, 5.0], 4.0);
    let north = ball([0.0, 4.0, 5.0], 4.0);
    let can = upright(0.0, 0.0, 2.0);
    // Each spherical cap a plane at distance d from the centre cuts off: 2 pi r (r - d).
    let cap = |d: f64| 2.0 * PI * 5.0 * (5.0 - d);
    for tools in [
        [Tool::Surface(&east), Tool::Surface(&can)],
        [Tool::Surface(&east), Tool::Surface(&north)],
    ] {
        let done = cut(&body, &[face], &tools).unwrap_or_else(|e| panic!("{e:?}"));
        covers(&body, &[face], &done);
        let got = piece_areas(&done, face);
        let (seq, groups, _) = in_turn(&body, &[face], &tools);
        let mut each: Vec<f64> = groups[0].iter().map(|&p| area(&seq, p)).collect();
        each.sort_by(f64::total_cmp);
        same(&got, &each);
    }
    // By the cylinder and the east sphere: the south cap below z = -sqrt 21, which the east
    // circle never reaches, is one piece in closed form.
    let done = cut(&body, &[face], &[Tool::Surface(&east), Tool::Surface(&can)]).unwrap();
    let got = piece_areas(&done, face);
    let polar = cap(21.0_f64.sqrt());
    assert!(
        got.iter().any(|&a| (a - polar).abs() <= 1e-6 * polar),
        "{got:?}"
    );
    // One sphere tool alone: the cap past 4x + 5z = 25 (in two, either side of the seam)
    // and the rest, in closed form.
    let done = cut(&body, &[face], &[Tool::Surface(&east)]).unwrap();
    let d = 25.0 / 41.0_f64.sqrt();
    let got = piece_areas(&done, face);
    let (rest, parts) = got.split_last().unwrap();
    close(parts.iter().sum(), cap(d));
    close(*rest, 100.0 * PI - cap(d));
}

/// Two tools whose circles on a ball are one circle, or touch, off any plane (the pin's
/// `merge_curves_on_surface` classifies each curve against the face's others in 3D: a shared
/// stretch is one edge, a touch a vertex). Their pcurves' meet in uv stays singular; on main
/// both were `SplitUnsupported::Crossing`. A ball of radius 5:
/// - a sphere tool about (5, 0, 0) of radius sqrt 20 meets it in the circle x = 3, and a
///   cylinder of radius 4 about the x axis in x = +-3: the shared circle is one edge of both
///   tools, the caps past x = +-3 each 2 pi 5 (5 - 3) = 20 pi, the band between 60 pi;
/// - the same sphere tool and one about 5 (-7/25, 24/25, 0) of radius sqrt 20 (the circle
///   (-7 x + 24 y) / 25 = 3): the two planes meet in a line tangent to the ball at (3, 4, 0),
///   where the circles touch: two caps of 20 pi and the rest, 60 pi, each cap's edge its own
///   tool's, with a vertex at the touch.
#[test]
fn circles_on_a_ball_shared_or_touching_off_a_plane() {
    let doc = Document::default();
    let (body, face) = solid_ball(doc);
    let east = ball([5.0, 0.0, 0.0], 20.0_f64.sqrt());
    let over = ball([-1.4, 4.8, 0.0], 20.0_f64.sqrt());
    let along = Surface::Cylinder(
        scx_surface::Cylinder::new(
            frame([0.0; 3], [1.0, 0.0, 0.0]),
            Length::from_mm(4.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let cap = 20.0 * PI;
    // Each region's area: a cap across the seam comes in two faces (75 §13.70b).
    let regions = |done: &Done<scx_boolean::NoItems>| {
        let got = piece_areas(done, face);
        let total: f64 = got.iter().sum();
        close(total, 100.0 * PI);
        got
    };
    // Shared: the circle x = 3 one edge, made by both tools.
    let done = cut(
        &body,
        &[face],
        &[Tool::Surface(&east), Tool::Surface(&along)],
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    covers(&body, &[face], &done);
    let got = regions(&done);
    assert_eq!(got.len(), 4, "{got:?}");
    close(got[0] + got[1], cap);
    close(got[2], cap);
    close(got[3], 60.0 * PI);
    let cuts = made(&done);
    let both: Vec<_> = cuts.iter().filter(|(_, t)| t == &[1, 2]).collect();
    assert!(!both.is_empty(), "{cuts:?}");
    for (e, _) in &both {
        close(mid_of(&done, *e).x, 3.0);
    }
    assert!(
        cuts.iter()
            .all(|(e, t)| t == &[1, 2] || (t == &[2] && (mid_of(&done, *e).x + 3.0).abs() < 1e-9)),
        "{cuts:?}"
    );
    // Touching at (3, 4, 0): a vertex of both cuts there.
    let tools = [Tool::Surface(&east), Tool::Surface(&over)];
    let done = cut(&body, &[face], &tools).unwrap_or_else(|e| panic!("{e:?}"));
    covers(&body, &[face], &done);
    let got = regions(&done);
    assert_eq!(got.len(), 4, "{got:?}");
    close(got[0] + got[1], cap);
    close(got[2], cap);
    close(got[3], 60.0 * PI);
    let touch = Point3::new(3.0, 4.0, 0.0);
    assert!(
        done.body
            .vertices()
            .any(|v| v.point().distance(touch) <= 1e-9),
        "a vertex at the touch"
    );
    // As one tool at a time gives it.
    let (seq, groups, _) = in_turn(&body, &[face], &tools);
    let mut each: Vec<f64> = groups[0].iter().map(|&p| area(&seq, p)).collect();
    each.sort_by(f64::total_cmp);
    same(&got, &each);
}

/// Two upright cylinder tools through the same two rulings of a rod's side (radius 5): one
/// about (5, 0) of radius 5 and one about (10, 0) of radius sqrt 75, both through
/// (2.5, +-sqrt 18.75). Neither is a plane, so the lines are decided in space as one stretch
/// each, made by both tools; on main the pair's meet in uv stayed singular
/// (`SplitUnsupported::Crossing`). The side's pieces are the one tool's.
#[test]
fn line_cuts_of_two_curved_tools_on_one_ruling_are_one_edge() {
    let doc = Document::default();
    let body = rod(doc);
    let side = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let (near, far) = (upright(5.0, 0.0, 5.0), upright(10.0, 0.0, 75.0_f64.sqrt()));
    let done = cut(&body, &[side], &[Tool::Surface(&near), Tool::Surface(&far)])
        .unwrap_or_else(|e| panic!("{e:?}"));
    covers(&body, &[side], &done);
    let alone = cut(&body, &[side], &[Tool::Surface(&near)]).unwrap();
    same(&piece_areas(&done, side), &piece_areas(&alone, side));
    // The arc between the rulings, a third of a turn (cos = 0.5), and the rest: 10 r angle.
    let total: f64 = piece_areas(&done, side).iter().sum();
    close(total, 100.0 * PI);
    let cuts = made(&done);
    assert_eq!(cuts.len(), 2, "{cuts:?}");
    assert!(cuts.iter().all(|(_, t)| t == &[1, 2]), "{cuts:?}");
    for (e, _) in &cuts {
        close(mid_of(&done, *e).x, 2.5);
    }
}

/// A cylinder tool of radius `r` whose axis runs through `(x, y, 10)` along
/// `(lean_x, 0, 1)`: it meets the plane z = 10 in an ellipse about `(x, y)`, with half axes
/// `r sqrt(1 + lean_x^2)` along x and `r` along y. Two tools leaning opposite ways are mirror
/// images in that plane, so their ellipses are one.
fn leaning(x: f64, y: f64, lean_x: f64, r: f64) -> Surface {
    Surface::Cylinder(
        scx_surface::Cylinder::new(
            frame([x, y, 10.0], [lean_x, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// Two tools whose ellipses on a plane are one ellipse, or touch (the pin's
/// `merge_curves_on_surface` classifies each curve against the face's others in 3D, with its
/// general curve-curve intersection: a shared stretch is one edge, a touch a vertex). Their
/// pcurves' meet in uv stays singular, and an ellipse has no planar atom; on main both were
/// `SplitUnsupported::Crossing`. The top z = 10 of the box [-10, 10]^2 x [0, 10]:
/// - cylinders of radius 2 through (0, 0, 10) leaning along (+-1, 0, 1): both meet the top in
///   the ellipse of half axes 2 sqrt 2 and 2, one edge made by both tools; the pieces are the
///   ellipse, 4 pi sqrt 2, and the rest;
/// - cylinders of radius 1.5 leaning along (1, 0, 1) through (0, +-1.5, 10): ellipses of half
///   axes 1.5 sqrt 2 and 1.5 that touch at the origin, a vertex of both cuts; three pieces.
#[test]
fn ellipses_on_a_plane_shared_or_touching() {
    let doc = Document::default();
    let body = cuboid([-10.0, -10.0, 0.0], [10.0, 10.0, 10.0], doc);
    let top = face_at(&body, 2, 10.0);
    let s2 = 2.0_f64.sqrt();
    // Shared: one ellipse, one edge of both tools.
    let (a, b) = (leaning(0.0, 0.0, 1.0, 2.0), leaning(0.0, 0.0, -1.0, 2.0));
    let tools = [Tool::Surface(&a), Tool::Surface(&b)];
    let done = cut(&body, &[top], &tools).unwrap_or_else(|e| panic!("{e:?}"));
    covers(&body, &[top], &done);
    let inner = 4.0 * PI * s2;
    same(&piece_areas(&done, top), want(&mut [inner, 400.0 - inner]));
    let cuts = made(&done);
    assert!(!cuts.is_empty(), "{cuts:?}");
    assert!(cuts.iter().all(|(_, t)| t == &[1, 2]), "{cuts:?}");
    // Touching at the origin: a vertex of both cuts there.
    let (a, b) = (leaning(0.0, 1.5, 1.0, 1.5), leaning(0.0, -1.5, 1.0, 1.5));
    let tools = [Tool::Surface(&a), Tool::Surface(&b)];
    let done = cut(&body, &[top], &tools).unwrap_or_else(|e| panic!("{e:?}"));
    covers(&body, &[top], &done);
    let each = 2.25 * PI * s2;
    same(
        &piece_areas(&done, top),
        want(&mut [each, each, 400.0 - 2.0 * each]),
    );
    let touch = Point3::new(0.0, 0.0, 10.0);
    assert!(
        done.body
            .vertices()
            .any(|v| v.point().distance(touch) <= 1e-9),
        "a vertex at the touch"
    );
    // As one tool at a time gives it.
    let (seq, groups, _) = in_turn(&body, &[top], &tools);
    let mut g: Vec<f64> = groups[0].iter().map(|&p| area(&seq, p)).collect();
    g.sort_by(f64::total_cmp);
    same(&piece_areas(&done, top), &g);
}

/// What `split_faces` owes, on its body, or in the scratch where it is refused; and its answer.
fn cut_owing(body: &Brep, faces: &[FaceId], tools: &[Tool<'_>]) -> (Res, Vec<scx_num::cert::Owed>) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mark = cx.scratch.owed_mark();
    let r = split_faces(body, faces, tools, &mut cx);
    let left = cx.scratch.take_owed(mark).into_iter().map(|o| o.owed);
    let on_body = r.iter().flat_map(|d| d.body.noted());
    let owed = left
        .chain(on_body.filter_map(|b| b.owed().or_else(|| b.decided())))
        .collect();
    (r, owed)
}

/// Two sphere tools whose NURBS sections of a rod's side (radius 5, z 0 to 10) touch: about
/// (10, 0, 5) of radius sqrt 65 and (20, 0, 5) of radius sqrt 305, meeting the side where
/// x = 3 + (z - 5)^2 / 20 and x = 3 + (z - 5)^2 / 40, which touch at (3, +-4, 5). The pin's
/// `merge_curves_on_surface` meets them with its search (`global_curve_intersect`), as
/// `Curve::meetings` finds the touches here without a proof for two NURBS curves: the
/// answer owes `SplitMeetingsUnproved`. On main the pair was `SplitUnsupported::Crossing`.
/// The pin makes 7 faces of the side: the first sphere's band (two faces, either side of the
/// seam), the four pieces between the sections, pinched at the touches, and the rest; the
/// areas add to the side's, and those of each tool alone are the regions they part.
#[test]
fn nurbs_sections_touching_on_a_rod() {
    let doc = Document::default();
    let body = rod(doc);
    let side = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let (a, b) = (
        ball([10.0, 0.0, 5.0], 65.0_f64.sqrt()),
        ball([20.0, 0.0, 5.0], 305.0_f64.sqrt()),
    );
    let tools = [Tool::Surface(&a), Tool::Surface(&b)];
    let (done, owed) = cut_owing(&body, &[side], &tools);
    let done = done.unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(owed, vec![scx_num::cert::Owed::SplitMeetingsUnproved]);
    covers(&body, &[side], &done);
    let got = piece_areas(&done, side);
    assert_eq!(got.len(), 7, "{got:?}");
    let alone = |t: &Surface| piece_areas(&cut(&body, &[side], &[Tool::Surface(t)]).unwrap(), side);
    let (pa, pb) = (alone(&a), alone(&b));
    // Each alone: its band in two faces and the rest.
    let band = |p: &[f64]| p[0] + p[1];
    // The first band's two faces are pieces of both; the four between add to the bands'
    // difference, the rest is the second's rest.
    let mut lenses = got.clone();
    for w in [pa[0], pa[1], pb[2]] {
        let k = lenses
            .iter()
            .position(|g| (g - w).abs() <= 1e-6 * w)
            .unwrap_or_else(|| panic!("{w} in {got:?}"));
        lenses.remove(k);
    }
    close(lenses.iter().sum(), band(&pb) - band(&pa));
    // Both sides alike, and each side's two pieces either side of the touch alike.
    for w in lenses.windows(2) {
        close(w[0], w[1]);
    }
    // A vertex at each touch.
    for y in [4.0, -4.0] {
        let touch = Point3::new(3.0, y, 5.0);
        assert!(
            done.body
                .vertices()
                .any(|v| v.point().distance(touch) <= 1e-6),
            "a vertex at {touch:?}"
        );
    }
}

/// A circle cut round a rod's side, across its seam, crossed by two line cuts either side of
/// the seam: a sphere tool about (0, 0, 5) of radius sqrt 34 meets the side (radius 5, z 0 to
/// 10) in the circles z = 2 and z = 8, and an upright cylinder tool about (5, 0) of radius 1
/// in the rulings at angle +-t, t = atan2(sqrt 0.99, 4.9). A whole circle on the side has no
/// pcurve in one piece, so the pair was `SplitUnsupported::Crossing` met in uv; met in space
/// (the pin's `global_curve_intersect`) each line crosses each circle once. The side parts
/// into the three bands (heights 2, 6, 2), each into the strip between the rulings (2 t wide)
/// and the rest; a piece across the seam may come as two faces, so each region's area is
/// summed against its closed form.
#[test]
fn a_circle_across_the_seam_crossed_by_rulings() {
    let doc = Document::default();
    let body = rod(doc);
    let side = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let (s, c) = (
        ball([0.0, 0.0, 5.0], 34.0_f64.sqrt()),
        upright(5.0, 0.0, 1.0),
    );
    let tools = [Tool::Surface(&s), Tool::Surface(&c)];
    let (done, owed) = cut_owing(&body, &[side], &tools);
    let done = done.unwrap_or_else(|e| panic!("{e:?}"));
    assert!(owed.is_empty(), "{owed:?}");
    covers(&body, &[side], &done);
    let t = scx_num::fmath::atan2(0.99_f64.sqrt(), 4.9);
    // Each piece by the band and side of the rulings its middle lies in.
    let mut regions: BTreeMap<(i32, bool), f64> = BTreeMap::new();
    for p in pieces(&done, side) {
        let f = done.body.face(p).unwrap();
        let uv = f.record().uv_extent().unwrap();
        let mid = f.surface().point(scx_num::vector2d::Point2::new(
            0.5 * (uv.x_interval().min() + uv.x_interval().max()),
            0.5 * (uv.y_interval().min() + uv.y_interval().max()),
        ));
        let band = if mid.z < 2.0 {
            0
        } else if mid.z < 8.0 {
            1
        } else {
            2
        };
        let strip = scx_num::fmath::atan2(mid.y, mid.x).abs() < t;
        *regions.entry((band, strip)).or_default() += area(&done.body, p);
    }
    assert_eq!(regions.len(), 6, "{regions:?}");
    for ((band, strip), got) in regions {
        let h = if band == 1 { 6.0 } else { 2.0 };
        let turn = if strip { 2.0 * t } else { 2.0 * PI - 2.0 * t };
        close(got, 5.0 * turn * h);
    }
    // A vertex at each of the four crossings.
    for (y, z) in [(1.0, 2.0), (1.0, 8.0), (-1.0, 2.0), (-1.0, 8.0)] {
        let at = Point3::new(4.9, y * 0.99_f64.sqrt(), z);
        assert!(
            done.body.vertices().any(|v| v.point().distance(at) <= 1e-6),
            "a vertex at {at:?}"
        );
    }
}

/// A rod's side cut by a plane sheet tangent to it along a whole ruling (PF2370's tangent
/// contact: the round's cylinder on the plane it rolls onto), with the plane through the axis
/// across it: the tangent ruling is a cut like any other, and the side falls into quarters
/// of `pi r h / 2` (the upper half is two, parted at the side's seam).
#[test]
fn a_rod_s_side_by_a_tangent_plane_sheet() {
    let doc = Document::default();
    // r 5 along y from 0 to 10, its axis at z = 5: the plane z = 0 touches it along x = 0.
    let rod = cylinder(
        &frame([0.0, 0.0, 5.0], [0.0, 1.0, 0.0]),
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let side = rod
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let floor: [[f64; 3]; 4] = [
        [-10.0, -2.0, 0.0],
        [10.0, -2.0, 0.0],
        [10.0, 12.0, 0.0],
        [-10.0, 12.0, 0.0],
    ];
    let (sheet_body, sf) = sheet(&[(&floor, [0.0, 0.0, 1.0])], doc);
    let tangent = Tool::Sheet {
        sheet: &sheet_body,
        facing: sf[0],
    };
    let across = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let done = cut(&rod, &[side], &[tangent, Tool::Surface(&across)]).unwrap();
    covers(&rod, &[side], &done);
    let quarter = 0.5 * PI * 5.0 * 10.0;
    same(&piece_areas(&done, side), want(&mut [quarter; 4]));
    // The tangent ruling is an edge of the two lower pieces.
    let on_ruling = done.body.edges().any(|e| {
        let (a, b) = (e.start().point(), e.end().point());
        [a, b].iter().all(|p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9) && (a.y - b.y).abs() > 9.0
    });
    assert!(on_ruling);
}

// ---------------------------------------------------------------------------------------
// SolidCraft's Split Face tests (PF3018 batch B9), from `crates/kernel-solidcore/src/
// splitface.rs`: the faces SolidCraft picks cut by the tool its sketch or pick makes (a line
// drawn edge-on and swept along the view is a plane, a picked cylinder's side its cylinder),
// each piece against its closed form.

/// The faces of `b` that are not planes.
fn curved_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// SolidCraft's `plane_splits_a_box_top` (`splitface.rs`): the top of a `10 x 20 x 30` box
/// split by the plane `x = 4`: seven faces, the top in 80 and 120, the volume and the sides as
/// they were. A later cut works on the split body: a hole of radius 2 through it at
/// `(5, 10)` leaves `6000 - 4 pi 30`.
#[test]
fn sc_plane_splits_a_box_top() {
    let body = cuboid([0.0; 3], [10.0, 20.0, 30.0], Document::default());
    let top = face_at(&body, 2, 30.0);
    let x = plane([4.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = cut(&body, &[top], &[Tool::Surface(&x)]).unwrap();
    covers(&body, &[top], &done);
    assert_eq!(done.body.faces().len(), 7);
    same(&piece_areas(&done, top), &[80.0, 120.0]);
    let total: f64 = done.body.faces().map(|f| area(&done.body, f.id())).sum();
    close(total, 2.0 * (200.0 + 300.0 + 600.0));
    let pin = cylinder(
        &frame([5.0, 10.0, -1.0], [0.0, 0.0, 1.0]),
        Length::from_mm(2.0),
        Length::from_mm(40.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let holed =
        run(|cx| scx_boolean::boolean(&done.body, &pin, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    close(volume(&holed), 6000.0 - PI * 4.0 * 30.0);
}

/// SolidCraft's `sketch_curve_splits_a_cylinder_side_and_a_circle_splits_a_top`
/// (`splitface.rs`): a cylinder of radius 10, 20 tall. A line across it at `z = 5` drawn in the
/// front view and swept along the view is the plane `z = 5`: the side (one face round the
/// whole turn) splits into a quarter and three quarters of `400 pi`. A smaller cylinder's side
/// (radius 4) splits the top into a disc of `16 pi` and a ring of `84 pi`. The volume stays.
#[test]
fn sc_sketch_curve_splits_a_cylinder_side_and_a_circle_splits_a_top() {
    let doc = Document::default();
    let c = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc,
    )
    .unwrap()
    .body;
    let [side] = curved_faces(&c)[..] else {
        panic!("one side")
    };
    let z5 = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let done = cut(&c, &[side], &[Tool::Surface(&z5)]).unwrap();
    covers(&c, &[side], &done);
    same(&piece_areas(&done, side), &[100.0 * PI, 300.0 * PI]);
    let top = face_at(&c, 2, 20.0);
    let pin = Surface::Cylinder(
        scx_surface::Cylinder::new(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(4.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let done = cut(&c, &[top], &[Tool::Surface(&pin)]).unwrap();
    covers(&c, &[top], &done);
    same(&piece_areas(&done, top), &[16.0 * PI, 84.0 * PI]);
}

/// SolidCraft's `plane_through_a_hole_splits_the_face` (`splitface.rs`): a `40 x 30 x 10`
/// plate with a hole of radius 5 through `(20, 15)`, its top split by the plane `x = 20`
/// through the hole: two pieces of `(1200 - 25 pi) / 2`, each holding half the hole's rim.
#[test]
fn sc_plane_through_a_hole_splits_the_face() {
    let doc = Document::default();
    let plate = cuboid([0.0; 3], [40.0, 30.0, 10.0], doc);
    let pin = cylinder(
        &frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Length::from_mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    let b = run(|cx| scx_boolean::boolean(&plate, &pin, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = face_at(&b, 2, 10.0);
    let x = plane([20.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let done = cut(&b, &[top], &[Tool::Surface(&x)]).unwrap();
    covers(&b, &[top], &done);
    let half = (1200.0 - PI * 25.0) / 2.0;
    same(&piece_areas(&done, top), &[half, half]);
}

/// SolidCraft's `a_turned_wall_splits_and_its_pieces_keep_its_side` (`splitface.rs`, #13640): a
/// wall over `y = 0`, `x` and `z` in `[0, 10]`, facing `-y` and turned to face `+y`, split by the
/// plane `x = 5`: two halves of 50, each facing as the wall it came from.
#[test]
fn sc_a_turned_wall_splits_and_its_pieces_keep_its_side() {
    let x = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [0.0, 0.0, 10.0],
    ];
    for turned in [false, true] {
        let mut c = corners;
        let mut n = [0.0, -1.0, 0.0];
        if turned {
            c.reverse();
            n = [0.0, 1.0, 0.0];
        }
        let (w, faces) = sheet(&[(&c, n)], Document::default());
        let done = cut(&w, &faces, &[Tool::Surface(&x)]).unwrap();
        assert_eq!(done.body.faces().len(), 2, "turned {turned}");
        same(&piece_areas(&done, faces[0]), &[50.0, 50.0]);
        for f in done.body.faces() {
            let Surface::Plane(p) = f.surface() else {
                panic!("a plane")
            };
            let z = p.frame().z();
            assert!(
                (z.x - n[0]).abs() < 1e-12 && (z.y - n[1]).abs() < 1e-12,
                "turned {turned}: {z:?}"
            );
        }
    }
}

/// SolidCraft's `a_tool_that_misses_is_an_error` (`splitface.rs`) and the misses half of
/// `sketch_arc_splits_exactly_and_misses_are_named`: the kernel answers a tool that misses an
/// asked face by leaving that face as it was (the pin's `None`, SolidCraft's error naming the
/// face is its own), and refuses a face the body lacks. Asked the `x = 10` side and the top of
/// a `10 x 20 x 30` box, the plane `z = 10` splits the side and leaves the top alone.
#[test]
fn sc_a_tool_that_misses_is_an_error() {
    let body = cuboid([0.0; 3], [10.0, 20.0, 30.0], Document::default());
    let far = plane([50.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let first = all_faces(&body)[0];
    let done = cut(&body, &[first], &[Tool::Surface(&far)]).unwrap();
    assert!(done.changes.is_empty());
    let missing = FaceId::from_raw(99);
    let xy = plane([0.0; 3], [0.0, 0.0, 1.0]);
    assert_eq!(
        cut(&body, &[missing], &[Tool::Surface(&xy)]).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::NotBodyFace(missing)))
    );
    let (side, top) = (face_at(&body, 0, 10.0), face_at(&body, 2, 30.0));
    let mid = plane([0.0, 0.0, 10.0], [0.0, 0.0, 1.0]);
    let done = cut(&body, &[side, top], &[Tool::Surface(&mid)]).unwrap();
    same(&piece_areas(&done, side), &[200.0, 400.0]);
    assert!(
        done.changes.faces.split_of(top).is_none(),
        "the top is missed"
    );
    same(&piece_areas(&done, top), &[200.0]);
}

// Cuts that cross where two sheets of one tool plane meet.

/// The sine and cosine of `deg` degrees.
fn sin_cos(deg: u32) -> (f64, f64) {
    let a = f64::from(deg).to_radians();
    (scx_num::fmath::sin(a), scx_num::fmath::cos(a))
}

/// The level sheets of `joint`: the plane `z = z0 + lean x` in three strips that meet edge to edge at
/// y = -`joint` and y = `joint`, each a body of its own.
fn strips(z0: f64, lean: f64, joint: f64, doc: Document) -> Vec<(Brep, Vec<FaceId>)> {
    let at = |x: f64, y: f64| [x, y, z0 + lean * x];
    [(-40.0, -joint), (-joint, joint), (joint, 40.0)]
        .map(|(a, b)| {
            let corners = [at(-40.0, a), at(40.0, a), at(40.0, b), at(-40.0, b)];
            sheet(&[(&corners, [-lean, 0.0, 1.0])], doc)
        })
        .into()
}

/// The areas of `f`'s pieces on each side of the two planes (`o`, `n`), summed: [below both, above
/// the first, above the second, above both]. A piece with edges on both sides of one is not cut.
fn quarters(
    done: &Done<scx_boolean::NoItems>,
    f: FaceId,
    planes: [([f64; 3], [f64; 3]); 2],
) -> [f64; 4] {
    let mut sums = [0.0; 4];
    for p in pieces(done, f) {
        let view = done.body.face(p).unwrap();
        let mut at = 0;
        for (i, (o, n)) in planes.into_iter().enumerate() {
            let (o, n) = (Point3::new(o[0], o[1], o[2]), Vec3::new(n[0], n[1], n[2]));
            let off: Vec<f64> = view
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .filter_map(|u| {
                    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                        return None;
                    };
                    Some((curve.clone(), *interval))
                })
                .flat_map(|(c, t)| {
                    (0..=8)
                        .map(move |k| c.point(t.min() + (t.max() - t.min()) * f64::from(k) / 8.0))
                })
                .map(|q| (q - o).dot(n) / n.length())
                .collect();
            let (lo, hi) = off
                .iter()
                .fold((0.0_f64, 0.0_f64), |(a, b), &d| (a.min(d), b.max(d)));
            assert!(lo > -1e-6 || hi < 1e-6, "a piece runs from {lo} to {hi}");
            if hi > -lo {
                at += 1 << i;
            }
        }
        sums[at] += area(&done.body, p);
    }
    sums
}

/// `f` of `body` cut by the strips of `z = z0 + lean x` meeting at y = +-`joint` and by the plane
/// (`o`, `n`), the strips first, last, and the plane whole in their place: the same pieces each way, with
/// the areas `want` in [`quarters`]' order.
fn crossed_at_joints(
    (body, f): (&Brep, FaceId),
    (z0, lean, joint): (f64, f64, f64),
    (o, n): ([f64; 3], [f64; 3]),
    want: [f64; 4],
    doc: Document,
) {
    let level = ([0.0, 0.0, z0], [-lean, 0.0, 1.0]);
    let (whole, through) = (plane(level.0, level.1), plane(o, n));
    let parts = strips(z0, lean, joint, doc);
    let sheets = || {
        parts.iter().map(|(sheet, faces)| Tool::Sheet {
            sheet,
            facing: faces[0],
        })
    };
    let first: Vec<_> = sheets().chain([Tool::Surface(&through)]).collect();
    let last: Vec<_> = [Tool::Surface(&through)]
        .into_iter()
        .chain(sheets())
        .collect();
    let alone = cut(
        body,
        &[f],
        &[Tool::Surface(&whole), Tool::Surface(&through)],
    )
    .unwrap();
    let count = pieces(&alone, f).len();
    for (name, done) in [
        ("whole", alone),
        ("first", cut(body, &[f], &first).unwrap()),
        ("last", cut(body, &[f], &last).unwrap()),
    ] {
        assert_eq!(pieces(&done, f).len(), count, "{name}, joint {joint}");
        for (got, want) in quarters(&done, f, [level, (o, n)]).iter().zip(want) {
            assert!(
                (got - want).abs() <= 1e-6 * want.max(1.0),
                "{name}, joint {joint}: {got}, want {want}"
            );
        }
        if body.regions().any(scx_brep::Region::is_solid) {
            close(volume(&done.body), volume(body));
            run(|cx| scx_check::contract(&done.body, cx, scx_check::Contacts::Refused))
                .unwrap_or_else(|e| panic!("{name}, joint {joint}: {e:?}"));
        }
    }
}

/// A rod of radius 10, 20 high, by z = 5 in strips and the plane through its axis and the strips' joint at
/// (10 cos a, -10 sin a): half the turn on each side, 10 pi long, 5 below and 15 above.
#[test]
fn a_rod_crossed_where_level_sheets_meet() {
    let doc = Document::default();
    let up = frame([0.0; 3], [0.0, 0.0, 1.0]);
    let (r, h) = (Length::from_mm(10.0), Length::from_mm(20.0));
    let body = cylinder(&up, r, h, &doc).unwrap().body;
    let f = curved_faces(&body)[0];
    let (low, high) = (50.0 * PI, 150.0 * PI);
    for k in 1..=80 {
        let (sin, cos) = sin_cos(k);
        let n = [10.0 * sin, 10.0 * cos, 0.0];
        let by = ([0.0; 3], n);
        crossed_at_joints(
            (&body, f),
            (5.0, 0.0, 10.0 * sin),
            by,
            [low, high, low, high],
            doc,
        );
    }
}

/// The same rod by z = 10 + 0.3 x in strips, whose cuts are arcs of an ellipse. Above the axis plane's side
/// that `n` names, the height below the cut, 10 + 3 cos t, adds up to 100 pi + 60 sin a over the half turn.
#[test]
fn a_rod_crossed_where_leaning_sheets_meet() {
    let doc = Document::default();
    let up = frame([0.0; 3], [0.0, 0.0, 1.0]);
    let (r, h) = (Length::from_mm(10.0), Length::from_mm(20.0));
    let body = cylinder(&up, r, h, &doc).unwrap().body;
    let f = curved_faces(&body)[0];
    for k in 1..=80 {
        let (sin, cos) = sin_cos(k);
        let by = ([0.0; 3], [sin, cos, 0.0]);
        let (more, less) = (100.0 * PI + 60.0 * sin, 100.0 * PI - 60.0 * sin);
        crossed_at_joints(
            (&body, f),
            (10.0, 0.3, 10.0 * sin),
            by,
            [less, more, more, less],
            doc,
        );
    }
}

/// The rod with its seam through the joint (10 cos a, -10 sin a), by z = 10 in strips and a plane that
/// leans up by one half square to that ruling: between the two over half a turn, 0.5 * 2 r^2 = 100.
#[test]
fn a_rod_crossed_on_its_seam_where_level_sheets_meet() {
    let doc = Document::default();
    for k in 1..=80 {
        let (sin, cos) = sin_cos(k);
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(cos, -sin, 0.0)).unwrap();
        let (r, h) = (Length::from_mm(10.0), Length::from_mm(20.0));
        let body = cylinder(&up, r, h, &doc).unwrap().body;
        let f = curved_faces(&body)[0];
        let by = ([0.0, 0.0, 10.0], [-0.5 * sin, -0.5 * cos, 1.0]);
        let rest = 200.0 * PI - 100.0;
        crossed_at_joints(
            (&body, f),
            (10.0, 0.0, 10.0 * sin),
            by,
            [rest, 100.0, 100.0, rest],
            doc,
        );
    }
}

/// A cone from radius 10 at z = 0 to 4 at z = 12, by z = 6 (radius 7) in strips and a plane through its axis.
/// Half the turn of a band from radius a to b is pi (a + b) s / 2, s = sqrt 45 its slant height.
#[test]
fn a_cone_crossed_where_level_sheets_meet() {
    let doc = Document::default();
    let up = frame([0.0; 3], [0.0, 0.0, 1.0]);
    let [r0, r1, h] = [10.0, 4.0, 12.0].map(Length::from_mm);
    let body = cone(&up, [r0, r1], h, &doc).unwrap().body;
    let f = curved_faces(&body)[0];
    let s = 45.0_f64.sqrt();
    let (low, high) = (8.5 * PI * s, 5.5 * PI * s);
    for k in 1..=80 {
        let (sin, cos) = sin_cos(k);
        let by = ([0.0; 3], [sin, cos, 0.0]);
        crossed_at_joints(
            (&body, f),
            (6.0, 0.0, 7.0 * sin),
            by,
            [low, high, low, high],
            doc,
        );
    }
}

/// A ball of radius 5 by z = 1.4 (a circle of radius 4.8) in strips and an upright plane through their joint
/// at a distance d from the centre. The part past both planes, h and d from the centre, is by Gauss and Bonnet
/// r^2 (2 pi - 2 acos(-h d / (a b))) - r (2 h acos(d / a) + 2 d acos(h / b)), a and b the radii of the circles.
#[test]
fn a_ball_crossed_where_level_sheets_meet() {
    let doc = Document::default();
    let (body, f) = solid_ball(doc);
    let (r, h, a) = (5.0_f64, 1.4_f64, 4.8_f64);
    for k in 1..=80 {
        let (sin, cos) = sin_cos(k);
        let (x, y) = (a * cos, -a * sin);
        let n = [0.6, 0.8, 0.0];
        let d = n[0] * x + n[1] * y;
        let b = (r * r - d * d).sqrt();
        let both = r * r * (2.0 * PI - 2.0 * scx_num::fmath::acos(-h * d / (a * b)))
            - r * (2.0 * h * scx_num::fmath::acos(d / a) + 2.0 * d * scx_num::fmath::acos(h / b));
        let cap = |d: f64| 2.0 * PI * r * (r - d);
        let want = [
            4.0 * PI * r * r - cap(h) - cap(d) + both,
            cap(h) - both,
            cap(d) - both,
            both,
        ];
        crossed_at_joints((&body, f), (h, 0.0, a * sin), ([x, y, h], n), want, doc);
    }
}

/// The rod's wall as a spline sheet, by the rod's own tools: the same pieces.
#[test]
fn a_spline_rod_crossed_where_level_sheets_meet() {
    let doc = Document::default();
    let up = frame([0.0; 3], [0.0, 0.0, 1.0]);
    let (r, h) = (Length::from_mm(10.0), Length::from_mm(20.0));
    let rod = cylinder(&up, r, h, &doc).unwrap().body;
    let view = rod.face(curved_faces(&rod)[0]).unwrap();
    let Surface::Cylinder(wall) = view.surface() else {
        panic!("a cylinder")
    };
    let net = wall.to_nurbs(&view.uv_box().unwrap()).unwrap();
    let on = Surface::Nurbs(std::sync::Arc::new(net.clone()));
    let loops = scx_brep::iso_face::box_loops(&net.domain()).unwrap();
    let mut budget = Budget::unlimited();
    let body = scx_brep::iso_face::iso_sheet(&on, &net, loops, true, &mut budget, doc);
    let body = body.unwrap().0;
    let f = all_faces(&body)[0];
    let (low, high) = (50.0 * PI, 150.0 * PI);
    for k in (2..=80).step_by(6) {
        let (sin, cos) = sin_cos(k);
        let by = ([0.0; 3], [sin, cos, 0.0]);
        let want = [low, high, low, high];
        crossed_at_joints((&body, f), (5.0, 0.0, 10.0 * sin), by, want, doc);
    }
}

// Spline cuts that leave a plane's cut and come back to it.

/// The upright cubic patch over z in -5..15 whose level sections have the poles (`x`, `y`).
fn upright_cubic(x: [f64; 4], y: [f64; 4]) -> Surface {
    let along = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let up = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
    let net = x
        .into_iter()
        .zip(y)
        .flat_map(|(x, y)| [[x, y, -5.0], [x, y, 15.0]]);
    let net = scx_nurbs_surface::Net::new(4, 2, net.collect()).unwrap();
    Surface::Nurbs(std::sync::Arc::new(
        scx_nurbs_surface::NurbsSurface::new(along.unwrap(), up.unwrap(), net, None).unwrap(),
    ))
}

/// The top, 3 by 10, of a block cut by the upright sheet `tool`, whose cut runs across it from beside y = 0,
/// and by y = 0 from x = `from` on: pieces of `areas` to `within`, whichever comes first.
fn beside_a_plane(
    name: &str,
    tool: &Surface,
    from: f64,
    (areas, within): (&[f64], f64),
    doc: Document,
) {
    let body = cuboid([0.0, -5.0, 0.0], [3.0, 5.0, 10.0], doc);
    let top = face_at(&body, 2, 10.0);
    let side = [
        [from, 0.0, -5.0],
        [4.0, 0.0, -5.0],
        [4.0, 0.0, 15.0],
        [from, 0.0, 15.0],
    ];
    let (strip, sf) = sheet(&[(&side, [0.0, -1.0, 0.0])], doc);
    let flat = Tool::Sheet {
        sheet: &strip,
        facing: sf[0],
    };
    for tools in [[Tool::Surface(tool), flat], [flat, Tool::Surface(tool)]] {
        let done = cut(&body, &[top], &tools).unwrap();
        covers(&body, &[top], &done);
        let got = piece_areas(&done, top);
        assert_eq!(got.len(), areas.len(), "{name} from {from}: {got:?}");
        for (g, w) in got.iter().zip(want(&mut areas.to_vec())) {
            assert!((g - w).abs() < within, "{name} from {from}: {got:?}, {w}");
        }
        close(volume(&done.body), 300.0);
        run(|cx| scx_check::contract(&done.body, cx, scx_check::Contacts::Refused))
            .unwrap_or_else(|e| panic!("{name} from {from}: {e:?}"));
    }
}

/// The area between the cubic of the heights `y` over x = 3 t and y = 0 from t = 0 to where it crosses that, as
/// Newton finds from `t`; the area from there to t = 1, below; and the crossing.
fn arch(y: [f64; 4], mut t: f64) -> [f64; 3] {
    let [a, b, c, d] = y;
    let k = [
        a,
        3.0 * (b - a),
        3.0 * (c - 2.0 * b + a),
        d - 3.0 * c + 3.0 * b - a,
    ];
    for _ in 0..60 {
        let height = k[0] + t * (k[1] + t * (k[2] + t * k[3]));
        t -= height / (k[1] + t * (2.0 * k[2] + t * 3.0 * k[3]));
    }
    assert!(t > 0.0 && t < 1.0, "{t}");
    let under = |t: f64| 3.0 * t * (k[0] + t * (k[1] / 2.0 + t * (k[2] / 3.0 + t * k[3] / 4.0)));
    [under(t), under(t) - under(1.0), t]
}

/// A spline cut that starts beside a plane's cut, on the block's side, rises and comes down through it: the
/// crossing parts both, in either sense of the spline, and where the plane's cut starts past the spline's start
/// too. The second is under 1e-5 off halfway to the crossing and over it before that, and so is the third, which
/// ends 1.2e-5 below.
#[test]
fn a_spline_that_starts_beside_a_plane_s_cut_and_crosses_it_parts_both() {
    let doc = Document::default();
    for (name, y, near) in [
        ("high", [0.9e-5, 1.0, 0.0, -2.0], 0.5),
        ("low", [0.9e-5, 1.023e-4, 1.956e-4, -2.0], 0.02),
        ("hair", [0.9e-5, 2e-5, -1.9e-5, -1.2e-5], 0.5),
    ] {
        let [above, below, t] = arch(y, near);
        let [y0, y1, y2, y3] = y;
        for tool in [
            upright_cubic([0.0, 1.0, 2.0, 3.0], y),
            upright_cubic([3.0, 2.0, 1.0, 0.0], [y3, y2, y1, y0]),
        ] {
            let whole = [above, below, 15.0 - above, 15.0 - below];
            beside_a_plane(name, &tool, -1.0, (&whole, 1e-9), doc);
            let part = [below, 15.0 + above - below, 15.0 - above];
            beside_a_plane(name, &tool, 1.5 * t, (&part, 1e-9), doc);
        }
    }
}

/// A cut that starts beside a plane's cut, on the block's side, and stays within 1e-5 of it until it has crossed
/// it shares that stretch with it, one edge, and no piece lies between the two: splines that start level, that
/// fall and that rise by less than that first, and arcs of a circle about a point straight below their start and
/// half a unit beside that. One that stays so to its end is the plane's cut.
#[test]
fn a_cut_that_runs_along_a_plane_s_until_it_crosses_it_shares_an_edge_with_it() {
    let doc = Document::default();
    for (name, y) in [
        ("level", [0.5e-5, 0.5e-5, 0.5e-5, -2.0]),
        ("falling", [0.5e-5, 0.0, 0.0, -2.0]),
        ("rising", [0.5e-5, 1e-4, 1e-4, -2.0]),
        ("steep", [0.5e-5, -0.5, -1.0, -2.0]),
    ] {
        let [_, below, _] = arch(y, 0.02);
        let [y0, y1, y2, y3] = y;
        for tool in [
            upright_cubic([0.0, 1.0, 2.0, 3.0], y),
            upright_cubic([3.0, 2.0, 1.0, 0.0], [y3, y2, y1, y0]),
        ] {
            let areas = [below, 15.0 - below, 15.0];
            beside_a_plane(name, &tool, -1.0, (&areas, 1e-6), doc);
        }
    }
    // Poles 1.2e-5 off, the cut itself no more than 9e-6: all of it is the plane's.
    let tool = upright_cubic([0.0, 1.0, 2.0, 3.0], [0.0, 1.2e-5, 1.2e-5, 0.0]);
    beside_a_plane("bow", &tool, -1.0, (&[15.0, 15.0], 1e-4), doc);
    for beside in [0.0_f64, 0.5] {
        let low = 0.5e-5 - (25.0 - beside * beside).sqrt();
        // Under the circle about (0, `low`) between two places of x.
        let sector =
            |x: f64| 0.5 * (x * (25.0 - x * x).sqrt() + 25.0 * scx_num::fmath::asin(x / 5.0));
        let (from, to) = ((25.0 - low * low).sqrt(), 3.0 + beside);
        let below = -(low * (to - from) + sector(to) - sector(from));
        let areas = [below, 15.0 - below, 15.0];
        let tool = upright(-beside, low, 5.0);
        beside_a_plane("arc", &tool, -1.0, (&areas, 1e-6), doc);
    }
}

// Tools that lean on the face: near the tool is not near its cut.

/// The plane through the top's line y = 0 (z = 10) that leans on the top by `lean`, moved by `to` and turned a
/// quarter turn about the z axis where `turned`; its normal the other way where `back`.
fn leaning_plane(lean: f64, turned: bool, back: bool, to: [f64; 3]) -> Surface {
    let way = if back { -1.0 } else { 1.0 };
    // Upright from 1e6 on.
    let (lean, up) = if lean > 1e6 { (1.0, 0.0) } else { (lean, 1.0) };
    let n = if turned {
        [-lean, 0.0, up]
    } else {
        [0.0, lean, up]
    };
    plane([to[0], to[1], to[2] + 10.0], n.map(|x| way * x))
}

/// `tools` on the top, 3 by 10, of the block, moved by `to` and turned as [`leaning_plane`], in both orders: pieces
/// of `areas` to `within`.
fn leaning_on_the_top(
    name: &str,
    tools: [&Surface; 2],
    (turned, to): (bool, [f64; 3]),
    (areas, within): (&[f64], f64),
    doc: Document,
) {
    let [lo, hi] = if turned {
        [[-5.0, 0.0, 0.0], [5.0, 3.0, 10.0]]
    } else {
        [[0.0, -5.0, 0.0], [3.0, 5.0, 10.0]]
    };
    let at = |p: [f64; 3]| [p[0] + to[0], p[1] + to[1], p[2] + to[2]];
    let body = cuboid(at(lo), at(hi), doc);
    let top = face_at(&body, 2, 10.0 + to[2]);
    for [a, b] in [tools, [tools[1], tools[0]]] {
        let done = cut(&body, &[top], &[Tool::Surface(a), Tool::Surface(b)])
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let got = piece_areas(&done, top);
        assert_eq!(got.len(), areas.len(), "{name}: {got:?}");
        for (g, w) in got.iter().zip(want(&mut areas.to_vec())) {
            assert!((g - w).abs() < within, "{name}: {got:?}, {w}");
        }
        run(|cx| scx_check::contract(&done.body, cx, scx_check::Contacts::Refused))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    }
}

/// [`upright_cubic`] with x = 3 t and the heights `y`, run back where `back`, turned and moved as [`leaning_plane`].
fn placed_cubic(y: [f64; 4], turned: bool, back: bool, to: [f64; 3]) -> Surface {
    let mut net: Vec<[f64; 2]> = [0.0, 1.0, 2.0, 3.0]
        .into_iter()
        .zip(y)
        .map(|(x, y)| if turned { [-y, x] } else { [x, y] })
        .collect();
    if back {
        net.reverse();
    }
    let of = |i: usize| -> [f64; 4] { core::array::from_fn(|k| net[k][i] + to[i]) };
    upright_cubic(of(0), of(1))
}

/// A cubic that starts along the line y = 0, rises 5.4e-4 from it, crosses it at t = 48/55 and ends 7e-4 below,
/// against planes through that line that lean on the top so that all of the cubic is within 7e-6 of them: four
/// pieces, as against the upright plane, in either order, either sense of both, on either axis, here and far off.
#[test]
fn a_cut_beside_a_leaning_plane_still_crosses_its_cut() {
    let doc = Document::default();
    for (turned, scale, lean) in [(false, 1.0, 0.01), (true, 1.0, 0.01), (true, 100.0, 1e-4)] {
        let y = [0.0, 0.0, 0.0016 * scale, -0.0007 * scale];
        let [above, below, t] = arch(y, 0.9);
        assert!((t - 48.0 / 55.0).abs() < 1e-12);
        let areas = [above, below, 15.0 - above, 15.0 - below];
        for to in [[0.0; 3], [1e5, 1e5, 0.0]] {
            for (back, down) in [(false, false), (true, false), (false, true), (true, true)] {
                let cubic = placed_cubic(y, turned, back, to);
                for lean in [lean, 1e9] {
                    let plane = leaning_plane(lean, turned, down, to);
                    let name = format!("{turned} {scale} {to:?} {back} {down} {lean}");
                    leaning_on_the_top(&name, [&cubic, &plane], (turned, to), (&areas, 1e-8), doc);
                }
            }
        }
    }
}

/// A cubic that stands 1.013e-5 off the line y = 0 at its two peaks and less at its quarters and its middle is not
/// that line; one that stands 9.9e-6 off at the most is, and both are one edge. Against planes that lean by
/// a half and by 0.01, and the upright one.
#[test]
fn a_cut_is_a_leaning_plane_s_only_where_its_peaks_are_near_too() {
    let doc = Document::default();
    for lean in [0.5, 0.01, 1e9] {
        for back in [false, true] {
            // y = 3 p t (1 - t) (1 - 2 t), and each lobe is 9 p / 32.
            let p = 3.51e-5;
            let plane = leaning_plane(lean, false, back, [0.0; 3]);
            let far = placed_cubic([0.0, p, -p, 0.0], false, back, [0.0; 3]);
            let lobe = 9.0 * p / 32.0;
            let areas = [lobe, lobe, 15.0 - lobe, 15.0 - lobe];
            let at = (false, [0.0; 3]);
            leaning_on_the_top("far", [&far, &plane], at, (&areas, 1e-9), doc);
            let p = 3.42e-5;
            let near = placed_cubic([0.0, p, -p, 0.0], false, back, [0.0; 3]);
            leaning_on_the_top("near", [&near, &plane], at, (&[15.0, 15.0], 1e-4), doc);
            // Poles 1.2e-5 off, 9e-6 at the most.
            let bow = placed_cubic([0.0, 1.2e-5, 1.2e-5, 0.0], false, back, [0.0; 3]);
            leaning_on_the_top("bow", [&bow, &plane], at, (&[15.0, 15.0], 1e-4), doc);
        }
    }
}

/// Curved sheets whose cut is the line y = 0 and that lean on the top there by `lean`: a rod along x, and a spline
/// sheet with a parabola's section. Their second cut is past the block.
fn leaning_sheets(lean: f64) -> [Surface; 2] {
    let r = 10.0 / lean;
    let size = (1.0 + lean * lean).sqrt();
    let axis = [0.0, -r * lean / size, 10.0 - r / size];
    let x = Frame::new(Point3::from(axis), Vec3::X, Vec3::Y).unwrap();
    let rod = scx_surface::Cylinder::new(x, Length::from_mm(r), Sense::Forward).unwrap();
    let across = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let along = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
    // z = 10 - lean (y + y^2 / 10) over y = -6 to 6.
    let z = |s: f64, t: f64| 10.0 - lean * (0.5 * (s + t) + s * t / 10.0);
    let net = [(-6.0, -6.0), (-6.0, 6.0), (6.0, 6.0)];
    let net = net.into_iter().flat_map(|(s, t)| {
        let y = 0.5 * (s + t);
        [[-1.0, y, z(s, t)], [4.0, y, z(s, t)]]
    });
    let net = scx_nurbs_surface::Net::new(3, 2, net.collect()).unwrap();
    let sheet = scx_nurbs_surface::NurbsSurface::new(across.unwrap(), along.unwrap(), net, None);
    [
        Surface::Cylinder(rod),
        Surface::Nurbs(std::sync::Arc::new(sheet.unwrap())),
    ]
}

/// The same cubic against a rod and a spline sheet that lean on the top by 0.01; and the cut of a ball, a circle
/// of radius 100 that crosses y = 0 at x = 1 and x = 2, against the plane, the rod and the spline sheet.
#[test]
fn a_cut_beside_a_leaning_rod_or_sheet_still_crosses_its_cut() {
    let doc = Document::default();
    let y = [0.0, 0.0, 0.0016, -0.0007];
    let [above, below, _] = arch(y, 0.9);
    let areas = [above, below, 15.0 - above, 15.0 - below];
    let at = (false, [0.0; 3]);
    let [rod, sheet] = leaning_sheets(0.01);
    for (name, tool) in [("rod", &rod), ("sheet", &sheet)] {
        for back in [false, true] {
            let cubic = placed_cubic(y, false, back, [0.0; 3]);
            leaning_on_the_top(name, [&cubic, tool], at, (&areas, 1e-8), doc);
        }
    }
    // The circle about (1.5, h), h^2 = 100^2 - 0.5^2: y = h - sqrt(100^2 - (x - 1.5)^2).
    let h = (1e4_f64 - 0.25).sqrt();
    let under =
        |x: f64| h * x - 0.5 * (x * (1e4 - x * x).sqrt() + 1e4 * scx_num::fmath::asin(x / 100.0));
    let side = under(1.5) - under(0.5);
    let lobe = -2.0 * under(0.5);
    let areas = [side, side, lobe, 15.0 - 2.0 * side, 15.0 - lobe];
    let round = ball([1.5, h, 10.0], 100.0);
    let [rod, sheet] = leaning_sheets(0.001);
    let plane = leaning_plane(0.001, false, false, [0.0; 3]);
    let upright = leaning_plane(1e9, false, false, [0.0; 3]);
    for (name, tool) in [
        ("ball, plane", &plane),
        ("ball, upright", &upright),
        ("ball, rod", &rod),
        ("ball, sheet", &sheet),
    ] {
        leaning_on_the_top(name, [&round, tool], at, (&areas, 1e-8), doc);
    }
}

/// A finite sheet that leans on the top by 0.01, its cut y = 0 from x = `from` on: the cubic is beside its plane all
/// along and its cut only from there. Three pieces.
#[test]
fn a_leaning_sheet_s_cut_ends_where_the_sheet_does() {
    let doc = Document::default();
    let y = [0.0, 0.0, 0.0016, -0.0007];
    let [above, below, _] = arch(y, 0.9);
    let body = cuboid([0.0, -5.0, 0.0], [3.0, 5.0, 10.0], doc);
    let top = face_at(&body, 2, 10.0);
    for from in [0.5, 1.0, 2.0] {
        let side = [
            [from, 1.0, 9.99],
            [4.0, 1.0, 9.99],
            [4.0, -1.0, 10.01],
            [from, -1.0, 10.01],
        ];
        let n = (1.0_f64 + 1e-4).sqrt();
        let (strip, sf) = sheet(&[(&side, [0.0, -0.01 / n, -1.0 / n])], doc);
        let flat = Tool::Sheet {
            sheet: &strip,
            facing: sf[0],
        };
        for back in [false, true] {
            let cubic = placed_cubic(y, false, back, [0.0; 3]);
            for tools in [[Tool::Surface(&cubic), flat], [flat, Tool::Surface(&cubic)]] {
                let done = cut(&body, &[top], &tools).unwrap();
                covers(&body, &[top], &done);
                let got = piece_areas(&done, top);
                let mut areas = [below, 15.0 + above - below, 15.0 - above];
                assert_eq!(got.len(), 3, "{from}: {got:?}");
                for (g, w) in got.iter().zip(want(&mut areas)) {
                    assert!((g - w).abs() < 1e-8, "{from}: {got:?}, {w}");
                }
            }
        }
    }
}

/// A rod's side by two planes near its tangent plane, x = 4.999 and x = 4.999 + 2e-6 z: each cut lies within 1e-5
/// of the other plane, and up to 5e-4 from the other cut, which it crosses at z = 0. Six pieces, one of
/// them in two by the seam, wherever that is.
#[test]
fn cuts_of_planes_that_lean_on_a_rod_still_cross() {
    let doc = Document::default();
    let (d, e) = (4.999, 2e-6);
    let plane = |e: f64| Surface::Plane(Plane::new(frame([d, 0.0, 0.0], [1.0, 0.0, -e])));
    let [straight, tilted] = [plane(0.0), plane(e)];
    // Half the angle each cuts off, and the area between the two from z = 0 up or down.
    let half = |z: f64| scx_num::fmath::acos((d + e * z) / 5.0);
    let between = |way: f64| {
        let n = 200;
        let w = |i: usize| {
            if i == 0 || i == n {
                1.0
            } else {
                f64::from(2 + 2 * (i as u32 % 2))
            }
        };
        let f = |i: usize| (half(way * 5.0 * i as f64 / n as f64) - half(0.0)).abs();
        5.0 * (0..=n).map(|i| w(i) * f(i)).sum::<f64>() * 5.0 / n as f64 / 3.0
    };
    let (up, down) = (between(1.0), between(-1.0));
    let inner = 2.0 * 50.0 * half(0.0);
    let (inner, outer) = (inner - 2.0 * up, 100.0 * PI - inner - 2.0 * down);
    for seam in [0.0_f64, 0.6131, PI / 2.0, PI] {
        let x = Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0);
        let axis = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, x).unwrap();
        let (r, h) = (Length::from_mm(5.0), Length::from_mm(10.0));
        let body = cylinder(&axis, r, h, &doc).unwrap().body;
        let side = curved_faces(&body)[0];
        // The seam parts the piece it runs through, its side's share of it a wall 10 high less half of what
        // lies within.
        let mut areas = vec![up, up, down, down];
        areas.extend(if seam == 0.0 {
            vec![0.5 * inner, 0.5 * inner, outer]
        } else {
            let part = 50.0 * seam - 0.5 * inner - down - up;
            vec![inner, part, outer - part]
        });
        for tools in [[&straight, &tilted], [&tilted, &straight]] {
            let done = cut(&body, &[side], &tools.map(Tool::Surface)).unwrap();
            covers(&body, &[side], &done);
            let got = piece_areas(&done, side);
            assert_eq!(got.len(), areas.len(), "{seam}: {got:?}");
            for (g, w) in got.iter().zip(want(&mut areas.clone())) {
                assert!((g - w).abs() < 1e-7, "{seam}: {got:?}, {w}");
            }
        }
    }
}

/// Cuts that leave one point of the block's side and are 2.7e-5 apart at the far one: three pieces,
/// never the face with a cut missing. The cubics are beside the line y = 0 at their start, and the second
/// crosses it and comes back to its end.
#[test]
fn cuts_that_end_just_apart_part_the_face() {
    let doc = Document::default();
    let body = cuboid([0.0, -5.0, 0.0], [3.0, 5.0, 10.0], doc);
    let top = face_at(&body, 2, 10.0);
    for y in [
        [3.6e-6, 1.2e-6, 8.9e-6, 2.66e-5],
        [-1.6e-4, -1.7e-4, 1.3e-5, 0.0],
    ] {
        for lean in [0.01, 1e9] {
            for back in [false, true] {
                let cubic = placed_cubic(y, false, back, [0.0; 3]);
                let flat = leaning_plane(lean, false, back, [0.0; 3]);
                for tools in [[&cubic, &flat], [&flat, &cubic]] {
                    let done = cut(&body, &[top], &tools.map(Tool::Surface))
                        .unwrap_or_else(|e| panic!("{y:?} {lean}: {e:?}"));
                    assert_eq!(piece_areas(&done, top).len(), 3, "{y:?} {lean}");
                }
            }
        }
    }
}

/// Sheets of two tools that run from a hole to the plate's side: cuts that join the hole's rim to the outline
/// bound one piece on both sides until the second is there. One sheet alone parts nothing.
#[test]
fn sheets_from_a_hole_to_the_side_part_the_face_together() {
    let doc = Document::default();
    let plate = cuboid([-10.0, -10.0, 0.0], [10.0, 10.0, 10.0], doc);
    let pin = cylinder(
        &frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Length::from_mm(12.0),
        &doc,
    );
    let pin = pin.unwrap().body;
    let b = run(|cx| scx_boolean::boolean(&plate, &pin, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = face_at(&b, 2, 10.0);
    let along_x = [
        [1.0, 0.0, -5.0],
        [12.0, 0.0, -5.0],
        [12.0, 0.0, 15.0],
        [1.0, 0.0, 15.0],
    ];
    let along_y = [
        [0.0, 1.0, -5.0],
        [0.0, 12.0, -5.0],
        [0.0, 12.0, 15.0],
        [0.0, 1.0, 15.0],
    ];
    let (x, xf) = sheet(&[(&along_x, [0.0, -1.0, 0.0])], doc);
    let (y, yf) = sheet(&[(&along_y, [1.0, 0.0, 0.0])], doc);
    let x = Tool::Sheet {
        sheet: &x,
        facing: xf[0],
    };
    let y = Tool::Sheet {
        sheet: &y,
        facing: yf[0],
    };
    let whole = 400.0 - 25.0 * PI;
    for tools in [[x, y], [y, x]] {
        let done = cut(&b, &[top], &tools).unwrap();
        covers(&b, &[top], &done);
        same(&piece_areas(&done, top), &[0.25 * whole, 0.75 * whole]);
    }
}

/// A spline cut from the side on that is y = 0 from x = `d` on, with a flat sheet's cut of that line from `d`. Before
/// it the spline stays within 1e-5 of the sheet's start, level or out by 5.8e-6 and back: the block's top and a rod's
/// side are parted once, in either order, by one edge of both. Where it runs out by 2.9e-4 there, to one side
/// and back to the other in less than 1e-5 of x, it is not the sheet's cut: what lies between is too thin to
/// keep, so the two pieces by hand or a refusal by name, and no other count. So where it runs out by 9.5e-6,
/// within 1e-5 of its own start and not of the sheet. Either order gives the same of the two.
#[test]
fn a_hairpin_before_a_sheets_cut_parts_the_face_once() {
    let doc = Document::default();
    let n = [0.0, -1.0, 0.0];
    let body = cuboid([0.0, -5.0, 0.0], [3.0, 5.0, 10.0], doc);
    let top = (face_at(&body, 2, 10.0), body, [15.0, 15.0]);
    let on_x = |turn: f64| {
        let (s, c) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
        let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::new(0.0, s, c)).unwrap();
        let b = cylinder(&f, Length::from_mm(10.0), Length::from_mm(3.0), &doc);
        let b = b.unwrap().body;
        // From the seam to the line, and the rest of the rod's side.
        (
            curved_faces(&b)[0],
            b,
            [30.0 * turn, 60.0 * PI - 30.0 * turn],
        )
    };
    for (name, (face, body, areas)) in [
        ("top", top),
        ("rod", on_x(PI / 2.0)),
        ("seam", on_x(0.6131)),
    ] {
        let there_and_back = |d: f64, h: f64| (d, h, [[d / 3.0, h], [2.0 * d / 3.0, -h]], 2.0);
        let (d, h) = (9.99e-6, 12.8e-6);
        for (d, h, [p, q], last) in [
            there_and_back(5e-6, 0.0),
            there_and_back(9e-6, 0.0),
            there_and_back(5e-6, 2e-5),
            there_and_back(5e-6, 0.001),
            there_and_back(9e-6, 0.001),
            (d, h, [[0.005 * d, h], [0.010 * d, h]], 5.0),
        ] {
            let xy = [[0.0, 0.0], p, q, [d, 0.0]];
            let knots = [[0.0; 4].as_slice(), &[1.0; 3], &[last; 4]].concat();
            let xy = xy.into_iter().chain([[1.0, 0.0], [2.0, 0.0], [3.0, 0.0]]);
            let net = xy.flat_map(|[x, y]| [[x, y, 9.0], [x, y, 11.0]]);
            let net = scx_nurbs_surface::Net::new(7, 2, net.collect()).unwrap();
            let along = scx_nurbs::KnotVector::new(3, knots).unwrap();
            let up = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let bent = scx_nurbs_surface::NurbsSurface::new(along, up, net, None).unwrap();
            let bent = Surface::Nurbs(std::sync::Arc::new(bent));
            let side = [
                [d, 0.0, 9.0],
                [3.0, 0.0, 9.0],
                [3.0, 0.0, 11.0],
                [d, 0.0, 11.0],
            ];
            let (strip, sf) = sheet(&[(&side, n)], doc);
            let flat = Tool::Sheet {
                sheet: &strip,
                facing: sf[0],
            };
            let bent = Tool::Surface(&bent);
            let told = [[bent, flat], [flat, bent]].map(|tools| cut(&body, &[face], &tools));
            assert_eq!(told[0].is_ok(), told[1].is_ok(), "{name} {d} {h}: {told:?}");
            for told in told {
                if let (true, Err(BooleanError::Unsupported(_) | BooleanError::Refused(_))) =
                    (h > 1e-4 || last > 2.0, &told)
                {
                    continue;
                }
                let done = told.unwrap_or_else(|e| panic!("{name} {d} {h}: {e:?}"));
                covers(&body, &[face], &done);
                same(&piece_areas(&done, face), &areas);
                let edges: Vec<Vec<u32>> = made(&done).into_iter().map(|(_, t)| t).collect();
                assert_eq!(edges, [[1, 2]], "{name} {d} {h}");
                run(|cx| scx_check::contract(&done.body, cx, scx_check::Contacts::Refused))
                    .unwrap_or_else(|e| panic!("{name} {d} {h}: {e:?}"));
            }
        }
    }
}

// Cuts that leave one point close together.

/// A cut of the height o + a x + k x^2 / 2 + c x^3 at x, with `[o, a, k, c]`.
type Rise = [f64; 4];

/// How a cut is made: by a plane or the rod round a circle of that start, slope and curvature there (c is 0), or
/// by an upright spline sheet.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Made {
    Conic,
    Net,
}

/// Where the cuts of a fan start and how their tools are turned: over x = 0 to `long`, from the other end where
/// `far`, mirrored in y = 0 where `flip`, the tools turned over where `back`.
#[derive(Debug, Clone, Copy)]
struct Lie {
    long: f64,
    far: bool,
    flip: bool,
    back: bool,
}

/// The centre's height over the start, its place along x, and the radius of the circle of `rise`.
fn round([o, a, k, _]: Rise) -> [f64; 3] {
    let size = (1.0 + a * a).sqrt();
    let r = size * size * size / k;
    [o + r / size, -a * r / size, r]
}

/// The height of the cut at x = `long`, and the area under it over 0 to there: on a wall, the rod's, whose arcs are
/// longer than the heights.
fn risen(rise: Rise, made: Made, long: f64, wall: bool) -> (f64, f64) {
    let [o, a, k, c] = rise;
    let at = |x: f64| {
        if made == Made::Conic && k != 0.0 {
            let [y, x0, r] = round(rise);
            let d = x - x0;
            y - r.signum() * (r * r - d * d).sqrt()
        } else {
            o + x * (a + x * (k / 2.0 + x * c))
        }
    };
    let wide = |y: f64| {
        if wall {
            10.0 * scx_num::fmath::asin(y / 10.0)
        } else {
            y
        }
    };
    let n = 2000;
    let step = long / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let weight = [if i % 2 == 1 { 4.0 } else { 2.0 }, 1.0][usize::from(i == 0 || i == n)];
            weight * wide(at(f64::from(i) * step))
        })
        .sum();
    (at(long), sum * step / 3.0)
}

/// The tool of the cut, from z = -5 to `high`; on a wall, its sheet stands from x = 5 to 15 over y and z.
fn riser(rise: Rise, made: Made, lie: Lie, wall: bool, high: f64) -> Surface {
    let [o, a, k, c] = rise;
    let side = if lie.flip { -1.0 } else { 1.0 };
    let along = |x: f64| if lie.far { lie.long - x } else { x };
    let ahead = if lie.far { -1.0 } else { 1.0 };
    let turn = if lie.back { -1.0 } else { 1.0 };
    if made == Made::Conic && !wall {
        if k == 0.0 {
            return plane(
                [along(0.0), side * o, 0.0],
                [-a * ahead * side * turn, turn, 0.0],
            );
        }
        let [y, x, r] = round(rise);
        let axis = frame([along(x), side * y, 0.0], [0.0, 0.0, turn]);
        let round = scx_surface::Cylinder::new(axis, Length::from_mm(r.abs()), Sense::Forward);
        return Surface::Cylinder(round.unwrap());
    }
    let (b, q) = (a * lie.long / 3.0, k * lie.long * lie.long / 6.0);
    let last = o + 3.0 * b + 3.0 * q + c * lie.long * lie.long * lie.long;
    let mut poles: Vec<[f64; 2]> = [o, o + b, o + 2.0 * b + q, last]
        .into_iter()
        .enumerate()
        .map(|(i, y)| [along(lie.long * i as f64 / 3.0), side * y])
        .collect();
    if lie.back {
        poles.reverse();
    }
    let net = poles.into_iter().flat_map(|[x, y]| {
        if wall {
            [[5.0, y, x], [15.0, y, x]]
        } else {
            [[x, y, -5.0], [x, y, high]]
        }
    });
    let across = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let up = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]);
    let net = scx_nurbs_surface::Net::new(4, 2, net.collect()).unwrap();
    Surface::Nurbs(std::sync::Arc::new(
        scx_nurbs_surface::NurbsSurface::new(across.unwrap(), up.unwrap(), net, None).unwrap(),
    ))
}

/// The areas of the pieces that cuts of `rises`, each above the one before it, part the face in: the top of a block
/// over x = 0 to `long` and y = -5 to 5, or the side of a rod of radius 10 and that height,
/// whose seam, opposite the cuts, ends the two outer pieces.
fn fanned(rises: &[(Rise, Made)], long: f64, wall: bool) -> Vec<f64> {
    let under: Vec<f64> = rises
        .iter()
        .map(|&(r, m)| risen(r, m, long, wall).1)
        .collect();
    let whole = if wall { 20.0 * PI * long } else { 10.0 * long };
    let (first, last) = (under[0], under[under.len() - 1]);
    let mut out: Vec<f64> = under.windows(2).map(|w| w[1] - w[0]).collect();
    out.extend([whole / 2.0 + first, whole / 2.0 - last]);
    out.sort_by(f64::total_cmp);
    out
}

/// The face split by the tools of `rises` in `order`, on the body it is of.
fn fan(rises: &[(Rise, Made)], order: &[usize], lie: Lie, wall: bool) -> (Brep, FaceId, Res) {
    let doc = Document::default();
    let (body, face) = if wall {
        // The seam on the far side of the cuts.
        let up = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, -Vec3::X).unwrap();
        let (r, h) = (Length::from_mm(10.0), Length::from_mm(lie.long));
        let body = cylinder(&up, r, h, &doc).unwrap().body;
        let face = curved_faces(&body)[0];
        (body, face)
    } else {
        let body = cuboid([0.0, -5.0, 0.0], [lie.long, 5.0, 10.0], doc);
        let face = face_at(&body, 2, 10.0);
        (body, face)
    };
    let tools: Vec<Surface> = order
        .iter()
        .map(|&i| riser(rises[i].0, rises[i].1, lie, wall, 15.0))
        .collect();
    let tools: Vec<Tool<'_>> = tools.iter().map(Tool::Surface).collect();
    let done = cut(&body, &[face], &tools);
    (body, face, done)
}

/// Each fan in every order of its tools, from either end, mirrored and with the tools turned over: a piece
/// between each two cuts and the rest, by their closed-form areas, and the contract holds.
fn fans(name: &str, rises: &[(Rise, Made)], long: f64, wall: bool) {
    // A spline sheet's section of a rod is fitted, well within the resolution.
    let within = if wall { 5e-6 } else { 2e-6 };
    let want = fanned(rises, long, wall);
    let orders: &[&[usize]] = match rises.len() {
        2 => &[&[0, 1], &[1, 0]],
        _ => &[&[0, 1, 2], &[2, 1, 0], &[1, 2, 0]],
    };
    for order in orders {
        for turned in 0..8 {
            let [far, flip, back] = [1, 2, 4].map(|bit| turned & bit != 0);
            let lie = Lie {
                long,
                far,
                flip,
                back,
            };
            let (body, face, done) = fan(rises, order, lie, wall);
            let done = done.unwrap_or_else(|e| panic!("{name} {order:?} {lie:?}: {e:?}"));
            covers(&body, &[face], &done);
            let got = piece_areas(&done, face);
            assert_eq!(got.len(), want.len(), "{name} {order:?} {lie:?}: {got:?}");
            for (g, w) in got.iter().zip(&want) {
                assert!(
                    (g - w).abs() < within * long,
                    "{name} {order:?} {lie:?}: {g} for {w}"
                );
            }
            run(|cx| scx_check::contract(&done.body, cx, scx_check::Contacts::Refused))
                .unwrap_or_else(|e| panic!("{name} {order:?} {lie:?}: {e:?}"));
        }
    }
}

/// The cubic of #4954, whose control points stand 3.6e-6, 1.2e-6, 8.9e-6 and 2.66e-5 over y = 0: it leaves its
/// start towards that line and ends 2.66e-5 from it.
const TOWARDS: Rise = [3.6e-6, -2.4e-6, 2.0 * 10.1e-6 / 3.0, -1e-7 / 27.0];

/// Two cuts that start 3.6e-6 apart, run towards each other there and end 2.66e-5 apart part the top in three, and
/// so a rod's side with its seam (#4954).
#[test]
fn cuts_from_one_point_that_first_draw_together_part_the_face() {
    let line = ([0.0; 4], Made::Conic);
    let net = ([0.0; 4], Made::Net);
    let towards = (TOWARDS, Made::Net);
    let want = fanned(&[line, towards], 3.0, false);
    assert!((want[0] - 3.0 * (3.6 + 1.2 + 8.9 + 26.6) * 1e-6 / 4.0).abs() < 1e-15);
    fans("plane", &[line, towards], 3.0, false);
    fans("spline line", &[net, towards], 3.0, false);
    fans("rod", &[net, towards], 3.0, true);
}

/// Cuts that leave one point at angles from 1e-7 up, as planes' lines and as splines, where they start at one
/// place and where they start 9e-6 apart and lean towards each other first: circles and their spline
/// parabolas that turn back 1e-6 before they meet, and a cubic without curvature at its start.
#[test]
fn cuts_from_one_point_part_the_face_at_any_angle() {
    for made in [Made::Conic, Made::Net] {
        let flat = ([0.0; 4], made);
        for (angle, long) in [(1e-7, 300.0), (1e-6, 30.0), (1e-5, 3.0), (1e-3, 3.0)] {
            fans(
                "apart",
                &[flat, ([0.0, angle, 0.0, 0.0], made)],
                long,
                false,
            );
        }
        for (angle, long) in [(1e-6, 60.0), (1e-5, 6.0), (1e-3, 3.0)] {
            let turn: Rise = [9e-6, -angle, angle * angle / (2.0 * 8e-6), 0.0];
            fans("turning back", &[flat, (turn, made)], long, false);
        }
    }
    let late = 1.5 * 8e-6 / 1e-3;
    let late: Rise = [9e-6, -1e-3, 0.0, 1e-3 / (3.0 * late * late)];
    fans(
        "late",
        &[([0.0; 4], Made::Conic), (late, Made::Net)],
        0.5,
        false,
    );
}

/// Three cuts from one point, each starting above the one before and leaning towards it.
#[test]
fn three_cuts_from_one_point_part_the_face() {
    let bent = |o: f64, a: f64| -> Rise { [o, -a, a * a / (1.6 * 4e-6), 0.0] };
    for (made, wall) in [(Made::Conic, false), (Made::Net, false), (Made::Net, true)] {
        let of = |r: Rise| (r, made);
        // As circles, and on the rod, these are refused by name, as tools that share part of a stretch.
        if made == Made::Net && !wall {
            let rises = [[0.0; 4], bent(4e-6, 3e-4), bent(8e-6, 6e-4)];
            fans("bent", &rises.map(of), 3.0, wall);
        }
        let rises = [[0.0; 4], [0.0, 1e-5, 0.0, 0.0], [0.0, 3e-5, 0.0, 0.0]];
        fans("straight", &rises.map(of), 3.0, wall);
    }
}

/// The order of cuts from one point is paid for: every shorter grant ends as that, never as another split.
#[test]
fn cuts_from_one_point_are_ordered_on_the_budget() {
    let doc = Document::default();
    let body = cuboid([0.0, -5.0, 0.0], [3.0, 5.0, 10.0], doc);
    let top = face_at(&body, 2, 10.0);
    let lie = Lie {
        long: 3.0,
        far: false,
        flip: false,
        back: false,
    };
    let line = riser([0.0; 4], Made::Conic, lie, false, 15.0);
    let towards = riser(TOWARDS, Made::Net, lie, false, 15.0);
    let under = |limit: u64| {
        let (settings, mut scratch) = (Settings::new().with_budget(limit), Scratch::new());
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let tools = [Tool::Surface(&line), Tool::Surface(&towards)];
        split_faces(&body, &[top], &tools, &mut cx)
    };
    let work = under(Settings::new().budget().limit()).unwrap().report.work;
    assert_eq!(piece_areas(&under(work).unwrap(), top).len(), 3);
    let step = usize::try_from(work / 200).unwrap().max(1);
    for limit in (0..work).step_by(step).chain(work.saturating_sub(40)..work) {
        let got = under(limit);
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {work}: {got:?}"
        );
    }
}

/// Three cuts up a rod's side from one point that run within 1e-5 of each other for a while, and part where no order
/// of the three is clear: four pieces, or a refusal by name, never a side with two cuts missing.
#[test]
fn cuts_up_a_rod_are_never_left_out_without_a_word() {
    let rises = [
        [0.0, -0.0044284, 0.0, 0.0],
        [8.96147e-6, -0.0045368736, 0.0, 0.0280744690],
        [9.57888e-6, -0.0045439771, 0.0, 0.0287024293],
    ]
    .map(|r| (r, Made::Net));
    for turned in 0..8 {
        let [far, flip, back] = [1, 2, 4].map(|bit| turned & bit != 0);
        let lie = Lie {
            long: 3.0,
            far,
            flip,
            back,
        };
        for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
            let (_, face, done) = fan(&rises, &order, lie, true);
            match done {
                Ok(done) => assert_eq!(piece_areas(&done, face).len(), 4, "{order:?} {lie:?}"),
                Err(BooleanError::Unsupported(scx_boolean::BooleanUnsupported::Split(
                    scx_boolean::SplitUnsupported::Crossing { face: at, .. },
                ))) => assert_eq!(at, face),
                Err(BooleanError::Refused(BooleanRefusal::Split(SplitRefusal::ToolsOverlap {
                    ..
                }))) => {}
                Err(e) => panic!("{order:?} {lie:?}: {e:?}"),
            }
        }
    }
}
