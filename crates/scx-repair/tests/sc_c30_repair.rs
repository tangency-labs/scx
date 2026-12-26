// Written for solidcorex. Apache-2.0.
//! SolidCraft's Repair Part tests of the c30 pin (#37306, issue #37221): a missing flat face with
//! holes is one face, its outline and holes together, not a face over each loop. Each body is
//! judged against its own closed form, never a number read from SolidCraft.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, FaceId, RegionId, ShellRecord, VertexId};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{OnItemFailure, PatchCause, RepairCause, RepairError, patch_holes};
use scx_stitch::{Want, stitch};
use scx_testkit::bodies::made;

fn with_cx<T>(d: &Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `faces` of `body` copied into `dr` as one sheet, a shell of its own.
fn add_sheet<'a>(dr: &mut Draft, body: &Brep, faces: impl Iterator<Item = scx_brep::Face<'a>>) {
    let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for f in faces {
        let mut rec = f.record().clone();
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            let e = u.edge;
            if let Some(&x) = es.get(&e) {
                u.edge = x;
                continue;
            }
            let mut g = body.edge(e).unwrap().geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = *vs.entry(v).or_insert_with(|| {
                    dr.add_vertex(body.vertex(v).unwrap().record().clone())
                        .unwrap()
                });
            }
            let x = dr.add_edge(g).unwrap();
            es.insert(e, x);
            u.edge = x;
        }
        rec.sides = [shell, shell];
        dr.add_face(rec).unwrap();
    }
}

/// `body`'s faces but those the closure names, each its own sheet, stitched open.
fn without(body: &Brep, leave: impl Fn(&scx_brep::Face<'_>) -> bool, d: &Document) -> Brep {
    let mut sheets = Vec::new();
    for f in body.faces().filter(|f| !leave(f)) {
        let mut dr = Draft::new();
        add_sheet(&mut dr, body, core::iter::once(f));
        sheets.push(dr.finish(d).map_err(|u| u.cause).unwrap().0);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    with_cx(d, |cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// Solids open at a flat end, each without its flat faces at its height `z`, as one body: a
/// sheet each, their edges numbered in the order given.
fn open_ends(solids: &[(&Brep, f64)], d: &Document) -> Brep {
    let mut dr = Draft::new();
    for &(solid, z) in solids {
        let gone: Vec<FaceId> = solid
            .faces()
            .filter(|f| {
                f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .all(|u| (u.start().point().z - z).abs() < 1e-7)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(gone.len(), 1, "{z}");
        add_sheet(
            &mut dr,
            solid,
            solid.faces().filter(|f| !gone.contains(&f.id())),
        );
    }
    dr.finish(d).map_err(|u| u.cause).unwrap().0
}

fn frame(at: [f64; 3], turn: f64) -> Frame {
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        x,
    )
    .unwrap()
}

fn cuboid(at: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&frame(at, 0.0), size.map(Length::from_mm), &doc)
        .unwrap()
        .body
}

/// The cylinder about z from `at` up, its seam at the angle `turn`.
fn bore(at: [f64; 3], turn: f64, r: f64, h: f64) -> Brep {
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    made::cylinder(&frame(at, turn), r, h, &Document::default())
        .unwrap()
        .body
}

fn combined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(&Document::default(), |cx| boolean(a, b, op, cx))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    combined(a, b, BooleanOp::Subtract)
}

/// Every flat face of `solid` whose edges all lie at the height `z` along `up` and whose
/// outline is `gone`'s: the faces with a vertex at one of the points `gone`.
fn faces_at(solid: &Brep, up: Vec3, z: f64, gone: &[Point3]) -> Vec<FaceId> {
    solid
        .faces()
        .filter(|f| {
            let mut ends: Vec<Point3> = f
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.start().point())
                .collect();
            ends.dedup();
            ends.iter()
                .all(|p| ((*p - Point3::new(0.0, 0.0, 0.0)).dot(up) - z).abs() < 1e-6)
                && ends
                    .iter()
                    .any(|p| gone.iter().any(|g| (*p - *g).length() < 1e-6))
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The form of the open body's faces and edges.
#[derive(Clone, Copy, Debug)]
enum Form {
    Own,
    Nurbs,
}

/// `body` with every face and edge on its NURBS form.
fn on_nurbs(body: &Brep, d: &Document) -> Brep {
    use scx_brep::EdgeShape;
    let faces = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let mut t = faces.edit();
    for e in faces.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        if matches!(curve, scx_curve::Curve::Nurbs(_)) {
            continue;
        }
        let n = curve.nurbs_over(*interval).unwrap();
        let interval = n.domain();
        t.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: scx_curve::Curve::Nurbs(std::sync::Arc::new(n)),
            interval,
        };
    }
    for f in faces.faces() {
        let (mut b, stop) = (Budget::unlimited(), Stop::new());
        t.write_pcurves_fitting(f.id(), d, scx_brep::op::Proofs::Prove, &mut b, &stop)
            .unwrap();
    }
    t.finish(d).map_err(|u| u.cause).unwrap().0
}

/// `solid` without its faces `gone`, its holes patched: the solid again, each missing face one
/// face, the volume and the area its own (a loop covered twice adds area).
fn comes_back(
    form: Form,
    what: &str,
    solid: &Brep,
    gone: &[FaceId],
    of: usize,
    volume_of: f64,
) -> Result<(), String> {
    let d = Document::default();
    if gone.len() != of {
        return Err(format!(
            "{what}: {} faces to remove, wanted {of}",
            gone.len()
        ));
    }
    assert!(
        (volume(solid) - volume_of).abs() < 1e-9 * volume_of,
        "{what}"
    );
    let open = without(solid, |f| gone.contains(&f.id()), &d);
    let open = match form {
        Form::Own => open,
        Form::Nurbs => on_nurbs(&open, &d),
    };
    let fixed = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Collect, cx))
        .map_err(|e| format!("{what}: {e}"))?
        .done
        .body;
    let clean = with_cx(&d, |cx| scx_check::check(&fixed, cx, Scope::Full)).unwrap();
    let faces = (fixed.faces().len(), solid.faces().len());
    let is_solid = fixed.regions().any(scx_brep::Region::is_solid);
    let volumes = (if is_solid { volume(&fixed) } else { 0.0 }, volume_of);
    let areas = (area(&fixed), area(solid));
    // A net's circle is its own to a rounding; an edge written by projection is within the zone.
    let within = match form {
        Form::Own => 1e-9,
        Form::Nurbs => 1e-6,
    };
    let same = |(a, b): (f64, f64)| (a - b).abs() < within * b;
    if faces.0 == faces.1 && clean.is_clean() && same(volumes) && same(areas) {
        Ok(())
    } else {
        Err(format!(
            "{what}: faces {faces:?} volume {volumes:?} area {areas:?} clean {}",
            clean.is_clean()
        ))
    }
}

/// SolidCraft's `a_missing_flat_face_with_holes_comes_back_as_one_face` (#37221).
#[test]
fn a_missing_flat_face_with_holes_comes_back_as_one_face() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let block = cuboid([0.0; 3], [20.0, 20.0, 10.0]);
    let corner = |z: f64| Point3::new(0.0, 0.0, z);
    let mut failed = Vec::new();
    let mut run = |what: &str, solid: &Brep, gone: Vec<FaceId>, of: usize, volume: f64| {
        for form in [Form::Own, Form::Nurbs] {
            let what = format!("{what}, {form:?}");
            failed.extend(comes_back(form, &what, solid, &gone, of, volume).err());
        }
    };
    let plate = cut(&block, &bore([10.0, 10.0, -1.0], 0.0, 3.0, 12.0));
    let v = 4000.0 - 90.0 * PI;
    let bottom = faces_at(&plate, up, 0.0, &[corner(0.0)]);
    let both: Vec<FaceId> = bottom
        .iter()
        .copied()
        .chain(faces_at(&plate, up, 10.0, &[corner(10.0)]))
        .collect();
    run("a hole, no bottom", &plate, bottom, 1, v);
    run("a hole, neither end", &plate, both, 2, v);
    // Two holes, one of them blind and square.
    let two = cut(
        &cut(&block, &bore([5.0, 5.0, -1.0], 0.0, 2.0, 12.0)),
        &cuboid([11.0, 11.0, -1.0], [5.0, 6.0, 7.0]),
    );
    let bottom = faces_at(&two, up, 0.0, &[corner(0.0)]);
    run("two holes", &two, bottom, 1, 4000.0 - 40.0 * PI - 180.0);
    // A round tube, and a hole a hair from its outer rim.
    let rod = bore([0.0; 3], 0.0, 10.0, 10.0);
    let rim = |r: f64| Point3::new(r, 0.0, 0.0);
    let tube = cut(&rod, &bore([0.0, 0.0, -1.0], 0.0, 6.0, 12.0));
    let bottom = faces_at(&tube, up, 0.0, &[rim(10.0)]);
    run("tube", &tube, bottom, 1, 640.0 * PI);
    let near = cut(&rod, &bore([8.99, 0.0, -1.0], 0.0, 1.0, 12.0));
    let bottom = faces_at(&near, up, 0.0, &[rim(10.0)]);
    run("a hole near the rim", &near, bottom, 1, 990.0 * PI);
    // Thin walls, the bore's seam turned from the outside's: a point of the bore's polygon may
    // lie outside the outer rim's.
    for (wall, turn) in [(1.8, 0.19635), (1.0, 0.1), (0.5, 1.0)] {
        let r = 100.0 - wall;
        let tube = cut(
            &bore([0.0; 3], 0.0, 100.0, 30.0),
            &bore([0.0, 0.0, -1.0], turn, r, 32.0),
        );
        let bottom = faces_at(&tube, up, 0.0, &[rim(100.0)]);
        let v = 30.0 * PI * (10000.0 - r * r);
        run(&format!("wall {wall}"), &tube, bottom, 1, v);
    }
    // Turned about x by the angle whose cosine is 0.8, and away from the origin.
    let place = Affine::from_axes(
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.8, 0.6),
        Vec3::new(0.0, -0.6, 0.8),
        Point3::new(100.0, 200.0, 300.0),
    );
    let mut d = plate.edit();
    d.transform(&place, &Document::default()).unwrap();
    let away = d.finish(&Document::default()).unwrap().0;
    let up = Vec3::new(0.0, -0.6, 0.8);
    let bottom = faces_at(&away, up, 120.0, &[Point3::new(100.0, 200.0, 300.0)]);
    run("turned and moved", &away, bottom, 1, v);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// SolidCraft's `a_pin_in_a_missing_faces_bore_gets_its_own_end` (#37221): a missing flat face
/// round a pin that stands in its bore; the pin's end is a face of its own.
#[test]
fn a_pin_in_a_missing_faces_bore_gets_its_own_end() {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let plate = cut(
        &cuboid([0.0; 3], [20.0, 20.0, 10.0]),
        &bore([10.0, 10.0, -1.0], 0.0, 6.0, 8.0),
    );
    let pinned = combined(
        &plate,
        &bore([10.0, 10.0, 0.0], 0.0, 3.0, 8.0),
        BooleanOp::Union,
    );
    let v = 4000.0 - 7.0 * 27.0 * PI;
    let outline = Point3::new(0.0, 0.0, 0.0);
    let end = Point3::new(13.0, 10.0, 0.0);
    let bottom = faces_at(&pinned, up, 0.0, &[outline]);
    let ends = faces_at(&pinned, up, 0.0, &[outline, end]);
    let failed: Vec<String> = [
        comes_back(Form::Own, "the plate's bottom", &pinned, &bottom, 1, v),
        comes_back(Form::Own, "and the pin's end", &pinned, &ends, 2, v),
    ]
    .into_iter()
    .filter_map(Result::err)
    .collect();
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A plate with neither end and its bore's wall turned over, as loose surfaces come: the wall is
/// a sheet of its own, whose rims run the outline's way, and the plate still comes back whole.
#[test]
fn a_missing_face_takes_a_hole_whose_wall_is_turned_over() {
    let d = Document::default();
    let plate = cut(
        &cuboid([0.0; 3], [20.0, 20.0, 10.0]),
        &bore([10.0, 10.0, -1.0], 0.0, 3.0, 12.0),
    );
    let ends = [0.0, 10.0].map(|z| {
        faces_at(
            &plate,
            Vec3::new(0.0, 0.0, 1.0),
            z,
            &[Point3::new(0.0, 0.0, z)],
        )
    });
    let open = without(&plate, |f| ends.concat().contains(&f.id()), &d);
    let wall: Vec<FaceId> = open
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let mut t = open.edit();
    t.turn_over(&d, &wall).unwrap();
    let open = t.finish(&d).map_err(|u| u.cause).unwrap().0;
    let made = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Collect, cx)).unwrap();
    assert_eq!(made.holes.len(), 2);
    let fixed = made.done.body;
    assert_eq!(fixed.faces().len(), plate.faces().len());
    let want = 4000.0 - 90.0 * PI;
    assert!((volume(&fixed) - want).abs() < 1e-9 * want);
}

/// Two cups of radius 3 and depth 5 about x = `-apart` and `apart`, the one's mouth at z = 8e-6
/// and its floor above, the other's at z = -8e-6 and its floor below: each mouth lies within the
/// resolution of z = 0, and neither within it of the other's plane.
fn cups(apart: f64) -> [(Brep, f64); 2] {
    let off = 8e-6;
    [
        (bore([-apart, 0.0, off], 0.0, 3.0, 5.0), off),
        (bore([apart, 0.0, -5.0 - off], 0.0, 3.0, 5.0), -off),
    ]
}

/// A can of radius 10 open at z = 0 with [`cups`] in its opening that would cross on its plane:
/// the three loops fail as one item, by name, in either order of the cups, and an opening
/// elsewhere is still filled. The first review of the port found it: each cup's mouth lies in
/// the can's plane, and neither in the other's, so pair by pair each was a hole of the can.
#[test]
fn holes_that_would_cross_on_the_faces_plane_are_refused_together() {
    let d = Document::default();
    let can = bore([0.0; 3], 0.0, 10.0, 20.0);
    let block = cuboid([50.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
    let [up, down] = cups(1.0);
    for order in [[&up, &down], [&down, &up]] {
        let [a, b] = order.map(|(c, z)| (c, *z));
        let open = open_ends(&[(&can, 0.0), a, b, (&block, 0.0)], &d);
        let of = |how| with_cx(&d, |cx| patch_holes(&open, how, cx));
        let skipped = of(OnItemFailure::Skip).unwrap();
        assert_eq!(skipped.holes.len(), 1);
        assert_eq!(
            (skipped.holes[0].item, skipped.holes[0].edges.len()),
            (1, 4)
        );
        let [s] = skipped.done.report.skipped.as_slice() else {
            panic!("{:?}", skipped.done.report.skipped);
        };
        assert_eq!(
            (s.item, s.cause.name(), s.cause.edges().len()),
            (0, "nesting", 3)
        );
        let RepairError::Items(all) = of(OnItemFailure::Collect).unwrap_err() else {
            panic!("not by item");
        };
        assert_eq!(all.len(), 1);
        assert!(matches!(
            of(OnItemFailure::Stop).unwrap_err(),
            RepairError::Cause(RepairCause::Patch(PatchCause::Nesting { .. }))
        ));
    }
}

/// [`cups`] clear of each other: one face with two holes, in either order, and the can's volume
/// less the one cup and with the other.
#[test]
fn holes_a_little_either_side_of_the_faces_plane_are_holes_of_it() {
    let d = Document::default();
    let can = bore([0.0; 3], 0.0, 10.0, 20.0);
    let [up, down] = cups(4.0);
    for order in [[&up, &down], [&down, &up]] {
        let [a, b] = order.map(|(c, z)| (c, *z));
        let open = open_ends(&[a, (&can, 0.0), b], &d);
        let made = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Collect, cx)).unwrap();
        assert_eq!(made.holes.len(), 1);
        assert_eq!(made.holes[0].edges.len(), 3);
        let fixed = made.done.body;
        assert_eq!(fixed.faces().len(), 7);
        let clean = with_cx(&d, |cx| scx_check::check(&fixed, cx, Scope::Full)).unwrap();
        assert!(clean.is_clean(), "{clean:?}");
        let want = 2000.0 * PI;
        assert!((volume(&fixed) - want).abs() < 1e-6 * want);
    }
}

/// A flat face with a hole is an item by the lowest edge of either loop: the cup's mouth is
/// numbered first, then another opening, then the can round the cup.
#[test]
fn a_face_with_holes_comes_in_the_order_of_its_lowest_edge() {
    let d = Document::default();
    let can = bore([0.0; 3], 0.0, 10.0, 20.0);
    let cup = bore([0.0; 3], 0.0, 3.0, 5.0);
    let block = cuboid([50.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
    let open = open_ends(&[(&cup, 0.0), (&block, 0.0), (&can, 0.0)], &d);
    let rims = scx_stitch::open_edges(&open);
    assert_eq!(rims.len(), 6);
    let made = with_cx(&d, |cx| patch_holes(&open, OnItemFailure::Collect, cx)).unwrap();
    let items: Vec<(usize, Vec<EdgeId>)> = made
        .holes
        .iter()
        .map(|h| (h.item, h.edges.clone()))
        .collect();
    let [(0, holed), (1, plain)] = items.as_slice() else {
        panic!("{items:?}");
    };
    // The can's rim, numbered last, and then the cup's, numbered first.
    assert_eq!(holed.as_slice(), [rims[5], rims[0]]);
    assert_eq!(plain.len(), 4);
    let want = 2000.0 * PI - 45.0 * PI + 64.0;
    assert!((volume(&made.done.body) - want).abs() < 1e-9 * want);
}

/// `body` with an edge from `a` to `b` lying in its face `f` as a loop there and back; with
/// `first` that loop heads the face's list.
fn with_slit(
    body: &Brep,
    f: FaceId,
    [a, b]: [Point3; 2],
    first: bool,
) -> Result<Brep, scx_brep::finish::FinishCause> {
    use scx_brep::{EdgeGeom, EdgeShape, EdgeUse, LoopRecord, UseGeom, VertexRecord};
    let d = Document::default();
    let mut t = body.edit();
    let ends = [a, b].map(|p| t.add_vertex(VertexRecord::new(p)).unwrap());
    let along = scx_curve::Curve::Line(scx_curve::Line::through(a, b).unwrap());
    let over = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let e = t
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: along,
                interval: over,
            },
            ends,
        ))
        .unwrap();
    let blank = || UseGeom::Point(scx_num::vector2d::Point2::new(0.0, 0.0));
    let slit = LoopRecord::new(
        [
            scx_num::frame::Sense::Forward,
            scx_num::frame::Sense::Reversed,
        ]
        .map(|s| EdgeUse::new(e, s, blank()))
        .to_vec(),
    );
    // The face anew, so that its edges have its new uses.
    let mut rec = t.remove_face(f).unwrap();
    let at = if first { 0 } else { rec.loops.len() };
    rec.loops.insert(at, slit);
    let f = t.add_face(rec).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    t.write_pcurves_projecting(f, &d, d.resolution().zone(), &mut budget, &stop)
        .unwrap();
    t.finish(&d).map(|(b, _)| b).map_err(|u| u.cause)
}

/// SolidCraft's `a_face_loop_of_no_area_is_removed_and_the_part_passes_the_check` (#34376, issue
/// #34348): a loop there and back along an edge no other face uses goes with its edge and ends;
/// the block is the block again. The same on the block's faces as nets. A face whose list the slit
/// heads, the outer loop second, is no body here: it does not finish.
#[test]
fn a_face_loop_of_no_area_is_taken_out() {
    use scx_repair::{RepairCause, RepairError, Step, repair};
    let d = Document::default();
    let block = cuboid([0.0; 3], [10.0; 3]);
    let nets = scx_bodyq::nurbs_twin(&block, &[]).unwrap().body;
    for (what, block) in [("planes", block), ("nets", nets)] {
        let top = faces_at(
            &block,
            Vec3::new(0.0, 0.0, 1.0),
            10.0,
            &[Point3::new(0.0, 0.0, 10.0)],
        )[0];
        let ends = [Point3::new(3.0, 5.0, 10.0), Point3::new(7.0, 5.0, 10.0)];
        assert!(
            matches!(
                with_slit(&block, top, ends, true),
                Err(scx_brep::finish::FinishCause::Geometry(
                    scx_brep::finish::GeometryCause::LoopOrientation { lp: 1, .. }
                ))
            ),
            "{what}"
        );
        let bad = with_slit(&block, top, ends, false).unwrap();
        let check = |b: &Brep| with_cx(&d, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
        assert!(!check(&bad).is_clean(), "{what}: the check names the slit");
        let done = with_cx(&d, |cx| {
            repair(&bad, &[Step::Loops], OnItemFailure::Collect, cx)
        })
        .unwrap();
        assert!(done.report.skipped.is_empty(), "{what}");
        let fixed = done.body;
        assert_eq!(
            [
                fixed.faces().len(),
                fixed.edges().len(),
                fixed.vertices().len()
            ],
            [6, 12, 8],
            "{what}"
        );
        assert!(check(&fixed).is_clean(), "{what}");
        assert!((volume(&fixed) - 1000.0).abs() < 1e-9);
        let again = with_cx(&d, |cx| {
            repair(&fixed, &[Step::Loops], OnItemFailure::Collect, cx)
        });
        assert!(matches!(
            again,
            Err(RepairError::Cause(RepairCause::NothingToRepair))
        ));
    }
}

/// The slit that runs in from a corner, out and back in the face's own outline, goes too, where the
/// pin leaves it to fail the check: the block again.
#[test]
fn a_slit_that_runs_in_from_the_outline_is_taken_out() {
    use scx_brep::{EdgeGeom, EdgeShape, EdgeUse, UseGeom, VertexRecord};
    let d = Document::default();
    let block = cuboid([0.0; 3], [10.0; 3]);
    let corner = Point3::new(0.0, 0.0, 10.0);
    let top = faces_at(&block, Vec3::new(0.0, 0.0, 1.0), 10.0, &[corner])[0];
    let from = block.vertices().find(|v| v.point() == corner).unwrap().id();
    let tip = Point3::new(3.0, 3.0, 10.0);
    let mut t = block.edit();
    let to = t.add_vertex(VertexRecord::new(tip)).unwrap();
    let line = scx_curve::Line::through(corner, tip).unwrap();
    let interval = scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap();
    let shape = EdgeShape::Curve {
        curve: scx_curve::Curve::Line(line),
        interval,
    };
    let e = t.add_edge(EdgeGeom::new(shape, [from, to])).unwrap();
    let mut rec = t.remove_face(top).unwrap();
    let at = rec.loops[0]
        .uses
        .iter()
        .position(|u| {
            let ends = block.edge(u.edge).unwrap().ends();
            ends[usize::from(u.sense == scx_num::frame::Sense::Reversed)] == from
        })
        .unwrap();
    let blank = || UseGeom::Point(scx_num::vector2d::Point2::new(0.0, 0.0));
    for s in [
        scx_num::frame::Sense::Reversed,
        scx_num::frame::Sense::Forward,
    ] {
        rec.loops[0].uses.insert(at, EdgeUse::new(e, s, blank()));
    }
    let f = t.add_face(rec).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    t.write_pcurves_projecting(f, &d, d.resolution().zone(), &mut budget, &stop)
        .unwrap();
    let bad = t.finish(&d).map_err(|u| u.cause).unwrap().0;
    let check = |b: &Brep| with_cx(&d, |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(!check(&bad).is_clean());
    let done = with_cx(&d, |cx| {
        scx_repair::heal_loops(&bad, OnItemFailure::Collect, cx)
    })
    .unwrap();
    let b = done.body;
    assert_eq!([b.edges().len(), b.vertices().len()], [12, 8]);
    assert!(check(&b).is_clean());
    assert!((volume(&b) - 1000.0).abs() < 1e-9);
}

/// `solid` with every region void: a surface that closes on itself, as a full-turn surface
/// revolve makes one.
fn emptied(solid: &Brep) -> Brep {
    let mut d = solid.edit();
    let ids: Vec<RegionId> = solid.regions().map(scx_brep::Region::id).collect();
    for r in ids {
        d.region_mut(r).unwrap().solid = false;
    }
    d.finish(&Document::default()).unwrap().0
}

/// SolidCraft's `fill_closed_shells` (`an_emptied_solid_is_filled_as_it_was`, #37086): the box of
/// 30 with a cavity of 10 and a box of 4 in that, emptied, is material, empty and material again:
/// 27000 - 1000 + 64. Its faces and regions are the ones it had.
#[test]
fn an_emptied_solid_is_filled_as_it_was() {
    let doc = Document::default();
    let hollow = cut(&cuboid([0.0; 3], [30.0; 3]), &cuboid([10.0; 3], [10.0; 3]));
    let nested = combined(&hollow, &cuboid([13.0; 3], [4.0; 3]), BooleanOp::Union);
    let want = 27000.0 - 1000.0 + 64.0;
    assert!((volume(&nested) - want).abs() < 1e-9 * want);
    let empty = emptied(&nested);
    assert!(!empty.regions().any(scx_brep::Region::is_solid));
    let filled = empty.fill_closed_shells(&doc).unwrap();
    assert!((volume(&filled) - want).abs() < 1e-9 * want);
    for (a, b) in filled.faces().zip(nested.faces()) {
        assert_eq!((a.id(), a.record().sides), (b.id(), b.record().sides));
    }
    for (a, b) in filled.regions().zip(nested.regions()) {
        assert_eq!((a.id(), a.is_solid()), (b.id(), b.is_solid()));
    }
}

/// The closed box beside an open one, both holding nothing: the closed one is filled, 1000, and the
/// open one is the sheet of 500 it was. Alone, the open one has nothing to fill.
#[test]
fn a_closed_shell_is_filled_beside_an_open_one() {
    let doc = Document::default();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let closed = emptied(&cuboid([0.0; 3], [10.0; 3]));
    let far = cuboid([20.0, 0.0, 0.0], [10.0; 3]);
    let lid = faces_at(&far, up, 10.0, &[Point3::new(20.0, 0.0, 10.0)]);
    let open = without(&far, |f| lid.contains(&f.id()), &doc);
    assert!((area(&open) - 500.0).abs() < 1e-9);
    let alone = open.fill_closed_shells(&doc).unwrap();
    assert!(!alone.regions().any(scx_brep::Region::is_solid));
    let both = with_cx(&doc, |cx| scx_stitch::gather(&[&open, &closed], cx))
        .unwrap()
        .body;
    let filled = both.fill_closed_shells(&doc).unwrap();
    assert!((volume(&filled) - 1000.0).abs() < 1e-9);
    assert!((area(&filled) - 1100.0).abs() < 1e-9);
    assert_eq!(filled.regions().filter(|r| r.is_solid()).count(), 1);
}

/// The unit cells of the box `n`, each in the region `of` names (0 the outside), as one body that
/// holds nothing: a unit square wherever two cells of different regions meet, a shell for each set
/// of a region's sides joined through edges.
fn cells(n: [i32; 3], of: impl Fn([i32; 3]) -> usize) -> Brep {
    use scx_brep::{EdgeGeom, EdgeShape, FaceRecord, VertexRecord};
    use scx_num::frame::Sense;
    let doc = Document::default();
    let at = |c: [i32; 3]| {
        let within = c.iter().zip(n).all(|(&x, n)| (0..n).contains(&x));
        if within { of(c) } else { 0 }
    };
    // Each square's corners counter-clockwise about its axis, and the regions above and below it.
    let mut squares: Vec<([[i32; 3]; 4], [usize; 2])> = Vec::new();
    for k in 0..3 {
        let (u, v) = ((k + 1) % 3, (k + 2) % 3);
        for x in 0..=n[0] {
            for y in 0..=n[1] {
                for z in 0..=n[2] {
                    let c = [x, y, z];
                    let mut below = c;
                    below[k] -= 1;
                    let sides = [at(c), at(below)];
                    if sides[0] == sides[1] {
                        continue;
                    }
                    let corner = |a: i32, b: i32| {
                        let mut p = c;
                        p[u] += a;
                        p[v] += b;
                        p
                    };
                    let ring = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
                    squares.push((ring, sides));
                }
            }
        }
    }
    let sides_of = |i: usize| (0..4).map(move |j| (i, j));
    let key = |a: [i32; 3], b: [i32; 3]| if a < b { (a, b) } else { (b, a) };
    // The shell of each square's side, named by its least (square, side).
    let mut shell: Vec<[(usize, usize); 2]> =
        (0..squares.len()).map(|i| [(i, 0), (i, 1)]).collect();
    loop {
        let mut least: BTreeMap<_, (usize, usize)> = BTreeMap::new();
        for (i, (ring, regions)) in squares.iter().enumerate() {
            for (_, j) in sides_of(i) {
                for s in 0..2 {
                    let at = (key(ring[j], ring[(j + 1) % 4]), regions[s]);
                    let l = least.entry(at).or_insert(shell[i][s]);
                    *l = (*l).min(shell[i][s]);
                }
            }
        }
        let mut moved = false;
        for (i, (ring, regions)) in squares.iter().enumerate() {
            for (_, j) in sides_of(i) {
                for s in 0..2 {
                    let l = least[&(key(ring[j], ring[(j + 1) % 4]), regions[s])];
                    moved |= l < shell[i][s];
                    shell[i][s] = shell[i][s].min(l);
                }
            }
        }
        if !moved {
            break;
        }
    }
    let mut d = Draft::new();
    let mut regions = BTreeMap::from([(0, RegionId::OUTSIDE)]);
    let mut shells = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let point = |p: [i32; 3]| Point3::new(p[0].into(), p[1].into(), p[2].into());
    for (i, (ring, of)) in squares.iter().enumerate() {
        let sides = [0, 1].map(|s| {
            let r = *regions
                .entry(of[s])
                .or_insert_with(|| d.add_region(false).unwrap());
            *shells
                .entry(shell[i][s])
                .or_insert_with(|| d.add_shell(ShellRecord::new(r)).unwrap())
        });
        let mut uses = Vec::new();
        for j in 0..4 {
            let (a, b) = (ring[j], ring[(j + 1) % 4]);
            let (lo, hi) = key(a, b);
            let ends = [lo, hi].map(|p| {
                *vertices
                    .entry(p)
                    .or_insert_with(|| d.add_vertex(VertexRecord::new(point(p))).unwrap())
            });
            let e = *edges.entry((lo, hi)).or_insert_with(|| {
                let line = scx_curve::Line::through(point(lo), point(hi)).unwrap();
                let shape = EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(line),
                    interval: scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
                };
                d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
            });
            uses.push((
                e,
                if a == lo {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            ));
        }
        let [o, p, q] = [0, 1, 2].map(|j| point(ring[j]));
        let plane = Frame::new(o, (p - o).cross(q - p), p - o).unwrap();
        let plane = scx_surface::Surface::Plane(scx_surface::Plane::new(plane));
        let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, sides, loops)).unwrap();
    }
    // Added square by square, the fins of an edge of three or four are in no order round it.
    for &e in edges.values() {
        d.order_fins(e, 1e-6).unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// How deep a space lies is told by the boundaries round it (t2, 1266A), each body of unit cells and
/// the cells of material counted: walls that part a skin's inside leave it all material; a cavity is
/// one though a wall parts it, though it touch the skin along an edge, or in a corner point. The
/// middle one of 27 cells, each its own, is told by none and refused by name.
#[test]
fn a_cavity_is_told_from_a_cell_by_the_boundary_round_it() {
    let doc = Document::default();
    let cell = |c: [i32; 3], of: [i32; 3]| usize::from(c == of);
    let slabs = cells([3; 3], |c| usize::try_from(c[2]).unwrap() + 1);
    let parted = cells([4, 3, 3], |c| {
        1 + cell(c, [1, 1, 1]) + 2 * cell(c, [2, 1, 1])
    });
    // The column at x, y = 0 is outside: the skin turns in along the cavity's edge there.
    let by_an_edge = cells([3; 3], |c| match c {
        [0, 0, _] => 0,
        _ => 1 + cell(c, [1, 1, 1]),
    });
    // The corner cell is outside, and the cavity meets it in one point.
    let by_a_point = cells([3; 3], |c| match c {
        [0, 0, 0] => 0,
        _ => 1 + cell(c, [1, 1, 1]),
    });
    for (what, body, want) in [
        ("slabs", slabs, 27.0),
        ("a parted cavity", parted, 34.0),
        ("a cavity by an edge", by_an_edge, 23.0),
        ("a cavity by a point", by_a_point, 25.0),
    ] {
        let filled = body
            .fill_closed_shells(&doc)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        let v = volume(&filled);
        assert!((v - want).abs() < 1e-9 * want, "{what}: {v} {want}");
    }
    let all = cells([3; 3], |[x, y, z]| {
        usize::try_from(1 + x + 3 * y + 9 * z).unwrap()
    });
    let e = all.fill_closed_shells(&doc).unwrap_err();
    assert_eq!(e.name(), "fill_region_unplaced");
}
