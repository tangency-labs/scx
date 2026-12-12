// Written for solidcorex. Apache-2.0.
//! SolidCraft's surface tests of PF3018 batch B26 (`crates/kernel-solidcore/src/surfaces.rs`),
//! restated over scx's sheet makers, [`scx_stitch::stitch`], [`scx_boolean::trim`] and
//! `Brep::without_faces` (a face taken off a body on its own), each held to a closed form
//! (a wall's area is its length times its height, a stitched box is `abc`):
//!
//! - `extrude_sheet_of_open_and_closed_chains`;
//! - `trim_keeps_one_side`;
//! - `unstitch_a_box_and_stitch_it_back` (scx has no `unstitch`: a body's faces are taken off
//!   with `without_faces`, as the stitch recipes of the difftest do, and a one-face body has
//!   no face to take it off from, so the pin's refusal is not restated);
//! - `stitch_six_faces_into_a_box_and_patch_a_hole`, its stitching half (the patch of the open
//!   box is `scx-surfacing`'s `sc_b26` fill test);
//! - `stitch_retains_exact_history_when_import_changes_loop_starts`: each loop of each face
//!   starts at another edge, and the stitched body still names, face by face, the sheet each
//!   face came from.

use core::f64::consts::FRAC_PI_2;

use scx_boolean::trim;
use scx_brep::op::Cx;
use scx_brep::{Brep, Document, FaceId, Origin};
use scx_check::Class;
use scx_make::{Span, extrude_sheet, sheet};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_planar::{Polycurve, Segment};
use scx_stitch::{Want, stitch};

use super::{at, clean, frame, mm, near, p2, polygon, region, res, sound, volume, with_cx};

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn chain(segments: Vec<Segment>) -> Polycurve {
    Polycurve::new(segments, res()).unwrap()
}

fn wall(c: &Polycurve, from: f64, to: f64) -> scx_make::Made<scx_make::SheetWalls> {
    with_cx(|cx| extrude_sheet(c, &at([0.0; 3]), Span::new(mm(from), mm(to)), cx)).unwrap()
}

fn square() -> scx_planar::Region {
    region(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![],
    )
}

fn plane_sheet(r: &scx_planar::Region, z: f64) -> Brep {
    with_cx(|cx| sheet(std::slice::from_ref(r), &at([0.0, 0.0, z]), cx))
        .unwrap()
        .body
}

fn stitched(sheets: &[&Brep], want: Want) -> Brep {
    with_cx(|cx: &mut Cx<'_>| stitch(sheets, want, cx))
        .unwrap_or_else(|e| panic!("stitch: {e:?}"))
        .done
        .body
}

/// Walls swept from an open line, an open arc and a closed square: areas are length times
/// height, no caps, and stitching two patches onto the square's walls closes the box.
#[test]
fn extrude_sheet_of_open_and_closed_chains() {
    let line = Segment::line(p2(0.0, 0.0), p2(10.0, 0.0));
    let s = wall(&chain(vec![line.clone()]), 0.0, 5.0);
    assert_eq!(s.body.faces().len(), 1);
    assert_eq!(clean("line wall", &s.body), Class::Sheet);
    near("line wall", area(&s.body), 50.0, 1e-9);
    // a quarter arc of radius 4 swept from 2 down to -1: area r theta h
    let arc = Segment::arc(p2(0.0, 0.0), p2(4.0, 0.0), p2(0.0, 4.0), Sense::Forward);
    let a = wall(&chain(vec![arc]), 2.0, -1.0);
    near("arc wall", area(&a.body), 4.0 * FRAC_PI_2 * 3.0, 1e-9);
    // a line then a line back up: one chain, two faces
    let bent = chain(vec![line, Segment::line(p2(10.0, 0.0), p2(10.0, 6.0))]);
    assert_eq!(wall(&bent, 0.0, 1.0).body.faces().len(), 2);
    // a closed square: four walls, open at both ends; with a patch on each end, a solid box
    let outline = chain(polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
    ]));
    let walls = wall(&outline, 0.0, 4.0).body;
    assert_eq!(walls.faces().len(), 4);
    assert_eq!(clean("walls", &walls), Class::Sheet);
    near("walls", area(&walls), 160.0, 1e-9);
    let (bottom, top) = (plane_sheet(&square(), 0.0), plane_sheet(&square(), 4.0));
    let closed = stitched(&[&walls, &bottom, &top], Want::Solid);
    sound("walls and lids", &closed);
    near("box", volume(&closed), 400.0, 1e-9);
}

#[test]
fn trim_keeps_one_side() {
    let target = plane_sheet(&square(), 0.0);
    // the plane x = 3 as a sheet wider than the square: its frame's z along +X, x along +Y
    let big = region(
        polygon(&[[-5.0, -5.0], [15.0, -5.0], [15.0, 5.0], [-5.0, 5.0]]),
        vec![],
    );
    let tool = with_cx(|cx| {
        sheet(
            std::slice::from_ref(&big),
            &frame([3.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            cx,
        )
    })
    .unwrap()
    .body;
    let side = |p: [f64; 3]| {
        with_cx(|cx| trim(&target, &tool, &[Point3::new(p[0], p[1], p[2])], cx))
            .unwrap_or_else(|e| panic!("trim: {e:?}"))
            .body
    };
    let left = side([1.0, 5.0, 0.0]);
    assert_eq!(clean("left", &left), Class::Sheet);
    near("left of x = 3", area(&left), 30.0, 1e-9);
    let right = side([8.0, 5.0, 0.0]);
    assert_eq!(clean("right", &right), Class::Sheet);
    near("right of x = 3", area(&right), 70.0, 1e-9);
}

/// The box's faces, each as a sheet of its own.
fn faces_apart(b: &Brep) -> Vec<Brep> {
    let doc = Document::default();
    let ids: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    ids.iter()
        .map(|keep| {
            let gone: Vec<FaceId> = ids.iter().copied().filter(|f| f != keep).collect();
            b.without_faces(&gone, &doc).unwrap()
        })
        .collect()
}

fn box10(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    super::cuboid(lo, hi)
}

/// A box taken apart into its six faces (each a 10 x 10 sheet) and stitched back into the
/// same solid; two faces come off on their own, the other four stay together.
#[test]
fn unstitch_a_box_and_stitch_it_back() {
    let b = box10([0.0; 3], [10.0; 3]);
    let pieces = faces_apart(&b);
    assert_eq!(pieces.len(), 6);
    for p in &pieces {
        assert_eq!(p.faces().len(), 1);
        assert_eq!(clean("piece", p), Class::Sheet);
        near("piece", area(p), 100.0, 1e-9);
    }
    let back = stitched(&pieces.iter().collect::<Vec<_>>(), Want::Solid);
    sound("back", &back);
    near("box", volume(&back), 1000.0, 1e-9);
    // the top and the bottom come off; the other four stay one sheet
    let doc = Document::default();
    let top = b.faces().find(|f| near_plane(f, 2, 10.0)).unwrap().id();
    let bottom = b.faces().find(|f| near_plane(f, 2, 0.0)).unwrap().id();
    let rest = b.without_faces(&[top, bottom], &doc).unwrap();
    assert_eq!(rest.faces().len(), 4);
    assert_eq!(clean("rest", &rest), Class::Sheet);
    near("rest", area(&rest), 400.0, 1e-9);
}

/// Whether `f` is on the plane whose normal is axis `k` at `at`.
fn near_plane(f: &scx_brep::Face<'_>, k: usize, at: f64) -> bool {
    match f.surface() {
        scx_surface::Surface::Plane(p) => {
            let o = p.frame().origin();
            let z = [o.x, o.y, o.z][k];
            let n = p.frame().z();
            let n = [n.x, n.y, n.z][k];
            n.abs() > 0.999 && (z - at).abs() < 1e-9
        }
        _ => false,
    }
}

/// Six single-face sheets of a 10 x 20 x 30 box stitch into the box; five leave an open box.
#[test]
fn stitch_six_faces_into_a_box_and_patch_a_hole() {
    let b = box10([0.0; 3], [10.0, 20.0, 30.0]);
    let parts = faces_apart(&b);
    let all: Vec<&Brep> = parts.iter().collect();
    let s = stitched(&all, Want::Solid);
    sound("six faces", &s);
    near("box", volume(&s), 6000.0, 1e-9);
    // five faces leave an open box: a sheet, not a solid
    let top = b.faces().position(|f| near_plane(&f, 2, 30.0)).unwrap();
    let five: Vec<&Brep> = all
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != top)
        .map(|(_, p)| *p)
        .collect();
    let open = stitched(&five, Want::Sheets);
    assert_eq!(open.faces().len(), 5);
    assert_eq!(clean("open box", &open), Class::Sheet);
    near(
        "open box",
        area(&open),
        2.0 * 10.0 * 20.0 + 2.0 * 10.0 * 30.0 + 2.0 * 20.0 * 30.0 - 200.0,
        1e-9,
    );
    // as a solid it is refused by name: an open edge is left
    let refused = with_cx(|cx| stitch(&five, Want::Solid, cx));
    assert!(refused.is_err(), "an open box is no solid");
}

/// Each loop of each face of a unit-2 box starts one use later than it did, as a file may
/// write them: the sheets still stitch into the box with no vertex or edge lost, and the
/// result names the sheet each face came from (sheet 0's face kept in place, the others'
/// created from their own operand).
#[test]
fn stitch_retains_exact_history_when_import_changes_loop_starts() {
    let b = box10([-1.0, -1.0, -2.0], [1.0, 1.0, 0.0]);
    let doc = Document::default();
    let rotated: Vec<Brep> = faces_apart(&b)
        .into_iter()
        .map(|s| {
            let mut d = s.edit();
            let id = s.faces().next().unwrap().id();
            d.edit_face(id, |rec| {
                for l in &mut rec.loops {
                    l.uses.rotate_left(1);
                }
            })
            .unwrap();
            d.finish(&doc).map_err(|u| u.cause).unwrap().0
        })
        .collect();
    let all: Vec<&Brep> = rotated.iter().collect();
    let out = with_cx(|cx| stitch(&all, Want::Solid, cx)).unwrap();
    let body = &out.done.body;
    sound("rotated starts", body);
    assert_eq!(body.faces().len(), 6);
    assert_eq!(body.edges().len(), 12);
    assert_eq!(body.vertices().len(), 8);
    near("volume", volume(body), 8.0, 1e-8);
    // every face is sheet 0's, kept, or created from exactly one face of exactly one other
    // sheet
    let faces = &out.done.changes.faces;
    let mut from = vec![0usize; 6];
    for f in body.faces() {
        match faces.origins(f.id()) {
            None => from[0] += 1,
            Some(o) => {
                let operands: Vec<_> = o
                    .as_slice()
                    .iter()
                    .filter_map(|o| match o {
                        Origin::Operand(op, _) => Some(*op),
                        _ => None,
                    })
                    .collect();
                assert_eq!(operands.len(), 1, "{o:?}");
                from[operands[0].index() as usize] += 1;
            }
        }
    }
    assert_eq!(from, vec![1; 6], "one face from each sheet");
    assert!(
        body.edges().all(|e| e.fins().count() == 2),
        "every edge is shared by two faces"
    );
}
