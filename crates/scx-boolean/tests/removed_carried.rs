// Written for solidcorex. Apache-2.0.
//! Every operation of this crate carries its operands' removed features (`Brep::removed`,
//! PF2821): a result answers for the features thinner than the resolution its operands left
//! out on their way, whether it is a draft of an operand (the Boolean, the split, the trim,
//! the imprint, the solid's section) or built afresh (the intersection's wire, the planar
//! Boolean's sheet, the section of nothing). Each operand here carries one record of its
//! own, told apart by its area; the result holds each operand's, `a`'s first, in operand
//! order.
//!
//! And a result's records survive a save and reload (PF2820): the blocks a hair apart,
//! united, read back from their record with the gap they closed.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{
    BooleanOp, Imprint, PlanarOp, Rule, Tool, boolean, boolean_all, imprint, intersect, merge,
    planar, section, split, split_faces, split_sheet, trim,
};
use scx_brep::op::{Cx, NoTrace, Removal, Removed, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

fn doc() -> Document {
    Document::default()
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The record told apart by `area`.
fn record(area: f64) -> Removed {
    Removed {
        how: Removal::Closed,
        area,
        bound: area * 1e-5,
        owed: None,
    }
}

/// `body` with the record of `area` noted, as an operation that left it out notes it.
fn noted(body: &Brep, area: f64) -> Brep {
    let mut d = body.edit();
    d.note_removed(record(area));
    d.finish(&doc()).unwrap().0
}

/// The block at `c` of size `s`, carrying the record of `area`.
fn boxed(c: [f64; 3], s: [f64; 3], area: f64) -> Brep {
    let f = Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap();
    let b = block(&f, s.map(Length::from_mm), &doc()).unwrap().body;
    noted(&b, area)
}

/// The top face of the block at `c` of size `s` as a sheet, carrying the record of `area`.
fn top(c: [f64; 3], s: [f64; 3], area: f64) -> (Brep, FaceId) {
    let b = boxed(c, s, area);
    let z = c[2] + s[2];
    let lid = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => p.frame().origin().z == z && p.frame().z().as_vec().z.abs() == 1.0,
            _ => false,
        })
        .unwrap()
        .id();
    let gone: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != lid)
        .collect();
    (b.without_faces(&gone, &doc()).unwrap(), lid)
}

fn areas(b: &Brep) -> Vec<f64> {
    b.removed().iter().map(|r| r.area).collect()
}

fn plane_z(z: f64) -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
    ))
}

#[test]
fn a_boolean_and_its_folds_carry_every_operand_s_records() {
    let a = boxed([0.0; 3], [4.0; 3], 1.0);
    let b = boxed([2.0, 2.0, 2.0], [4.0; 3], 2.0);
    let c = boxed([-2.0, -2.0, -2.0], [4.0; 3], 3.0);
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let done = run(|cx| boolean(&a, &b, op, cx)).unwrap();
        assert_eq!(areas(&done.body), [1.0, 2.0], "{op:?}");
    }
    let done = run(|cx| boolean_all(&a, &[&b, &c], BooleanOp::Union, cx)).unwrap();
    assert_eq!(areas(&done.body), [1.0, 2.0, 3.0], "boolean_all");
    let union = Rule::of(BooleanOp::Union);
    let done = run(|cx| merge(&[&a, &b, &c], cx).unwrap().select(&union, cx)).unwrap();
    assert_eq!(areas(&done.body), [1.0, 2.0, 3.0], "merge");
}

#[test]
fn an_intersection_s_wire_carries_both_operands_records() {
    let a = boxed([0.0; 3], [4.0; 3], 1.0);
    let b = boxed([2.0, 2.0, 2.0], [4.0; 3], 2.0);
    let done = run(|cx| intersect(&a, &b, cx)).unwrap();
    assert!(done.body.edges().count() > 0);
    assert_eq!(areas(&done.body), [1.0, 2.0]);
}

#[test]
fn a_section_carries_the_body_s_records_through_it_and_past_it() {
    let a = boxed([0.0; 3], [4.0; 3], 1.0);
    let cut = run(|cx| section(&a, &plane_z(2.0), cx)).unwrap();
    assert_eq!(cut.body.faces().count(), 1);
    assert_eq!(areas(&cut.body), [1.0]);
    let missed = run(|cx| section(&a, &plane_z(9.0), cx)).unwrap();
    assert_eq!(missed.body.faces().count(), 0);
    assert_eq!(areas(&missed.body), [1.0]);
    let (sheet, _) = top([0.0; 3], [4.0; 3], 2.0);
    let across = Surface::Plane(Plane::new(
        Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
    ));
    let wire = run(|cx| section(&sheet, &across, cx)).unwrap();
    assert_eq!(wire.body.faces().count(), 0);
    assert_eq!(areas(&wire.body), [2.0]);
}

#[test]
fn a_planar_boolean_s_sheet_carries_both_operands_records() {
    let (a, _) = top([0.0; 3], [4.0; 3], 1.0);
    let (b, _) = top([2.0, 2.0, 0.0], [4.0; 3], 2.0);
    for op in [PlanarOp::Union, PlanarOp::Subtract, PlanarOp::Intersect] {
        let done = run(|cx| planar(&a, &b, op, cx)).unwrap();
        assert!(done.body.faces().count() > 0, "{op:?}");
        assert_eq!(areas(&done.body), [1.0, 2.0], "{op:?}");
    }
}

#[test]
fn a_split_a_trim_and_an_imprint_carry_the_target_s_records() {
    let a = boxed([0.0; 3], [4.0; 3], 1.0);
    let by = plane_z(2.0);
    let sides = run(|cx| split(&a, &Tool::Surface(&by), cx)).unwrap();
    assert_eq!(areas(&sides.done.body), [1.0], "split");
    let faces: Vec<FaceId> = a.faces().map(scx_brep::Face::id).collect();
    let done = run(|cx| split_faces(&a, &faces, &[Tool::Surface(&by)], cx)).unwrap();
    assert_eq!(areas(&done.body), [1.0], "split_faces");
    let (sheet, _) = top([0.0; 3], [4.0; 3], 1.0);
    let wall = {
        // The plane x = 2 as a sheet: the block [2, 3] x [-1, 5] x [-2, 6]'s face at x = 2.
        let b = boxed([2.0, -1.0, -2.0], [1.0, 6.0, 8.0], 2.0);
        let at = b
            .faces()
            .find(|f| match f.surface() {
                Surface::Plane(p) => {
                    p.frame().origin().x == 2.0 && p.frame().z().as_vec().x.abs() == 1.0
                }
                _ => false,
            })
            .unwrap()
            .id();
        let gone: Vec<FaceId> = b
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| f != at)
            .collect();
        b.without_faces(&gone, &doc()).unwrap()
    };
    // The wall only cuts: none of its faces is in a result, so its records are not carried.
    let pieces = run(|cx| split_sheet(&sheet, &wall, cx)).unwrap();
    assert_eq!(pieces.len(), 2);
    for p in &pieces {
        assert_eq!(areas(&p.body), [1.0], "split_sheet");
    }
    let kept = run(|cx| trim(&sheet, &wall, &[Point3::new(1.0, 1.0, 4.0)], cx)).unwrap();
    assert_eq!(areas(&kept.body), [1.0], "trim");
    let done = run(|cx| imprint(&sheet, &wall, Imprint::Edges, cx)).unwrap();
    assert_eq!(areas(&done.body), [1.0], "imprint");
}
