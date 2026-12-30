// Written for solidcorex. Apache-2.0.
//! Holes of a plane face that a cut does not reach (#2478): the imprint keeps the record of each as
//! it is, and asks only which piece of the face it is a hole of. A plate of 60 by 40 by 5 with holes of radius 2
//! on a grid of 10, cut so that the holes go to two pieces of a face, one piece stands inside
//! another, a cut crosses a hole, ends at the vertex of one or takes one away whole. Each result
//! is a Full clean solid of the volume its sizes give, its top's pieces with the holes they should have.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// A hole's area.
const HOLE: f64 = 4.0 * PI;

fn at([x, y, z]: [f64; 3], seam: Vec3) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, seam).unwrap()
}

fn block(lo: [f64; 3], size: [f64; 3], doc: Document) -> Brep {
    let size = size.map(Length::from_mm);
    made::block(&at(lo, Vec3::X), size, &doc).unwrap().body
}

fn rod(foot: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    let [r, h] = [r, h].map(Length::from_mm);
    made::cylinder(&at(foot, Vec3::X), r, h, &doc).unwrap().body
}

fn less(a: &Brep, b: &Brep, proofs: Proofs, doc: Document) -> Brep {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

/// The plate, its corner at the origin and its top at 5, with a hole through it at each of
/// `(5 + 10 i, 5 + 10 j)`: 24, each with its seam at +x.
fn plate(proofs: Proofs, doc: Document) -> Brep {
    let mut body = block([0.0; 3], [60.0, 40.0, 5.0], doc);
    for k in 0..24 {
        let [x, y] = [k % 6, k / 6].map(|i| 5.0 + 10.0 * f64::from(i));
        body = less(&body, &rod([x, y, -1.0], 2.0, 7.0, doc), proofs, doc);
    }
    body
}

/// How many holes each plane face at the height `z` has, ascending.
fn holes(body: &Brep, z: f64) -> Vec<usize> {
    let mut out: Vec<usize> = body
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.5)
                && f.uses().all(|u| (u.start().point().z - z).abs() < 1e-9)
        })
        .map(|f| f.loops().len() - 1)
        .collect();
    out.sort_unstable();
    out
}

fn solid(body: &Brep, volume: f64, proofs: Proofs, doc: Document) {
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{report:?}"
    );
    let v = scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - volume).abs() <= 1e-9 * volume, "{v} for {volume}");
}

/// A groove 2 wide and 1 deep across the plate between two columns of holes: the top is two
/// faces, each with the holes on its side, and the bottom the one face it was. A slot of the
/// same width all through leaves two lumps, the bottom in two faces as well.
#[test]
fn the_holes_either_side_of_a_groove_go_to_their_own_piece() {
    let doc = Document::default();
    for proofs in PROOFS {
        let body = plate(proofs, doc);
        assert_eq!(holes(&body, 5.0), [24]);
        let whole = 5.0 * (2400.0 - 24.0 * HOLE);
        let groove = block([19.0, -1.0, 4.0], [2.0, 42.0, 2.0], doc);
        let cut = less(&body, &groove, proofs, doc);
        assert_eq!(holes(&cut, 5.0), [8, 16], "{proofs:?}");
        assert_eq!(holes(&cut, 0.0), [24], "{proofs:?}");
        solid(&cut, whole - 80.0, proofs, doc);
        let slot = block([19.0, -1.0, -1.0], [2.0, 42.0, 7.0], doc);
        let cut = less(&body, &slot, proofs, doc);
        assert_eq!(holes(&cut, 5.0), [8, 16], "{proofs:?}");
        assert_eq!(holes(&cut, 0.0), [8, 16], "{proofs:?}");
        solid(&cut, whole - 400.0, proofs, doc);
    }
}

/// A square groove round four holes: they are holes of the face left inside it, and the face
/// outside has the other twenty and the groove's own rim.
#[test]
fn the_holes_inside_a_groove_s_round_go_to_the_piece_inside() {
    let doc = Document::default();
    for proofs in PROOFS {
        let body = plate(proofs, doc);
        let ring = less(
            &block([19.5, 9.5, 4.0], [21.0, 21.0, 2.0], doc),
            &block([20.5, 10.5, 3.0], [19.0, 19.0, 4.0], doc),
            proofs,
            doc,
        );
        let cut = less(&body, &ring, proofs, doc);
        assert_eq!(holes(&cut, 5.0), [4, 21], "{proofs:?}");
        assert_eq!(holes(&cut, 0.0), [24], "{proofs:?}");
        let whole = 5.0 * (2400.0 - 24.0 * HOLE);
        solid(&cut, whole - (441.0 - 361.0), proofs, doc);
    }
}

/// A pocket 1 deep whose side crosses a hole off its middle, one whose side runs through a hole's middle
/// and so ends at its seam's vertex, and one that takes a hole's whole rim in: the hole reached is traced,
/// and the others stay the top's.
#[test]
fn a_hole_the_cut_reaches_is_not_kept() {
    let doc = Document::default();
    // the part of a hole of radius 2 on the far side of a line `d` off its middle
    let past = |d: f64| 4.0 * scx_num::fmath::acos(d / 2.0) - d * (4.0 - d * d).sqrt();
    for proofs in PROOFS {
        let body = plate(proofs, doc);
        let whole = 5.0 * (2400.0 - 24.0 * HOLE);
        for (name, lo, size, gone) in [
            // x 22 to 28 about the hole at (25, 15), its side y = 16
            ("across", [22.0, 16.0], [6.0, 3.0], past(1.0)),
            // its side y = 15, through the seam's vertex (27, 15)
            ("at the vertex", [22.0, 15.0], [6.0, 4.0], 0.5 * HOLE),
            ("round", [22.0, 12.0], [6.0, 6.0], HOLE),
        ] {
            let tool = block([lo[0], lo[1], 4.0], [size[0], size[1], 2.0], doc);
            let cut = less(&body, &tool, proofs, doc);
            let volume = whole - (size[0] * size[1] - gone);
            solid(&cut, volume, proofs, doc);
            // the pocket and the hole it crosses are one loop of the top, or the pocket's own
            // round the hole it takes in
            assert_eq!(holes(&cut, 5.0), [24], "{name} {proofs:?}");
            assert_eq!(holes(&cut, 0.0), [24], "{name} {proofs:?}");
        }
    }
}

/// The holes of the tool's own face are kept as well: a drilled plate taken from a block leaves a
/// pin in each hole, and its flat side beside the block's.
#[test]
fn the_holes_of_a_tool_are_kept() {
    let doc = Document::default();
    for proofs in PROOFS {
        let tool = plate(proofs, doc);
        let base = block([-10.0, -10.0, -5.0], [40.0, 60.0, 8.0], doc);
        let cut = less(&base, &tool, proofs, doc);
        // the tool covers x 0 to 30: twelve holes, a pin 3 high in each
        assert_eq!(holes(&cut, 0.0), [12], "{proofs:?}");
        let taken = 3.0 * (30.0 * 40.0 - 12.0 * HOLE);
        solid(&cut, 40.0 * 60.0 * 8.0 - taken, proofs, doc);
    }
}
