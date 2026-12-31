// Written for solidcorex. Apache-2.0.
//! Closed bodies taken apart into their faces and stitched, all of them at once, where they stand
//! flush against each other (issue #3701): faces of both leave one line alike, so no radial order
//! is proved there. Each body comes back a solid of its own. The volumes are the boxes' and the
//! cylinders', by hand.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Vertex};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Left, StitchError, Stitched, Want, stitch};
use scx_testkit::bodies::made;

mod common;

use common::{explode, refs, regions, vol};

/// A box: its least corner and its sizes.
type Block = ([f64; 3], [f64; 3]);

const LOWER: Block = ([0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);

fn block((at, size): Block) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn volume((_, [x, y, z]): &Block) -> f64 {
    x * y * z
}

fn stitched(sheets: &[&Brep], want: Want, proofs: Proofs) -> Result<Stitched, StitchError> {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    stitch(
        sheets,
        want,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// Each solid of `b` as a body of its own ([`Brep::part`]).
fn solids(b: &Brep) -> Vec<Brep> {
    let doc = Document::default();
    b.lumps().map(|r| b.part(&[r], &doc).unwrap().0).collect()
}

/// The box `b` as its least corner and sizes.
fn extent(b: &Brep) -> Block {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in b.vertices().map(Vertex::point) {
        for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            (lo[k], hi[k]) = (lo[k].min(x), hi[k].max(x));
        }
    }
    (lo, [0, 1, 2].map(|k| hi[k] - lo[k]))
}

/// `sheets` stitched, for both wants and both kinds of proof, are `count` closed solids of `want`
/// mm³ together, no edge left open and each edge of two faces, and every solid by itself passes the
/// full check. Its solids are returned, for each of the four.
fn closes(sheets: &[&Brep], count: usize, want: f64, edges: usize, what: &str) -> Vec<Vec<Brep>> {
    let mut made = Vec::new();
    for ask in [Want::Closed, Want::Solid] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = stitched(sheets, ask, proofs)
                .unwrap_or_else(|e| panic!("{what} {ask:?} {proofs:?}: {e}"));
            let b = &got.done.body;
            assert!(got.report.left.is_empty(), "{what}: {:?}", got.report.left);
            assert_eq!(regions(b), (count, 0), "{what} {ask:?} {proofs:?}");
            assert!(b.edges().all(|e| e.fins().len() == 2), "{what}");
            assert_eq!(b.edges().count(), edges, "{what} {ask:?} {proofs:?}");
            assert!((vol(b) - want).abs() < 1e-9 * want, "{what}: {}", vol(b));
            let each = solids(b);
            for s in &each {
                let doc = Document::default();
                let found = scx_check::check(s, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                let (list, open) = (&found.list, &found.undecided);
                assert!(found.is_clean(), "{what}: {list:?} {open:?}");
            }
            made.push(each);
        }
    }
    made
}

/// `given`, each taken apart into its six faces, come back as they were, for the faces in several
/// orders and some of them turned over.
fn come_back(given: &[Block], what: &str) {
    let mut want = given.to_vec();
    want.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let all: f64 = given.iter().map(volume).sum();
    for turned in 0..3 {
        let sheets: Vec<Brep> = given
            .iter()
            .flat_map(|&b| explode(&block(b), |f| turned > 0 && f.index() % 3 < turned))
            .collect();
        let n = sheets.len();
        // each step has no factor in common with the count, so it takes every face once
        for (from, step) in [(0, 1), (n - 1, n - 1), (5, n / 2 + 1 + (n / 2) % 2), (7, 1)] {
            let order: Vec<&Brep> = (0..n).map(|k| &sheets[(from + k * step) % n]).collect();
            let what = format!("{what}, turned {turned}, from {from} by {step}");
            for each in closes(&order, given.len(), all, 12 * given.len(), &what) {
                let mut got: Vec<Block> = each.iter().map(extent).collect();
                got.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let numbers = |bs: &[Block]| -> Vec<f64> {
                    bs.iter()
                        .flat_map(|(at, size)| [*at, *size])
                        .flatten()
                        .collect()
                };
                let (a, b) = (numbers(&got), numbers(&want));
                assert_eq!(a.len(), b.len(), "{what}");
                let near = a.iter().zip(&b).all(|(x, y)| (x - y).abs() < 1e-9);
                assert!(near, "{what}: {got:?}");
                for (b, of) in each.iter().map(|b| (b, extent(b))) {
                    assert!(
                        (vol(b) - volume(&of)).abs() < 1e-9 * all,
                        "{what}: {}",
                        vol(b)
                    );
                }
            }
        }
    }
}

/// The table of the issue: a box on the lower one, or beside it, with one or more sides flush.
#[test]
fn a_box_flush_with_another_comes_back_as_a_solid_of_its_own() {
    for (at, size, what) in [
        ([5.0, 5.0, 10.0], [10.0, 10.0, 10.0], "inside the edges"),
        (
            [5.0, 0.001, 10.0],
            [10.0, 10.0, 10.0],
            "front a little behind",
        ),
        (
            [5.0, -0.001, 10.0],
            [10.0, 10.0, 10.0],
            "front a little before",
        ),
        ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0], "front flush"),
        ([0.0, 0.0, 10.0], [10.0, 10.0, 10.0], "front and left flush"),
        (
            [0.0, 0.0, 10.0],
            [20.0, 10.0, 10.0],
            "front and both sides flush",
        ),
        ([0.0, 0.0, 10.0], [20.0, 20.0, 10.0], "all sides flush"),
        (
            [20.0, 5.0, 0.0],
            [10.0, 10.0, 10.0],
            "beside it, floor and top flush",
        ),
        (
            [20.0, 0.0, 0.0],
            [10.0, 20.0, 10.0],
            "beside it, all sides flush",
        ),
    ] {
        come_back(&[LOWER, (at, size)], what);
    }
}

#[test]
fn three_boxes_flush_with_each_other_come_back_as_three() {
    let row = |x: f64| ([x, 0.0, 0.0], [10.0, 10.0, 10.0]);
    come_back(&[row(0.0), row(10.0), row(20.0)], "three in a row");
    let on = |x: f64| ([x, 0.0, 10.0], [5.0, 10.0, 10.0]);
    come_back(&[LOWER, on(2.0), on(10.0)], "two on one, apart");
    come_back(&[LOWER, on(5.0), on(10.0)], "two on one, side by side");
}

/// Four boxes about one line, each flush with its two neighbours and touching the fourth at the line.
#[test]
fn four_boxes_about_one_line_come_back_as_four() {
    let at = |x: f64, y: f64| ([x, y, 0.0], [10.0, 10.0, 10.0]);
    come_back(
        &[at(0.0, 0.0), at(10.0, 0.0), at(0.0, 10.0), at(10.0, 10.0)],
        "four",
    );
}

/// A pin in a plate's hole, both ends flush: the walls lie on each other over their whole length, and
/// neither has another edge to tell whose it is.
#[test]
fn a_pin_flush_in_its_hole_comes_back_beside_the_plate() {
    let (doc, r, h) = (Document::default(), 4.0, Length::from_mm(12.0));
    let frame = |x: f64, y: f64| Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    let hole = made::Hole {
        centre: [10.0, 10.0],
        radius: r,
    };
    let plate = made::plate(&frame(0.0, 0.0), [20.0, 20.0], h, &[hole], &doc).unwrap();
    let pin = made::cylinder(&frame(10.0, 10.0), Length::from_mm(r), h, &doc).unwrap();
    let mut sheets = explode(&pin.body, |_| false);
    sheets.extend(explode(&plate.body, |_| false));
    assert_eq!(sheets.len(), 3 + 7);
    let mut back = refs(&sheets);
    back.reverse();
    for order in [refs(&sheets), back] {
        for each in closes(&order, 2, 20.0 * 20.0 * 12.0, 3 + 15, "pin and plate") {
            let rod = each.iter().find(|b| b.faces().count() == 3).unwrap();
            let want = core::f64::consts::PI * r * r * 12.0;
            assert!((vol(rod) - want).abs() < 1e-9 * want, "{}", vol(rod));
        }
    }
}

/// Two cylinders of one radius, one on the other: a single round line of four faces, the caps lying
/// on each other and the walls going on into each other.
#[test]
fn a_cylinder_on_another_of_its_radius_comes_back_as_its_own() {
    let doc = Document::default();
    let (r, h) = (5.0, [7.0, 3.0]);
    let on = |z: f64, h: f64| {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        made::cylinder(&frame, Length::from_mm(r), Length::from_mm(h), &doc).unwrap()
    };
    let mut sheets = explode(&on(0.0, h[0]).body, |_| false);
    sheets.extend(explode(&on(h[0], h[1]).body, |_| false));
    let disc = core::f64::consts::PI * r * r;
    for each in closes(&refs(&sheets), 2, disc * 10.0, 6, "one on the other") {
        let mut got: Vec<f64> = each.iter().map(vol).collect();
        got.sort_by(f64::total_cmp);
        for (v, h) in got.iter().zip([h[1], h[0]]) {
            assert!((v - disc * h).abs() < 1e-9 * v, "{got:?}");
        }
    }
}

/// With a face missing the bodies do not all close, and the line is left as it was: open, each of its
/// four edges told with the other three.
#[test]
fn a_missing_face_leaves_the_line_open() {
    let on = ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0]);
    let mut sheets = explode(&block(LOWER), |_| false);
    sheets.extend(explode(&block(on), |_| false));
    // the upper box's back, which has no part in the line
    let back = sheets
        .iter()
        .skip(6)
        .position(|s| s.vertices().all(|v| (v.point().y - 10.0).abs() < 1e-9));
    sheets.remove(6 + back.unwrap());
    let got = stitched(&refs(&sheets), Want::Closed, Proofs::Prove).unwrap();
    let four = |l: &&Left| matches!(l, Left::Ambiguous { partners, .. } if partners.len() == 3);
    assert_eq!(got.report.left.iter().filter(four).count(), 4);
    assert_eq!(regions(&got.done.body), (0, 0));
    stitched(&refs(&sheets), Want::Solid, Proofs::Prove).unwrap_err();
}

/// A box inside the lower one, flush with its front and its floor: a cavity there would be open to the
/// outside, and is no part of a solid. The sheets are left as they were.
#[test]
fn a_box_inside_another_flush_with_two_of_its_sides_is_no_cavity() {
    let on = ([5.0, 0.0, 0.0], [10.0, 10.0, 5.0]);
    let mut sheets = explode(&block(LOWER), |_| false);
    sheets.extend(explode(&block(on), |_| false));
    let got = stitched(&refs(&sheets), Want::Closed, Proofs::Prove).unwrap();
    assert_eq!(got.report.left.len(), 4, "{:?}", got.report.left);
    assert_eq!(regions(&got.done.body), (0, 0));
    stitched(&refs(&sheets), Want::Solid, Proofs::Prove).unwrap_err();
}

/// Sheets that are asked for as sheets stay so, and the line stays open.
#[test]
fn sheets_asked_for_as_sheets_are_not_told_apart() {
    let on = ([5.0, 0.0, 10.0], [10.0, 10.0, 10.0]);
    let mut sheets = explode(&block(LOWER), |_| false);
    sheets.extend(explode(&block(on), |_| false));
    let got = stitched(&refs(&sheets), Want::Sheets, Proofs::Prove).unwrap();
    assert_eq!(got.report.left.len(), 4, "{:?}", got.report.left);
}

/// Boxes that fill a part of the space twice are no two solids, though their edges tell them apart:
/// flush on four sides and half in each other, a hair in each other, and one the half of the other.
/// The sheets are left as they were.
#[test]
fn flush_boxes_that_overlap_are_no_two_solids() {
    let one: Block = ([0.0, 0.0, 0.0], [20.0, 10.0, 10.0]);
    for (x, length) in [(10.0, 20.0), (19.999, 20.0), (10.0, 10.0)] {
        let two: Block = ([x, 0.0, 0.0], [length, 10.0, 10.0]);
        for pair in [[one, two], [two, one]] {
            let sheets: Vec<Brep> = pair
                .iter()
                .flat_map(|&b| explode(&block(b), |_| false))
                .collect();
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = stitched(&refs(&sheets), Want::Closed, proofs).unwrap();
                assert!(!got.report.left.is_empty(), "{x} {length} {proofs:?}");
                assert_eq!(regions(&got.done.body), (0, 0), "{x} {length} {proofs:?}");
                stitched(&refs(&sheets), Want::Solid, proofs).unwrap_err();
            }
        }
    }
}
