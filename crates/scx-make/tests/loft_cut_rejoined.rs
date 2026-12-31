// Written for solidcorex. Apache-2.0.
//! A loft cut in two by a box and its halves united again (row PF935): the loft of circles of
//! radius 5, 4 and 5 at heights 0, 5 and 10, one wall net that closes round the tube.
//!
//! The halves' walls are two patches of that one net, and they share the strip each side of
//! the cut that the plane `x = 0.3` leaves where it is not a line of constant u: the union
//! reads them as coincident there (the pin's `base_coincidence_check`, whose first test is one
//! surface). The half whose wall runs on across the net's seam is read a period past the
//! net's domain, which the net's restriction moves back by the period.
//!
//! **Truth.** The loft holds 592.7138139772744 (the pin's volume, the same here); the two
//! halves add up to it, and each union of them in either order is the loft again.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::block;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

const LOFT: f64 = 592.713_813_977_274_4;

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tube() -> Brep {
    let section = |(z, r): (f64, f64)| {
        Section::new(
            frame([0.0, 0.0, z]),
            vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        )
    };
    let doc = Document::default();
    let sections = [(0.0, 5.0), (5.0, 4.0), (10.0, 5.0)].map(section);
    loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: {got} against {want}"
    );
}

#[test]
fn a_loft_cut_by_a_box_is_whole_again_when_its_halves_unite() {
    let doc = Document::default();
    let tube = tube();
    close(volume(&tube), LOFT, "loft");
    // The row's box, and one whose wall stops short of the net's seam on both halves; then
    // (PF1267) three whose cut planes hold a wall's boundary curve where it meets a cap
    // circle at the window's corner, each half's wall read across the net's seam.
    for (name, o) in [
        ("x 0.3", [0.3, -8.0, -1.0]),
        ("x 1", [1.0, -8.0, -1.0]),
        ("x 0", [0.0, -8.0, -1.0]),
        ("x 1 y 1", [1.0, 1.0, -1.0]),
        ("x 1 z 4", [1.0, -8.0, 4.0]),
    ] {
        let doc2 = Document::default();
        let cut = block(
            &frame(o),
            [9.0, 16.0, 12.0].map(Length::from_mm),
            &mut PlainCx::new().cx(&doc2),
        )
        .unwrap()
        .body;
        let a = run(&tube, &cut, BooleanOp::Intersect, name);
        let b = run(&tube, &cut, BooleanOp::Subtract, name);
        close(volume(&a) + volume(&b), LOFT, name);
        for (order, p, q) in [("ab", &a, &b), ("ba", &b, &a)] {
            let what = format!("{name} {order}");
            let u = run(p, q, BooleanOp::Union, &what);
            close(volume(&u), LOFT, &what);
            scx_check::contract(&u, &mut PlainCx::new().cx(&doc), Contacts::Refused)
                .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
        }
    }
}
