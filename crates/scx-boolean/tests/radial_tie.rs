// Written for solidcorex. Apache-2.0.
//! A block meeting a cylinder tangent to it (#18639): the block's face lies `d` off the
//! cylinder's wall. Within the resolution (an overlap up to it, an exact touch, a gap under
//! it) the crevice beside the line, thinner than the resolution between two solids, is closed
//! and the union is one solid (PF2957; Brett's Q4-A and sub-resolution ruling (a)). Before
//! PF2957 the union's line edge carried four fins, and this test read their radial order
//! (bodyq port slice 14). A gap of exactly the resolution is not closed (clause (e)): the line
//! edge of four fins stands, two of them (the block's face and the cylinder's) leaving it in
//! one direction, and the check reads that tie past the tangent faces' contact band, as the
//! pin's `tangent_sections` does, and finds the order kept: no finding and no undecided order,
//! where the tie was left `Why::Tangent` before.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Finding, Scope, Undecided, check};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The unit cylinder at the origin and the unit block whose face `x = 1 - d` lies `d` into it.
fn pair(d: f64, doc: Document) -> (Brep, Brep) {
    let mm = Length::from_mm;
    let at = Frame::new(
        Point3::new(1.0 - d, -0.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let drum = cylinder(&Frame::WORLD, mm(1.0), mm(1.0), &doc)
        .unwrap()
        .body;
    let brick = block(&at, [1.0, 1.0, 1.0].map(mm), &doc).unwrap().body;
    (drum, brick)
}

#[test]
fn a_block_tangent_to_a_cylinder_within_the_resolution_joins_it() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // Exactly tangent, inside by the issue's 5e-6 and by 1e-8, and outside by 5e-6.
    for d in [0.0, 5e-6, 1e-8, -5e-6] {
        let (drum, brick) = pair(d, doc);
        let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("d {d}: {e:?}"))
            .body;
        assert_eq!(u.regions().filter(|r| r.is_solid()).count(), 1, "d {d}");
        assert!(u.edges().all(|e| e.fins().len() == 2), "d {d}: manifold");
        scx_check::contract(&u, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("d {d}: contract {e:?}"));
        let removed = u.removed();
        assert!(!removed.is_empty(), "d {d}: nothing recorded");
        assert!(
            removed.iter().all(|r| r.how == Removal::Closed),
            "d {d}: {removed:?}"
        );
        let bound: f64 = removed.iter().map(|r| r.bound).sum();
        // The exact union: the two less the lens of depth `d` they share over the height 1.
        let o = d.max(0.0);
        let lens = scx_num::fmath::acos(1.0 - o) - (1.0 - o) * (2.0 * o - o * o).sqrt();
        let want = core::f64::consts::PI + 1.0 - lens;
        let got = scx_mass::volume(
            &u,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            got >= want - 1e-11 * want && got <= want + bound + 1e-11 * want,
            "d {d}: volume {got} against {want}, bound {bound}"
        );
    }
}

#[test]
fn a_block_the_resolution_off_a_cylinder_keeps_its_order_round_their_line_edge() {
    let doc = Document::default();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let (drum, brick) = pair(-1e-5, doc);
    let u = boolean(&drum, &brick, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let fins: Vec<usize> = u
        .edges()
        .map(|e| e.fins().len())
        .filter(|&n| n > 2)
        .collect();
    assert_eq!(fins, [4], "one four-fin edge");
    let f = check(&u, &mut cx, Scope::Import).unwrap();
    assert!(
        !f.list
            .iter()
            .any(|x| matches!(x, Finding::RadialOrder { .. })),
        "{:?}",
        f.list
    );
    assert!(
        !f.undecided
            .iter()
            .any(|x| matches!(x, Undecided::RadialOrder { .. })),
        "{:?}",
        f.undecided
    );
}
