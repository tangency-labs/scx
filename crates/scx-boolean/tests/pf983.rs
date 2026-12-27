// Written for solidcorex. Apache-2.0.
//! Near-coincidences a blend's crease subtract hands the Boolean (row `PF983`), each pair
//! of operands as the blend made it:
//!
//! - the 12342 wall-and-ledge body, its ledge's round 3.0001: the region's cap passes the
//!   wall's corner twice, 1.7e-9 apart, so its face is pinched there and is split at that
//!   point by its own loop order; turned, a section piece runs between two merged points
//!   1e-4 apart yet never leaves one's reach, and is that point;
//! - the same with the ledge's round 4.003, whose arc crosses the wall's round's arc by
//!   1.5e-6: a piece 1e-3 long is along the edge both its ends are held on, not the nearer
//!   line across the corner;
//! - the 1080 as-wide basin chamfer 1.5 zones past the rim: the end face is pinched where
//!   the slab's front edge rests on the crease.
//!
//! The pin refuses the wall-and-ledge sizes inside the blend, so those builds go beyond it.
//! The basin chamfer exactly one zone past the rim still fails (row `PF990`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_testkit::relations::arcs_as_nets;

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

macro_rules! pair {
    ($name:literal) => {
        [
            read(include_str!(concat!("data/pf983/", $name, "-a.txt"))),
            read(include_str!(concat!("data/pf983/", $name, "-b.txt"))),
        ]
    };
}

fn subtract([a, b]: &[Brep; 2]) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc)).map(|d| d.body)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// A solid that keeps its contract, with these counts.
fn built(b: &Brep, counts: [usize; 3]) {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused).unwrap();
    let got = [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(got, counts);
}

/// What a round `r` takes from a square corner, along 10 of the ledge or 42 of the wall.
fn taken(r: f64) -> f64 {
    r * r * (1.0 - PI / 4.0)
}

#[test]
fn a_cap_pinched_at_the_walls_corner_is_split_there() {
    for ops in [pair!("l3.0001-identity"), pair!("l3.0001-turned")] {
        let out = subtract(&ops).unwrap();
        built(&out, [9, 21, 14]);
        let want = vol(&ops[0]) - 10.0 * taken(3.0001);
        assert!(
            (vol(&out) - want).abs() <= 1e-11 * want,
            "{} {want}",
            vol(&out)
        );
    }
}

/// Mirrored, the cap's line and the round's arc leave the wall's corner 1e-4 from where they
/// meet at a tangent, within 1.7e-9 of each other between: one edge, not a 2-gon face (row
/// `PF991`). At 3.00004 the 2-gon's turn was not certified (`LoopSense`).
#[test]
fn a_cusp_between_a_line_and_an_arc_is_one_edge() {
    for (ops, l) in [
        (pair!("l3.0001-mirrored"), 3.0001),
        (pair!("l3.00004-mirrored"), 3.00004),
    ] {
        let out = subtract(&ops).unwrap();
        built(&out, [9, 21, 14]);
        let want = vol(&ops[0]) - 10.0 * taken(l);
        assert!(
            (vol(&out) - want).abs() <= 1e-11 * want,
            "{} {want}",
            vol(&out)
        );
    }
}

#[test]
fn a_short_arc_beside_a_corner_runs_along_the_arc_holding_its_ends() {
    let ops = pair!("l4.003-identity");
    let out = subtract(&ops).unwrap();
    built(&out, [10, 25, 17]);
    let want = vol(&ops[0]) - 42.0 * taken(1.0);
    assert!(
        (vol(&out) - want).abs() <= 1e-11 * want,
        "{} {want}",
        vol(&out)
    );
}

/// The same with every arc of both bodies stored as its rational net: the same solids, the last
/// with one edge cut in two.
#[test]
fn the_wall_and_ledge_pairs_are_cut_alike_with_their_arcs_as_nets() {
    let cases = [
        ("identity", pair!("l3.0001-identity"), 3.0001, [9, 21, 14]),
        ("turned", pair!("l3.0001-turned"), 3.0001, [9, 21, 14]),
        ("mirrored", pair!("l3.0001-mirrored"), 3.0001, [9, 21, 14]),
        ("mirrored", pair!("l3.00004-mirrored"), 3.00004, [9, 21, 14]),
        ("identity", pair!("l4.003-identity"), 4.003, [10, 26, 18]),
    ];
    for (name, ops, l, counts) in cases {
        let cut = if l < 4.0 {
            10.0 * taken(l)
        } else {
            42.0 * taken(1.0)
        };
        let want = vol(&ops[0]) - cut;
        let nets = ops.map(|b| arcs_as_nets(&b).unwrap());
        let out = subtract(&nets).unwrap_or_else(|e| panic!("{l} {name}: {e:?}"));
        built(&out, counts);
        let got = vol(&out);
        assert!(
            (got - want).abs() <= 1e-10 * want,
            "{l} {name}: {got} {want}"
        );
    }
}

/// The volume against the exact chamfer is checked by the blend's own test
/// (`a_rail_resting_on_another_edge_ends_there`); here, the body the subtract gives.
#[test]
fn a_basin_end_face_pinched_on_the_crease_is_split_there() {
    let ops = pair!("basin1.5e-5");
    let out = subtract(&ops).unwrap();
    built(&out, [12, 28, 18]);
    assert!((vol(&out) - 144_511.670_305_795_6).abs() <= 1e-8);
    // one zone past, the front edge and the crease join the same two points and run along
    // each other (row PF990)
    let out = subtract(&pair!("basin1e-5")).unwrap();
    built(&out, [12, 28, 18]);
    assert!((vol(&out) - 144_511.670_521_982_7).abs() <= 1e-8);
}
