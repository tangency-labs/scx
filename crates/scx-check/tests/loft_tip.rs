// Written for solidcorex. Apache-2.0.
//! A loft to a point with a tangent tip (row `PF2624`, SolidCraft's
//! `a_loft_to_a_point_takes_a_tangent_tip`): the 20 x 20 square at z = 0 lofted to the
//! point (0, 0, 30). Its four walls are rational quadratic in v (weights 1, sqrt(1/2), 1), each
//! a quarter ellipse from a side of the square to the apex, where every wall collapses and
//! every wall's tangent plane is z = 30. Opposite walls meet only there; adjacent walls meet
//! along a crease from a corner of the square that closes to tangency at the apex.
//!
//! Main took 130-165 s over the full check and left all six wall pairs undecided at the tip:
//! the corner ball there was open with both faces collapsed, and the adjacent walls' crease
//! was not banded, so the intersector was asked into the tip. Both are now read from the
//! walls' pole factors (`corner` module doc, "Two faces collapsed to the vertex"; `band`
//! module doc, "Failing ends").

#![allow(missing_docs, clippy::pedantic, clippy::unwrap_used, clippy::panic)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

#[test]
fn a_loft_to_a_tangent_tip_is_checked_in_full() {
    let doc = Document::default();
    let body = scx_record::read_text(
        include_str!("data/loft_tangent_tip.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    // The volume in closed form: the section at height z is the square scaled by
    // sqrt(1 - (z / 30)^2), so 400 (30 - 30 / 3) = 8000.
    let v = volume(
        &body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 8000.0).abs() < 1e-7, "volume {v}");
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = check(&body, &mut cx, Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{:?}", found.list);
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}
