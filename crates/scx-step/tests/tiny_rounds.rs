// Written for solidcorex. Apache-2.0.
//! Row PF2316: SolidCraft's `step_tiny_rounds_coarse_tolerance` (the pin's
//! `faces_smaller_than_a_coarse_tolerance_read`, `tiny_rounds_coarse_tolerance.step`,
//! tests/data): a pin's quarter round, a corner ball and a rim's quarter torus, each of radius
//! 0.05 mm, in a file of 0.1 mm uncertainty, read with SolidCraft's options (units assumed,
//! gaps closed, healing). The file's sheet is open, so closing its gaps sews its faces built
//! one by one at the 0.1 mm allowance; the ball's face, smaller than that, is refused alone,
//! and the sheet as the file wrote it stands (the pin's `surface_part`). Truth: 3 faces of
//! area a quarter turn of the round 1 mm long, an eighth of the ball, and a quarter of the
//! torus's tube on a quarter of its ring (radius 2), the pin's closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_p21::parse;
use scx_step::{BuildError, Note, ReadOptions, SolidOrSheet, build_body, read};

fn read_with(opts: &ReadOptions) -> (scx_step::Built, bool) {
    let ex = parse(include_str!("data/tiny_rounds_coarse_tolerance.step"))
        .unwrap()
        .exchange;
    let r = read(&ex, opts).unwrap();
    assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    assert_eq!(r.bodies.len(), 1);
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = build_body(&ex, &r.bodies[0], opts, &mut cx).unwrap_or_else(|e| panic!("{e}"));
    let retried = b
        .body
        .edges()
        .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::PinRetry));
    (b, retried)
}

fn truth() -> f64 {
    let (r, ring) = (0.05, 2.0);
    FRAC_PI_2 * r + 4.0 * PI * r * r / 8.0 + FRAC_PI_2 * r * (ring * FRAC_PI_2 + r)
}

fn sheet_area(b: &scx_step::Built) -> f64 {
    area(
        &b.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's reader call: the file's 3-face sheet, at the closed form's area (the pin
/// holds it to 1e-3), its edge owing the pin's fallback from the sewing (RD86).
#[test]
fn faces_smaller_than_the_allowance_read_closing_gaps() {
    let opts = ReadOptions::default()
        .assuming_units(scx_p21::units::Units::default())
        .closing_gaps()
        .healing();
    let (b, retried) = read_with(&opts);
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(b.body.faces().len(), 3);
    let (got, want) = (sheet_area(&b), truth());
    assert!((got - want).abs() <= 1e-3 * want, "area {got} vs {want}");
    assert!(retried, "the sewing's fallback is noted PinRetry");
    // Why, and the ball's face, refused alone: each side of it, a quarter of a circle, is 0.079 mm long.
    assert!(
        matches!(
            b.unsewn.as_deref(),
            Some(BuildError::Degenerate { edge: 54 })
        ),
        "{:?}",
        b.unsewn
    );
    let note = Note::NotSewn {
        body: b.entity,
        face: Some(77),
    };
    assert!(b.notes.contains(&note), "{:?}", b.notes);
}

/// The default options build the same sheet with no sewing and nothing owed for it.
#[test]
fn faces_smaller_than_the_allowance_read_plain() {
    let (b, retried) = read_with(&ReadOptions::default());
    assert_eq!(b.body.faces().len(), 3);
    let (got, want) = (sheet_area(&b), truth());
    assert!((got - want).abs() <= 1e-3 * want, "area {got} vs {want}");
    assert!(!retried);
    assert!(b.unsewn.is_none());
}
