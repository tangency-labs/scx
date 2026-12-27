// Written for solidcorex. Apache-2.0.
//! Rounds on the walls of a slot cut through the foot of a revolved body (row PF1906, the
//! pin's #18506 `rounds_on_a_slots_walls_in_a_revolved_body_stop_at_its_ceiling` in
//! `solidcore-ops/tests/blend_room.rs`).
//!
//! The body is the region under the arc through (0, 0) and (0, 25) with centre (m, 12.5),
//! turned about z (a spindle whose radius at z = 12.5 is `T`), less the block -7 <= x <= 7,
//! -20 <= y <= 20, -1 <= z <= 4.5: a slot through its foot with walls x = -+7 and a ceiling
//! z = 4.5. Each wall meets the spindle in one U-shaped edge, x = -7's in one piece and
//! x = 7's in two, split at the spindle's seam. Each round ends where the ceiling cuts it,
//! past the rails' own span on the spindle side, so the net is built over the trace's spans
//! there (the pin's surface extension).
//!
//! The pin's answers are its volumes on the app's body (the same closed form), recorded with
//! the pin probe: the round takes off the same volume on each wall, the three edges twice
//! the one's.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Turn, block, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The spindle's radius at its middle (the app's body).
const T: f64 = 13.312_991_699_359_163;

/// The pin's volume of the body before any round.
const PIN_BEFORE: f64 = 8726.163347355694;

/// The regression threshold on volume (mm^3) on a sampled round, an estimate: the farthest from an
/// integral over the ball's centres over 41 of these rounds is 1.2e-5, with the seam parting them
/// or not.
const SAMPLED: f64 = 2e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    with_cx_in(Proofs::Prove, f)
}

fn with_cx_in<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn body() -> Brep {
    body_with_seam_at(0.0)
}

/// [`body`] with the revolved wall's seam `turn` degrees round from x > 0: the same solid.
fn body_with_seam_at(turn: f64) -> Brep {
    let doc = Document::default();
    let m = (T * T - 12.5 * 12.5) / (2.0 * T);
    let p = Point2::new;
    let segs = vec![
        Segment::arc(p(m, 12.5), p(0.0, 0.0), p(0.0, 25.0), Sense::Forward),
        Segment::line(p(0.0, 25.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the region in the plane through z at `turn`, turned about z
    let (sin, cos) = fmath::sin_cos(turn.to_radians());
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(sin, -cos, 0.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    let solid = revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let slot_frame = Frame::new(Point3::new(-7.0, -20.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let slot = block(
        &slot_frame,
        [mm(14.0), mm(40.0), mm(5.5)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| {
        boolean(&solid, &slot, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The edges of the wall x = `x` below the ceiling.
fn wall_edges(b: &Brep, x: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0,
                    )
                };
                (0..=64).all(|i| (at(i).x - x).abs() < 1e-6)
                    && (0..=64).any(|i| at(i).z < 4.5 - 1e-3)
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The round `r` on `edges` builds one sound solid of the pin's volume `want`.
fn builds_as_the_pin(b: &Brep, edges: Vec<EdgeId>, r: f64, want: f64) {
    let _ = rounded(b, edges, r, want, Proofs::Prove);
}

/// [`builds_as_the_pin`] in the proof mode `proofs`: the body it builds.
fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, want: f64, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let got = with_cx_in(proofs, |cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "r {r}");
    let after = vol(&got);
    let bound = if proofs == Proofs::Sample {
        SAMPLED
    } else {
        1e-9 * want
    };
    assert!(
        (after - want).abs() < bound,
        "r {r}: the volume {after}, not the pin's {want}"
    );
    got
}

#[test]
fn the_body_is_the_apps() {
    let b = body();
    assert!((vol(&b) - PIN_BEFORE).abs() < 1e-9 * PIN_BEFORE);
    assert_eq!(wall_edges(&b, -7.0).len(), 1);
    assert_eq!(wall_edges(&b, 7.0).len(), 2);
}

/// The one-piece wall's round, cut by the ceiling past its rails' span, builds as the pin's
/// up to the largest size the pin builds (1.44; the limit is 1.4486).
#[test]
fn a_round_on_the_one_piece_wall_ends_on_the_ceiling() {
    let b = body();
    let wall = wall_edges(&b, -7.0);
    builds_as_the_pin(&b, wall.clone(), 0.5, 8723.172548958346);
    builds_as_the_pin(&b, wall, 1.44, 8701.324318598499);
}

/// Both walls' rounds end on the one ceiling apart: the insert builds them (not the crease
/// trim, which takes rounds of lines and circles only), twice the one wall's.
#[test]
fn rounds_on_both_walls_end_on_the_ceiling_apart() {
    let b = body();
    let mut walls = wall_edges(&b, -7.0);
    walls.extend(wall_edges(&b, 7.0));
    builds_as_the_pin(&b, walls, 1.0, 8701.951784833760);
}

/// At 1.44 the two-piece wall's links have their wall foot above the ceiling at their
/// middles and quarters: each is marched from the join at the seam, where both feet are on
/// their faces (the pin traces the chain as one from its end section).
#[test]
fn rounds_on_both_walls_build_at_the_largest_size_the_pin_builds() {
    let b = body();
    let mut walls = wall_edges(&b, -7.0);
    walls.extend(wall_edges(&b, 7.0));
    builds_as_the_pin(&b, walls, 1.44, 8676.485289841305);
}

/// Row PF9758: the revolved wall's own seam parts no round it crosses (Brett, 12-22), wherever on
/// the round it crosses: one face more than the body has for the wall rounded, and the volume of
/// the wall no seam crosses, in both proof modes and on either wall.
fn one_round_at(turn: f64, x: f64, sizes: [(f64, f64); 2]) {
    let b = body_with_seam_at(turn);
    let wall = wall_edges(&b, x);
    assert_eq!(wall.len(), 2, "the seam at {turn} crosses the wall x = {x}");
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (r, want) in sizes {
            let got = rounded(&b, wall.clone(), r, want, proofs);
            assert_eq!(
                got.faces().len(),
                b.faces().len() + 1,
                "{proofs:?}, seam at {turn}, r {r}: one round face"
            );
        }
    }
}

/// One wall's round at 0.5, by the pin.
const AT_HALF: (f64, f64) = (0.5, 8723.172548958346);

#[test]
fn a_revolved_walls_seam_at_the_rounds_middle_does_not_part_it() {
    let sizes = [AT_HALF, (1.44, 8701.324318598499)];
    one_round_at(0.0, 7.0, sizes);
    one_round_at(180.0, -7.0, sizes);
}

/// At 1, one wall's round takes off half of what the pin's two do. (From 12 degrees off the
/// middle on, a round near the largest size is refused, its short link's foot past the ceiling.)
#[test]
fn a_revolved_walls_seam_off_the_rounds_middle_does_not_part_it() {
    let at_one = (1.0, 0.5 * (PIN_BEFORE + 8701.951784833760));
    for turn in [-20.0, 3.0, 12.0] {
        one_round_at(turn, 7.0, [AT_HALF, at_one]);
    }
}

/// The pin's largest size: `(43.25 + 14m) / (2(R + 7 - m))` for the spindle's arc, less its fit
/// margin (1000 of the edge's accuracy, 1e-5): the ball that still reaches the x = -7 wall
/// across its side edges at the edge's ends.
const FITS: f64 = 1.448613690711697 - 0.01;

/// Asked past it, the round is refused as too large at the pin's size, on the wall it is off.
fn refused_at_the_pins_fit(b: &Brep, edges: Vec<EdgeId>, r: f64) {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    match with_cx(|cx| blend(b, &[ask], cx)) {
        Err(scx_blend::InsertError::TooLarge { fits, site, .. }) => {
            assert!((fits - FITS).abs() <= 1e-9, "fits {fits}, the pin's {FITS}");
            let at = site.and_then(|s| s.at).expect("the side edge point");
            assert!((at.x + 7.0).abs() <= 1e-9, "on the x = -7 wall, at {at:?}");
        }
        other => panic!("r {r}: {:?}", other.map(|_| ())),
    }
}

/// The pin's `rounds_on_a_slots_walls_in_a_revolved_body_stop_at_its_ceiling`, past its
/// largest size: all three edges at 1.45 and 2 (`untraced_round_leaves_its_face`,
/// `largest_round_reaching_its_face`).
#[test]
fn rounds_on_both_walls_past_the_largest_size_are_refused_at_it() {
    let b = body();
    let mut all = wall_edges(&b, -7.0);
    all.extend(wall_edges(&b, 7.0));
    refused_at_the_pins_fit(&b, all.clone(), 1.45);
    refused_at_the_pins_fit(&b, all, 2.0);
}

/// The same for the one-piece wall's edge alone at 2.
#[test]
fn a_round_on_the_one_piece_wall_past_the_largest_size_is_refused_at_it() {
    let b = body();
    refused_at_the_pins_fit(&b, wall_edges(&b, -7.0), 2.0);
}

/// The size the pin's refusal names, as it prints it.
const NAMED: f64 = 1.438613690711697;

/// At the pin's named size itself the rounds build, at the pin's volumes (the pin probe on the
/// app's body): the size a refusal names is one the insert takes.
#[test]
fn rounds_at_the_pins_named_size_build_as_the_pin() {
    let b = body();
    let wall = wall_edges(&b, -7.0);
    builds_as_the_pin(&b, wall.clone(), NAMED, 8701.369850788946);
    let mut all = wall;
    all.extend(wall_edges(&b, 7.0));
    builds_as_the_pin(&b, all, NAMED, 8676.5763542222);
}
