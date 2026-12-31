// Written for solidcorex. Apache-2.0.
//! A chamfer whose edge turns close to a curved end face (#3336).
//!
//! The plate is that of [`super::chamfer_split_edge_end`]: its edge starts on an arc of 6.5 about
//! `(-2.5, 6)` and turns at a joint. The rail of the first piece on the bottom runs from the arc's
//! cylinder to the mitre of the turn. With the turn at `(2, 0)` and a slope of 1 the two meet at
//! `x = 1.60`, at 0.96 from the edge, and a wider chamfer leaves nothing of that rail. Sizes from
//! there to about 1.4 were refused at the corner, though larger ones were built.
//!
//! What is taken is summed from the outline, as there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, SurfaceExtension, blend};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_surface::blend::Section;

use super::chamfer_split_edge_end::{
    BOTH, Plate, blended, chamfered, mm, on_a_leaning_post, outline, taken, taken_under,
};

/// The sizes of the issue, below, in and above the band, with the volumes it gives by hand.
#[test]
fn the_sizes_past_the_mitre_are_built() {
    for (turn, sizes) in [
        (
            2.0,
            &[
                (0.8, 1.84041),
                (0.95, 2.56105),
                (1.0, 2.82264),
                (1.2, 3.94460),
                (1.4, 5.16790),
                (1.6, 6.47726),
            ][..],
        ),
        (3.0, &[(1.6, 6.36321), (2.0, 9.59168), (2.2, 11.35645)]),
    ] {
        let plate = Plate::new(outline(&[turn], 1.0), 0.0, false);
        for &(d, by_hand) in sizes {
            let truth = taken(&plate.line, d, d);
            assert!((truth - by_hand).abs() < 1e-5, "{turn}, {d}: {truth}");
            plate.holds_at(d);
        }
    }
}

/// Just past the size where the rail is used up, and just short of it. The part of the second piece in
/// the arc's disc stays from there on, as the end face comes to it over the mitre.
#[test]
fn the_size_where_the_rail_is_used_up_is_nothing_special() {
    for (turn, slope) in [(2.0, 1.0), (3.0, 1.0), (2.0, 0.5), (2.0, -0.5)] {
        let plate = Plate::new(outline(&[turn], slope), 0.0, false);
        // on the mitre at `t` from the edge, how far the arc is past it
        let half = slope / (1.0 + (1.0_f64 + slope * slope).sqrt());
        let past = |t: f64| (42.25 - (t - 6.0) * (t - 6.0)).sqrt() - 2.5 - (turn - half * t);
        let (mut lo, mut hi) = (0.0, 6.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if past(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        for off in [-1e-2, -1e-4, 1e-4, 1e-2, 0.1] {
            plate.holds_at(lo + off);
        }
    }
}

/// 0.00001 past the size at which the arc comes to the joint it stands less than the resolution in the
/// next piece's part, and ends nothing there. A cut that thin was refused by the Boolean.
#[test]
fn a_hair_past_the_joint_is_built() {
    // the turn at (3.9, 0): on its mitre the arc is there at `d`
    let plate = Plate::new(outline(&[3.9], 0.5), 0.0, false);
    let d = 2.902_903_744 + 1e-5;
    let chamfer = Chamfer::Distances {
        along: plate.bottom(),
        first: mm(d),
        second: mm(2.5 * d),
    };
    for proofs in BOTH {
        plate.holds(chamfer, taken(&plate.line, d, 2.5 * d), proofs);
    }
}

/// A short grant ends as exhausted at every share of what the chamfer costs, and is never told as the
/// refusal at the corner that leads to the creases, nor as one of an end face past the joint.
#[test]
fn a_short_grant_is_told_as_one() {
    let plate = Plate::new(outline(&[1.0, 2.0], 1.0), 0.0, false);
    let ask = [BlendAsk {
        edges: plate.edges.clone(),
        size: Size::Chamfer(Chamfer::Equal(mm(1.2))),
        section: Section::Chord,
    }];
    let within = |settings: Settings| {
        let doc = Document::default();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&plate.body, &ask, &mut cx).map(|b| b.done.report.work)
    };
    let whole = within(Settings::new()).unwrap();
    let mut short = 0;
    for part in 0..32 {
        if let Err(e) = within(Settings::new().with_budget(whole * part / 32)) {
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{part}: {e}");
            short += 1;
        }
    }
    assert!(short > 1, "{short}");
}

/// The seam of the arc's cylinder on the boss, and in the part carried on over the chamfer.
#[test]
fn the_seam_and_the_side_are_nothing_to_it() {
    for degrees in [0.0, 30.0, 46.0, 57.0, 60.0, 180.0] {
        for mirror in [false, true] {
            let plate = Plate::new(outline(&[2.0], 1.0), degrees, mirror);
            for d in [1.0, 1.4] {
                plate.holds_at(d);
            }
        }
    }
}

/// The edge before the turn in pieces: the end face passes their joints, or the turn has taken the
/// last ones away where it comes to the mitre.
#[test]
fn a_first_piece_in_parts_ends_as_one() {
    let whole = outline(&[2.0], 1.0);
    for joints in [
        &[1.0, 2.0][..],
        &[1.7, 2.0],
        &[1.9, 2.0],
        &[0.5, 1.7, 1.9, 2.0],
    ] {
        let plate = Plate::new(outline(joints, 1.0), 0.0, false);
        for d in [0.8, 1.0, 1.2, 1.4, 1.6] {
            let truth = taken(&whole, d, d);
            for proofs in BOTH {
                plate.holds(Chamfer::Equal(mm(d)), truth, proofs);
            }
        }
    }
}

/// Only the length on the bottom decides whether the rail there is used up.
#[test]
fn a_chamfer_of_two_lengths_is_built_too() {
    let plate = Plate::new(outline(&[2.0], 1.0), 0.0, false);
    for (out, down) in [(0.8, 1.2), (1.2, 0.8), (1.2, 3.0), (1.4, 0.3)] {
        let chamfer = Chamfer::Distances {
            along: plate.bottom(),
            first: mm(out),
            second: mm(down),
        };
        for proofs in BOTH {
            plate.holds(chamfer, taken(&plate.line, out, down), proofs);
        }
    }
}

/// A round that ends on the cylinder carried on was refused from the same size on, with no upper end.
#[test]
fn a_round_is_built_too() {
    for (turn, slope) in [(2.0, 1.0), (3.0, 1.0), (2.0, 0.5)] {
        let plate = Plate::new(outline(&[turn], slope), 0.0, false);
        for r in [0.8, 1.2, 2.0, 2.4] {
            let truth = taken_under(&plate.line, r, |t| {
                r - (2.0 * r * t - t * t).max(0.0).sqrt()
            });
            for proofs in BOTH {
                let size = Size::Radius(mm(r));
                let follow = SurfaceExtension::Follow;
                let got = blended(
                    &plate.body,
                    &plate.edges,
                    (size, Section::Circle),
                    follow,
                    proofs,
                );
                let got = got.unwrap_or_else(|e| panic!("{turn} {slope}, {r} {proofs:?}: {e:?}"));
                assert!(
                    (got - truth).abs() < 1e-5 * truth.max(1.0),
                    "{turn} {slope}, {r} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// At an inward turn a round rolls about the side edge, and takes a little less than up to a mitre.
/// Past the size where its rail is used up it is still refused, and not built to the mitre.
#[test]
fn a_round_that_rolls_about_the_side_edge_is_not_mitred() {
    let plate = Plate::new(outline(&[2.0], -0.5), 0.0, false);
    let rounded = |r: f64, proofs| {
        let size = (Size::Radius(mm(r)), Section::Circle);
        blended(
            &plate.body,
            &plate.edges,
            size,
            SurfaceExtension::Follow,
            proofs,
        )
    };
    for proofs in BOTH {
        for r in [0.8, 1.2] {
            let mitred = taken_under(&plate.line, r, |t| {
                r - (2.0 * r * t - t * t).max(0.0).sqrt()
            });
            let less = mitred - rounded(r, proofs).unwrap();
            assert!(
                less > 1e-4 * r * r * r && less < 1e-3 * r * r * r,
                "{r}: {less}"
            );
        }
        for r in [1.4, 2.0] {
            let got = rounded(r, proofs);
            assert!(
                matches!(got, Err(InsertError::CornerSolve { .. })),
                "{got:?}"
            );
        }
    }
}

/// A post that leans in place of the arc. The volumes are by hand: the part of the chamfer's wedge
/// outside the post's ellipse, summed over the distance from the edge and the height, which leaves
/// about 1e-5.
#[test]
fn an_end_on_a_leaning_post_is_built_too() {
    for (lean, sizes) in [
        (0.05, [(0.8, 1.84346), (1.0, 2.82873), (1.4, 5.18938)]),
        (-0.2, [(0.8, 1.80410), (1.0, 2.74572), (1.4, 4.87530)]),
    ] {
        let (body, edges) = on_a_leaning_post(lean, &outline(&[2.0], 1.0));
        for (d, truth) in sizes {
            for proofs in BOTH {
                let got = chamfered(&body, &edges, Chamfer::Equal(mm(d)), proofs)
                    .unwrap_or_else(|e| panic!("{lean}, {d} {proofs:?}: {e:?}"));
                assert!(
                    (got - truth).abs() < 2e-5,
                    "{lean}, {d} {proofs:?}: {got}, not {truth}"
                );
            }
        }
    }
}

/// The second edge runs through the arc carried on, so that face does not end its piece alone. The
/// corner's refusal stands.
#[test]
fn an_end_face_across_the_next_edge_is_refused_at_the_corner() {
    let plate = Plate::new(outline(&[2.0], 2.5), 0.0, false);
    for proofs in BOTH {
        let got = chamfered(&plate.body, &plate.edges, Chamfer::Equal(mm(1.2)), proofs);
        assert!(
            matches!(got, Err(InsertError::CornerSolve { at: Some(p), .. })
                if (p.x - 2.0).abs() < 1e-9 && p.y.abs() < 1e-9),
            "{got:?}"
        );
    }
}
