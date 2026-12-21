// Written for solidcorex. Apache-2.0.
//! A tab's end rounded at both corners with a bore between the rounds (row PF6245, reduced from
//! NIST CTC-01's face 46 in SolidCraft's `ctc_01_face_edits_build_with_certify_off_as_certified`,
//! catch-up c22): offsetting the flat between the rounds carries the rounds (they are taken off,
//! the rest moved, and made again), so it deletes both rounds at once. The second round's patch
//! took in the growth the first round's closure gave the flat's edges as well, a box over the
//! whole tab end that met the bore, and the deletion was refused as `MeetsOtherFaces`. Each
//! closure now adds only past what an earlier one ran the shared edge on to.
//!
//! The tab: 150 x 100 in plan, 20 thick, its two corners at y = 100 rounded at 50 (a flat 50
//! wide between them), a bore of radius 17.5 through it at (75, 50). Closed forms: the rounds
//! deleted give the block less the bore; the flat moved out by 2 moves the whole rounded end
//! (the rounds made again on the moved flat and the sides run on), adding 2 x 150 x 20.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::delete_faces;
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_offset::{Join, offset_faces};
use scx_planar::{Segment, Sense};

use crate::sc_b12::{counts, cut, cylinder, extrude_xy, face_at, mm, p2, rel, sound, vol};

const R: f64 = 50.0;
const BORE: f64 = 17.5;
const T: f64 = 20.0;

/// `f` under a fresh operation context with `proofs`.
fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The tab, and its two rounds.
fn tab() -> (Brep, [FaceId; 2]) {
    let outline = vec![
        Segment::line(p2(0.0, 0.0), p2(150.0, 0.0)),
        Segment::line(p2(150.0, 0.0), p2(150.0, 50.0)),
        Segment::arc(
            p2(100.0, 50.0),
            p2(150.0, 50.0),
            p2(100.0, 100.0),
            Sense::Forward,
        ),
        Segment::line(p2(100.0, 100.0), p2(50.0, 100.0)),
        Segment::arc(
            p2(50.0, 50.0),
            p2(50.0, 100.0),
            p2(0.0, 50.0),
            Sense::Forward,
        ),
        Segment::line(p2(0.0, 50.0), p2(0.0, 0.0)),
    ];
    let plate = extrude_xy(outline, 0.0, T);
    let b = cut(
        &plate,
        &cylinder([75.0, 50.0, -1.0], [0.0, 0.0, 1.0], BORE, T + 2.0),
    );
    let s = R * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let rounds = [
        face_at(&b, [150.0 - s, 100.0 - s, T / 2.0]),
        face_at(&b, [s, 100.0 - s, T / 2.0]),
    ];
    (b, rounds)
}

/// The tab's volume: the block less its two corners' outsides of the rounds, less the bore.
fn tab_volume() -> f64 {
    (150.0 * 100.0 - 2.0 * R * R * (1.0 - PI / 4.0) - PI * BORE * BORE) * T
}

#[test]
fn the_tab_is_as_drawn() {
    let (b, _) = tab();
    sound("tab", &b);
    assert!(
        rel(vol(&b), tab_volume()) < 1e-9,
        "{} for {}",
        vol(&b),
        tab_volume()
    );
}

#[test]
fn both_rounds_deleted_past_the_bore_give_the_block_less_the_bore() {
    let (b, rounds) = tab();
    let done = under(Proofs::Prove, |cx| delete_faces(&b, &rounds, cx)).unwrap();
    sound("rounds deleted", &done.body);
    let want = (150.0 * 100.0 - PI * BORE * BORE) * T;
    assert!(
        rel(vol(&done.body), want) < 1e-9,
        "{} for {want}",
        vol(&done.body)
    );
    assert_eq!(counts(&done.body)[0], counts(&b)[0] - 2);
}

#[test]
fn the_flat_between_the_rounds_offset_carries_them_past_the_bore() {
    let (b, _) = tab();
    let flat = face_at(&b, [75.0, 100.0, T / 2.0]);
    let want = tab_volume() + 2.0 * 150.0 * T;
    let mut volumes = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = under(proofs, |cx| {
            offset_faces(&b, &[(flat, mm(2.0))], Join::Extend, cx)
        })
        .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        sound("flat offset", &done.body);
        let v = vol(&done.body);
        assert!(rel(v, want) < 1e-9, "{proofs:?}: {v} for {want}");
        assert_eq!(counts(&done.body), counts(&b), "{proofs:?}");
        volumes.push(v);
    }
    assert!(rel(volumes[0], volumes[1]) < 1e-12, "{volumes:?}");
}
