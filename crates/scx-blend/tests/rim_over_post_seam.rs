// Written for solidcorex. Apache-2.0.
//! A post's rim that rolls over the round at a side boss's foot and back, with the post's own seam at
//! any angle (#2674): under the boss the seam ends on the circle where the foot's round starts, and
//! parts it there, so the rim's round leaves the post over one part and comes back over another.
//!
//! The shapes and the volumes are those of `two_rims_over_foot`; a seam takes no part in a volume.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::Proofs;

use crate::sc::vol;
use crate::two_rims_over_foot::{BOTTOM, CASES, TOP, post, rounded};

/// The boss is at 270 degrees. Beside it, at the ends of what the rim's round takes, within that, right
/// under the boss, and a hair off it.
const SEAMS: [f64; 11] = [
    200.0, 235.0, 240.0, 250.0, 262.0, 269.999, 270.0, 285.0, 290.0, 300.0, 330.0,
];

#[test]
fn a_rim_rolls_over_the_foot_round_wherever_the_seam_is() {
    for (boss, r, one) in CASES {
        for seam in SEAMS {
            let bare = post(0.0, seam, boss);
            for rim in [TOP, BOTTOM] {
                let what = format!("boss {boss:?} r {r} seam {seam} rim {rim:?}");
                let made = rounded(&bare, &[rim], r, Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let took = vol(&bare) - vol(&made);
                assert!((took - one).abs() < 1e-4, "{what}: took {took}");
            }
        }
    }
}

#[test]
fn both_rims_roll_over_the_foot_round_wherever_the_seam_is() {
    for (boss, r, one) in CASES {
        for seam in SEAMS {
            let bare = post(0.0, seam, boss);
            let what = format!("boss {boss:?} r {r} seam {seam}");
            let made = rounded(&bare, &[TOP, BOTTOM], r, Proofs::Sample)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let took = vol(&bare) - vol(&made);
            assert!((took - 2.0 * one).abs() < 2e-4, "{what}: took {took}");
        }
    }
}

/// The seam leaves no trace in what is built: as many faces as with the seam away from the boss.
#[test]
fn the_seam_adds_no_face() {
    for (boss, r, _) in CASES {
        let faces = |seam: f64| {
            let bare = post(0.0, seam, boss);
            let made = rounded(&bare, &[TOP], r, Proofs::Sample).unwrap();
            made.faces().count()
        };
        let away = faces(90.0);
        for seam in SEAMS {
            assert_eq!(faces(seam), away, "boss {boss:?} r {r} seam {seam}");
        }
    }
}
