// Written for solidcorex. Apache-2.0.
//! SolidCraft's seam report of a rounded box (row `PF3018`, batch B4; SolidCraft
//! `crates/kernel-solidcore/src/continuity.rs` at 3ca17ff6e4), restated on
//! [`scx_bodyq::continuity`]: SolidCraft's verdicts are the order proved along each edge, its
//! curvature jump the measured G2 drop.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b4::base::{block, full_clean, p3};
use crate::sc::b4::{fillet_turn, seam_tolerances};
use scx_blend::TurnChoice;
use scx_bodyq::{Order, continuity};
use scx_num::budget::{Budget, Stop};

/// SolidCraft `continuity.rs::a_fillet_seam_is_tangent_with_the_fillets_curvature_jump`: a
/// 10 mm cube with an upright edge rounded R4 has 15 edges: the two where the round meets its
/// planes are G1 and no more, the curvature jumping by 1/4 (a plane tangent to a cylinder,
/// neither section's curvature changing); the other 13 are sharp.
#[test]
fn a_fillet_seam_is_tangent_with_the_fillets_curvature_jump() {
    let body = block([0.0; 3], [10.0; 3]);
    let rounded = fillet_turn(&body, &[p3(10.0, 10.0, 5.0)], 4.0, TurnChoice::Mitre).unwrap();
    full_clean(&rounded, "rounded cube");
    let seams: Vec<_> = rounded
        .edges()
        .map(|e| {
            continuity(
                &rounded,
                e.id(),
                &seam_tolerances(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        })
        .collect();
    assert_eq!(seams.len(), 15);
    let tangent: Vec<_> = seams
        .iter()
        .filter(|c| c.proved.is_some_and(|o| o >= Order::G1))
        .collect();
    assert_eq!(tangent.len(), 2, "{seams:?}");
    for c in &tangent {
        assert_eq!(c.proved, Some(Order::G1), "{c:?}");
        assert!(c.measured[0].bracket.hi < 1e-6, "{c:?}");
        let jump = c.measured[2].bracket;
        assert!(
            (jump.lo - 0.25).abs() < 1e-6 && (jump.hi - 0.25).abs() < 1e-6,
            "1 / radius: {c:?}"
        );
    }
    let sharp = seams.iter().filter(|c| c.proved == Some(Order::G0)).count();
    assert_eq!(sharp, 13, "{seams:?}");
}
