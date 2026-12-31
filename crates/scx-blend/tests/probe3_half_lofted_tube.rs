// Written for solidcorex. Apache-2.0.
//! The pin's #31627 (#31040): rounding every non-smooth edge of a half lofted tube builds and
//! matches the rotated reference whether or not the kept half holds the loft's seam.
//!
//! Pin test: solidcore-ops `tests/blend.rs`, `issue_31040_round_half_lofted_tube_holding_loft_seam`.
//! The tube is lofted through circles of radius 26.5, 27.4, 25.2 and 23.0 at z = -10, -44, -78
//! and -106 (cubic skin, capped), less the same loft 2.5 narrower, intersected with the box
//! `[3.2, 93.2] x [-45, 45] x [-123, 7]` (the half). The loft's seam is at 90 degrees (the
//! reference) or 0 (the seam in the kept half). The pin: R0.5 and R0.8 each build on both, the
//! seam one valid, its removed volume within 1% of the reference's, and its volume falling
//! with the radius. The pin runs it with every upstream fix on and with none; scx has no fix
//! switches, so each case runs once.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::TurnChoice;
use scx_bodyq::{Tangency, tangent_all_along};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId};
use scx_make::loft::{Loft, LoftRules, Section};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::probe3_a2_support::{block_at, full_valid, intersect, round_with, subtract, vol_to};

/// The loft through the four circles, each `less` narrower, its seam at angle `seam`.
fn tube(seam: f64, less: f64) -> Brep {
    let sections: Vec<Section> = [(-10.0, 26.5), (-44.0, 27.4), (-78.0, 25.2), (-106.0, 23.0)]
        .iter()
        .map(|&(z, r)| {
            let r = r - less;
            let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            let at = Point2::new(r * fmath::cos(seam), r * fmath::sin(seam));
            let circle = Segment::circle_seamed_at(Point2::ORIGIN, r, at, Sense::Forward).unwrap();
            Section::new(frame, vec![circle])
        })
        .collect();
    scx_make::loft::loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The half tube and its edges that are decided not smooth to 0.01 radians.
fn half_tube(seam: f64) -> (Brep, Vec<EdgeId>) {
    let ring = subtract(&tube(seam, 0.0), &tube(seam, 2.5));
    let cut = block_at([3.2, -45.0, -123.0], [90.0, 90.0, 130.0]);
    let half = intersect(&ring, &cut);
    let edges: Vec<EdgeId> = half
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| {
            matches!(
                tangent_all_along(&half, e, 0.01, &mut Budget::unlimited(), &Stop::new()),
                Ok(Tangency::NotTangent { .. })
            )
        })
        .collect();
    (half, edges)
}

#[test]
fn probe3_round_half_lofted_tube_holding_loft_seam() {
    let (ref_half, ref_edges) = half_tube(FRAC_PI_2);
    let ref_base = vol_to(&ref_half, 1e-12);
    let (seam_half, seam_edges) = half_tube(0.0);
    let seam_base = vol_to(&seam_half, 1e-12);
    assert!(
        (seam_base - ref_base).abs() < 1e-2,
        "half tubes must have equal volume ({seam_base} vs {ref_base})"
    );

    let mut previous: Option<f64> = None;
    for r in [0.5, 0.8] {
        let ref_body = round_with(
            &ref_half,
            &ref_edges,
            r,
            Proofs::Prove,
            TurnChoice::default(),
        )
        .unwrap_or_else(|e| panic!("seam=90deg r={r} must succeed: {e:?}"));
        let ref_removed = ref_base - vol_to(&ref_body, 1e-12);

        let seam_body = round_with(
            &seam_half,
            &seam_edges,
            r,
            Proofs::Prove,
            TurnChoice::default(),
        )
        .unwrap_or_else(|e| panic!("seam=0deg r={r} must succeed: {e:?}"));
        full_valid(&format!("seam=0deg r={r}"), &seam_body);
        let seam_vol = vol_to(&seam_body, 1e-12);
        let seam_removed = seam_base - seam_vol;
        assert!(
            (seam_removed - ref_removed).abs() <= 0.01 * ref_removed.max(1e-6),
            "seam=0deg r={r}: removed volume {seam_removed:.6} differs from seam=90deg reference {ref_removed:.6}"
        );
        if let Some(prev) = previous {
            assert!(
                seam_vol < prev,
                "seam=0deg r={r}: volume {seam_vol:.6} must decrease from {prev:.6}"
            );
        }
        previous = Some(seam_vol);
    }
}
