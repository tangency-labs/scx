// Written for solidcorex (docs/09-tolerances.md §7.1, docs/07-conventions.md §6): the one
// definition of each tolerance constant the layers share. Values are solidcore's at
// commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8, unchanged.
//! Shared numeric constants, one definition each.
//!
//! Each constant names its unit and who owns the decision it makes. The values are
//! solidcore's; the older names ([`crate::math::EFF_ZERO_PARAM`],
//! [`crate::units::Resolution::DEFAULT`]) are defined from these, so changing one here
//! changes every reader.
//! [`crate::tol::LARGE_SMALL_SIZE_RATIO`] is not one of them: it has the same value as
//! [`MAX_ACCURACY_RATIO`] but a different owner.

/// The default zone (resolution): two points closer than this are one point.
/// Millimetres. Owner: the tolerance policy (`docs/09-tolerances.md`); solidcore's
/// `SM_ZONE_TOL_3D`, 1e-5.
pub const ZONE_DEFAULT: f64 = 1.0e-5;

/// The absolute numeric zero, a length. Millimetres. solidcore's `SM_EFF_ZERO` read as
/// an absolute value. Its sites still use [`crate::math::EFF_ZERO`]; each is to be
/// classified as absolute ([`EPS_LEN`]) or relative ([`EPS_REL`]), not done yet.
pub const EPS_LEN: f64 = crate::math::EFF_ZERO;

/// The relative numeric zero, applied as `EPS_REL * (1 + |x|)` (the scaled zeros of
/// [`crate::tol`]). Unitless. solidcore's `SM_EFF_ZERO` read as a relative factor; see
/// [`EPS_LEN`].
pub const EPS_REL: f64 = crate::math::EFF_ZERO;

/// The numeric zero of a curve or surface parameter (knots, parameter values). A
/// parameter. solidcore's `SM_EFF_ZERO_PARAM`, 1.2e-8.
pub const EPS_PARAM: f64 = 1.2e-8;

/// The largest ratio of an entity's tolerance to the body's, a validity limit (Test 82
/// of the validity spec). Unitless. Owner: the validity checks. The value of solidcore's
/// `SM_LARGE_SMALL_SIZE_RATIO`, 1000, but not that constant: the tolerance default
/// [`crate::tol::LARGE_SMALL_SIZE_RATIO`] is its own literal, and changing one does not
/// change the other (a test holds them equal for now).
pub const MAX_ACCURACY_RATIO: f64 = 1000.0;

/// The largest angle between two directions that are parallel (or, from a right angle,
/// perpendicular), the default of [`crate::tol::are_parallel`]'s callers. Degrees.
/// Owner: the tolerance policy. solidcore's `SM_ANG_TOL_DEG`, 0.5.
pub const PARALLEL_ANGLE_DEG: f64 = 0.5;

/// [`PARALLEL_ANGLE_DEG`] in radians, `0.5 * PI / 180` as solidcore's `SM_ANG_TOL_RAD`
/// computes it.
pub const PARALLEL_ANGLE_RAD: f64 = PARALLEL_ANGLE_DEG * crate::math::PI / 180.0;

/// The largest error bound a NURBS degree elevation answers with: past it the elevation
/// is refused as unstable. Relative, to the largest homogeneous coordinate of the control
/// points. Owner: `scx-nurbs` degree elevation (`docs/05-status.md` §6); not solidcore's,
/// whose A5.9 has no bound. Between what the seeded truths need (a bound of `9e-9` at
/// degree 23, with the result `4e-11` off) and what it refuses (uniform knots raised to
/// degree 28 or more, where the result would be `3e-8` off or more).
pub const ELEVATION_ERROR: f64 = 1.0e-7;

/// Nodes and weights of the 2-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 3), as [`GAUSS_LEGENDRE_8`]'s.
pub const GAUSS_LEGENDRE_2: [(f64, f64); 2] = [
    (-0.577_350_269_189_625_7, 1.0),
    (0.577_350_269_189_625_7, 1.0),
];

/// Nodes and weights of the 3-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 5), as [`GAUSS_LEGENDRE_8`]'s.
pub const GAUSS_LEGENDRE_3: [(f64, f64); 3] = [
    (-0.774_596_669_241_483_4, 0.555_555_555_555_555_6),
    (0.0, 0.888_888_888_888_888_8),
    (0.774_596_669_241_483_4, 0.555_555_555_555_555_6),
];

/// Nodes and weights of the 4-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 7), as [`GAUSS_LEGENDRE_8`]'s.
pub const GAUSS_LEGENDRE_4: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    (-0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
];

/// Nodes and weights of the 5-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 9), as [`GAUSS_LEGENDRE_8`]'s.
pub const GAUSS_LEGENDRE_5: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.0, 0.568_888_888_888_888_9),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// Nodes and weights of the 6-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 11), as [`GAUSS_LEGENDRE_8`]'s.
pub const GAUSS_LEGENDRE_6: [(f64, f64); 6] = [
    (-0.932_469_514_203_152, 0.171_324_492_379_170_36),
    (-0.661_209_386_466_264_5, 0.360_761_573_048_138_6),
    (-0.238_619_186_083_196_9, 0.467_913_934_572_691_04),
    (0.238_619_186_083_196_9, 0.467_913_934_572_691_04),
    (0.661_209_386_466_264_5, 0.360_761_573_048_138_6),
    (0.932_469_514_203_152, 0.171_324_492_379_170_36),
];

/// Nodes and weights of the 8-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 15). Each entry is `(node, weight)` in ascending node order,
/// rounded to the nearest `f64`; the positive half, from the middle out, is the last four.
/// [`crate::quadrature`] moves a rule to `[0, 1]` and makes one of any number of points.
pub const GAUSS_LEGENDRE_8: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
];

/// Nodes and weights of the 10-point Gauss-Legendre quadrature rule on `[-1, 1]` (exact for
/// polynomials up to degree 19), as [`GAUSS_LEGENDRE_8`]'s.
pub const GAUSS_LEGENDRE_10: [(f64, f64); 10] = [
    (-0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
    (-0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (-0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
    (-0.433_395_394_129_247_2, 0.269_266_719_309_996_35),
    (-0.148_874_338_981_631_22, 0.295_524_224_714_752_87),
    (0.148_874_338_981_631_22, 0.295_524_224_714_752_87),
    (0.433_395_394_129_247_2, 0.269_266_719_309_996_35),
    (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
    (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
    (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_solidcores() {
        assert_eq!(ZONE_DEFAULT.to_bits(), 1.0e-5f64.to_bits());
        assert_eq!(EPS_LEN.to_bits(), 1.0e-12f64.to_bits());
        assert_eq!(EPS_REL.to_bits(), 1.0e-12f64.to_bits());
        assert_eq!(EPS_PARAM.to_bits(), 1.2e-8f64.to_bits());
        assert_eq!(MAX_ACCURACY_RATIO, 1000.0);
        assert_eq!(PARALLEL_ANGLE_DEG, 0.5);
        assert_eq!(
            PARALLEL_ANGLE_RAD.to_bits(),
            (0.5 * crate::math::PI / 180.0).to_bits()
        );
    }

    #[test]
    fn the_validity_ratio_and_the_size_ratio_default_agree_for_now() {
        // Two decisions with two owners that happen to share a value at the pin; when one
        // moves, this test is where that is decided.
        assert_eq!(MAX_ACCURACY_RATIO, crate::tol::LARGE_SMALL_SIZE_RATIO);
    }

    #[test]
    fn gauss_legendre_8_is_symmetric_and_exact_to_degree_15() {
        // Exact nearest-f64 bit patterns for the four positive (node, weight) pairs.
        let expected_bits: [(u64, u64); 4] = [
            (0x3fc7_7ac9_4f3c_7345, 0x3fd7_3636_0b19_9343),
            (0x3fe0_d129_5832_84b4, 0x3fd4_13c5_0a25_5615),
            (0x3fe9_7e4a_b249_f41e, 0x3fcc_76fb_531d_2b96),
            (0x3fee_bab1_cb0a_cc67, 0x3fb9_ea1d_04ca_0374),
        ];
        for (i, &(xb, wb)) in expected_bits.iter().enumerate() {
            let (xr, wr) = GAUSS_LEGENDRE_8[4 + i];
            assert_eq!(xr.to_bits(), xb, "positive node {i}");
            assert_eq!(wr.to_bits(), wb, "positive weight {i}");
        }
        for i in 0..4 {
            let (xl, wl) = GAUSS_LEGENDRE_8[i];
            let (xr, wr) = GAUSS_LEGENDRE_8[7 - i];
            assert_eq!(xl, -xr);
            assert_eq!(wl, wr);
            assert!(wl > 0.0);
        }
        for pair in GAUSS_LEGENDRE_8.windows(2) {
            assert!(pair[0].0 < pair[1].0);
        }
        for deg in 0..=15_i32 {
            let got: f64 = GAUSS_LEGENDRE_8
                .iter()
                .map(|&(x, w)| w * crate::fmath::powi(x, deg))
                .sum();
            let want = if deg % 2 == 0 {
                2.0 / f64::from(deg + 1)
            } else {
                0.0
            };
            assert!(
                (got - want).abs() < 1.0e-14,
                "deg {deg}: got {got}, want {want}"
            );
        }
    }
}
