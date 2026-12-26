// Written for solidcorex. Apache-2.0.
//! Registration and sign regressions on STEP solids with splines.
use scx_brep::{Document, op::PlainCx};
use scx_hybrid::native::BrepSolid;
use scx_num::budget::{Budget, Stop};

fn explain(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}

fn import(text: &str) -> Result<BrepSolid, String> {
    let parsed = scx_p21::parse(text).map_err(explain)?;
    assert!(parsed.warnings.is_empty());
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let mut options = scx_step::ReadOptions::default();
    options.closed_models = scx_step::ClosedModels::Surfaces;
    let imported = scx_step::import(&parsed.exchange, &options, &mut cx).map_err(explain)?;
    assert!(imported.read.report.warnings.is_empty());
    assert!(imported.unbuilt.is_empty());
    let [part] = imported.built.as_slice() else {
        return Err("expected one solid".into());
    };
    assert_eq!(part.kind, scx_step::SolidOrSheet::Solid);
    assert!(part.findings.is_clean());
    let checked = scx_check::contract_with_budget(
        &part.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut Budget::new(10_000_000),
    )
    .map_err(explain)?;
    BrepSolid::metered_only(checked.into_body()).map_err(explain)
}

#[test]
fn a_periodic_seam_needs_no_continuation_allowance() -> Result<(), String> {
    let solid = import(include_str!(
        "../../scx-step/tests/data/spindle_pin_end_in_halves.step"
    ))?;
    // A half turn spans u = 0.625 .. 1.125 in the face's chart.
    // The control hull uses the full [0, 1] period across the seam.
    assert!(solid.body().faces().any(|f| {
        let (Some(uv), Some(reach), Some((cover, past))) =
            (f.uv_box(), f.net_reach(), f.net_cover_past())
        else {
            return false;
        };
        past == 0. && reach.is_contained_by(&uv, 0.) && !cover.is_contained_by(&uv, 0.)
    }));
    Ok(())
}

fn check_above_cap(text: &str, height: f64, slope: f64, probes: &[[f64; 3]]) -> Result<(), String> {
    let solid = import(text)?;
    let stop = Stop::new();
    for &[x, y, z] in probes {
        // All material lies below z = height + slope*x. The orthogonal
        // foot is within radius 10 even when the probe itself is not.
        let gap = z - height - slope * x;
        let square = 1. + slope * slope;
        let foot_x = x + slope * gap / square;
        assert!(gap > 0. && foot_x * foot_x + y * y < 100.);
        let expected = gap / square.sqrt();
        let got = solid
            .query([x, y, z], &mut Budget::new(1_000_000), &stop)
            .map_err(explain)?;
        assert!(
            (got - expected).abs() < 1e-10,
            "({x}, {y}, {z}) mm gave {got}, expected {expected}"
        );
    }
    Ok(())
}

#[test]
fn tilted_cap_above_the_spline_seam() -> Result<(), String> {
    // Repository sample indices 23, 33, 35, 36, 46, 54 and 55.
    check_above_cap(
        include_str!("../../scx-step/tests/data/cylinder_rim_two_edges_at_spline_seam.step"),
        20.,
        0.5,
        &[
            [
                5.388_029_758_185_445_5,
                8.395_596_927_440_522,
                22.701_102_239_875_386,
            ],
            [
                -5.403_080_309_055_686,
                -8.391_473_574_097_617,
                17.298_687_421_277_105,
            ],
            [
                5.393_747_745_485_328,
                8.391_203_321_533_448,
                22.714_007_079_772_31,
            ],
            [
                8.111_700_940_227_983,
                -2.469_893_213_791_126,
                26.112_678_221_271_437,
            ],
            [
                -11.716_558_387_226_264,
                -5.434_008_109_157_475_5,
                27.361_094_065_556_884,
            ],
            [
                -8.111_420_327_689_128,
                -4.116_623_711_216_876,
                16.375_034_635_844_948,
            ],
            [
                5.389_234_629_474_466,
                8.406_142_138_446_555,
                22.707_550_122_624_13,
            ],
        ],
    )
}

#[test]
fn flat_cap_inside_the_spline_rim() -> Result<(), String> {
    // Repository sample index 55.
    check_above_cap(
        include_str!("../../scx-step/tests/data/cylinder_spline_rims.step"),
        5.,
        0.,
        &[[
            -4.175_283_695_070_998,
            9.085_393_840_492_99,
            5.005_305_086_566_237,
        ]],
    )
}
