// Written for solidcorex. Apache-2.0.
//! Differential tests: every public scx-num and scx-algo function (interval modules in `t_interval`, scx-p21 in `t_p21`) against its counterpart in the
//! pinned solidcore, on the same inputs. scx's result must be the same to the bit when run
//! twice, and must agree with solidcore's within `harness::Tol` (same shape, floats close).
//! Each test prints `difftest <name>: <n> inputs, <e> exact, <w> within tolerance,
//! <p> pin defects, <m> mismatches, <d> nondeterministic`; a pin defect is an input where
//! the pin is known wrong and scx passed a check against the true value instead
//! (`pin_defects.rs`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::needless_range_loop,
    clippy::unwrap_used
)]

pub mod berns;
pub mod bless;
pub mod boundaries;
// Exercise the capture writer in CI without linking the pin.
#[cfg(not(scx_pin_recorder))]
#[path = "../../../scx-pin-record/capture/src/output.rs"]
mod capture;
pub mod checks;
pub mod facade;
pub mod form_twin;
pub mod harness;
pub mod hollowed_saved_bodies;
pub mod odes;
pub mod pin_arc;
pub mod pin_cache;
pub mod pin_cases;
pub mod pin_defects;
pub mod pin_err;
#[cfg(scx_pin_recorder)]
pub mod pin_extent;
pub mod pin_got;
pub mod pin_record;
pub mod pin_truths;
pub mod proofs;
pub mod sampled;
pub mod solvers;
pub mod t_algo;
pub mod t_asks;
pub mod t_bern;
pub mod t_blend_inputs;
pub mod t_blend_replay;
pub mod t_bodies;
pub mod t_boolean_inputs;
pub mod t_booleans;
pub mod t_btree;
pub mod t_cadir_replay;
pub mod t_cell_grid;
pub mod t_chamfer_fits;
pub mod t_curve;
pub mod t_curve_query;
pub mod t_curve_surface;
pub mod t_cylinder_foot_round;
pub mod t_defeature_replay;
pub mod t_ellipse_rim;
pub mod t_extent;
pub mod t_fillets;
pub mod t_focal_round;
pub mod t_gsolve;
pub mod t_gutil;
pub mod t_hash;
pub mod t_hlr;
pub mod t_hypot_truth;
pub mod t_interval;
pub mod t_kept_contact;
pub mod t_kraw;
pub mod t_line_family;
pub mod t_line_touch;
pub mod t_local;
pub mod t_mass;
pub mod t_math;
pub mod t_mesh;
pub mod t_mirrored_ring;
pub mod t_nested_notes;
pub mod t_nurbs;
pub mod t_nurbs_surface;
pub mod t_nurbs_surface_edit;
pub mod t_nurbs_surface_enclose;
pub mod t_nurbs_surface_eval;
pub mod t_nurbs_surface_iges;
pub mod t_nurbs_surface_match;
pub mod t_nurbs_surface_seam;
pub mod t_ode;
pub mod t_offset;
pub mod t_offset_inputs;
pub mod t_offset_replay;
pub mod t_open_conic;
pub mod t_p21;
pub mod t_past_end;
pub mod t_pbox;
pub mod t_pcurve;
pub mod t_pcurve_write;
pub mod t_pset;
pub mod t_rest;
pub mod t_rig;
pub mod t_rng;
pub mod t_round_ends_on_ball;
pub mod t_rounded_pole_boolean;
pub mod t_rounded_pole_offset;
pub mod t_sc_calls;
pub mod t_seam;
pub mod t_sheet;
pub mod t_sketch_profiles3d;
pub mod t_sketch_replay;
pub mod t_sketch_sense;
pub mod t_sketch_wire;
pub mod t_slice;
pub mod t_slice7;
pub mod t_solve;
pub mod t_spline_fit;
pub mod t_split_cases;
pub mod t_ssi;
pub mod t_ssi_coaxial;
pub mod t_step_replay;
pub mod t_surface;
pub mod t_taper;
pub mod t_tess_bodies;
pub mod t_tol;
pub mod t_transform;
pub mod t_vector;
pub mod wide_truths;

/// The harness itself: a different function, a nondeterministic one and a change in shape
/// must each fail; a rounding error of drift must pass; the fingerprint stays bit-exact (one NaN); a
/// pin defect excuses only inputs whose check passes, and one that applies to none fails.
pub mod controls {
    use crate::harness::{
        Applies, CHUNK, CHUNK_SEED, Item, Law, PinDefect, RecBetter, RecJudge, RecRow, Tol,
        judge_recorded, out_hash, run, run_defect, run_law, shard_cases, shot,
    };
    use std::sync::atomic::{AtomicU64, Ordering};

    #[test]
    #[should_panic(expected = "inputs differ")]
    fn a_different_function_is_caught() {
        run::<(f64, f64), _, _>("control", |(a, b)| a.max(b), |(a, b)| a.min(b));
    }

    #[test]
    #[should_panic(expected = "not deterministic")]
    fn a_nondeterministic_function_is_caught() {
        static N: AtomicU64 = AtomicU64::new(0);
        run::<(f64,), _, _>(
            "control_nondet",
            |(a,)| a + N.fetch_add(1, Ordering::Relaxed) as f64,
            |(a,)| a,
        );
    }

    /// A "pin" that is wrong for negative inputs, excused where scx returns `|a|`.
    fn wrong_below_zero(check: fn(&(f64,), &f64) -> Result<(), String>) -> PinDefect<(f64,), f64> {
        PinDefect {
            reason: "control",
            applies: Applies::Inputs(|&(a,)| a < 0.0),
            check,
        }
    }

    #[test]
    fn a_pin_defect_excuses_the_inputs_it_checks() {
        run_defect::<(f64,), _, _>(
            "control_defect",
            &wrong_below_zero(|&(a,), &x| {
                if x == a.abs() {
                    Ok(())
                } else {
                    Err("not |a|".to_owned())
                }
            }),
            |(a,)| a.abs(),
            |(a,)| a,
        );
    }

    #[test]
    #[should_panic(expected = "inputs differ")]
    fn a_failed_pin_defect_check_is_caught() {
        run_defect::<(f64,), _, _>(
            "control_defect_check",
            &wrong_below_zero(|_, _| Err("never true".to_owned())),
            |(a,)| a.abs(),
            |(a,)| a,
        );
    }

    #[test]
    #[should_panic(expected = "applies to no input")]
    fn a_stale_pin_defect_is_caught() {
        run_defect::<(f64,), _, _>(
            "control_defect_stale",
            &PinDefect {
                reason: "control",
                applies: Applies::Inputs(|_| false),
                check: |_, _| Ok(()),
            },
            |(a,)| a,
            |(a,)| a,
        );
    }

    /// The law control: `|a|` is never negative.
    fn non_negative() -> Law<(f64,), f64> {
        Law::new("control", |_, &x| {
            if x >= 0.0 || x.is_nan() {
                Ok(())
            } else {
                Err(format!("{x} < 0"))
            }
        })
    }

    #[test]
    fn a_law_that_holds_passes() {
        run_law::<(f64,), _>("control_law", "control", (0, 1), &non_negative(), |(a,)| {
            a.abs()
        });
    }

    #[test]
    #[should_panic(expected = "inputs differ")]
    fn a_broken_law_is_caught() {
        run_law::<(f64,), _>(
            "control_law_broken",
            "control",
            (0, 1),
            &non_negative(),
            |(a,)| -a.abs(),
        );
    }

    #[test]
    #[should_panic(expected = "not deterministic")]
    fn a_nondeterministic_law_case_is_caught() {
        static N: AtomicU64 = AtomicU64::new(0);
        run_law::<(f64,), _>(
            "control_law_nondet",
            "control",
            (0, 1),
            &non_negative(),
            |(a,)| a.abs() + N.fetch_add(1, Ordering::Relaxed) as f64,
        );
    }

    /// A record as the recorder writes it, of a "pin" `sf` against scx's `xf`.
    fn row_of(cases: &[(f64,)], xf: fn(f64) -> f64, sf: fn(f64) -> f64) -> RecRow {
        let mut row = RecRow {
            n: cases.len(),
            chunks: vec![None; cases.len().div_ceil(CHUNK)],
            ..RecRow::default()
        };
        for (i, &(a,)) in cases.iter().enumerate() {
            let os = shot(|| sf(a));
            if shot(|| xf(a)) == os {
                let h = &mut row.chunks[i / CHUNK];
                *h = Some(out_hash(h.unwrap_or(CHUNK_SEED), i, &os));
            } else {
                row.full.insert(i, os);
            }
        }
        row
    }

    fn judge_row(row: &RecRow, xf: fn(f64) -> f64) {
        let cases: Vec<(f64,)> = shard_cases("control", (0, 1));
        judge_recorded(
            "control_rec",
            "control",
            &cases,
            row,
            &RecJudge::Pin,
            |(a,)| xf(a),
        );
    }

    /// The "pin" differs from scx (by far) on negative inputs.
    fn pin_abs(a: f64) -> f64 {
        if a < 0.0 { a } else { a.abs() }
    }

    #[test]
    fn a_recorded_row_scx_matches_passes() {
        let cases: Vec<(f64,)> = shard_cases("control", (0, 1));
        let row = row_of(&cases, f64::abs, f64::abs);
        assert!(row.full.is_empty());
        judge_row(&row, f64::abs);
    }

    #[test]
    #[should_panic(expected = "no longer give the pin's answers")]
    fn a_moved_exact_answer_is_caught() {
        let cases: Vec<(f64,)> = shard_cases("control", (0, 1));
        let row = row_of(&cases, f64::abs, f64::abs);
        judge_row(&row, |a| a.abs() * (1.0 + f64::EPSILON));
    }

    #[test]
    #[should_panic(expected = "inputs differ")]
    fn a_recorded_full_answer_is_compared() {
        let cases: Vec<(f64,)> = shard_cases("control", (0, 1));
        let row = row_of(&cases, f64::abs, pin_abs);
        judge_row(&row, f64::abs);
    }

    // Recorded controls (80 QK11): each judge of a recorded `diff!`, end to end through
    // the record `controls_pin.txt` (the recorder's `controls`). `max2` differs from the pin
    // on a NaN operand (`pin_truths::max2`).
    use crate::diff;
    use crate::harness::Verdict;

    /// The NaN operands, never compared with the pin.
    pub fn rec_nan_skipped() -> PinDefect<(f64, f64), f64> {
        PinDefect {
            reason: "control: a NaN operand",
            applies: Applies::Inputs(|&(a, b)| a.is_nan() || b.is_nan()),
            check: |&(a, b), &x| {
                if x.to_bits() == a.to_bits() || x.to_bits() == b.to_bits() {
                    Ok(())
                } else {
                    Err(format!("{x} is neither operand"))
                }
            },
        }
    }

    /// Where scx and the pin disagree, scx's answer is one of the operands.
    pub fn rec_an_operand() -> RecBetter<(f64, f64), f64> {
        RecBetter {
            reason: "control: an operand",
            check: |&(a, b), &x, _| {
                if x.to_bits() == a.to_bits() || x.to_bits() == b.to_bits() {
                    Ok(Verdict::Labelled("an operand"))
                } else {
                    Err(format!("{x} is neither operand"))
                }
            },
        }
    }

    diff!(rec_pin, recorded, |a: f64, b: f64| {
        if a.is_nan() || b.is_nan() {
            0.0
        } else {
            m::math::max2(a, b)
        }
    });
    diff!(
        rec_defect,
        recorded,
        pin_defect = rec_nan_skipped,
        |a: f64, b: f64| m::math::max2(a, b)
    );
    diff!(
        rec_truth,
        recorded,
        truth_defect = crate::pin_truths::max2,
        |a: f64, b: f64| m::math::max2(a, b)
    );
    diff!(
        rec_better,
        recorded,
        better = rec_an_operand,
        shard = (1, 2, "rec_truth"),
        |a: f64, b: f64| m::math::max2(a, b)
    );
    crate::diff_recorder!(rec_pin, rec_defect, rec_truth, rec_better);

    #[test]
    fn one_rounding_of_drift_agrees_and_a_real_change_does_not() {
        let t = Tol::DEFAULT;
        assert!(t.agree(&shot(|| 1.0f64), &shot(|| 1.0f64 + f64::EPSILON)));
        assert!(t.agree(&shot(|| 0.0f64), &shot(|| -0.0f64)));
        assert!(t.agree(&shot(|| f64::NAN), &shot(|| -f64::NAN)));
        assert!(!t.agree(&shot(|| 1.0f64), &shot(|| 1.0f64 + 1e-9)));
        assert!(!t.agree(&shot(|| f64::INFINITY), &shot(|| f64::MAX)));
        assert!(!t.agree(&shot(|| Some(1.0f64)), &shot(|| -> Option<f64> { None })));
        assert!(!t.agree(&shot(|| 1usize), &shot(|| 2usize)));
        assert!(!t.agree(&shot(|| 1.0f64), &shot(|| -> f64 { panic!("x") })));
    }

    /// Bit-exact on every float but NaN: a NaN's sign and payload are unspecified in Rust and
    /// move with codegen (87 QK16), so every NaN fingerprints as one, on any host and build.
    #[test]
    fn the_fingerprint_is_bit_exact() {
        assert_ne!(shot(|| 0.0f64), shot(|| -0.0f64));
        assert_eq!(shot(|| f64::NAN), shot(|| -f64::NAN));
        assert_eq!(
            shot(|| f64::NAN),
            shot(|| f64::from_bits(0xfff0_0000_0000_0001))
        );
        assert_eq!(shot(|| f64::NAN).bits, [Item::F(0x7ff8_0000_0000_0000)]);
        assert_ne!(shot(|| 1.0f64), shot(|| 1.0f64 + f64::EPSILON));
        assert_ne!(shot(|| 1.0f64), shot(|| -> f64 { panic!("x") }));
        assert_eq!(
            shot(|| (1.0f64, Some(2.0f64))),
            shot(|| (1.0f64, Some(2.0f64)))
        );
    }
}
