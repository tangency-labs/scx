// Written for solidcorex. Apache-2.0.
//! PF3018 batch B29: SolidCraft's spur-gear outline tests (`crates/engine/src/cmd/gear_profile.rs`,
//! `mod tests`) and two of its involute-spline tests (`crates/feature-shaft-spline/src/tests/involute.rs`),
//! restated on scx's rack-cut gears ([`InvoluteRack::spur`], [`InvoluteRack::internal`]).
//!
//! SolidCraft's `GearSpec` draws a pure involute flank, sampled, run straight down the radius
//! below the base circle; scx cuts the tooth with the ISO rack, so its root is the rack's
//! trochoid fillet and every piece is exact. What the tests hold is the same: the textbook
//! circles, the tooth `pi m / 2` thick on the pitch circle less the backlash (scx's
//! `thinning`; a thicker tooth is a negative thinning, SolidCraft's `thicker`), the clearance
//! moving the root (`dedendum = 1 + c`), an internal gear's space as wide as the external tooth
//! it meshes with, the outline between its root and tip circles and repeating every pitch, the
//! flank on the involute of the base circle, and hostile numbers refused by name. SolidCraft's
//! caps (6..=1000 teeth, pressure angle at most 35 degrees, no profile shift on an internal
//! gear, no negative backlash) are its dialog's, not geometry: here such numbers build or are
//! refused by a geometric cause.
//!
//! Truth: closed forms (ISO 53 proportions, the involute function), exact counts, named refusals.
#![allow(clippy::panic, clippy::indexing_slicing, clippy::float_cmp)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_nurbs::fit::CurveFn;
use scx_teeth::gear::InternalGear;
use scx_teeth::{InvoluteRack, Outline, Quantity, RackCut, TeethError, TeethRefusal};

fn deg(d: f64) -> f64 {
    d.to_radians()
}

/// SolidCraft's `GearSpec::new(module, teeth, pressure_angle_deg)`: addendum 1, dedendum
/// `1 + 0.25`, no shift, no backlash; the ISO rack's tip round 0.38 (scx's spur rack).
fn spec(module: f64, teeth: u32, pressure_angle_deg: f64) -> InvoluteRack {
    InvoluteRack {
        pressure_angle: deg(pressure_angle_deg),
        ..InvoluteRack::spur(module, teeth)
    }
}

fn cut(rack: &InvoluteRack) -> RackCut {
    rack.cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{rack:?}: {e}"))
}

fn ring(rack: &InvoluteRack) -> InternalGear {
    rack.internal().unwrap_or_else(|e| panic!("{rack:?}: {e}"))
}

fn refusal<T: core::fmt::Debug>(r: &Result<T, TeethError>) -> Option<TeethRefusal> {
    match r {
        Ok(v) => panic!("accepted: {v:?}"),
        Err(e) => e.refusal(),
    }
}

fn out_of_range(r: Option<TeethRefusal>) -> Option<Quantity> {
    match r {
        Some(TeethRefusal::OutOfRange { what, .. }) => Some(what),
        _ => None,
    }
}

/// The outline's closed chain of points within `aim`, and the chain's bound.
fn points(o: &Outline, aim: f64) -> (Vec<[f64; 2]>, f64) {
    let s = o
        .points(aim, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    (s.points().iter().map(|p| [p.x, p.y]).collect(), s.bound())
}

fn radius(p: &[f64; 2]) -> f64 {
    fmath::hypot(p[0], p[1])
}

/// `inv a = tan a - a`.
fn involute(a: f64) -> f64 {
    fmath::tan(a) - a
}

/// SolidCraft `a_standard_gear_has_the_textbook_circles` (`engine/src/cmd/gear_profile.rs`).
#[test]
fn a_standard_gear_has_the_textbook_circles() {
    let g = cut(&spec(2.0, 20, 20.0));
    assert!((g.pitch_radius() - 20.0).abs() < 1e-12);
    assert!((g.base_radius() - 20.0 * fmath::cos(deg(20.0))).abs() < 1e-12);
    assert!((g.tip_radius() - 22.0).abs() < 1e-12);
    assert!((g.root_radius() - 17.5).abs() < 1e-12);
}

/// SolidCraft `every_point_lies_between_the_root_and_tip_circles` (`gear_profile.rs`). The
/// rack's fillet reaches the root circle itself, so the least radius is the root's too.
#[test]
fn every_point_lies_between_the_root_and_tip_circles() {
    let g = cut(&spec(2.0, 24, 20.0));
    let (pts, bound) = points(&g.outline().unwrap(), 1e-4);
    let slack = bound + 1e-12;
    let (lo, hi) = (g.root_radius() - slack, g.tip_radius() + slack);
    assert!(pts.iter().all(|p| (lo..=hi).contains(&radius(p))));
    let most = pts.iter().map(radius).fold(0.0, f64::max);
    let least = pts.iter().map(radius).fold(f64::MAX, f64::min);
    assert!((most - g.tip_radius()).abs() <= slack, "{most}");
    assert!((least - g.root_radius()).abs() <= slack, "{least}");
}

/// SolidCraft `the_outline_repeats_every_tooth_pitch` (`gear_profile.rs`).
#[test]
fn the_outline_repeats_every_tooth_pitch() {
    let o = cut(&spec(1.5, 18, 20.0)).outline().unwrap();
    let (pts, _) = points(&o, 1e-4);
    assert_eq!(pts.len() % 18, 0);
    let per = pts.len() / 18;
    let turn = TAU / 18.0;
    let (c, s) = (fmath::cos(turn), fmath::sin(turn));
    for (i, p) in pts.iter().enumerate().skip(per) {
        let q = pts[i - per];
        let rot = [q[0] * c - q[1] * s, q[0] * s + q[1] * c];
        assert!(
            (rot[0] - p[0]).abs() < 1e-9 && (rot[1] - p[1]).abs() < 1e-9,
            "{i}"
        );
    }
}

/// SolidCraft `the_tooth_is_half_a_pitch_thick_on_the_pitch_circle` (`gear_profile.rs`): a
/// standard gear with no backlash is `pi m / 2` thick on the pitch circle, by the angle the
/// tooth spans there.
#[test]
fn the_tooth_is_half_a_pitch_thick_on_the_pitch_circle() {
    let g = cut(&spec(2.0, 30, 20.0));
    let half = g.half_angle_at(g.pitch_radius()).unwrap();
    assert!((2.0 * half * g.pitch_radius() - PI * 2.0 / 2.0).abs() < 1e-9);
    assert!((g.tooth_thickness() - PI * 2.0 / 2.0).abs() < 1e-12);
}

/// SolidCraft `backlash_thins_the_tooth_by_that_amount` (`gear_profile.rs`).
#[test]
fn backlash_thins_the_tooth_by_that_amount() {
    let g = cut(&InvoluteRack {
        thinning: 0.1,
        ..spec(2.0, 30, 20.0)
    });
    let half = g.half_angle_at(g.pitch_radius()).unwrap();
    assert!((2.0 * half * g.pitch_radius() - (PI * 2.0 / 2.0 - 0.1)).abs() < 1e-9);
}

/// SolidCraft `flank_points_lie_on_the_involute_of_the_base_circle` (`gear_profile.rs`): a
/// point at radius `R` on the upper flank lies `inv(acos(rb / R))` short of where the
/// involute leaves the base circle, the angle the tooth spans there being
/// `s / (2r) + inv a`.
#[test]
fn flank_points_lie_on_the_involute_of_the_base_circle() {
    let g = cut(&spec(2.0, 24, 20.0));
    let (r, rb, a) = (g.pitch_radius(), g.base_radius(), g.pressure_angle());
    let at_base = g.tooth_thickness() / (2.0 * r) + involute(a);
    let flank = g.flank();
    let d = flank.domain();
    for i in 0..=16 {
        let v = d.min() + (d.max() - d.min()) * f64::from(i) / 16.0;
        let p = flank.point(v);
        let big_r = radius(&p);
        let want = at_base - involute(fmath::acos(rb / big_r));
        assert!(
            (fmath::atan2(p[1], p[0]) - want).abs() < 1e-9,
            "{i}: at radius {big_r}"
        );
    }
}

/// SolidCraft `an_internal_gear_has_its_teeth_pointing_inward` (`gear_profile.rs`): the tips an
/// addendum inside the pitch circle, the roots `1.25 m` outside, every point between.
#[test]
fn an_internal_gear_has_its_teeth_pointing_inward() {
    let g = ring(&spec(2.0, 40, 20.0));
    assert!((g.tip_radius() - 38.0).abs() < 1e-12 && (g.root_radius() - 42.5).abs() < 1e-12);
    let (pts, bound) = points(&g.outline().unwrap(), 1e-4);
    let slack = bound + 1e-12;
    let (lo, hi) = (g.tip_radius() - slack, g.root_radius() + slack);
    assert!(pts.iter().all(|p| (lo..=hi).contains(&radius(p))));
    let least = pts.iter().map(radius).fold(f64::MAX, f64::min);
    let most = pts.iter().map(radius).fold(0.0, f64::max);
    assert!((least - g.tip_radius()).abs() <= slack, "{least}");
    assert!((most - g.root_radius()).abs() <= slack, "{most}");
}

/// The width of an internal gear's space on its pitch circle, read off its flank: the involute
/// point at the pitch radius, `2 psi r`.
fn space_on_pitch(g: &InternalGear) -> f64 {
    let flank = g.form().flank();
    let (r, rb) = (g.pitch_radius(), g.base_radius());
    let unwound = f64::sqrt(r * r - rb * rb);
    let p = flank.point(unwound);
    assert!((radius(&p) - r).abs() < 1e-12);
    2.0 * fmath::atan2(p[1], p[0]) * r
}

/// SolidCraft `an_internal_gear_space_is_as_wide_as_the_external_tooth_it_meshes_with`
/// (`gear_profile.rs`): on the pitch circle the ring's space is the external tooth, `pi m / 2`,
/// plus the backlash.
#[test]
fn an_internal_gear_space_is_as_wide_as_the_external_tooth_it_meshes_with() {
    let space = |backlash: f64| {
        space_on_pitch(&ring(&InvoluteRack {
            thinning: backlash,
            ..spec(2.0, 40, 20.0)
        }))
    };
    assert!((space(0.0) - PI * 2.0 / 2.0).abs() < 1e-9, "{}", space(0.0));
    assert!((space(0.1) - (PI + 0.1)).abs() < 1e-9, "{}", space(0.1));
    // The same width the external gear of these numbers has as its tooth.
    let ext = cut(&spec(2.0, 40, 20.0));
    assert!((space(0.0) - ext.tooth_thickness()).abs() < 1e-9);
}

/// SolidCraft `clearance_moves_the_roots_and_the_thicker_direction_widens_the_teeth`
/// (`gear_profile.rs`): a clearance of 0.4 is a dedendum of 1.4 modules, for the root of an
/// external gear and of an internal one; SolidCraft's backlash made "thicker" is a negative
/// thinning. An internal gear of SolidCraft's 24 teeth has its tips (r 22) inside the base
/// circle (r 22.55), where there is no involute: refused by name here, so its root is read on
/// 40 teeth.
#[test]
fn clearance_moves_the_roots_and_the_thicker_direction_widens_the_teeth() {
    // SolidCraft draws no root rounds; the ISO round (0.38) does not fit the rack of a root
    // 1.4 modules deep with a tooth 0.2 thicker, so these teeth take 0.2.
    let g = InvoluteRack {
        dedendum: 1.4,
        tip_round: 0.2,
        ..spec(2.0, 24, 20.0)
    };
    assert!((cut(&g).root_radius() - (24.0 - 2.0 * 1.4)).abs() < 1e-12);
    assert_eq!(refusal(&g.internal()), Some(TeethRefusal::TipsBelowBase));
    let ring40 = InvoluteRack {
        teeth: 40,
        tip_round: 0.2,
        ..g
    };
    assert!((ring(&ring40).root_radius() - (40.0 + 2.0 * 1.4)).abs() < 1e-12);
    let thickness = |thinning: f64| {
        let c = cut(&InvoluteRack { thinning, ..g });
        2.0 * c.half_angle_at(c.pitch_radius()).unwrap() * c.pitch_radius()
    };
    assert!((thickness(0.2) - (PI - 0.2)).abs() < 1e-9);
    assert!((thickness(-0.2) - (PI + 0.2)).abs() < 1e-9);
}

/// SolidCraft `hostile_parameters_are_refused_not_panics` (`gear_profile.rs`): numbers that make
/// no gear are refused by name. SolidCraft's dialog caps (5 and 5000 teeth, a 50 module shift,
/// a negative backlash, a shifted internal gear) are not geometry: here they build sound
/// outlines or are refused by a geometric cause, never a panic.
#[test]
fn hostile_parameters_are_refused_not_panics() {
    let refused = |m: f64, z: u32, a: f64| {
        refusal(&spec(m, z, a).cut(&mut Budget::unlimited(), &Stop::new()))
    };
    for m in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            out_of_range(refused(m, 20, 20.0)),
            Some(Quantity::Module),
            "{m}"
        );
    }
    assert_eq!(out_of_range(refused(2.0, 0, 20.0)), Some(Quantity::Teeth));
    for a in [0.0, f64::NAN] {
        assert_eq!(
            out_of_range(refused(2.0, 20, a)),
            Some(Quantity::PressureAngle),
            "{a}"
        );
    }
    // Steep flanks: the rack's tip rounds overlap (SolidCraft capped at 35 degrees).
    assert_eq!(refused(2.0, 20, 89.0), Some(TeethRefusal::TipRoundsOverlap));
    assert_eq!(
        out_of_range(refusal(
            &InvoluteRack {
                pressure_angle: FRAC_PI_2 + 1e-9,
                ..spec(2.0, 20, 20.0)
            }
            .cut(&mut Budget::unlimited(), &Stop::new())
        )),
        Some(Quantity::PressureAngle)
    );
    let base = spec(2.0, 20, 20.0);
    let why = |e: InvoluteRack| refusal(&e.cut(&mut Budget::unlimited(), &Stop::new()));
    // A shift of 50 modules makes the tooth thicker than the pitch: m (pi/2 + 2 x 50 tan a).
    assert_eq!(
        why(InvoluteRack {
            shift: 50.0,
            ..base
        }),
        Some(TeethRefusal::ToothThickness)
    );
    assert_eq!(
        out_of_range(why(InvoluteRack {
            shift: f64::NAN,
            ..base
        })),
        Some(Quantity::Shift)
    );
    assert_eq!(
        why(InvoluteRack {
            thinning: 1e9,
            ..base
        }),
        Some(TeethRefusal::ToothThickness)
    );
    // SolidCraft's caps: 5 and 5000 teeth, a thicker tooth, a shifted internal gear.
    for e in [
        spec(2.0, 5, 20.0),
        spec(2.0, 5000, 20.0),
        InvoluteRack {
            thinning: -0.1,
            ..base
        },
    ] {
        match e.cut(&mut Budget::unlimited(), &Stop::new()) {
            Ok(c) => {
                let o = c.outline().unwrap();
                assert!(o.gap().is_finite() && o.teeth() == e.teeth, "{e:?}");
            }
            Err(err) => assert!(err.refusal().is_some(), "{e:?}: {err}"),
        }
    }
    let shifted_ring = InvoluteRack { shift: 0.5, ..base }.internal();
    match shifted_ring {
        Ok(g) => assert!(g.outline().is_ok()),
        Err(err) => assert!(err.refusal().is_some(), "{err}"),
    }
}

/// SolidCraft `a_gear_too_small_for_its_pressure_angle_still_gives_a_clean_outline`
/// (`gear_profile.rs`): eight teeth of module 1 at 25 degrees, fewer than the `2 / sin^2 a`
/// (11.2) that cut clear, so undercut. The ISO 20 degree rack's tip round (0.38) does not fit
/// a 25 degree rack's tip (its rounds overlap, refused by name); SolidCraft drew no round, so
/// the outline is cut with a round of 0.25.
#[test]
fn a_gear_too_small_for_its_pressure_angle_still_gives_a_clean_outline() {
    assert_eq!(
        refusal(&spec(1.0, 8, 25.0).cut(&mut Budget::unlimited(), &Stop::new())),
        Some(TeethRefusal::TipRoundsOverlap)
    );
    let g = cut(&InvoluteRack {
        tip_round: 0.25,
        ..spec(1.0, 8, 25.0)
    });
    assert!(g.is_undercut());
    let (pts, bound) = points(&g.outline().unwrap(), 1e-4);
    assert!(pts.iter().all(|p| p[0].is_finite() && p[1].is_finite()));
    assert!(bound.is_finite() && bound <= 1e-4);
}

/// SolidCraft `an_undercut_tooth_cut_through_at_its_root_is_refused_and_no_accepted_outline_crosses_itself`
/// (`feature-shaft-spline/src/tests/involute.rs`), the part scx's
/// `involute_outlines_are_accepted_only_when_they_do_not_cross_themselves` (`tests/outline.rs`)
/// does not hold: the grid of few, drawn-back teeth is mostly made (more than 150 of its 192;
/// that test asks only for one). Its twelve-crossing shaft is scx's
/// `a_deeply_undercut_tooth_is_refused_as_cut_through` (`tests/involute.rs`).
#[test]
fn the_grid_of_few_drawn_back_teeth_is_mostly_made() {
    let base = InvoluteRack {
        module: 2.0,
        teeth: 6,
        pressure_angle: deg(14.5),
        addendum: 1.0,
        dedendum: 1.25,
        shift: -0.6,
        tip_round: 0.0,
        thinning: 0.0,
    };
    let mut accepted = 0;
    for pressure_angle in [14.5, 17.5, 20.0] {
        for teeth in [6, 8, 10, 12] {
            for shift in [-0.6, -0.4, -0.2, 0.0] {
                for tip_round in [0.0, 0.3] {
                    for thinning in [0.0, 0.1] {
                        let e = InvoluteRack {
                            teeth,
                            pressure_angle: deg(pressure_angle),
                            shift,
                            tip_round,
                            thinning,
                            ..base
                        };
                        if e.cut(&mut Budget::unlimited(), &Stop::new()).is_ok() {
                            accepted += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(accepted > 150, "{accepted}");
}

/// SolidCraft `the_fillet_proof_decides_as_the_old_sampling_did` (`feature-shaft-spline/src/tests/involute.rs`),
/// for the teeth the proof keeps: over SolidCraft's corpus of 880 teeth (module 1, addendum 1,
/// dedendum 1.25), every root fillet of a tooth that is cut lies, at 256 points along it,
/// strictly between the middle of its tooth (angle 0) and the middle of the space (`pi / z`),
/// as the old sampling decided. A tooth the proof refuses is refused as cut through or as
/// fillets that cross (or another named cause), never left unproved.
#[test]
fn the_fillets_the_proof_keeps_lie_between_the_middles_of_tooth_and_space() {
    let (mut kept, mut refused) = (0, 0);
    for teeth in [6, 7, 8, 9, 10, 12, 15, 20, 30, 50, 80] {
        for pressure_angle in [14.5, 20.0, 25.0, 30.0] {
            for shift in [-0.8, -0.4, 0.0, 0.4, 0.8] {
                for tip_round in [0.0, 0.1, 0.25, 0.4] {
                    let e = InvoluteRack {
                        module: 1.0,
                        teeth,
                        pressure_angle: deg(pressure_angle),
                        addendum: 1.0,
                        dedendum: 1.25,
                        shift,
                        tip_round,
                        thinning: 0.0,
                    };
                    let c = match e.cut(&mut Budget::unlimited(), &Stop::new()) {
                        Ok(c) => c,
                        Err(err) => {
                            assert!(err.refusal().is_some(), "{e:?}: {err}");
                            refused += 1;
                            continue;
                        }
                    };
                    kept += 1;
                    let fillet = c.fillet();
                    let d = fillet.domain();
                    let beta = PI / f64::from(teeth);
                    for i in 0..=256 {
                        let phi = d.min() + (d.max() - d.min()) * f64::from(i) / 256.0;
                        let [x, y] = fillet.point(phi);
                        let angle = fmath::atan2(y, x);
                        assert!(angle > 0.0 && angle < beta, "{e:?}: {angle} at {phi}");
                    }
                }
            }
        }
    }
    assert_eq!(kept + refused, 880);
    assert!(kept > 0 && refused > 0, "kept {kept}, refused {refused}");
}
