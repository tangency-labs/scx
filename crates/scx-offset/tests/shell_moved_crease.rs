// Written for solidcorex. Apache-2.0.
//! The pcurve of a crease met at stations in SolidCraft's shell of its moved form (row PF3140;
//! SolidCraft's `forms_prototype` shell of the moved form, -0.8 mm, Fast). The shell of the
//! 18-face form built 36 faces whose 16 creases between offset faces failed the Full check
//! (`PcurveOffEdge`): each crease's curve, met at stations (`Owed::CreaseStations`, recorded
//! 7.65e-4), runs 26 knot spans in its first eighth, and its pcurve was fitted under
//! `Proofs::Defer` as one cubic span whose 16 even samples saw `1.0e-4`, so it stated `2.0e-4`
//! (the pin's `sampled_trim_raise_distance`), but stood `7.5e-4` off its curve at the same
//! parameter between the samples. A span about to be deferred is now also sampled inside each
//! knot span of its edge curve, as the pin's `sampled_trim_gap` samples a trim.
//!
//! Data: crease 73's curve and its offset face 18's surface, cut to the pcurve's uv box padded
//! (`NurbsSurface::restrict`, the same parameters), from the shell's body (26 KB of the 259 KB
//! record). The shell itself is checked by hand (the record is kept outside the suite): Full
//! finds nothing, with the 16 face pairs across the creases undecided (`SsiRefused`, the
//! offsets meet at a vanishing angle towards the creases' tangent ends).
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_record::{Record, Source, TextReader};
use scx_surface::{PcurveAim, Surface, spline_pcurve};

/// The crease's record: its curve's recorded accuracy (`Owed::CreaseStations`).
const CREASE_RECORD: f64 = 7.649_632_252_265_762e-4;

fn crease() -> (Curve, Surface) {
    let mut r = TextReader::new(include_str!("data/shell_moved_crease.scx.txt"));
    let curve = Curve::take(&mut r).unwrap();
    let surface = Surface::take(&mut r).unwrap();
    r.finish().unwrap();
    (curve, surface)
}

/// The largest same-parameter distance `|S(p(t)) - C(t)|` at `n + 1` even points of `over`.
fn reached(
    surface: &Surface,
    pc: &scx_curve::Curve2,
    curve: &Curve,
    over: Extent1d,
    n: u32,
) -> f64 {
    (0..=n)
        .map(|i| over.min() + (over.max() - over.min()) * f64::from(i) / f64::from(n))
        .map(|t| (surface.point(pc.point(t)) - curve.point(t)).length())
        .fold(0.0, f64::max)
}

/// Under `Proofs::Defer` the crease's pcurve states at least what it reaches: each span's
/// bound covers its same-parameter gap at 2000 points, and the whole fit's bound covers the
/// gap at 20000 points (on main: bound `2.04e-4`, reached `7.5e-4`), within the fit's aim
/// (half the zone plus the crease's record, as the fitting writer asks).
#[test]
fn a_crease_met_at_stations_gets_a_pcurve_that_states_what_it_reaches() {
    let (curve, surface) = crease();
    let over = Extent1d::new(5.541_811_752_767_708e-14, 1.0).unwrap();
    let res = Resolution::default();
    let within = res.zone().mm() / 2.0 + CREASE_RECORD;
    let aim = PcurveAim::within(within).with_proofs(Proofs::Defer);
    let fit = spline_pcurve(
        &curve,
        &surface,
        over,
        aim,
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    for s in &fit.spans {
        let seen = reached(&surface, &pc, &curve, s.span, 2000);
        assert!(seen <= s.bound, "{:?} {seen} {}", s.span, s.bound);
    }
    let seen = reached(&surface, &pc, &curve, over, 20000);
    assert!(
        seen <= fit.bound && fit.bound <= within,
        "{seen} {}",
        fit.bound
    );
}
