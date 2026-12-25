// Written for solidcorex. Apache-2.0.
//! A curve in space cut where test 14 of the curve check ([`ShapeTest::Radius`]) finds its
//! radius of curvature too small at an end, so that every piece passes that test with the
//! curve's own geometry (the pin's `BSplineCurve::split_sharp_ends`, #22184, with
//! `small_radius` and `cut_sharp_end`; research 81 §52's Open, closed here).
//!
//! The splitter reads test 14 against a ten-thousandth of the curve's control box over its
//! parameter length (the pin's `bounded_scale`, [`RadiusRule::Splitter`], row PF4556), not
//! against the check's own tolerance (`bounded_radius_tol`, row PF4510), as the pin's
//! `small_radius` does. A piece cut off at an end keeps the radius
//! there while its tolerance tends to a ten-thousandth of the speed at that end as the piece
//! shrinks, so a turn sharp only against the whole curve's speed passes once cut off. The
//! longest such piece found by halving (from half the curve towards the end) is cut off, and
//! the rest read again, at most [`SHARP_END_CUTS`] times.
//!
//! **Against the pin.** The pin reads the first solution of its sampled radius search; here
//! the certified check ([`ShapeCheck`]) decides whether test 14 fails at all (its failures
//! listed, [`ShapeCheck::failures`]), and a check that leaves a test undecided answers
//! `None` (the pin's analysis failing). The check reports where a failing stretch starts,
//! not where the radius is least, so the end to cut is the one whose own radius is below the
//! test's tolerance, the smaller first where both are (the pin's least solution); where
//! neither is, or where a reading inside is smaller than the end's (row PF4556), the least
//! radius is inside and the answer is `None`, as the pin's. That reading is in floating point, a choice of where to cut, not a certificate: every piece kept is
//! certified by the check. The cuts are exact ([`NurbsCurve::trimmed`]): no snap to a knot, no short span
//! dropped, so the pieces always meet at one parameter.

use std::sync::Arc;

use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use crate::cubic::polygon_box;
use crate::edit::{ParamShift, length_shift, shifted_nurbs};
use crate::shape_check::{RadiusRule, box_diagonal};
use crate::{PropertyError, ShapeCheck, ShapeTest, ShapeVerdict};

/// The most ends cut off one curve (the pin's `SHARP_END_CUTS`).
pub const SHARP_END_CUTS: usize = 53;

/// How test 14 reads a curve's radius (the pin's `SmallRadius`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SmallRadius {
    /// Every test passes, or fails elsewhere than test 14.
    Nowhere,
    /// Test 14 fails at this end only (0: the start, 1: the end).
    End(usize),
    /// Test 14 fails inside the curve, or a test is undecided.
    Elsewhere,
}

/// `curve` cut where test 14 fails at an end, so that every piece passes it (module docs):
/// the pieces in order, each the curve over consecutive parts of its domain; `None` (the curve
/// is used as it is) when the test passes, when it fails inside the curve, or when no cuts make
/// every piece pass. The check is read as on a curve on no edge (no tangent ends), at `res`.
///
/// # Errors
///
/// The check's ([`ShapeCheck::run`]): the budget and the stop.
pub fn split_sharp_ends(
    curve: &NurbsCurve<3>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<NurbsCurve<3>>>, PropertyError> {
    let mut rest = curve.clone();
    // the pieces cut off the start, and off the end (the last cut the innermost)
    let (mut head, mut tail): (Vec<NurbsCurve<3>>, Vec<NurbsCurve<3>>) = (Vec::new(), Vec::new());
    for _ in 0..=SHARP_END_CUTS {
        match small_radius(&rest, res, budget, stop)? {
            SmallRadius::Nowhere if head.is_empty() && tail.is_empty() => return Ok(None),
            SmallRadius::Nowhere => {
                tail.reverse();
                return Ok(Some(head.into_iter().chain([rest]).chain(tail).collect()));
            }
            SmallRadius::End(end) => {
                let Some((piece, left)) = cut_sharp_end(&rest, end, res, budget, stop)? else {
                    return Ok(None);
                };
                if end == 0 {
                    head.push(piece);
                } else {
                    tail.push(piece);
                }
                rest = left;
            }
            SmallRadius::Elsewhere => return Ok(None),
        }
    }
    Ok(None)
}

/// How test 14 reads `c` against the splitter's threshold, the speed's tolerance
/// ([`RadiusRule::Splitter`]; the pin's `small_radius`, row PF4556).
fn small_radius(
    c: &NurbsCurve<3>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SmallRadius, PropertyError> {
    let check = ShapeCheck {
        curve: Arc::new(c.clone()),
        ends: [crate::EndSupport::Free; 2],
        res,
    };
    match check.run_rule(RadiusRule::Splitter, budget, stop)? {
        ShapeVerdict::Passes => return Ok(SmallRadius::Nowhere),
        ShapeVerdict::Undecided { .. } => return Ok(SmallRadius::Elsewhere),
        ShapeVerdict::Fails { .. } => {}
    }
    if !check
        .failures_rule(RadiusRule::Splitter, budget, stop)?
        .iter()
        .any(|&(t, _)| t == ShapeTest::Radius)
    {
        return Ok(SmallRadius::Nowhere);
    }
    // the check reports where a failing stretch starts, not its least radius: an end fails
    // where its own radius is below the test's tolerance (read in floating point, a choice of
    // where to cut, which the pieces' own check then certifies)
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let tol = radius_tol(c);
    let r = [
        radius_at(c, lo, Approach::Above).unwrap_or(f64::INFINITY),
        radius_at(c, hi, Approach::Below).unwrap_or(f64::INFINITY),
    ];
    // the pin's least solution is inside where a reading inside is smaller than both ends'
    // (row PF4556: an end below the tolerance beside a sharper turn inside is not cut)
    let inside = least_inside(c);
    let fails = [r[0] < tol && r[0] <= inside, r[1] < tol && r[1] <= inside];
    Ok(match fails {
        [false, false] => SmallRadius::Elsewhere,
        // the end with the smaller radius first where both fail (the pin's least solution)
        [true, true] if r[1] < r[0] => SmallRadius::End(1),
        [false, true] => SmallRadius::End(1),
        _ => SmallRadius::End(0),
    })
}

/// The least radius of curvature of `c` read inside its domain, [`SCAN_PER_SPAN`] readings per
/// knot span less the curve's ends (in floating point: where the pin's least solution lies,
/// a choice that the pieces' own check then certifies); infinite where none is read.
fn least_inside(c: &NurbsCurve<3>) -> f64 {
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let mut breaks: Vec<f64> = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .chain([lo, hi])
        .collect();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut least = f64::INFINITY;
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        for i in 1..=SCAN_PER_SPAN {
            let u = a + (b - a) * f64::from(i) / f64::from(SCAN_PER_SPAN);
            if u >= hi {
                continue;
            }
            if let Some(r) = radius_at(c, u, Approach::Above) {
                least = least.min(r);
            }
        }
    }
    least
}

/// Whether `c` reads, somewhere over `within`, a radius of curvature below the sharp-end
/// threshold ([`split_sharp_ends`]'s): [`SCAN_PER_SPAN`] readings per knot span there and one
/// at its end, in floating point. A screen for a caller choosing what curve to build, not a
/// certificate.
#[must_use]
pub fn turns_sharp(c: &NurbsCurve<3>, within: &Extent1d) -> bool {
    let tol = radius_tol(c);
    let (lo, hi) = (within.min(), within.max());
    let mut breaks: Vec<f64> = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .chain([lo, hi])
        .collect();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let sharp = |u: f64, side| radius_at(c, u, side).is_some_and(|r| r < tol);
    tol.is_finite()
        && (sharp(hi, Approach::Below)
            || breaks.array_windows().any(|&[a, b]| {
                (0..SCAN_PER_SPAN).any(|i| {
                    let u = a + (b - a) * f64::from(i) / f64::from(SCAN_PER_SPAN);
                    sharp(u, Approach::Above)
                })
            }))
}

/// The sharp-end threshold for `c`: a ten-thousandth of its control box over its parameter
/// length (the pin's `split_sharp_ends` reads `bounded_scale`, not test 14's
/// `bounded_radius_tol`, row PF4510).
fn radius_tol(c: &NurbsCurve<3>) -> f64 {
    let points: Vec<Point3> = c
        .points()
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let (blo, bhi) = polygon_box(&points);
    box_diagonal(c, blo, bhi) / c.domain().length() / 10_000.0
}

/// Readings per knot span in [`sharp_end_cut`]'s scan.
const SCAN_PER_SPAN: u32 = 16;

/// Where to end `c` short of its end `end` (0: the start, 1: the end) so that the rest passes
/// test 14 ([`ShapeTest::Radius`]) with the curve's own geometry, the tail beyond being a turn
/// sharper than the test's tolerance (PF2422: a section's hyperbola tip beside a tangent
/// vertex). The parameter of the cut, or `None` where the end's own radius is not below the
/// tolerance, where the turn reaches past the curve's middle, or where the rest is not
/// certified to pass.
///
/// The cut is chosen in floating point (each span read at [`SCAN_PER_SPAN`] places, against
/// the whole curve's tolerance): one place past the last reading under the tolerance from
/// `end`'s side, within the half of the curve at `end`. That is a choice of where to cut, not
/// a certificate: the rest is then certified by the check ([`ShapeCheck`]), with its own
/// tolerance; a rest that fails is `None`, never cut again.
///
/// # Errors
///
/// The check's ([`ShapeCheck::run`]): the budget and the stop.
pub fn sharp_end_cut(
    c: &NurbsCurve<3>,
    end: usize,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, PropertyError> {
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let tol = radius_tol(c);
    let (at, side) = if end == 0 {
        (lo, Approach::Above)
    } else {
        (hi, Approach::Below)
    };
    if !(tol.is_finite() && radius_at(c, at, side).is_some_and(|r| r < tol)) {
        return Ok(None);
    }
    let Some(cut) = past_turn(c, end, tol, true, |_| true) else {
        return Ok(None);
    };
    let rest = if end == 0 {
        Extent1d::new(cut, hi)
    } else {
        Extent1d::new(lo, cut)
    };
    let Some(Ok(rest)) = rest.map(|r| c.trimmed(r)) else {
        return Ok(None);
    };
    Ok(passes_radius(&rest, RadiusRule::Check, res, budget, stop)?.then_some(cut))
}

/// A piece of a curve cut where it bends tightly at an end ([`bend_pieces`]): the part of the
/// curve's domain it covers, and the change of parameter it is written on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BendPiece {
    /// The part of the curve's domain the piece covers.
    pub over: Extent1d,
    /// Its change of parameter: [`ParamShift::NONE`] for the rest of the curve, which keeps
    /// the curve's own; the pin's heal parametrisation ([`length_shift`]) for a piece cut off
    /// at a bend.
    pub shift: ParamShift,
}

/// `c` cut short of each end at which it bends tighter than test 14 of the curve check
/// ([`ShapeTest::Radius`]) allows, the turn kept as a piece of its own (row PF4052, ruled
/// 12-14): the pieces in order over `c`'s domain, or none where no end is that tight or the
/// cuts do not make every piece pass.
///
/// A faithful curve can turn that tightly: two surfaces crossing nearly tangent beside a
/// vertex meet in a curve whose radius there is the surfaces' own (a round run on past a wall
/// kinked by `eps` meets it in a parabola of radius `r |eps|`), and the test reads it against
/// a ten-thousandth of the whole curve's control box (the pin's `bounded_scale`). Cut off,
/// the turn is a piece whose tolerance scales with its own box: the end's piece is written on
/// the pin's heal parametrisation ([`length_shift`], `[0, max(length, 1)]`), so its tolerance
/// is a ten-thousandth of its own box, far below a radius the size of the turn. The rest keeps
/// the curve's parameter.
///
/// Each cut is [`sharp_end_cut`]'s (the rest certified to pass test 14 by the check), the end
/// read sharp where its own radius is below the tolerance, or [`turn_near_end_cut`]'s where the
/// curve fails test 14 by a turn beside that end; each end piece, on its parameter, must pass
/// every test of the check, and the rest test 14 ([`ShapeCheck`]): a choice of where to cut in
/// floating point, every piece certified.
///
/// # Errors
///
/// The check's ([`ShapeCheck::run`]): the budget and the stop.
pub fn bend_pieces(
    c: &NurbsCurve<3>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<BendPiece>, PropertyError> {
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let tol = radius_tol(c);
    let sharp = [(lo, Approach::Above), (hi, Approach::Below)]
        .map(|(at, side)| tol.is_finite() && radius_at(c, at, side).is_some_and(|r| r < tol));
    // a turn just inside an end that is not sharp itself (row PF7001: a rib whose first
    // stations stand off its knee by the rounding of a body at x = 2000)
    // perf: a scan of the curve's radius, and the check only where that reads one too small
    let mut inside = [false, false];
    if tol.is_finite()
        && sharp != [true, true]
        && least_inside(c) < tol
        && !passes_radius(c, RadiusRule::Check, res, budget, stop)?
    {
        for (end, (slot, at)) in inside.iter_mut().zip(sharp).enumerate() {
            *slot = !at && past_turn(c, end, tol, false, |_| true).is_some();
        }
    }
    if sharp == [false, false] && inside == [false, false] {
        return Ok(Vec::new());
    }
    // the rest, cut from each sharp end in turn, each cut read on what is left
    let mut rest = c.clone();
    let mut cuts = [None; 2];
    for (end, (at, near)) in sharp.into_iter().zip(inside).enumerate() {
        let cut = if at {
            sharp_end_cut(&rest, end, res, budget, stop)?
        } else if near {
            turn_near_end_cut(&rest, end, |_| true, res, budget, stop)?
        } else {
            continue;
        };
        let Some(s) = cut else {
            return Ok(Vec::new());
        };
        let d = rest.domain();
        let left = if end == 0 {
            Extent1d::new(s, d.max())
        } else {
            Extent1d::new(d.min(), s)
        };
        let Some(Ok(left)) = left.map(|l| rest.trimmed(l)) else {
            return Ok(Vec::new());
        };
        rest = left;
        if let Some(slot) = cuts.get_mut(end) {
            *slot = Some(s);
        }
    }
    let mid = rest.domain();
    let mut pieces = Vec::with_capacity(3);
    for (end, cut) in cuts.into_iter().enumerate() {
        let Some(s) = cut else { continue };
        let over = if end == 0 {
            Extent1d::new(lo, s)
        } else {
            Extent1d::new(s, hi)
        };
        let Some(over) = over else {
            return Ok(Vec::new());
        };
        let Ok(piece) = c.trimmed(over) else {
            return Ok(Vec::new());
        };
        let shift = length_shift(&piece, over).unwrap_or(ParamShift::NONE);
        let Some(moved) = shifted_nurbs(&piece, shift) else {
            return Ok(Vec::new());
        };
        let check = ShapeCheck {
            curve: Arc::new(moved),
            ends: [crate::EndSupport::Free; 2],
            res,
        };
        if check.run(budget, stop)? != ShapeVerdict::Passes {
            return Ok(Vec::new());
        }
        pieces.push((end, BendPiece { over, shift }));
    }
    let rest = BendPiece {
        over: mid,
        shift: ParamShift::NONE,
    };
    let mut out: Vec<BendPiece> = pieces
        .iter()
        .filter(|(end, _)| *end == 0)
        .map(|x| x.1)
        .collect();
    out.push(rest);
    out.extend(pieces.iter().filter(|(end, _)| *end == 1).map(|x| x.1));
    Ok(out)
}

/// The reading just past the last turn sharper than `tol` that [`sharp_end_cut`]'s scan meets
/// from `end` towards the middle, the scan read only while `within` holds of its places (in
/// order from `end`); `sharp` says whether the end itself is read sharp. `None` where no turn
/// is met, or the scan ends inside one.
fn past_turn(
    c: &NurbsCurve<3>,
    end: usize,
    tol: f64,
    mut sharp: bool,
    mut within: impl FnMut(f64) -> bool,
) -> Option<f64> {
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let side = if end == 0 {
        Approach::Above
    } else {
        Approach::Below
    };
    let mid = 0.5 * (lo + hi);
    // The readings from `end` to the middle, in that order.
    let mut breaks: Vec<f64> = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > lo && k < hi)
        .chain([lo, mid, hi])
        .filter(|&k| if end == 0 { k <= mid } else { k >= mid })
        .collect();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    if end == 1 {
        breaks.reverse();
    }
    let mut cut = None;
    'scan: for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        for i in 1..=SCAN_PER_SPAN {
            let u = a + (b - a) * f64::from(i) / f64::from(SCAN_PER_SPAN);
            if !within(u) {
                break 'scan;
            }
            let r = radius_at(c, u, side).unwrap_or(f64::INFINITY);
            if r < tol {
                sharp = true;
            } else if sharp {
                sharp = false;
                cut = Some(u);
            }
        }
    }
    cut.filter(|_| !sharp)
}

/// Where to end `c` short of its end `end` (0: the start, 1: the end) so that the rest passes
/// test 14 ([`ShapeTest::Radius`]) with the curve's own geometry, past a turn sharper than the
/// test's tolerance that lies near the end without reaching it (PF3545: a traced section that
/// runs along a rim into a node where the rim and the section cross, and leaves it along the
/// section, turning between the two within the node's reach). As [`sharp_end_cut`], but the
/// end's own radius need not be below the tolerance, and the scan reads only the places where
/// `within` holds, from the end inwards (the caller's region about the end's point). `None`
/// where no such turn lies there, or the rest is not certified to pass.
///
/// # Errors
///
/// The check's ([`ShapeCheck::run`]): the budget and the stop.
pub fn turn_near_end_cut(
    c: &NurbsCurve<3>,
    end: usize,
    within: impl FnMut(f64) -> bool,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, PropertyError> {
    let (lo, hi) = (c.domain().min(), c.domain().max());
    let tol = radius_tol(c);
    if !tol.is_finite() {
        return Ok(None);
    }
    let Some(cut) = past_turn(c, end, tol, false, within) else {
        return Ok(None);
    };
    let rest = if end == 0 {
        Extent1d::new(cut, hi)
    } else {
        Extent1d::new(lo, cut)
    };
    let Some(Ok(rest)) = rest.map(|r| c.trimmed(r)) else {
        return Ok(None);
    };
    Ok(passes_radius(&rest, RadiusRule::Check, res, budget, stop)?.then_some(cut))
}

/// The radius of curvature `|C'|^3 / |C' x C''|` at `u`, in floating point.
fn radius_at(c: &NurbsCurve<3>, u: f64, side: Approach) -> Option<f64> {
    let [_, d1, d2] = c.derivs::<3>(u, side).ok()?;
    let (a, b) = (
        Vec3::new(d1[0], d1[1], d1[2]),
        Vec3::new(d2[0], d2[1], d2[2]),
    );
    let s = a.length();
    let r = s * s * s / a.cross(b).length();
    (!r.is_nan()).then_some(r)
}

/// Whether test 14, read against `rule`, reads no radius of `c` below its tolerance and no
/// test is undecided (under [`RadiusRule::Splitter`], [`small_radius`] is
/// [`SmallRadius::Nowhere`]): the check's first answer alone where it settles that (it passes, is undecided, or fails test 14 first), its failures listed only
/// where another test fails first.
fn passes_radius(
    c: &NurbsCurve<3>,
    rule: RadiusRule,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PropertyError> {
    let check = ShapeCheck {
        curve: Arc::new(c.clone()),
        ends: [crate::EndSupport::Free; 2],
        res,
    };
    Ok(match check.run_rule(rule, budget, stop)? {
        ShapeVerdict::Passes => true,
        ShapeVerdict::Undecided { .. }
        | ShapeVerdict::Fails {
            test: ShapeTest::Radius,
            ..
        } => false,
        ShapeVerdict::Fails { .. } => !check
            .failures_rule(rule, budget, stop)?
            .iter()
            .any(|&(t, _)| t == ShapeTest::Radius),
    })
}

/// `c` cut in two where the longest piece at end `end` (0: the start, 1: the end) that
/// passes test 14 ends: the cut moved towards `end` by halving that piece's interval, from
/// half the curve, until the piece passes; `(piece, rest)`, or `None` once the piece's control
/// box is smaller than the zone (an edge that short is degenerate) or the interval halves no
/// more (the pin's `cut_sharp_end`).
fn cut_sharp_end(
    c: &NurbsCurve<3>,
    end: usize,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, NurbsCurve<3>)>, PropertyError> {
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let zone = res.zone().mm();
    let mut len = domain.length();
    loop {
        len *= 0.5;
        let s = if end == 0 { lo + len } else { hi - len };
        if !(s > lo && s < hi) {
            return Ok(None);
        }
        let (Some(a), Some(b)) = (Extent1d::new(lo, s), Extent1d::new(s, hi)) else {
            return Ok(None);
        };
        let (cut, rest) = if end == 0 { (a, b) } else { (b, a) };
        let Ok(piece) = c.trimmed(cut) else {
            return Ok(None);
        };
        let points: Vec<Point3> = piece
            .points()
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        let (blo, bhi) = polygon_box(&points);
        let size = (bhi - blo).length();
        if size.is_nan() || size < zone {
            return Ok(None);
        }
        if !passes_radius(&piece, RadiusRule::Splitter, res, budget, stop)? {
            continue;
        }
        let Ok(rest) = c.trimmed(rest) else {
            return Ok(None);
        };
        return Ok(Some((piece, rest)));
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_nurbs::KnotVector;

    fn bezier(points: [[f64; 3]; 4]) -> NurbsCurve<3> {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        NurbsCurve::new(knots, points.to_vec(), None).unwrap()
    }

    fn passes(c: &NurbsCurve<3>) -> bool {
        let check = ShapeCheck {
            curve: Arc::new(c.clone()),
            ends: [crate::EndSupport::Free; 2],
            res: Resolution::DEFAULT,
        };
        check.run(&mut Budget::unlimited(), &Stop::new()).unwrap() == ShapeVerdict::Passes
    }

    fn split(c: &NurbsCurve<3>) -> Option<Vec<NurbsCurve<3>>> {
        split_sharp_ends(
            c,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// `(0,0) (5,0) (10,0) (10,0.01)` turns up over its last hundredth: its radius at the end,
    /// `|C'|^3 / |C' x C''| = 3e-5`, is below the whole curve's tolerance (about `1e-3`), and
    /// the least radius is there. An end piece is cut off; every piece passes, and they meet
    /// exactly, in order, over the curve's domain.
    #[test]
    fn a_sharp_end_is_cut_off() {
        let c = bezier([
            [0.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.01, 0.0],
        ]);
        assert!(!passes(&c));
        let pieces = split(&c).unwrap();
        assert!(pieces.len() >= 2, "{}", pieces.len());
        let mut at = 0.0;
        for p in &pieces {
            assert!(passes(p));
            assert_eq!(p.domain().min(), at);
            at = p.domain().max();
        }
        assert_eq!(at, 1.0);
    }

    /// PF4052: the cubic of [`a_sharp_end_is_cut_off`] (its radius `3e-5` at the end against
    /// the whole curve's tolerance, about `1e-3`) is cut once, short of its turn: the rest on
    /// the curve's own parameter, the turn on its own (`[0, 1]`, the pin's heal
    /// parametrisation for a piece shorter than 1), both passing every test of the check. The
    /// pieces meet exactly and cover the domain; the turn's piece is the same points.
    #[test]
    fn a_tight_end_is_its_own_piece() {
        let c = bezier([
            [0.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.01, 0.0],
        ]);
        assert!(!passes(&c));
        let pieces = bend_pieces(
            &c,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let [rest, turn] = pieces[..] else {
            panic!("{pieces:?}");
        };
        assert_eq!(rest.over.min(), 0.0);
        assert_eq!(rest.over.max(), turn.over.min());
        assert_eq!(turn.over.max(), 1.0);
        assert_eq!(rest.shift, ParamShift::NONE);
        let on = turn.shift.extent(turn.over).unwrap();
        assert!(
            on.min().abs() < 1e-15 && (on.max() - 1.0).abs() < 1e-12,
            "{on:?}"
        );
        let piece = c.trimmed(turn.over).unwrap();
        let moved = shifted_nurbs(&piece, turn.shift).unwrap();
        assert!(passes(&moved));
        assert!(passes(&c.trimmed(rest.over).unwrap()));
        for k in 0..=8 {
            let s = f64::from(k) / 8.0;
            let t = turn.shift.unapply(s);
            let (a, b) = (
                moved.point(s, Approach::Above).unwrap(),
                c.point(t, Approach::Above).unwrap(),
            );
            let d: f64 = a.iter().zip(&b).map(|(x, y)| (x - y) * (x - y)).sum();
            assert!(d.sqrt() < 1e-12, "{s}: {a:?} {b:?}");
        }
    }

    /// No end tighter than the test's tolerance, no cut: a curve that passes, and one whose
    /// least radius is inside (the hairpin of [`no_sharp_end_no_cut`]), come back as no
    /// pieces.
    #[test]
    fn no_tight_end_no_pieces() {
        let smooth = bezier([[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]]);
        let h = 2000.0;
        let hairpin = bezier([[0., 0., 0.], [0.7, h, 0.], [0.3, h, 0.], [1., 0., 0.]]);
        for c in [smooth, hairpin] {
            let pieces = bend_pieces(
                &c,
                Resolution::DEFAULT,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(pieces.is_empty(), "{pieces:?}");
        }
    }

    /// A curve that passes is left as it is, and so is one whose least radius is inside (the
    /// hairpin `(0,0) (0.7,h) (0.3,h) (1,0)` at `h = 2000`, its tip at the middle).
    #[test]
    fn no_sharp_end_no_cut() {
        let smooth = bezier([[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]]);
        assert!(passes(&smooth));
        assert!(split(&smooth).is_none());
        let h = 2000.0;
        let hairpin = bezier([[0., 0., 0.], [0.7, h, 0.], [0.3, h, 0.], [1., 0., 0.]]);
        assert!(!passes(&hairpin));
        assert!(split(&hairpin).is_none());
    }

    /// PF4556: the pin's splitter reads the speed's tolerance (`bounded_scale`), not test 14's
    /// (`bounded_radius_tol`). The hairpin of [`no_sharp_end_no_cut`] cut at its tip (`t =
    /// 1/2`) leaves a half whose least radius is at its start; the pin's `split_sharp_ends`
    /// answers `None` on it (its `small_radius` finds the tip, and no piece cut off there
    /// clears the speed's tolerance, which tends to a ten-thousandth of the tip's speed): so
    /// does this. Against the check's own tolerance a short piece round the tip would pass
    /// (its box shrinks with it, its parameter length below 1): the halving finds one, which
    /// the splitter's threshold refuses.
    #[test]
    fn a_tip_piece_is_cut_only_against_the_speed() {
        let h = 2000.0;
        let hairpin = bezier([[0., 0., 0.], [0.7, h, 0.], [0.3, h, 0.], [1., 0., 0.]]);
        let half = hairpin.trimmed(Extent1d::new(0.5, 1.0).unwrap()).unwrap();
        assert!(!passes(&half));
        assert!(split(&half).is_none());
        let (b, stop, res) = (&mut Budget::unlimited(), &Stop::new(), Resolution::DEFAULT);
        let tip = std::iter::successors(Some(0.25_f64), |w| Some(w * 0.5))
            .take(39)
            .map(|w| 0.5 + w)
            .map(|s| half.trimmed(Extent1d::new(0.5, s).unwrap()).unwrap())
            .find(|p| passes_radius(p, RadiusRule::Check, res, b, stop).unwrap())
            .unwrap();
        assert!(!passes_radius(&tip, RadiusRule::Splitter, res, b, stop).unwrap());
    }

    /// PF3545: a turn near an end that does not reach it. The cubic runs down from
    /// `(10, 2e-3)` (its radius there about twelve times the tolerance), turns at `(10, 0)`
    /// sharper than the tolerance within its first span (to `0.1`, a double knot) and runs
    /// straight on to the origin. [`sharp_end_cut`] leaves it (the end's own radius passes);
    /// [`turn_near_end_cut`] cuts past the turn where the rest passes test 14, and cuts nothing
    /// where the scan may not reach the turn, nor at the far end.
    #[test]
    fn a_turn_near_an_end_is_cut_past() {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 0.1, 0.1, 1., 1., 1., 1.]).unwrap();
        let c = NurbsCurve::new(
            knots,
            vec![
                [10.0, 2e-3, 0.0],
                [10.0, 0.0, 0.0],
                [10.0 - 5e-4, 0.0, 0.0],
                [10.0 - 2e-2, 0.0, 0.0],
                [5.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        assert!(!passes(&c));
        let (mut b, s) = (Budget::unlimited(), Stop::new());
        let res = Resolution::DEFAULT;
        assert_eq!(sharp_end_cut(&c, 0, res, &mut b, &s).unwrap(), None);
        let at = turn_near_end_cut(&c, 0, |_| true, res, &mut b, &s)
            .unwrap()
            .unwrap();
        assert!(at > 0.0 && at <= 0.1, "{at}");
        assert!(passes(&c.trimmed(Extent1d::new(at, 1.0).unwrap()).unwrap()));
        assert_eq!(
            turn_near_end_cut(&c, 0, |u| u < 1e-9, res, &mut b, &s).unwrap(),
            None
        );
        assert_eq!(
            turn_near_end_cut(&c, 1, |_| true, res, &mut b, &s).unwrap(),
            None
        );
        // the turn's piece and the rest, both passing every test (row PF7001)
        let pieces = bend_pieces(&c, res, &mut b, &s).unwrap();
        let [turn, rest] = pieces[..] else {
            panic!("{pieces:?}");
        };
        assert_eq!((turn.over.min(), turn.over.max()), (0.0, at));
        assert_eq!((rest.over.min(), rest.over.max()), (at, 1.0));
        let piece = c.trimmed(turn.over).unwrap();
        assert!(passes(&shifted_nurbs(&piece, turn.shift).unwrap()));
    }

    /// PF2422: the curve with a sharp end is ended short of it where the rest passes test 14
    /// (the end's own radius 3e-5 is under the tolerance); the start, whose radius passes, is
    /// not cut; a smooth curve and the hairpin (its least radius inside) are not cut at all.
    #[test]
    fn a_sharp_end_cut_leaves_a_rest_that_passes() {
        let cut = |c: &NurbsCurve<3>, end| {
            sharp_end_cut(
                c,
                end,
                Resolution::DEFAULT,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        let c = bezier([
            [0.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.01, 0.0],
        ]);
        let at = cut(&c, 1).unwrap();
        assert!(at > 0.5 && at < 1.0, "{at}");
        assert!(passes(&c.trimmed(Extent1d::new(0.0, at).unwrap()).unwrap()));
        assert_eq!(cut(&c, 0), None);
        let smooth = bezier([[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]]);
        assert_eq!(cut(&smooth, 0), None);
        assert_eq!(cut(&smooth, 1), None);
        let h = 2000.0;
        let hairpin = bezier([[0., 0., 0.], [0.7, h, 0.], [0.3, h, 0.], [1., 0., 0.]]);
        assert_eq!(cut(&hairpin, 1), None);
    }
}
