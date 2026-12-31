// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_sections/runs.rs` (`loft_runs`,
// `joined_pieces`, `unify_curves` and what they call); `carry_unneeded` and the unneeded breaks
// kept out of the sharing after 303f928276.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). Replaces the forced
// first-section knots of SolidCraft's `loft_section_curves` (`crates/kernel/src/smlib_sweeps.rs`)
// and the knot union of `unified` (`crates/kernel/src/loft_rails.rs`), and holds the arithmetic of
// its `joined`, a sweep profile's pieces of one curve as one B-spline ([`joined_pieces`]).
// Changes: a run is a [`NurbsCurve`], joined, halved, raised and refined by scx-nurbs, where the
// pin has its own chain of Bézier spans and its own knot insertion and elevation. A section is one
// loop: a hole's runs are a call of their own. A section whose pieces do not meet is refused (the
// pin joins them as if they did, or takes the gap for the start of a hole). Curves that are not
// clamped are clamped (the pin refuses them). Errors are typed.

//! The runs of one drawn curve in a loft's sections (task `PF123`): each joined into one curve,
//! and the runs that pair across the sections brought to one parameter.
//!
//! A loft should depend on the curves as they were drawn, not on how they are stored. The spans of
//! a fitted spline, or the quarters of an ellipse, are one curve, so they are one wall and as
//! smooth as the curve is. The caller says which neighbouring pieces come from one drawn curve
//! ([`RunSection::joins`]).
//!
//! - **Runs.** A section is cut into runs where a piece is not joined to the one before it, and in
//!   an open section where the curve turns a corner. Runs pair in order across the sections. An
//!   open section with fewer runs has its longest run cut in half until it has as many.
//! - **One curve a run.** Each piece is given the length of parameter that keeps the speed through
//!   its joint with the one before. For the spans of a fitted spline that is chord length, and for
//!   those of a drawn B-spline its own knots. A joint's knot is then removed as often as that is
//!   proved to leave the curve within roundings of its own size of what was drawn, all the
//!   removals together ([`allowance`]).
//! - **Tangent joints.** Where two runs meet without a corner in two sections or more, they are
//!   given one speed ratio there ([`tangent`](super::tangent)), so that the skin is not creased
//!   between the sections.
//! - **One knot vector a column.** The runs that pair are over `[0, 1]` with one degree and one
//!   knot vector. Where knots of different sections nearly agree they share a place: two knots a
//!   breath apart would put control points a breath apart. A knot of full multiplicity in its
//!   own curve moves (to the mean, or onto a held knot it is near), while the spans are still
//!   Bézier curves, so no curve changes. A knot its curve has at less than full multiplicity is
//!   smooth there and is held (moved by a rounding at most, to meet a held knot of a section of
//!   the same shape): moved further, it would stay at full multiplicity and crease the skin
//!   between the sections (the pin moves it). It goes to the mean as the pin's does only where
//!   the move keeps its speed ratio within [`SAME`] of 1, the kernel's rule for sections that
//!   already agree at a joint (sections alike to a millionth). A break its own curve does not
//!   need (a cut the matching made where nothing was drawn) takes no part and moves with the
//!   needed breaks round it ([`carry_unneeded`], the pin's #25995).

use scx_num::math::{EFF_ZERO_RAD, EFF_ZERO_SQRT};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};

use super::error::{End, LoftDefect, LoftError, LoftRefusal};
use super::free::GAUSS_8;
use super::rules::LoftRules;
use super::tangent::smooth_joints;
use super::two_rails::unit;

/// How far, in roundings of the curve's own size, removing its joints' knots may move it, all of
/// them together ([`allowance`]). The pin takes 128 by an estimate; here it is a proved bound,
/// whose own count of its roundings reaches 30,000 for a rational curve of degree 6.
pub(super) const REMOVAL: f64 = 131_072.0;
/// How far besides, in roundings of the curve's largest coordinate: far from the origin a point is
/// only written to such a rounding, and a knot put in and taken out again leaves a few.
const PLACE: f64 = 64.0;
/// How far two breaks on `[0, 1]` may differ by rounding alone ([`REMOVAL`] roundings of 1): the
/// breaks of two sections of one shape, placed apart, are one knot, though each is held.
const ROUNDING: f64 = REMOVAL * f64::EPSILON;
/// How far two numbers of size 1 may differ and be one: parameters, speed ratios and weights'
/// slopes (the pin's `ONE_DERIVATIVE`).
pub(super) const SAME: f64 = EFF_ZERO_SQRT;
/// The least distance (mm) of two control points a column's knots are kept apart for (the pin's).
pub(super) const MIN_CONTROL_GAP: f64 = 1e-6;
/// The most passes of a column's shared knots (the pin's).
const SHARE_PASSES: usize = 16;

/// A loft section as its pieces, end to end, and which of them come from one drawn curve.
#[derive(Debug, Clone, PartialEq)]
pub struct RunSection {
    /// The pieces in the order the loft takes them. One that is not clamped is clamped first, so two
    /// of them meet where the curves do, whatever their control points past the ends.
    pub pieces: Vec<NurbsCurve<3>>,
    /// `joins[i]`: piece `i` goes on the curve of piece `i - 1`. A missing entry is `false`, and
    /// the first is not read: every section starts with a run of its own.
    pub joins: Vec<bool>,
}

/// A run of a section as the skin takes it.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionRun {
    /// The run as one curve over `[0, 1]`. Where any run of its column was joined, halved or made
    /// tangent, every section's is on one degree and one knot vector.
    pub curve: NurbsCurve<3>,
    /// The section's pieces it covers, in order.
    pub pieces: Vec<usize>,
    /// The piece it is, clamped, and otherwise unchanged but for its parameter.
    pub given: Option<usize>,
}

/// A run as it is worked on: its curve over `[0, 1]`, with a knot of full multiplicity between
/// its spans.
#[derive(Debug, Clone)]
pub(super) struct Run {
    pub(super) curve: NurbsCurve<3>,
    pub(super) pieces: Vec<usize>,
    pub(super) given: Option<usize>,
    /// Whether its column goes onto one knot vector: it is joined from several pieces, half of a
    /// run that was, or made tangent to its neighbour.
    pub(super) joined: bool,
}

/// The runs of `sections`, all `closed` or all open, in order: every section has as many, and run
/// `k` of each bounds column `k` of the skin ([module](self)). Two curves of one section meet when
/// they are within `gap` (mm).
///
/// Closed sections are given started alike, with as many runs as each other. The result is what
/// [`loft_sheet`](super::loft_sheet) takes as its sections.
///
/// # Errors
///
/// [`LoftError::Refused`] for a section with no piece, or closed sections with different counts
/// of runs ([`LoftRefusal::Count`]), and for pieces that do not meet ([`LoftRefusal::Gap`]); a
/// [`LoftError::Defect`] for a curve too high in degree to be raised to its neighbours'.
pub fn section_runs(
    sections: &[RunSection],
    closed: bool,
    gap: f64,
) -> Result<Vec<Vec<SectionRun>>, LoftError> {
    section_runs_by(sections, closed, gap, LoftRules::as_saved())
}

/// [`section_runs`] by `rules`, whose [`LoftRules::steady_halves`] says which run of an open section
/// with fewer is cut.
///
/// # Errors
///
/// As [`section_runs`].
pub fn section_runs_by(
    sections: &[RunSection],
    closed: bool,
    gap: f64,
    rules: LoftRules,
) -> Result<Vec<Vec<SectionRun>>, LoftError> {
    rules.check()?;
    let sections = sections
        .iter()
        .map(|s| {
            Ok(RunSection {
                pieces: s
                    .pieces
                    .iter()
                    .map(NurbsCurve::clamped)
                    .collect::<Result<_, _>>()?,
                joins: s.joins.clone(),
            })
        })
        .collect::<Result<Vec<_>, LoftError>>()?;
    strip_runs(&sections, &[], closed, gap, rules)
}

/// [`section_runs`] where the open sections are held together at `strips`: for each section the
/// pieces that start a run there, in order, as many as the others have. Between two of them the
/// sections are brought to one count of runs as they are between their ends. Every piece is clamped:
/// its ends are read at its first and last control points.
pub(super) fn strip_runs(
    sections: &[RunSection],
    strips: &[Vec<usize>],
    closed: bool,
    gap: f64,
    rules: LoftRules,
) -> Result<Vec<Vec<SectionRun>>, LoftError> {
    let count = |section, count| LoftError::Refused(LoftRefusal::Count { section, count });
    let mut all = sections
        .iter()
        .enumerate()
        .map(|(k, s)| runs_of(k, s, closed, gap))
        .collect::<Result<Vec<_>, _>>()?;
    let most = all.iter().map(Vec::len).max().unwrap_or(0);
    for (section, runs) in all.iter().enumerate() {
        if runs.is_empty() || (closed && runs.len() != most) {
            return Err(count(section, runs.len()));
        }
    }
    let held = strips.iter().map(Vec::len).max().unwrap_or(0);
    let mut most = 0;
    for strip in 0..=held {
        // The runs of the strip after the `most` ones of those before it.
        let mut own = Vec::with_capacity(all.len());
        for (k, runs) in all.iter().enumerate() {
            let next = strips.get(k).and_then(|s| s.get(strip));
            let before = |r: &&Run| next.is_none_or(|n| r.pieces.first() < Some(n));
            own.push(runs.iter().skip(most).take_while(before).count());
        }
        let want = own.iter().copied().max().unwrap_or(0);
        for (runs, own) in all.iter_mut().zip(own) {
            if own < want {
                let after = runs.split_off(most + own);
                let mut strip = runs.split_off(most);
                while strip.len() < want {
                    halve_longest(&mut strip, rules)?;
                }
                runs.extend(strip);
                runs.extend(after);
            }
        }
        most += want;
    }
    smooth_joints(&mut all, closed)?;
    let mut out: Vec<Vec<SectionRun>> = all.iter().map(|_| Vec::with_capacity(most)).collect();
    for k in 0..most {
        let column: Vec<&Run> = all.iter().filter_map(|s| s.get(k)).collect();
        let shared = column.iter().any(|r| r.joined);
        let curves: Vec<NurbsCurve<3>> = if shared {
            unify(column.iter().map(|r| r.curve.clone()).collect())?.curves
        } else {
            column
                .iter()
                .zip(sections)
                .map(|(r, s)| match r.given.and_then(|i| s.pieces.get(i)) {
                    Some(piece) => unit(piece),
                    None => Ok(simplified(&r.curve)?.0),
                })
                .collect::<Result<_, _>>()?
        };
        for ((runs, r), curve) in out.iter_mut().zip(&column).zip(curves) {
            runs.push(SectionRun {
                curve,
                pieces: r.pieces.clone(),
                given: r.given.filter(|_| !shared),
            });
        }
    }
    Ok(out)
}

/// The pieces of one drawn curve as that curve: the first over a length 1 of parameter, each next
/// one over the length that keeps the speed through their joint. Pieces meet when they are within
/// `gap` (mm).
///
/// A piece's control points stay as given. A rational piece's weights are scaled to meet those of
/// the one before it, and after a joint with no speed on a side (a cusp) a piece's first span is
/// as long as the last one before it.
///
/// # Errors
///
/// [`LoftError::Refused`] for no pieces ([`LoftRefusal::Count`]) or pieces that do not meet
/// ([`LoftRefusal::Gap`]).
pub fn joined_pieces(pieces: &[NurbsCurve<3>], gap: f64) -> Result<NurbsCurve<3>, LoftError> {
    let Some((first, rest)) = pieces.split_first() else {
        return Err(LoftError::Refused(LoftRefusal::Count {
            section: 0,
            count: 0,
        }));
    };
    let mut whole = unit(&spans_apart(first)?)?;
    for (curve, piece) in rest.iter().enumerate() {
        let piece = spans_apart(piece)?;
        if end(&whole, End::End).distance(end(&piece, End::Start)) > gap {
            return Err(LoftError::Refused(LoftRefusal::Gap { section: 0, curve }));
        }
        let (arrives, leaves) = (speed(&whole, End::End), speed(&piece, End::Start));
        let mut scale = leaves / arrives;
        if !(scale.is_finite() && scale > 0.0) {
            scale = last_span(&whole) / first_span(&piece);
        }
        whole = whole.joined(&stretched(&piece, scale)?, gap)?;
    }
    Ok(whole)
}

/// The columns of curves, `columns[k][s]` section `s`'s curve in column `k`, each on one degree and
/// one knot vector over `[0, 1]`, with knots that nearly agree shared. A curve changes its
/// parameter. Taking knots out changes its shape by no more than roundings of its own size and
/// place, at most 1e-6 mm ([`allowance`]); the few roundings of raising a degree, clamping and
/// putting knots in are not counted in that. The curves of a column that already share their degree
/// and knots come back as they are.
///
/// # Errors
///
/// A [`LoftError::Defect`] for a curve too high in degree to be raised to its neighbours'.
pub fn unify_columns(columns: &[Vec<NurbsCurve<3>>]) -> Result<Vec<Vec<NurbsCurve<3>>>, LoftError> {
    columns
        .iter()
        .map(|column| Ok(unify_column(column)?.curves))
        .collect()
}

/// Curves on one knot vector, and how far that moved them.
pub(super) struct Unified {
    pub curves: Vec<NurbsCurve<3>>,
    /// A bound (mm) of how far taking knots out moved any of them, at the parameter its breaks'
    /// move takes a point to: 0 for curves that came back as they were. The few roundings of
    /// raising a degree, clamping and putting knots in are not counted.
    pub moved: f64,
}

/// One column of [`unify_columns`].
pub(super) fn unify_column(column: &[NurbsCurve<3>]) -> Result<Unified, LoftError> {
    let one = |c: &[NurbsCurve<3>]| {
        c.windows(2)
            .all(|w| matches!(w, [a, b] if a.knot_vector() == b.knot_vector()))
    };
    let given: Vec<_> = column.iter().map(unit).collect::<Result<_, _>>()?;
    if one(&given) {
        return Ok(Unified {
            curves: given,
            moved: 0.0,
        });
    }
    unify(given.iter().map(spans_apart).collect::<Result<_, _>>()?)
}

/// The runs of section `k`.
fn runs_of(k: usize, s: &RunSection, closed: bool, gap: f64) -> Result<Vec<Run>, LoftError> {
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for (i, piece) in s.pieces.iter().enumerate() {
        let before = i.checked_sub(1).and_then(|b| s.pieces.get(b));
        if before.is_some_and(|b| end(b, End::End).distance(end(piece, End::Start)) > gap) {
            return Err(LoftError::Refused(LoftRefusal::Gap {
                section: k,
                curve: i - 1,
            }));
        }
        let joins = s.joins.get(i).copied().unwrap_or(false)
            && before.is_some_and(|b| {
                closed || runs_on(derivative(b, End::End), derivative(piece, End::Start))
            });
        match runs.last_mut() {
            Some(run) if joins => run.push(i),
            _ => runs.push(vec![i]),
        }
    }
    if let (true, Some(a), Some(b)) = (closed, s.pieces.last(), s.pieces.first())
        && end(a, End::End).distance(end(b, End::Start)) > gap
    {
        return Err(LoftError::Refused(LoftRefusal::Gap {
            section: k,
            curve: s.pieces.len() - 1,
        }));
    }
    runs.into_iter()
        .map(|run| {
            let of: Vec<NurbsCurve<3>> = run
                .iter()
                .filter_map(|&i| s.pieces.get(i).cloned())
                .collect();
            Ok(Run {
                curve: unit(&joined_pieces(&of, gap)?)?,
                given: match run.as_slice() {
                    [one] => Some(*one),
                    _ => None,
                },
                joined: run.len() > 1,
                pieces: run,
            })
        })
        .collect()
}

/// Cuts the longest run (the last of equal ones, by `rules`) in half at the middle of its parameter.
fn halve_longest(runs: &mut Vec<Run>, rules: LoftRules) -> Result<(), LoftError> {
    let longest = longest(runs.iter().map(|r| &r.curve), rules)?;
    let Some((i, run)) = longest.and_then(|i| Some((i, runs.get(i)?))) else {
        return Err(LoftError::Defect(LoftDefect::Matching));
    };
    let [a, b] = halves(&run.curve)?;
    let half = |curve| Run {
        curve,
        given: None,
        ..run.clone()
    };
    let halves = [half(a), half(b)];
    runs.splice(i..=i, halves);
    Ok(())
}

/// Which of `curves` is the longest (the last of equal ones, by `rules`), by length: `None` for no
/// curves.
pub(super) fn longest<'a>(
    curves: impl IntoIterator<Item = &'a NurbsCurve<3>>,
    rules: LoftRules,
) -> Result<Option<usize>, LoftError> {
    let lengths = curves
        .into_iter()
        .map(length)
        .collect::<Result<Vec<_>, _>>()?;
    Ok(rules.longest(lengths.iter().copied()))
}

/// The curve `c`, over `[0, 1]`, cut at the middle of its parameter: each half over `[0, 1]`.
pub(super) fn halves(c: &NurbsCurve<3>) -> Result<[NurbsCurve<3>; 2], LoftError> {
    let (a, b) = c.split(0.5)?;
    Ok([unit(&a)?, unit(&b)?])
}

/// The curves of a column, each over `[0, 1]` with knots of full multiplicity between its spans, on
/// one degree and one knot vector, those that nearly agree shared ([module](self)).
fn unify(curves: Vec<NurbsCurve<3>>) -> Result<Unified, LoftError> {
    let degree = curves.iter().map(NurbsCurve::degree).max().unwrap_or(1);
    let curves = curves
        .into_iter()
        .map(|c| Ok(c.elevate(degree - c.degree())?))
        .collect::<Result<Vec<_>, LoftError>>()?;
    let mut shortest = f64::INFINITY;
    for c in &curves {
        shortest = shortest.min(length(c)?);
    }
    let gap = MIN_CONTROL_GAP * degree as f64 / shortest;
    let near = if gap.is_finite() { gap.max(SAME) } else { SAME };
    let given: Vec<Vec<f64>> = curves.iter().map(inner).collect();
    // A break its own curve does not need (a cut the matching made where nothing was drawn) is
    // removed below; it takes no part in the sharing, which would move it off the point where it
    // is removable and so keep it as a crease (the pin's #25995). A break its curve needs at less
    // than full multiplicity (the curve is smooth there) is held where it is: moved, the spans
    // either side would be stretched apart and the knot kept at full multiplicity, a line where
    // the skin is no longer smooth between the sections (bug:loft-share-creases-simple-knots),
    // unless the stretch keeps it tangent by the kernel's rule ([`stays_tangent`]).
    let kinds = curves
        .iter()
        .zip(&given)
        .map(|(c, b)| {
            let (own, _) = simplified(c)?;
            let (p, knots) = (own.degree(), own.knot_vector());
            Ok(b.iter()
                .map(|&u| match knots.multiplicity(u) {
                    0 => Break::Unneeded,
                    m if m < p => Break::Held,
                    _ => Break::Free,
                })
                .collect())
        })
        .collect::<Result<Vec<Vec<Break>>, LoftError>>()?;
    let needed: Vec<Vec<bool>> = kinds
        .iter()
        .map(|k| k.iter().map(|&k| k != Break::Unneeded).collect())
        .collect();
    let mut breaks = given.clone();
    share(&mut breaks, &kinds, near);
    for ((m, b), n) in breaks.iter_mut().zip(&given).zip(&needed) {
        carry_unneeded(m, b, n);
    }
    let mut moved = 0.0_f64;
    let curves = curves
        .iter()
        .zip(&breaks)
        .map(|(c, b)| {
            let (c, by) = simplified(&with_breaks(c, b)?)?;
            moved = moved.max(by);
            Ok(c)
        })
        .collect::<Result<Vec<_>, LoftError>>()?;
    let one = CompatibleCurves::from_curves(&curves)?;
    let curves = (0..curves.len())
        .map(|k| one.curve(k).ok_or(LoftError::Defect(LoftDefect::Matching)))
        .collect::<Result<_, _>>()?;
    Ok(Unified { curves, moved })
}

/// What a break of a column's curve is to its own curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Break {
    /// The curve does not need it: it is removed, and moves with the needed breaks round it.
    Unneeded,
    /// The curve needs it at less than full multiplicity, smooth there: it moves by a rounding at
    /// most ([`ROUNDING`]).
    Held,
    /// A knot of full multiplicity in the curve: its spans are apart, so it may move freely.
    Free,
}

/// Brings breaks of different curves that lie within `near` of the first of them to one place:
/// their mean, or where there are held ones among them, the mean of those if they differ by no
/// more than [`ROUNDING`]. Held ones further apart go to the mean of the group (the pin's
/// `unify_column`) only where each stays tangent there by the kernel's rule ([`stays_tangent`]);
/// otherwise the group keeps where it is. Means can come near the next breaks, so the passes are
/// repeated until none moves.
fn share(breaks: &mut [Vec<f64>], kinds: &[Vec<Break>], near: f64) {
    let kind = |s: usize, i: usize| {
        kinds
            .get(s)
            .and_then(|k| k.get(i))
            .copied()
            .unwrap_or(Break::Free)
    };
    let given = breaks.to_vec();
    for _ in 0..SHARE_PASSES {
        let mut all: Vec<(f64, usize, usize)> = breaks
            .iter()
            .enumerate()
            .flat_map(|(s, b)| b.iter().enumerate().map(move |(i, &u)| (u, s, i)))
            .filter(|&(_, s, i)| kind(s, i) != Break::Unneeded)
            .collect();
        all.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut changed = false;
        let mut rest = all.as_slice();
        while let Some(&(first, ..)) = rest.first() {
            let mut seen = Vec::new();
            let count = rest
                .iter()
                .take_while(|&&(u, s, _)| {
                    let new = u - first <= near && !seen.contains(&s);
                    seen.push(s);
                    new
                })
                .count();
            let (together, after) = rest.split_at(count.max(1));
            rest = after;
            if together.len() < 2 {
                continue;
            }
            let held: Vec<f64> = together
                .iter()
                .filter(|&&(_, s, i)| kind(s, i) == Break::Held)
                .map(|m| m.0)
                .collect();
            let (low, high) = held
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &u| {
                    (l.min(u), h.max(u))
                });
            let mean = together.iter().map(|m| m.0).sum::<f64>() / together.len() as f64;
            let to = if held.is_empty() {
                mean
            } else if high - low <= ROUNDING {
                held.iter().sum::<f64>() / held.len() as f64
            } else if together
                .iter()
                .filter(|&&(_, s, i)| kind(s, i) == Break::Held)
                .all(|&(_, s, i)| stays_tangent(&given, breaks, &kind, (s, i), mean))
            {
                mean
            } else {
                continue;
            };
            for &(u, s, i) in together {
                if let Some(x) = breaks.get_mut(s).and_then(|b| b.get_mut(i)) {
                    changed |= u != to;
                    *x = to;
                }
            }
        }
        if !changed {
            return;
        }
    }
}

/// Whether held break `i` of curve `s` (`given` where it was, `breaks` where its curve's breaks
/// are now), moved to `to`, keeps the curve tangent there by the kernel's rule: the speed ratio
/// across it, 1 where it is (the curve is C1 there), stays within [`SAME`] of 1, as the ratios of
/// the sections at a joint between runs must agree to be left as they are
/// ([`tangent`](super::tangent)'s kept joint; the pin's `ONE_DERIVATIVE`). Its spans either side,
/// out to the curve's needed breaks next to it (or its ends), are stretched by `a` before and `c`
/// after, so the ratio becomes `a / c`. Moved, the knot keeps full multiplicity, as the pin's
/// does, and the skin turns across it between the sections by no more than that ratio; held
/// further, it would put control points of the column's curves a breath apart.
fn stays_tangent(
    given: &[Vec<f64>],
    breaks: &[Vec<f64>],
    kind: &impl Fn(usize, usize) -> Break,
    (s, i): (usize, usize),
    to: f64,
) -> bool {
    let (Some(given), Some(now)) = (given.get(s), breaks.get(s)) else {
        return false;
    };
    let needed = |k: &usize| kind(s, *k) != Break::Unneeded;
    let at = |k: Option<usize>, end: f64| {
        k.and_then(|k| Some((*given.get(k)?, *now.get(k)?)))
            .unwrap_or((end, end))
    };
    let before = at((0..i).rev().find(needed), 0.0);
    let after = at((i + 1..given.len()).find(needed), 1.0);
    let Some(&here) = given.get(i) else {
        return false;
    };
    let a = (to - before.1) / (here - before.0);
    let c = (after.1 - to) / (after.0 - here);
    let ratio = a / c;
    ratio.is_finite() && (ratio - 1.0).abs() <= SAME
}

/// Moves each break of one curve its curve does not need (`needed` false) with the needed breaks
/// round it: `given` are the curve's breaks, `moved` the same after the sharing moved the needed
/// ones (the pin's `carry_unneeded`). Between two needed breaks (or an end, 0 or 1) the unneeded
/// ones follow the affine map that takes the two from where they were to where they are, so they
/// keep their order and the spans between keep the ratios of their widths: a cut made inside one
/// span stays exactly removable.
fn carry_unneeded(moved: &mut [f64], given: &[f64], needed: &[bool]) {
    let mut from = (0.0, 0.0);
    let mut i = 0;
    while i < given.len() {
        let next = (i..given.len()).find(|&k| needed.get(k).copied().unwrap_or(true));
        let to = next
            .and_then(|k| Some((*given.get(k)?, *moved.get(k)?)))
            .unwrap_or((1.0, 1.0));
        let end = next.unwrap_or(given.len());
        for (x, u) in moved.iter_mut().zip(given).take(end).skip(i) {
            // The ratio first (it lies in [0, 1]), so the product cannot underflow for tiny spans.
            *x = from.1 + (u - from.0) / (to.0 - from.0) * (to.1 - from.1);
        }
        from = to;
        i = end + 1;
    }
}

/// `c` with its inner knots, each of full multiplicity, moved to `breaks`.
fn with_breaks(c: &NurbsCurve<3>, breaks: &[f64]) -> Result<NurbsCurve<3>, LoftError> {
    let p = c.degree();
    let knots = core::iter::repeat_n(0.0, p + 1)
        .chain(breaks.iter().flat_map(|&u| core::iter::repeat_n(u, p)))
        .chain(core::iter::repeat_n(1.0, p + 1))
        .collect();
    on_knots(c, knots)
}

/// `drawn` with each inner knot removed as often as its [`allowance`] lets it be, and a bound (mm)
/// of how far it is from `drawn` at any parameter. Each removal is held to `drawn` itself, not to
/// the curve the one before left, so together they stay within the one allowance.
fn simplified(drawn: &NurbsCurve<3>) -> Result<(NurbsCurve<3>, f64), LoftError> {
    let tolerance = allowance(drawn);
    let mut c = drawn.clone();
    let mut moved = 0.0_f64;
    // perf: where neighbouring knots all go, each is compared over the whole length merged so
    // far: quadratic in a run of breaks its curve does not need.
    for u in inner(drawn) {
        let times = c.knot_vector().multiplicity(u);
        let less = c.remove_knot_against(drawn, u, times, tolerance)?;
        moved = moved.max(less.bound);
        c = less.curve;
    }
    Ok((c, moved))
}

/// How far (mm) taking knots out of `c` may move it: [`REMOVAL`] roundings of its own size (its
/// reach from its first point, at least 1 mm) and [`PLACE`] of its largest coordinate, so that a
/// bend it needs stays however far out the curve lies; never more than [`MIN_CONTROL_GAP`].
fn allowance(c: &NurbsCurve<3>) -> f64 {
    let first = c.points().first().copied().unwrap_or_default();
    let (mut size, mut place) = (1.0_f64, 1.0_f64);
    for p in c.points() {
        for (x, o) in p.iter().zip(first) {
            size = size.max((x - o).abs());
            place = place.max(x.abs());
        }
    }
    ((REMOVAL * size + PLACE * place) * f64::EPSILON).min(MIN_CONTROL_GAP)
}

/// `c`, clamped, with every inner knot of full multiplicity, and polynomial where its weights are
/// all 1. The knots go in with both factors formed from the knots, so where two stand a few roundings
/// apart a point of little weight keeps its share of a heavy one.
pub(super) fn spans_apart(c: &NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
    let mut c = c.clamped()?;
    if c.weights().is_some_and(|w| w.iter().all(|&w| w == 1.0)) {
        c = NurbsCurve::new(c.knot_vector().clone(), c.points().to_vec(), None)?;
    }
    let p = c.degree();
    for u in inner(&c) {
        let have = c.knot_vector().multiplicity(u);
        if have < p {
            c = c.insert_knot_direct(u, p - have)?;
        }
    }
    Ok(c)
}

/// The knots strictly inside the domain of `c`, each once.
pub(super) fn inner(c: &NurbsCurve<3>) -> Vec<f64> {
    let (a, b) = c.knot_vector().ends();
    c.knot_vector()
        .breakpoints()
        .map(|(u, _)| u)
        .filter(|&u| a < u && u < b)
        .collect()
}

/// `c` with its parameter `scale` times as long.
fn stretched(c: &NurbsCurve<3>, scale: f64) -> Result<NurbsCurve<3>, LoftError> {
    let (a, _) = c.knot_vector().ends();
    on_knots(c, c.knots().iter().map(|&u| (u - a) * scale).collect())
}

/// `c` on other knots, its homogeneous points as it holds them: made again from the points and the
/// weights they round.
pub(super) fn on_knots(c: &NurbsCurve<3>, knots: Vec<f64>) -> Result<NurbsCurve<3>, LoftError> {
    let knots = KnotVector::new(c.degree(), knots)?;
    Ok(match (c.weighted_points(), c.weights()) {
        (Some(h), Some(w)) => NurbsCurve::from_homogeneous(knots, h.to_vec(), w.to_vec())?,
        _ => NurbsCurve::new(knots, c.points().to_vec(), None)?,
    })
}

/// `curves`, each over `[0, 1]`, end to end: curve `k` over `[k, k + 1]`. A `closed` whole ends at
/// its start bit for bit. They meet within `gap`.
pub(super) fn whole(
    curves: impl IntoIterator<Item = NurbsCurve<3>>,
    closed: bool,
    gap: f64,
) -> Result<NurbsCurve<3>, LoftError> {
    let mut curves = curves.into_iter();
    let first = curves
        .next()
        .ok_or(LoftError::Defect(LoftDefect::Matching))?;
    let whole = curves.try_fold(first, |whole, c| whole.joined(&c, gap))?;
    if !closed {
        return Ok(whole);
    }
    let (last, start) = (whole.points().len() - 1, end(&whole, End::Start));
    moved(&whole, |k| (k == last).then_some(start))
}

/// The curve with the control points `to` gives moved there.
pub(super) fn moved(
    c: &NurbsCurve<3>,
    to: impl Fn(usize) -> Option<Point3>,
) -> Result<NurbsCurve<3>, LoftError> {
    let points = c.points().iter().enumerate();
    Ok(NurbsCurve::new(
        c.knot_vector().clone(),
        points
            .map(|(k, &p)| to(k).map_or(p, Point3::to_array))
            .collect(),
        c.weights().map(<[f64]>::to_vec),
    )?)
}

/// The first ([`End::Start`]) or the last control point: a clamped curve's end.
pub(super) fn end(c: &NurbsCurve<3>, which: End) -> Point3 {
    let p = match which {
        End::Start => c.points().first(),
        End::End => c.points().last(),
    };
    p.map_or(Point3::ORIGIN, |&p| Point3::from_array(p))
}

/// The derivative at the start ([`End::Start`]) or the end of a curve; zero where it has none.
pub(super) fn derivative(c: &NurbsCurve<3>, which: End) -> Vec3 {
    let (a, b) = c.knot_vector().ends();
    let (u, side) = match which {
        End::Start => (a, Approach::Above),
        End::End => (b, Approach::Below),
    };
    c.derivs::<2>(u, side)
        .map_or(Vec3::ZERO, |[_, d]| Vec3::from_array(d))
}

fn speed(c: &NurbsCurve<3>, which: End) -> f64 {
    derivative(c, which).length()
}

/// How long the first span of `c` is in its parameter.
fn first_span(c: &NurbsCurve<3>) -> f64 {
    let (a, b) = c.knot_vector().ends();
    inner(c).first().copied().unwrap_or(b) - a
}

fn last_span(c: &NurbsCurve<3>) -> f64 {
    let (a, b) = c.knot_vector().ends();
    b - inner(c).last().copied().unwrap_or(a)
}

/// Whether a curve that arrives with the derivative `a` goes on with `b` without a corner: both
/// have a length, and they turn by no more than the angular zero (the pin's `smooth`).
pub(super) fn runs_on(a: Vec3, b: Vec3) -> bool {
    let lengths = a.length() * b.length();
    lengths > 0.0 && a.dot(b) > 0.0 && a.cross(b).length() <= EFF_ZERO_RAD * lengths
}

/// The length of `c`, each knot span by eight-point Gauss-Legendre.
fn length(c: &NurbsCurve<3>) -> Result<f64, LoftError> {
    let mut total = 0.0;
    for w in c.knots().windows(2) {
        let &[a, b] = w else { continue };
        if b <= a {
            continue;
        }
        let (middle, half) = (0.5 * (a + b), 0.5 * (b - a));
        for (x, weight) in GAUSS_8 {
            let [_, d] = c.derivs::<2>(middle + half * x, Approach::Above)?;
            total += weight * half * Vec3::from_array(d).length();
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use core::f64::consts::{FRAC_1_SQRT_2, TAU};

    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::vector2d::Point2;
    use scx_planar::spline::{Closure, fit_beziers};

    use super::*;

    const GAP: f64 = 1e-9;

    fn curve(knots: &[f64], points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsCurve<3> {
        let p = knots.len() - points.len() - 1;
        let knots = KnotVector::new(p, knots.to_vec()).unwrap();
        NurbsCurve::new(knots, points.to_vec(), weights.map(<[f64]>::to_vec)).unwrap()
    }

    fn bezier(points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsCurve<3> {
        let n = points.len();
        curve(&[vec![0.0; n], vec![1.0; n]].concat(), points, weights)
    }

    fn line(a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
        bezier(&[a, b], None)
    }

    /// The arc about `c` from `a` to `b`, under a half turn.
    fn arc(c: [f64; 3], a: [f64; 3], b: [f64; 3]) -> NurbsCurve<3> {
        let [c, a, b] = [c, a, b].map(Point3::from_array);
        let (u, v) = (a - c, b - c);
        let w = (0.5 + 0.5 * u.dot(v) / u.dot(u)).sqrt();
        let middle = c + (u + v) * (0.5 / (w * w));
        let points = [a, middle, b].map(Point3::to_array);
        bezier(&points, Some(&[1.0, w, 1.0]))
    }

    fn at(c: &NurbsCurve<3>, u: f64) -> Point3 {
        let [p] = c.derivs::<1>(u, Approach::Above).unwrap();
        Point3::from_array(p)
    }

    /// The spans of the natural chord-length cubic through `points` (a sketch's fitted spline).
    /// Unneeded breaks keep their place between the needed breaks round them (or an end); spans
    /// near 1e-200 do not underflow (the pin's test).
    #[test]
    fn unneeded_breaks_follow_the_needed_ones_round_them() {
        let given = [0.2, 0.4, 0.5, 0.8];
        let needed = [false, true, false, false];
        let mut moved = [0.2, 0.3, 0.5, 0.8];
        carry_unneeded(&mut moved, &given, &needed);
        let want = [0.15, 0.3, 0.3 + 0.1 * 0.7 / 0.6, 0.3 + 0.4 * 0.7 / 0.6];
        for (m, w) in moved.iter().zip(want) {
            assert!((m - w).abs() < 1e-15, "{moved:?}");
        }
        let mut tiny = [1e-200, 2e-200];
        carry_unneeded(&mut tiny, &[1e-200, 2e-200], &[false, true]);
        assert!(tiny[0] > 0.0 && tiny[0] < tiny[1], "{tiny:?}");
    }

    /// The chord lengths of a polyline.
    fn chords(pts: &[[f64; 3]]) -> Vec<f64> {
        pts.windows(2)
            .map(|w| fmath::hypot(w[1][0] - w[0][0], w[1][1] - w[0][1]))
            .collect()
    }

    /// `pieces` with piece `k` cut at its parameter `t` into its two halves.
    fn cut_at(pieces: &mut Vec<NurbsCurve<3>>, k: usize, t: f64) {
        let (l, r) = pieces[k].split(t).unwrap();
        pieces.splice(k..=k, [l, r]);
    }

    /// The count of each inner knot of every run (one a section).
    fn knot_counts(runs: &[Vec<SectionRun>]) -> Vec<Vec<usize>> {
        runs.iter()
            .map(|section| {
                let [run] = section.as_slice() else {
                    panic!("one run: {section:?}")
                };
                let kv = run.curve.knot_vector();
                inner(&run.curve)
                    .iter()
                    .map(|&u| kv.multiplicity(u))
                    .collect()
            })
            .collect()
    }

    /// Two fit splines lofted, the first's middle span cut where nothing was drawn, a hair (1e-9
    /// of its length) after a joint of the second, as matching the sections cuts a spline (the
    /// pin's #25995 test). The cut is no joint of the first's own curve: it is removed, not
    /// moved to share a knot with the second's joint, which would leave it there as a crease.
    /// Every knot of both curves is simple, as each spline is C2.
    #[test]
    fn a_cut_no_curve_needs_shares_no_knot_and_leaves_no_crease() {
        let a = [
            [0.0, 0.0, 0.0],
            [10.0, 4.0, 0.0],
            [20.0, 3.0, 0.0],
            [30.0, 0.0, 0.0],
        ];
        let b = [
            [0.0, 0.0, 10.0],
            [7.0, 5.0, 10.0],
            [15.0, 6.0, 10.0],
            [23.0, 4.0, 10.0],
            [30.0, 0.0, 10.0],
        ];
        let (ca, cb) = (chords(&a), chords(&b));
        let (ta, tb): (f64, f64) = (ca.iter().sum(), cb.iter().sum());
        let joint = (cb[0] + cb[1]) / tb;
        let t = (joint * ta + 1e-9 * ta - ca[0]) / ca[1];
        assert!(t > 0.1 && t < 0.9, "{t}");
        let mut pieces = fit(&a);
        cut_at(&mut pieces, 1, t);
        let sections = [
            RunSection {
                joins: vec![true; pieces.len()],
                pieces,
            },
            RunSection {
                pieces: fit(&b),
                joins: vec![true; 4],
            },
        ];
        let runs = section_runs(&sections, false, GAP).unwrap();
        for (s, counts) in knot_counts(&runs).iter().enumerate() {
            assert!(counts.iter().all(|&m| m == 1), "{s}: {counts:?}");
        }
    }

    /// A cut no curve needs 1e-5 before its own joint, beside a joint of the other section 6e-5
    /// before it (the pin's #25995 test, whose joints the pin shares at their mean, past the cut).
    /// The joints are simple knots of C2 splines, so they are held where they are (no shared mean:
    /// bug:loft-share-creases-simple-knots), and the cut is still removed: each curve has both
    /// sections' two joints, all simple. The cut carried past a shared mean is
    /// `a_cut_past_the_mean_of_a_shared_corner_moves_with_it`.
    #[test]
    fn a_cut_beside_a_near_joint_of_the_other_section_is_removed() {
        // Small sections (30 um), so knots share within 1e-4 (the control gap over the length)
        // and a cut that close to a joint is still a piece the curve can lose.
        let a = [
            [0.0, 0.0, 0.0],
            [0.01, 0.004, 0.0],
            [0.02, 0.003, 0.0],
            [0.03, 0.003, 0.0],
        ];
        let ca = chords(&a);
        let ta: f64 = ca.iter().sum();
        let ja = ca[0] / ta;
        // The second the same but its last chord longer, so its first joint is 6e-5 before the
        // first's: they share their mean, 3e-5 before `ja`.
        let mut b = a;
        for q in &mut b {
            q[2] = 0.01;
        }
        b[3][0] += 6e-5 * ta * ta / (ca[0] - 6e-5 * ta);
        let cb = chords(&b);
        let jb = cb[0] / cb.iter().sum::<f64>();
        assert!((ja - jb - 6e-5).abs() < 1e-12, "{}", ja - jb);
        // The first's first span cut 1e-5 before its joint: past the mean.
        let t = (ja - 1e-5) * ta / ca[0];
        let mut pieces = fit(&a);
        cut_at(&mut pieces, 0, t);
        let sections = [
            RunSection {
                joins: vec![true; pieces.len()],
                pieces,
            },
            RunSection {
                pieces: fit(&b),
                joins: vec![true; 3],
            },
        ];
        let runs = section_runs(&sections, false, GAP).unwrap();
        for (s, counts) in knot_counts(&runs).iter().enumerate() {
            assert_eq!(counts, &[1; 4], "{s}: {counts:?}");
        }
    }

    /// Two fit splines 30 mm long whose joints are 5e-7 apart in parameter, within the column's
    /// `near` (1e-6): each joint is a simple knot of a C2 curve, so it is held, not moved to the
    /// mean. Each curve is as drawn on its own parameter, and every knot of the column is simple:
    /// the skin is C2 across them. Shared, each joint would stay a triple knot (C0) and the skin
    /// would crease between the sections (bug:loft-share-creases-simple-knots): moved to the mean,
    /// each spline's speed ratio there would change by 1.0014e-6, past the kernel's rule (`SAME`).
    #[test]
    fn near_simple_knots_of_other_sections_are_held_and_stay_simple() {
        let a = [[0.0, 0.0, 0.0], [10.0, 4.0, 0.0], [20.0, 4.0, 0.0]];
        let ca = chords(&a);
        let ta: f64 = ca.iter().sum();
        let d = 5e-7;
        let mut b = a.map(|[x, y, _]| [x, y, 10.0]);
        // The last chord runs along x: made longer, it moves the joint back by `d`.
        b[2][0] += d * ta * ta / (ca[0] - d * ta);
        let cb = chords(&b);
        let (ja, jb) = (ca[0] / ta, cb[0] / cb.iter().sum::<f64>());
        assert!((ja - jb - d).abs() < 1e-12, "{}", ja - jb);
        let sections = [
            RunSection {
                pieces: fit(&a),
                joins: vec![true; 2],
            },
            RunSection {
                pieces: fit(&b),
                joins: vec![true; 2],
            },
        ];
        let runs = section_runs(&sections, false, GAP).unwrap();
        for (s, counts) in knot_counts(&runs).iter().enumerate() {
            assert_eq!(counts, &[1, 1], "{s}: {counts:?}");
        }
        for (given, run) in sections.iter().zip(&runs) {
            let [run] = run.as_slice() else { panic!() };
            assert!(strays(given, run) < 1e-9);
        }
        let knots = inner(&runs[0][0].curve);
        assert!((knots[0] - jb).abs() < 1e-12 && (knots[1] - ja).abs() < 1e-12);
    }

    /// Degree-1 curves 10 um long, every break a corner (a knot of full multiplicity, so free to
    /// move). The first's corner `ja` and the second's 6e-5 before it share their mean, within
    /// `near` (1e-4); the first's cut, 1e-5 before `ja` where nothing turns, is past the mean, and
    /// moves with its corner, so it stays before it and is removed (the pin's #25995 test, on
    /// corners).
    #[test]
    fn a_cut_past_the_mean_of_a_shared_corner_moves_with_it() {
        let (ja, jb, cut) = (0.4, 0.4 - 6e-5, 0.4 - 1e-5);
        let (p0, p1, p2) = ([0.0, 0.0, 0.0], [0.004, 0.003, 0.0], [0.01, 0.0, 0.0]);
        let on = |t: f64| core::array::from_fn(|k| p0[k] + (p1[k] - p0[k]) * t / ja);
        let first = curve(&[0.0, 0.0, cut, ja, 1.0, 1.0], &[p0, on(cut), p1, p2], None);
        let lift = |q: [f64; 3]| [q[0], q[1], 0.01];
        let second = curve(
            &[0.0, 0.0, jb, 1.0, 1.0],
            &[lift(p0), lift(p1), lift(p2)],
            None,
        );
        let [column] = unify_columns(&[vec![first, second]])
            .unwrap()
            .try_into()
            .unwrap();
        for c in &column {
            assert_eq!(c.knots(), &[0.0, 0.0, 0.5 * (ja + jb), 1.0, 1.0]);
        }
    }

    /// A straight run bent by 2^-14 mm at its middle, against one drawn with its ends alone: the
    /// bend stays, at the origin and 2^23 mm out, in either order. Taken by roundings of the
    /// largest coordinate, the allowance out there was 2^-12 mm, and the bend went.
    #[test]
    fn a_bend_far_from_the_origin_is_not_taken_out() {
        let h = 1.0 / 16384.0;
        for z in [0.0, 8_388_608.0] {
            let bent = curve(
                &[0.0, 0.0, 0.5, 1.0, 1.0],
                &[[0.0, 0.0, z], [1.0, h, z], [2.0, 0.0, z]],
                None,
            );
            let straight = curve(
                &[0.0, 0.0, 1.0, 1.0],
                &[[0.0, 0.0, z + 1.0], [2.0, 0.0, z + 1.0]],
                None,
            );
            for (place, column) in [
                (0, [bent.clone(), straight.clone()]),
                (1, [straight.clone(), bent.clone()]),
            ] {
                let made = unify_column(&column).unwrap();
                assert_eq!(at(&made.curves[place], 0.5), Point3::new(1.0, h, z), "{z}");
                assert!(made.moved <= MIN_CONTROL_GAP, "{z}: {}", made.moved);
            }
        }
    }

    /// A chain whose every joint turns by less than the allowance, but which bows by 25 times it.
    /// With a fresh allowance for each joint, ten went one after another and left the chain drawn
    /// by almost three allowances. What is left is within the one allowance, and the bound given.
    #[test]
    fn removals_one_after_another_share_one_allowance() {
        let n = 32_u32;
        let knots: Vec<f64> = core::iter::once(0.0)
            .chain((0..=n).map(|i| f64::from(i) / f64::from(n)))
            .chain([1.0])
            .collect();
        let bow = |each: f64| {
            let points: Vec<[f64; 3]> = (0..=n)
                .map(|i| {
                    [
                        f64::from(i) / f64::from(n),
                        each * f64::from(i * (n - i)),
                        0.0,
                    ]
                })
                .collect();
            curve(&knots, &points, None)
        };
        let each = 0.1 * allowance(&bow(0.0));
        let drawn = bow(each);
        let (less, moved) = simplified(&drawn).unwrap();
        assert!(moved <= allowance(&drawn), "{moved}");
        assert!(inner(&less).len() < inner(&drawn).len(), "none went");
        for i in 0..=1024 {
            let u = f64::from(i) / 1024.0;
            let d = at(&less, u).distance(at(&drawn, u));
            assert!(d <= moved, "{d} at {u}, {moved} said");
        }
    }

    /// Two C2 cubics whose simple knots differ by a few roundings (as two sections of one shape,
    /// placed apart, do): they are one knot, simple in both, and neither curve changes shape.
    #[test]
    fn held_knots_a_rounding_apart_are_one_simple_knot() {
        let h = 0.45;
        let points = [
            [0.0, 0.0, 0.0],
            [3.0, 4.0, 0.0],
            [8.0, 5.0, 0.0],
            [13.0, 2.0, 0.0],
            [18.0, 0.0, 0.0],
        ];
        let at_knot = |u: f64, z: f64| {
            curve(
                &[0.0, 0.0, 0.0, 0.0, u, 1.0, 1.0, 1.0, 1.0],
                &points.map(|[x, y, _]| [x, y, z]),
                None,
            )
        };
        let other = h + 4.0 * f64::EPSILON;
        let given = [at_knot(h, 0.0), at_knot(other, 5.0)];
        let [column] = unify_columns(&[given.to_vec()])
            .unwrap()
            .try_into()
            .unwrap();
        for (c, g) in column.iter().zip(&given) {
            let knots = inner(c);
            assert_eq!(knots.len(), 1, "{knots:?}");
            assert_eq!(c.knot_vector().multiplicity(knots[0]), 1);
            assert!((knots[0] - h).abs() <= 4.0 * f64::EPSILON);
            for i in 0..=32 {
                let u = f64::from(i) / 32.0;
                assert!(at(c, u).distance(at(g, u)) < 1e-12, "at {u}");
            }
        }
    }

    /// Two C2 cubics whose simple knots are further apart than a rounding, within the column's
    /// `near` (1e-6). 1e-9 apart, each moved to the mean keeps its speed ratio within 1e-8 of 1,
    /// inside the kernel's rule ([`SAME`]): they share the mean, at full multiplicity as the pin's
    /// do, and each curve keeps its shape on its stretched parameter (sections alike to a
    /// millionth, PF4876). 9e-7 apart, the ratio would move by 1.8e-6: each keeps its own simple
    /// knot (bug:loft-share-creases-simple-knots).
    #[test]
    fn held_knots_share_the_mean_only_where_they_stay_tangent() {
        let h = 0.45;
        let points = [
            [0.0, 0.0, 0.0],
            [3.0, 4.0, 0.0],
            [8.0, 5.0, 0.0],
            [13.0, 2.0, 0.0],
            [18.0, 0.0, 0.0],
        ];
        let at_knot = |u: f64, z: f64| {
            curve(
                &[0.0, 0.0, 0.0, 0.0, u, 1.0, 1.0, 1.0, 1.0],
                &points.map(|[x, y, _]| [x, y, z]),
                None,
            )
        };
        let other = h + 1e-9;
        let given = [at_knot(h, 0.0), at_knot(other, 5.0)];
        let [column] = unify_columns(&[given.to_vec()])
            .unwrap()
            .try_into()
            .unwrap();
        let mean = 0.5 * (h + other);
        for (c, (g, k)) in column.iter().zip(given.iter().zip([h, other])) {
            assert_eq!(inner(c), [mean]);
            assert_eq!(c.knot_vector().multiplicity(mean), 3);
            for i in 0..=32 {
                let u = f64::from(i) / 32.0;
                let old = if u <= mean {
                    u * k / mean
                } else {
                    k + (u - mean) * (1.0 - k) / (1.0 - mean)
                };
                assert!(at(c, u).distance(at(g, old)) < 1e-12, "at {u}");
            }
        }
        let apart = [at_knot(h, 0.0), at_knot(h + 9e-7, 5.0)];
        let [column] = unify_columns(&[apart.to_vec()])
            .unwrap()
            .try_into()
            .unwrap();
        for c in &column {
            assert_eq!(inner(c), [h, h + 9e-7]);
            assert_eq!(c.knot_vector().multiplicity(h), 1);
        }
    }

    /// A cubic's corner (a knot of full multiplicity, free) 5e-7 from a C2 cubic's simple knot
    /// (held) moves onto it, so the column has one knot there and neither curve changes shape.
    #[test]
    fn a_free_corner_moves_onto_a_held_knot_beside_it() {
        let h = 0.45;
        let held = curve(
            &[0.0, 0.0, 0.0, 0.0, h, 1.0, 1.0, 1.0, 1.0],
            &[
                [0.0, 0.0, 0.0],
                [3.0, 4.0, 0.0],
                [8.0, 5.0, 0.0],
                [13.0, 2.0, 0.0],
                [18.0, 0.0, 0.0],
            ],
            None,
        );
        let f = h + 5e-7;
        let free = curve(
            &[0.0, 0.0, 0.0, 0.0, f, f, f, 1.0, 1.0, 1.0, 1.0],
            &[
                [0.0, 0.0, 9.0],
                [4.0, 3.0, 9.0],
                [7.0, 6.0, 9.0],
                [9.0, 6.0, 9.0],
                [12.0, 3.0, 9.0],
                [15.0, 2.0, 9.0],
                [18.0, 0.0, 9.0],
            ],
            None,
        );
        let given = [held.clone(), free.clone()];
        let [column] = unify_columns(&[given.to_vec()])
            .unwrap()
            .try_into()
            .unwrap();
        for c in &column {
            assert_eq!(inner(c), [h]);
        }
        for i in 0..=32 {
            let u = f64::from(i) / 32.0;
            assert!(
                at(&column[0], u).distance(at(&held, u)) < 1e-12,
                "held at {u}"
            );
            // The free curve on its old parameter, stretched either side of its corner.
            let old = if u <= h {
                u * f / h
            } else {
                f + (u - h) * (1.0 - f) / (1.0 - h)
            };
            assert!(
                at(&column[1], u).distance(at(&free, old)) < 1e-9,
                "free at {u}"
            );
        }
    }

    fn fit(points: &[[f64; 3]]) -> Vec<NurbsCurve<3>> {
        let flat: Vec<Point2> = points.iter().map(|&[x, y, _]| Point2::new(x, y)).collect();
        let z = points[0][2];
        fit_beziers(&flat, Closure::Open)
            .unwrap()
            .iter()
            .map(|s| bezier(&s.map(|p| [p.x, p.y, z]), None))
            .collect()
    }

    fn each_its_own(pieces: Vec<NurbsCurve<3>>) -> RunSection {
        RunSection {
            joins: vec![false; pieces.len()],
            pieces,
        }
    }

    /// The farthest a run's curve strays from the pieces it covers: samples, each to its nearest
    /// point by golden sections.
    fn strays(given: &RunSection, run: &SectionRun) -> f64 {
        let near = |q: Point3, piece: &NurbsCurve<3>| {
            let d = |t: f64| at(piece, t).distance(q);
            let j = (0..=256)
                .min_by(|&a, &b| d(f64::from(a) / 256.0).total_cmp(&d(f64::from(b) / 256.0)))
                .unwrap();
            let (mut lo, mut hi) = (
                (f64::from(j) - 1.0).max(0.0) / 256.0,
                (f64::from(j) + 1.0).min(256.0) / 256.0,
            );
            for _ in 0..100 {
                let (x, y) = (hi - 0.618 * (hi - lo), lo + 0.618 * (hi - lo));
                if d(x) < d(y) {
                    hi = y;
                } else {
                    lo = x;
                }
            }
            d(0.5 * (lo + hi))
        };
        (0..=64)
            .map(|i| {
                let q = at(&run.curve, f64::from(i) / 64.0);
                run.pieces
                    .iter()
                    .map(|&k| near(q, &given.pieces[k]))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// The derivative in space and `w' / w` at an end.
    fn leaving(c: &NurbsCurve<3>, which: End) -> (Vec3, f64) {
        let w = c
            .weights()
            .map_or_else(|| vec![1.0; c.points().len()], <[f64]>::to_vec);
        let p = c.degree() as f64;
        let n = w.len();
        let rate = match which {
            End::Start => p * (w[1] - w[0]) / w[0] / first_span(c),
            End::End => p * (w[n - 1] - w[n - 2]) / w[n - 1] / last_span(c),
        };
        (derivative(c, which), rate)
    }

    /// The worst difference between the sections, over the joints `(left, right)`, of the speeds'
    /// ratio and of the jump of the weights' rates: the skin is tangent where both agree.
    fn disagreement(runs: &[Vec<SectionRun>], joints: &[(usize, usize)]) -> f64 {
        let mut worst = 0.0_f64;
        for &(l, r) in joints {
            let per: Vec<(f64, f64)> = runs
                .iter()
                .map(|s| {
                    let ((dl, wl), (dr, wr)) = (
                        leaving(&s[l].curve, End::End),
                        leaving(&s[r].curve, End::Start),
                    );
                    let ratio = dr.length() / dl.length();
                    (ratio, wr - ratio * wl)
                })
                .collect();
            for x in &per {
                worst = worst
                    .max((x.0 / per[0].0 - 1.0).abs())
                    .max((x.1 - per[0].1).abs());
            }
        }
        worst
    }

    /// The joints of a closed section of `n` runs.
    fn around(n: usize) -> Vec<(usize, usize)> {
        (0..n).map(|k| (k, (k + 1) % n)).collect()
    }

    /// Every piece as a run of its own, unchanged.
    fn as_given(sections: &[RunSection]) -> Vec<Vec<SectionRun>> {
        let run = |(i, c): (usize, &NurbsCurve<3>)| SectionRun {
            curve: unit(c).unwrap(),
            pieces: vec![i],
            given: Some(i),
        };
        sections
            .iter()
            .map(|s| s.pieces.iter().enumerate().map(run).collect())
            .collect()
    }

    /// The spans of a fitted spline join into one C2 curve through the same points, its knots the
    /// chords' lengths.
    #[test]
    fn a_fit_splines_spans_join_into_one_c2_curve_on_chord_knots() {
        let points = [
            [0.0, -598.27, 0.0],
            [677.78, -566.21, 0.0],
            [1217.13, -396.47, 0.0],
            [1650.0, 1200.0, 0.0],
        ];
        let pieces = fit(&points);
        let section = RunSection {
            pieces: pieces.clone(),
            joins: vec![true; 3],
        };
        let runs = section_runs(&[section], false, GAP).unwrap();
        let [run] = runs[0].as_slice() else {
            panic!("one run: {runs:?}")
        };
        assert_eq!(run.pieces, [0, 1, 2]);
        let c = &run.curve;
        let knots = inner(c);
        assert_eq!(c.points().len(), 6, "two simple knots: {:?}", c.knots());
        let chords: Vec<f64> = points
            .windows(2)
            .map(|w| Point3::from_array(w[0]).distance(Point3::from_array(w[1])))
            .collect();
        let total: f64 = chords.iter().sum();
        assert!((knots[0] - chords[0] / total).abs() < 1e-9, "{knots:?}");
        assert!((knots[1] - (chords[0] + chords[1]) / total).abs() < 1e-9);
        for (k, piece) in pieces.iter().enumerate() {
            for j in 0..=10 {
                let t = f64::from(j) / 10.0;
                let u = (chords[..k].iter().sum::<f64>() + t * chords[k]) / total;
                assert!(at(c, u.min(1.0)).distance(at(piece, t)) < 1e-9);
            }
        }
    }

    /// Pieces join on their own control points, a rational one's weights scaled to meet the one
    /// before, each over the parameter that keeps the speed, and over the last one's after a joint
    /// without speed. Pieces that do not meet are refused, where the pin refuses other degrees:
    /// here those are raised.
    #[test]
    fn a_profiles_pieces_join_on_their_own_points_at_the_speed_they_meet() {
        // Two quarters of a circle, the second with its weights doubled.
        let s = FRAC_1_SQRT_2;
        let a = [[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]];
        let b = [a[2], [-2.0, 2.0, 0.0], [-2.0, 0.0, 0.0]];
        let pieces = [
            bezier(&a, Some(&[1.0, s, 1.0])),
            bezier(&b, Some(&[2.0, 2.0 * s, 2.0])),
        ];
        let c = joined_pieces(&pieces, GAP).unwrap();
        assert_eq!(c.knots(), [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        assert_eq!(c.points(), [a[0], a[1], a[2], b[1], b[2]]);
        assert_eq!(c.weights().unwrap(), [1.0, s, 1.0, s, 1.0]);
        // Two cubics along x: the first arrives at speed 3, the second leaves at 6.
        let along = |x: [f64; 4]| bezier(&x.map(|x| [x, 0.0, 0.0]), None);
        let pieces = [along([0.0, 1.0, 2.0, 3.0]), along([3.0, 5.0, 7.0, 9.0])];
        let c = joined_pieces(&pieces, GAP).unwrap();
        assert_eq!(
            c.knots(),
            [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 3.0, 3.0, 3.0, 3.0]
        );
        let xs: Vec<f64> = c.points().iter().map(|p| p[0]).collect();
        assert_eq!(xs, [0.0, 1.0, 2.0, 3.0, 5.0, 7.0, 9.0]);
        // A cubic with a cusp at its middle, halved there.
        let cusp = bezier(
            &[
                [0.0, 0.0, 0.0],
                [3.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [3.0, 0.0, 0.0],
            ],
            None,
        );
        let (l, r) = cusp.split(0.5).unwrap();
        let c = joined_pieces(&[unit(&l).unwrap(), unit(&r).unwrap()], GAP).unwrap();
        assert_eq!(inner(&c), [1.0]);
        assert_eq!(c.knot_vector().ends(), (0.0, 2.0));
        let on = line([3.0, 0.0, 0.0], [9.0, 0.0, 0.0]);
        let raised = joined_pieces(&[along([0.0, 1.0, 2.0, 3.0]), on.clone()], GAP).unwrap();
        assert_eq!(raised.degree(), 3);
        assert_eq!(
            joined_pieces(&[on.clone(), on], GAP),
            Err(LoftError::Refused(LoftRefusal::Gap {
                section: 0,
                curve: 0
            }))
        );
        assert!(matches!(
            joined_pieces(&[], GAP),
            Err(LoftError::Refused(LoftRefusal::Count { .. }))
        ));
    }

    /// An open section's corner ends a run even within one drawn curve, and a section with fewer
    /// runs has its longest cut in half.
    #[test]
    fn corners_cut_runs_and_fewer_runs_are_halved() {
        let corner = RunSection {
            pieces: vec![
                bezier(&[0.0, 1.0, 2.0, 3.0].map(|x| [x, 0.0, 0.0]), None),
                bezier(&[0.0, 1.0, 2.0, 3.0].map(|y| [3.0, y, 0.0]), None),
            ],
            joins: vec![false, true],
        };
        let smooth = RunSection {
            pieces: fit(&[[0.0, 0.0, 4.0], [2.0, 1.0, 4.0], [3.0, 3.0, 4.0]]),
            joins: vec![false, true],
        };
        let runs = section_runs(&[corner, smooth.clone()], false, GAP).unwrap();
        assert_eq!((runs[0].len(), runs[1].len()), (2, 2));
        assert_eq!(
            (runs[0][0].pieces.as_slice(), runs[0][0].given),
            (&[0][..], None)
        );
        assert_eq!(runs[0][0].curve.knots(), runs[1][0].curve.knots());
        for run in &runs[1] {
            assert_eq!(run.pieces, [0, 1]);
            assert!(strays(&smooth, run) < 1e-9);
        }
    }

    /// A rounded rectangle on the plane `x`, turned by `turn` in it: lines and quarter arcs, each
    /// drawn on its own.
    fn rounded(x: f64, w: f64, h: f64, r: f64, turn: f64) -> RunSection {
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        let p = |y: f64, z: f64| [x, c * y - s * z, s * y + c * z];
        let (a, b) = (w / 2.0, h / 2.0);
        each_its_own(vec![
            line(p(-a + r, -b), p(a - r, -b)),
            arc(p(a - r, -b + r), p(a - r, -b), p(a, -b + r)),
            line(p(a, -b + r), p(a, b - r)),
            arc(p(a - r, b - r), p(a, b - r), p(a - r, b)),
            line(p(a - r, b), p(-a + r, b)),
            arc(p(-a + r, b - r), p(-a + r, b), p(-a, b - r)),
            line(p(-a, b - r), p(-a, -b + r)),
            arc(p(-a + r, -b + r), p(-a, -b + r), p(-a + r, -b)),
        ])
    }

    /// A rational line far out whose homogeneous points are not its points times its weights to the
    /// bit: `3 C / 2 + d` over `3 / 2`, where the quotient rounds, `C = 2^40`, `d = 2^-12`. On `[0, 1]`, from
    /// there or from another range, it holds the same ones: made again they stand `2 d / 3` off.
    #[test]
    fn a_rational_curve_on_the_unit_range_keeps_its_homogeneous_points() {
        let (far, d) = (fmath::powi(2.0, 40), fmath::powi(2.0, -12));
        let x = 1.5 * far + d;
        assert_ne!((x / 1.5) * 1.5, x);
        let weighted = vec![[x, 0.0, 0.0], [x, 15.0, 0.0]];
        for (from, to) in [(0.0, 1.0), (-3.0, 5.0)] {
            let c = NurbsCurve::from_homogeneous(
                KnotVector::new(1, vec![from, from, to, to]).unwrap(),
                weighted.clone(),
                vec![1.5, 1.5],
            )
            .unwrap();
            let on = unit(&c).unwrap();
            assert_eq!(on.knots(), [0.0, 0.0, 1.0, 1.0]);
            assert_eq!(on.weighted_points(), Some(&weighted[..]));
            assert_eq!(on.weights(), c.weights());
        }
    }

    /// The review of the change to `unit`: a piece that is not clamped, its last span ending halfway
    /// between its last two control points because of a knot outside the domain, which comes to the
    /// domain's end on `[0, 1]`. Its run is the piece itself, still ending halfway; so too turned
    /// round, and where the last span is half a rounding of its end.
    #[test]
    fn a_piece_shaped_by_a_knot_outside_its_domain_keeps_its_ends() {
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
        ];
        let ulp = f64::EPSILON;
        for (from, last, next) in [(-1.0, ulp, ulp), (0.0, 0.5 * ulp, ulp)] {
            let h = 1.0 - last;
            let knots = [from, from, from, h, h, 1.0, 1.0 + next, 2.0];
            // The end by the basis: the last two points in the ratio of the span to the two spans.
            let share = last / (last + next);
            let end_at = Point3::new(3.0 + share, 0.0, 0.0);
            let there = curve(&knots, &points, None);
            for piece in [there.clone(), there.reversed()] {
                let turned = piece.points()[0] != points[0];
                let section = RunSection {
                    pieces: vec![piece.clone()],
                    joins: vec![false],
                };
                let runs = section_runs(&[section], false, GAP).unwrap();
                let run = &runs[0][0];
                assert_eq!(run.given, Some(0));
                assert_eq!(run.curve.domain(), Extent1d::new(0.0, 1.0).unwrap());
                // Where a curve ends, not its last points: it may still not be clamped.
                let ends = |c: &NurbsCurve<3>| {
                    let d = c.domain();
                    [(d.min(), Approach::Above), (d.max(), Approach::Below)]
                        .map(|(u, side)| Point3::from_array(c.point(u, side).unwrap()))
                };
                let got = ends(&run.curve);
                let mut want = [Point3::ORIGIN, end_at];
                if turned {
                    want.reverse();
                }
                for ((got, was), want) in got.iter().zip(ends(&piece)).zip(want) {
                    let off = got.distance(want).max(was.distance(want));
                    assert!(off < 1e-14, "{from}, turned {turned}: an end is {off} off");
                }
            }
        }
    }

    /// Rational sections whose weight falls to nothing past their domain, though it is at least 1/2
    /// on it: a Bezier span whose unused last knot is a rounding off its end, and a curve whose end
    /// a knot a rounding outside shapes, half way between its last two homogeneous points,
    /// `(3, 0, 0; 1)` and `(2, 0, 0; 1/2)`. Two of each share their knots on `[0, 1]`; so do they
    /// turned round.
    #[test]
    fn a_rational_section_is_taken_whatever_its_weight_outside_its_domain() {
        let ulp = f64::EPSILON;
        let own = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]];
        let bezier_span = curve(
            &[-1.0, -1.0, -1.0, 1.0, 1.0, 1.0 + ulp],
            &own,
            Some(&[1.0, 1.0, 0.5]),
        );
        let h = 1.0 - ulp;
        let shaped = curve(
            &[-1.0, -1.0, -1.0, h, h, 1.0, 1.0 + ulp, 2.0],
            &[own[0], own[1], own[2], [3.0, 0.0, 0.0], [4.0, 0.0, 0.0]],
            Some(&[1.0, 1.0, 1.0, 1.0, 0.5]),
        );
        for (c, far, weight) in [(bezier_span, 2.0, 0.5), (shaped, 10.0 / 3.0, 0.75)] {
            for turned in [false, true] {
                let c = if turned { c.reversed() } else { c.clone() };
                let column = unify_columns(&[vec![c.clone(), c.clone()]]).unwrap();
                let [one, two] = &column[0][..] else {
                    panic!("two curves were given");
                };
                assert_eq!(one, two);
                assert_eq!(one.domain(), Extent1d::new(0.0, 1.0).unwrap());
                // The knot after the end rounds onto it on `[0, 1]`, so the curve comes clamped.
                // Turned round it stands before 0, where it does not round: the curve stays as
                // given, and its end is read once it is clamped.
                assert_eq!(one.knot_vector().is_clamped(), !turned);
                let one = &one.clamped().unwrap();
                if c.points().len() == 3 {
                    assert_eq!((one.points(), one.weights()), (c.points(), c.weights()));
                }
                let (near_end, far_end) = if turned {
                    (End::End, End::Start)
                } else {
                    (End::Start, End::End)
                };
                assert_eq!(end(one, near_end), Point3::ORIGIN);
                let off = end(one, far_end).distance(Point3::new(far, 0.0, 0.0));
                assert!(off < 1e-14, "turned {turned}: {off} off");
                let w = one.weights().unwrap();
                let w = if turned { w[0] } else { w[w.len() - 1] };
                assert!((w - weight).abs() < 1e-15);
            }
        }
    }

    /// An end of weight `2^-40` that a knot a rounding outside the domain gives `e / (2 + e)`,
    /// `e = 2^-52`, of the point of weight 1 before it: it stands at `y = 1 / 8193`. As given and on
    /// `[0, 1]`, both ways round.
    #[test]
    fn a_light_point_keeps_its_heavy_neighbour_s_share_on_the_unit_range() {
        let light = fmath::powi(2.0, -40);
        let points = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]];
        let c = curve(
            &[-1.0, -1.0, -1.0, 1.0, 1.0 + f64::EPSILON, 2.0],
            &points,
            Some(&[1.0, 1.0, light]),
        );
        let want = Point3::new(16385.0 / 8193.0, 1.0 / 8193.0, 0.0);
        for (c, u, side) in [
            (c.clone(), 1.0, Approach::Below),
            (c.reversed(), -1.0, Approach::Above),
        ] {
            let on = unit(&c).unwrap();
            let v = if u > 0.0 { 1.0 } else { 0.0 };
            for (c, u) in [(&c, u), (&on, v)] {
                let got = Point3::from_array(c.point(u, side).unwrap());
                let off = got.distance(want);
                assert!(off < 1e-14, "at {u}: {off} off");
            }
        }
    }

    /// The same share at an inner knot, one rounding before the end of `[1, 4]`: there the curve stands
    /// at `b = 2^-51 / 3` of the point of weight 1 and the rest of the one of `2^-40`. That span's
    /// length rounds on `[0, 1]`, so its spans are taken apart and the point is a control point.
    #[test]
    fn a_light_point_keeps_its_heavy_neighbour_s_share_where_spans_are_taken_apart() {
        let (step, light) = (fmath::powi(2.0, -51), fmath::powi(2.0, -40));
        let mid = 4.0 - step;
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
        ];
        let c = curve(
            &[1.0, 1.0, 1.0, mid, 4.0, 4.0, 4.0],
            &points,
            Some(&[1.0, 1.0, light, light]),
        );
        let b = step / 3.0;
        let (heavy, rest) = (b, (1.0 - b) * light);
        let w = heavy + rest;
        let want = Point3::new((heavy + 2.0 * rest) / w, heavy / w, 0.0);
        let on = unit(&c).unwrap();
        let [inner] = inner(&on)[..] else {
            panic!("one inner knot");
        };
        assert_eq!(on.knot_vector().multiplicity(inner), 2);
        for (c, u) in [(&c, mid), (&on, inner)] {
            let off = at(c, u).distance(want);
            assert!(off < 1e-14, "at {u}: {off} off");
        }
    }

    /// Every joint of a line and an arc is tangent in each section, with a ratio of speeds of its
    /// own. The arcs take the lines' ratio at twice their degree, the lines stay as given, and no
    /// section moves.
    #[test]
    fn rounded_rectangles_of_other_radii_are_made_tangent_across_every_joint() {
        let sections = [
            rounded(0.0, 60.0, 40.0, 5.0, 0.0),
            rounded(60.0, 50.0, 50.0, 20.0, 0.35),
            rounded(120.0, 80.0, 30.0, 2.0, -0.2),
        ];
        assert!(disagreement(&as_given(&sections), &around(8)) > 0.1);
        let runs = section_runs(&sections, true, GAP).unwrap();
        let left = disagreement(&runs, &around(8));
        assert!(left < 1e-9, "{left}");
        for (given, runs) in sections.iter().zip(&runs) {
            assert_eq!(runs.len(), 8);
            for run in runs {
                let piece = &given.pieces[run.pieces[0]];
                if piece.degree() == 1 {
                    assert_eq!(run.given, run.pieces.first().copied());
                    assert_eq!(run.curve, unit(piece).unwrap());
                } else {
                    assert_eq!(run.curve.degree(), 4);
                }
                let off = strays(given, run);
                assert!(off < 1e-9, "a section moves by {off}");
            }
        }
    }

    /// A closed curve of six cubics through points of an ellipse, tangent at each, the derivative
    /// after joint `j` `ratio(j)` times the one before; each cubic drawn on its own.
    fn creased(a: f64, b: f64, z: f64, ratio: impl Fn(usize) -> f64) -> RunSection {
        let n = 6;
        let angle = |j: usize| TAU * (j % n) as f64 / n as f64;
        let point = |j| Point3::new(a * fmath::cos(angle(j)), b * fmath::sin(angle(j)), z);
        let tangent = |j| {
            let t = Vec3::new(-a * fmath::sin(angle(j)), b * fmath::cos(angle(j)), 0.0);
            t * (1.0 / t.length())
        };
        let before = |j: usize| point(j).distance(point(j + n - 1));
        let after = |j: usize| ratio(j % n) * before(j);
        let piece = |j: usize| {
            let points = [
                point(j),
                point(j) + tangent(j) * (after(j) / 3.0),
                point(j + 1) - tangent(j + 1) * (before(j + 1) / 3.0),
                point(j + 1),
            ];
            bezier(&points.map(Point3::to_array), None)
        };
        each_its_own((0..n).map(piece).collect())
    }

    /// Ratios 1e-7 apart agree already, and nothing is rebuilt. At 1e-5 the joints are matched, on
    /// breaks the column shares: no two control points come close.
    #[test]
    fn nearly_equal_ratios_are_left_or_matched_on_shared_breaks() {
        let pattern =
            |d: f64| move |j: usize| 1.0 + d * if j.is_multiple_of(2) { 1.0 } else { -0.5 };
        for (d, matched) in [(1e-7, false), (1e-5, true)] {
            let sections = [
                creased(15.0, 10.0, 0.0, pattern(0.0)),
                creased(20.0, 12.0, 10.0, pattern(d)),
            ];
            let runs = section_runs(&sections, true, GAP).unwrap();
            if !matched {
                assert_eq!(runs, as_given(&sections), "{d}");
                continue;
            }
            assert!(runs.iter().flatten().all(|r| r.curve.degree() == 6));
            assert!(disagreement(&runs, &around(6)) < 1e-9);
            let least = runs
                .iter()
                .flatten()
                .flat_map(|r| r.curve.points().windows(2))
                .map(|w| Point3::from_array(w[0]).distance(Point3::from_array(w[1])))
                .fold(f64::INFINITY, f64::min);
            assert!(least > 0.1, "control points {least} mm apart");
        }
    }

    /// A conic of middle weight 10 between lines cannot be given a still weight (its `D` would pass
    /// zero): it stays as given. The arc further on is matched all the same.
    #[test]
    fn a_joint_that_cannot_be_matched_is_left_and_the_others_are_not() {
        let section = |z: f64, a: f64, r: f64, b: f64, big: f64| {
            let p = |x: f64, y: f64| [x, y, z];
            let conic = [p(0.0, 0.0), p(r, 0.0), p(r, r)];
            each_its_own(vec![
                line(p(-a, 0.0), p(0.0, 0.0)),
                bezier(&conic, Some(&[1.0, 10.0, 1.0])),
                line(p(r, r), p(r, r + b)),
                arc(p(r - big, r + b), p(r, r + b), p(r - big, r + b + big)),
                line(p(r - big, r + b + big), p(r - big - a, r + b + big)),
            ])
        };
        let sections = [
            section(0.0, 10.0, 4.0, 8.0, 5.0),
            section(20.0, 15.0, 6.0, 5.0, 12.0),
            section(40.0, 8.0, 3.0, 12.0, 7.0),
        ];
        let runs = section_runs(&sections, false, GAP).unwrap();
        for (given, runs) in sections.iter().zip(&runs) {
            assert_eq!(runs[1].given, Some(1), "the conic is left as given");
            assert_eq!(runs[1].curve, unit(&given.pieces[1]).unwrap());
            assert_eq!(runs[3].curve.degree(), 4, "the arc is matched");
        }
        let left = disagreement(&runs, &[(2, 3), (3, 4)]);
        assert!(left < 1e-9, "{left}");
    }

    /// An ellipse's quarters, drawn as one curve, beside a cubic circle's: the skin's rows would
    /// crease at the quarters, where the ellipse's weight turns, so the spans beside them are given
    /// a still weight there. Scaled copies of one ellipse turn alike and are left.
    #[test]
    fn a_rational_runs_own_joints_are_smoothed_unless_the_sections_turn_alike() {
        let w = FRAC_1_SQRT_2;
        let ellipse = |a: f64, b: f64, z: f64| {
            let corner = [
                [a, 0.0],
                [a, b],
                [0.0, b],
                [-a, b],
                [-a, 0.0],
                [-a, -b],
                [0.0, -b],
                [a, -b],
            ];
            let p = |k: usize| [corner[k % 8][0], corner[k % 8][1], z];
            let quarter = |k: usize| {
                bezier(
                    &[p(2 * k), p(2 * k + 1), p(2 * k + 2)],
                    Some(&[1.0, w, 1.0]),
                )
            };
            RunSection {
                pieces: (0..4).map(quarter).collect(),
                joins: vec![true; 4],
            }
        };
        let alike = [ellipse(3.0, 2.0, 0.0), ellipse(6.0, 4.0, 5.0)];
        let runs = section_runs(&alike, true, GAP).unwrap();
        assert!(
            runs.iter()
                .all(|r| r.len() == 1 && r[0].curve.degree() == 2)
        );
        let mut other = creased(5.0, 5.0, 5.0, |_| 1.0);
        other.joins = vec![true; 6];
        let mixed = [ellipse(3.0, 2.0, 0.0), other];
        let runs = section_runs(&mixed, true, GAP).unwrap();
        let c = &runs[0][0].curve;
        assert!(strays(&mixed[0], &runs[0][0]) < 1e-9);
        // The weight's rate either side of each quarter.
        let (p, weights) = (c.degree(), c.weights().unwrap());
        let quarters: Vec<f64> = (1..4).map(|k| f64::from(k) / 4.0).collect();
        for &u in &quarters {
            let (a, b) = c.split(u).unwrap();
            let (before, after) = (leaving(&a, End::End).1, leaving(&b, End::Start).1);
            assert!(
                (after - before).abs() < 1e-6,
                "{before} {after} at {u}: {p} {weights:?}"
            );
        }
    }
}
