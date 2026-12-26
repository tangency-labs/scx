// Written for solidcorex. Apache-2.0.
//! Control lines that turn back on themselves by no more than the allowance, taken out (the
//! pin's `topology::unfold_line`, `unfolded_curve` and `unfolded_surface`, #19471).
//!
//! An exporter's refinement can leave a spline's control polygon, or a row or column of its
//! net, stepping back on itself by a fraction of the file's uncertainty. The body check reads
//! such a net as folding (test 5, [`scx_surface::nurbs_health`]'s `Flaw::Folds`), and a curve
//! whose polygon runs out of its first point the wrong way stops and turns there. The reader
//! takes the wiggle out before anything is measured on the curve or surface:
//!
//! - a step that turns back by more than the check's 170 degrees on the last step that had a
//!   direction ([`step_turns_back`], [`step_has_direction`]), no longer than the allowance and
//!   shorter than that step, is a wiggle. Inside the line its inner end is moved onto its
//!   start; where it reaches the line's last point, every point from the end of the last
//!   forward step to the one before the last is moved onto the last;
//! - a run out of the first point, no longer than the allowance, that the next step turns back
//!   on and carries past the first point by more than the run, is turned the way the line goes:
//!   each of its points mirrored through the first point. The steps keep their lengths, so the
//!   curve keeps its speed at its start and leaves it the way it goes on.
//!
//! The ends never move. Each point keeps its weight, and a move is made only when it leaves the
//! point within the allowance of where the file has it, so (weights being positive, every point
//! of the curve or surface a convex combination of its control points) the shape moves by at
//! most the farthest any control point moved, the bound [`surface`] returns.

use std::ops::RangeInclusive;

use scx_curve::CurveError;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{NurbsCurve, NurbsError};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{SurfaceError, step_has_direction, step_rounding, step_turns_back};

use super::{NotMade, curve_err, surface_err};

/// The line `line` (its points as `original` has them, before any move) with its steps that
/// turn back by no more than `tol` (mm) taken out (see the module docs). A line not the length
/// of `original` is left as it is.
fn unfold_line(line: &mut [Point3], original: &[Point3], tol: f64) {
    if line.len() != original.len() {
        return;
    }
    let within = |i: usize, p: Point3| original.get(i).is_some_and(|o| o.distance(p) <= tol);
    let last = line.len().saturating_sub(1);
    // The last step that had a direction, and the index of the point it ended at.
    let mut before: Option<(Vec3, usize)> = None;
    // No step with a direction has turned back yet: the line is on its run out of its first
    // point.
    let mut running_out = true;
    for k in 0..last {
        let (Some(&a), Some(&b)) = (line.get(k), line.get(k + 1)) else {
            break;
        };
        // A step within the rounding of its two points carries no direction, as the check
        // takes it.
        if !step_has_direction(a, b) {
            continue;
        }
        let step = b - a;
        let back = before.filter(|&(d, _)| step_turns_back(d, step));
        // Back on the step before it, and shorter than that step: a wiggle on the way, not the
        // polygon running back (a curve that turns round, or one written back and forth).
        let turn = back.filter(|&(d, _)| step.length() <= tol && step.length() < d.length());
        if let Some((_, from)) = turn {
            // The points that move, and where to.
            let (run, onto): (RangeInclusive<usize>, Point3) = if k + 1 < last {
                (k + 1..=k + 1, a)
            } else {
                (from..=k, b)
            };
            if run.clone().all(|i| within(i, onto)) {
                for i in run {
                    if let Some(p) = line.get_mut(i) {
                        *p = onto;
                    }
                }
                continue;
            }
        }
        // Back past the first point, farther than the run out of it went: the run is the
        // wiggle, and is turned the way the line goes.
        if running_out
            && back.is_some()
            && let Some(&first) = line.first()
        {
            let run = first.distance(a);
            let mirror = |p: Point3| first + (first - p);
            let run_points = line.get(1..=k).map_or_default(<[Point3]>::to_vec);
            if run <= tol
                && first.distance(b) > run
                && run_points.len() == k
                && run_points
                    .iter()
                    .zip(1..)
                    .all(|(&p, i)| within(i, mirror(p)))
            {
                for (p, i) in run_points.into_iter().zip(1..) {
                    if let Some(q) = line.get_mut(i) {
                        *q = mirror(p);
                    }
                }
                before = Some((b - mirror(a), k + 1));
                running_out = false;
                continue;
            }
        }
        running_out &= back.is_none();
        before = Some((step, k + 1));
    }
    straighten_brackets(line, original, tol);
}

/// Whether `n`'s control polygon turns back on itself anywhere, by however little: where it does
/// not, [`curve`] leaves it as it is at every allowance.
pub(crate) fn turns_back(n: &NurbsCurve<3>) -> bool {
    let line: Vec<Point3> = n.points().iter().map(|&p| Point3::from(p)).collect();
    first_turn_back(&line, 0).is_some()
}

/// The widest bracket [`straighten_brackets`] tries, in steps (the pin's `MAX_BRACKET_WIDTH`).
const MAX_BRACKET_WIDTH: usize = 32;
/// The most brackets [`straighten_brackets`] tries over one line (the pin's
/// `MAX_BRACKET_CHECKS`): a line with more zigzags than this keeps the rest as the file has them.
const MAX_BRACKET_CHECKS: usize = 512;

/// The first step of `line`, at index `min_k` or after, that turns back on the last step
/// before it that had a direction (the pin's `step_turns_back_from`).
struct TurnBack {
    /// The index of the point the step before it ended at.
    from: usize,
    /// The step's index: it runs from point `k` to `k + 1`.
    k: usize,
    /// The length of the step before it.
    before: f64,
    /// The step's own length.
    length: f64,
    /// Whether the step before it is the line's first step with a direction (the run out of
    /// its first point).
    after_first: bool,
}

fn first_turn_back(line: &[Point3], min_k: usize) -> Option<TurnBack> {
    let mut before: Option<(Vec3, usize)> = None;
    let mut steps = 0usize;
    for (k, pair) in line.windows(2).enumerate() {
        let &[a, b] = pair else { break };
        if !step_has_direction(a, b) {
            continue;
        }
        let step = b - a;
        if k >= min_k
            && let Some((d, from)) = before.filter(|&(d, _)| step_turns_back(d, step))
        {
            return Some(TurnBack {
                from,
                k,
                before: d.length(),
                length: step.length(),
                after_first: steps <= 1,
            });
        }
        before = Some((step, k + 1));
        steps += 1;
    }
    None
}

/// The pin's pass for what [`unfold_line`]'s walk leaves (#25890): a step that still turns
/// back (an out-and-back of equal steps, or a zigzag whose step back is longer than the step
/// before it) is straightened on the narrowest bracket `[lo, hi]` round it, nearest the turn,
/// whose points moved onto the chord from `lo` to `hi` each stay within `tol` of where the
/// file has them and leave no step from `lo` to `hi` that turns back. Both ends of the bracket
/// stay. A first step back that carries the line past its first point by more than the run
/// out is the walk's own (the run is mirrored there or left as it is), and is passed over.
///
/// The brackets are tried narrowest first; the first that holds is the answer (the result is
/// defined as that bracket, not a retry after a refusal). The search stops after
/// [`MAX_BRACKET_CHECKS`] brackets of at most [`MAX_BRACKET_WIDTH`] steps, as the pin's does.
// perf: at most MAX_BRACKET_CHECKS brackets of up to MAX_BRACKET_WIDTH points each per line,
// a cost a line pays only once a step still turns back after the walk (#25890's pass).
fn straighten_brackets(line: &mut [Point3], original: &[Point3], tol: f64) {
    let within = |i: usize, p: Point3| original.get(i).is_some_and(|o| o.distance(p) <= tol);
    let last = line.len().saturating_sub(1);
    let mut patch: Vec<Point3> = Vec::new();
    let mut checks = 0usize;
    let mut min_k = 0;
    while checks < MAX_BRACKET_CHECKS
        && let Some(turn) = first_turn_back(line, min_k)
    {
        let TurnBack { from, k, .. } = turn;
        if turn.after_first && turn.length > turn.before {
            min_k = k + 1;
            continue;
        }
        let lo_turn = from.saturating_sub(1);
        let narrowest = k + 1 - lo_turn;
        let mut solved = false;
        'widths: for w in narrowest..=last.min(MAX_BRACKET_WIDTH) {
            let lo_min = (k + 1).saturating_sub(w);
            let lo_max = lo_turn.min(last.saturating_sub(w));
            for lo in (lo_min..=lo_max).rev() {
                if checks >= MAX_BRACKET_CHECKS {
                    break 'widths;
                }
                checks += 1;
                if bracket_holds(line, lo, lo + w, min_k, &within, &mut patch) {
                    if let Some(dst) = line.get_mut(lo + 1..lo + w) {
                        dst.copy_from_slice(&patch);
                    }
                    solved = true;
                    break 'widths;
                }
            }
        }
        if !solved {
            min_k = k + 1;
        }
    }
}

/// Whether the points of `line` strictly inside `[lo, hi]`, moved onto the chord from `lo` to
/// `hi` (onto `lo` where the two ends lie within the rounding of the bracket's steps), each
/// stay within the allowance (`within`) and leave no step from `lo` to `hi` turning back from
/// `min_k` on; `patch` gets the moved points.
fn bracket_holds(
    line: &[Point3],
    lo: usize,
    hi: usize,
    min_k: usize,
    within: &impl Fn(usize, Point3) -> bool,
    patch: &mut Vec<Point3>,
) -> bool {
    let (Some(&p_lo), Some(&p_hi)) = (line.get(lo), line.get(hi)) else {
        return false;
    };
    let w = hi - lo;
    // The pin's `4 w` roundings of the bracket's ends: the chord has no direction.
    let wf = w as f64;
    let collapsed = p_lo.distance(p_hi) <= wf * 4.0 * step_rounding(p_lo, p_hi);
    patch.clear();
    for i in lo + 1..hi {
        let q = if collapsed {
            p_lo
        } else {
            p_lo + (p_hi - p_lo) * ((i - lo) as f64 / wf)
        };
        if !within(i, q) {
            return false;
        }
        patch.push(q);
    }
    let at = |i: usize| {
        if i > lo && i < hi {
            patch.get(i - lo - 1).copied()
        } else {
            line.get(i).copied()
        }
    };
    // The last step with a direction that ends at or before `lo`.
    let mut before = line
        .get(..=lo)
        .unwrap_or_default()
        .windows(2)
        .rev()
        .find_map(|p| match *p {
            [a, b] if step_has_direction(a, b) => Some(b - a),
            _ => None,
        });
    let last = line.len().saturating_sub(1);
    for i in lo..=hi.min(last.saturating_sub(1)) {
        let (Some(a), Some(b)) = (at(i), at(i + 1)) else {
            return false;
        };
        if !step_has_direction(a, b) {
            continue;
        }
        let step = b - a;
        if i >= min_k && before.is_some_and(|d| step_turns_back(d, step)) {
            return false;
        }
        before = Some(step);
    }
    true
}

/// The farthest any point of `line` lies from its place in `original`, and whether any moved.
fn moved(line: &[Point3], original: &[Point3]) -> Option<f64> {
    line.iter()
        .zip(original)
        .filter(|(a, b)| a != b)
        .map(|(a, b)| a.distance(*b))
        .reduce(f64::max)
}

/// The spline curve `n` with its control polygon's steps that turn back by no more than
/// `tol` taken out ([`unfold_line`]), or `None` where none does. Its ends stay where they
/// are, its knots and weights are its own.
///
/// # Errors
///
/// The curve's own refusal of its moved points (none is expected: every point is one of the
/// file's or a mirror of one through another).
pub(crate) fn curve(n: &NurbsCurve<3>, tol: Length) -> Result<Option<NurbsCurve<3>>, NotMade> {
    let original: Vec<Point3> = n.points().iter().map(|&p| Point3::from(p)).collect();
    let mut line = original.clone();
    unfold_line(&mut line, &original, tol.mm());
    if moved(&line, &original).is_none() {
        return Ok(None);
    }
    let points = line.iter().map(|p| [p.x, p.y, p.z]).collect();
    NurbsCurve::new(
        n.knot_vector().clone(),
        points,
        n.weights().map(<[f64]>::to_vec),
    )
    .map(Some)
    .map_err(|e: NurbsError| curve_err(CurveError::Nurbs(e)))
}

/// The spline surface `n` with each control row, then each column, unfolded as a curve's
/// polygon is ([`unfold_line`]), every move bounded against the net as the file wrote it (so a
/// point its row and its column both move stays within `tol` of its place), with the
/// farthest any control point moved: the most the surface moves. `None` where nothing moved.
///
/// # Errors
///
/// The surface's own refusal of its moved net (none is expected, as for [`curve`]).
pub(crate) fn surface(
    n: &NurbsSurface<3>,
    tol: Length,
) -> Result<Option<(NurbsSurface<3>, Length)>, NotMade> {
    let tol = tol.mm();
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let original: Vec<Point3> = net.points().iter().map(|&p| Point3::from(p)).collect();
    let mut grid = original.clone();
    for i in 0..rows {
        let span = i * cols..(i + 1) * cols;
        if let (Some(row), Some(was)) = (grid.get_mut(span.clone()), original.get(span)) {
            unfold_line(row, was, tol);
        }
    }
    let column = |g: &[Point3], j: usize| -> Vec<Point3> {
        (0..rows)
            .filter_map(|i| g.get(i * cols + j).copied())
            .collect()
    };
    for j in 0..cols {
        let (mut line, was) = (column(&grid, j), column(&original, j));
        unfold_line(&mut line, &was, tol);
        for (i, p) in line.into_iter().enumerate() {
            if let Some(q) = grid.get_mut(i * cols + j) {
                *q = p;
            }
        }
    }
    let Some(far) = moved(&grid, &original) else {
        return Ok(None);
    };
    let bad = |e| surface_err(SurfaceError::Nurbs(e));
    let points =
        Net::new(rows, cols, grid.iter().map(|p| [p.x, p.y, p.z]).collect()).map_err(bad)?;
    let unfolded = n.with_points(points).map_err(bad)?.with_periods();
    Ok(Some((unfolded, Length::from_mm(far))))
}

#[cfg(test)]
mod tests;
