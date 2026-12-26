// Written for solidcorex. Apache-2.0.
//! A surface refitted to new degrees with spans of one length over its own box, and the
//! boundary rows of its net such a refit holds exactly (the pin's kernel
//! `nurbs::srf_rebuild`, PF4576).
//!
//! [`refit`] is the least-squares fit through the boundary rows of The NURBS Book §9.4.3,
//! made separable ([`least_squares_on`]): the surface is sampled at even steps of each
//! parameter, four samples per control point each way and one more, on knots the caller
//! plans ([`refit_knots`] gives spans of one length; a multi-face rebuild moves them onto a
//! held row's own or a neighbour's, within rounding). The fit reproduces constants, so a side
//! the surface closes to one point (a pole: its boundary row the very same numbers) is that
//! point in the refit too, exactly. The fit is polynomial whatever the surface is: a rational
//! surface is sampled at its points. How close the fit is, is not claimed here: a caller
//! certifies it ([`NurbsSurface::distance_within`]).
//!
//! [`held_row`] answers whether a boundary row of the surface lies in the space of a refit
//! along that side, and gives it there: the row raised to the refit's degree and refined to
//! its knots, exactly, when its knots are a part of the refit's. Whether they are is read
//! from the knots alone, before anything is raised, and only the row is raised (as a curve
//! of its own: each line of a net is raised and refined on its own). A refit that takes that
//! row for its boundary leaves the boundary where it was. A rational surface's row is a
//! polynomial curve on the very same numbers only where every weight along it is exactly 1: such
//! a row is held, any other is not.
//!
//! [`knots_onto`] carries one knot vector onto another domain affinely, so two faces sharing
//! an edge can take one knot vector along it; [`knots_match`] says whether two already agree.
//!
//! | solidcore at the pin (`nurbs::srf_rebuild`) | here |
//! |---|---|
//! | `refit_count`, `refit_samples`, `refit_budget` | the same names |
//! | `uniform_on` (`InvalidInput` for a narrow domain) | [`uniform_on`], `None` |
//! | `refit_knots` | [`refit_knots`] (clamped knots are the caller's check) |
//! | `refit` (fits on uniform knots; a caller installs its planned knots after) | [`refit`] on the planned knots themselves: the same knots to rounding, the fit made on them |
//! | `exact_poles` | private `exact_poles` |
//! | `held_row`, `inner`, `placement_slack`, `rounded_slots` | the same names; `weights_one` is private `row_is_polynomial` |
//! | `boundary_strip` (a one-span strip of the row, raised and refined) | the row as a curve of its own, raised and refined |
//! | `knots_onto`, `knots_match` (`InvalidInput` for other lengths) | the same names, `None` / `false` |
//! | `certificate_points`, `refit_certificate` | none: [`NurbsSurface::distance`] reads its patches one at a time, so a bound's memory does not grow with the patches |

use std::collections::BTreeMap;

use scx_num::math::EFF_ZERO_PARAM;
use scx_nurbs::{Approach, KnotVector, MAX_DEGREE, NurbsCurve};

use crate::fit::{SurfaceFitError, least_squares_on};
use crate::{Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result, SideOrigin};

/// The most control points a refit makes along one direction (the pin's `MAX_COUNT`).
pub const MAX_COUNT: usize = 4096;

/// The control points a refit of `degree` with `spans` spans makes along one direction,
/// `spans + degree`; `None` for a degree of 0 or past [`MAX_DEGREE`], no spans, or a count
/// past [`MAX_COUNT`].
#[must_use]
pub fn refit_count(degree: usize, spans: usize) -> Option<usize> {
    if degree == 0 || degree > MAX_DEGREE || spans == 0 {
        return None;
    }
    spans
        .checked_add(degree)
        .filter(|c| (2..=MAX_COUNT).contains(c))
}

/// The samples a refit of `count` control points takes along one direction: four per control
/// point and one more; `None` past `usize`.
#[must_use]
pub fn refit_samples(count: usize) -> Option<usize> {
    count.checked_mul(4)?.checked_add(1)
}

/// The samples [`refit`] takes for `degree` (u, v) with `spans` (u, v) spans, rows times
/// columns; `None` where [`refit_count`] refuses either way, or past `usize`.
#[must_use]
pub fn refit_budget(degree: [usize; 2], spans: [usize; 2]) -> Option<usize> {
    let [du, dv] = degree;
    let [su, sv] = spans;
    let rows = refit_samples(refit_count(du, su)?)?;
    let columns = refit_samples(refit_count(dv, sv)?)?;
    rows.checked_mul(columns)
}

/// The clamped knot vector of `count` control points of `degree`, its spans of one length, on
/// `[a, b]`: the ends exactly `a` and `b`, each inner knot `a + (b - a) i / spans`. `None` for
/// fewer points than `degree + 1`, ends not finite or not rising, or knots that do not rise
/// once placed (a domain too narrow for the count).
#[must_use]
pub fn uniform_on(count: usize, degree: usize, [a, b]: [f64; 2]) -> Option<Vec<f64>> {
    if !(a.is_finite() && b.is_finite() && a < b) || count <= degree {
        return None;
    }
    let length = b - a;
    if !length.is_finite() {
        return None;
    }
    let spans = count - degree;
    let mut out = vec![a; degree + 1];
    for i in 1..spans {
        let x = a + length * (i as f64 / spans as f64);
        if out.last().is_none_or(|&y| x <= y) || x >= b {
            return None;
        }
        out.push(x);
    }
    out.extend(core::iter::repeat_n(b, degree + 1));
    Some(out)
}

/// The domain `[first, last]` of a knot vector given as its knots.
fn ends(knots: &[f64]) -> Option<[f64; 2]> {
    Some([*knots.first()?, *knots.last()?])
}

/// The knots a refit of `s` to `degree` with `spans` spans is made on: each way, spans of one
/// length over `s`'s own domain ([`uniform_on`]). `None` where [`refit_count`] refuses either
/// way or [`uniform_on`] cannot place them.
#[must_use]
pub fn refit_knots<const D: usize>(
    s: &NurbsSurface<D>,
    degree: [usize; 2],
    spans: [usize; 2],
) -> Option<[Vec<f64>; 2]> {
    let [du, dv] = degree;
    let [su, sv] = spans;
    let (nu, nv) = (refit_count(du, su)?, refit_count(dv, sv)?);
    let on = |axis: ParamAxis| {
        let (a, b) = s.knot_vector(axis).ends();
        [a, b]
    };
    Some([
        uniform_on(nu, du, on(ParamAxis::U))?,
        uniform_on(nv, dv, on(ParamAxis::V))?,
    ])
}

/// `s` refitted on the clamped knots `knots` (u, v; on `s`'s own domain): the least-squares
/// fit through its boundary rows of its samples at even steps of each parameter, four per
/// control point each way and one more (module docs). A side `s` closes to one point is that
/// point exactly. `None` for more samples than `max_samples`, or knots off `s`'s domain.
///
/// # Errors
///
/// Those of the fit; the evaluation's as [`SurfaceFitError::Surface`].
pub fn refit<const D: usize>(
    s: &NurbsSurface<D>,
    knots: [&KnotVector; 2],
    max_samples: usize,
) -> core::result::Result<Option<NurbsSurface<D>>, SurfaceFitError> {
    let surface = SurfaceFitError::Surface;
    let [ku, kv] = knots;
    let (u0, u1) = s.knot_vector(ParamAxis::U).ends();
    let (v0, v1) = s.knot_vector(ParamAxis::V).ends();
    if ku.ends() != (u0, u1) || kv.ends() != (v0, v1) {
        return Ok(None);
    }
    let (Some(su), Some(sv)) = (
        refit_samples(ku.point_count()),
        refit_samples(kv.point_count()),
    ) else {
        return Ok(None);
    };
    if su.checked_mul(sv).is_none_or(|n| n > max_samples) {
        return Ok(None);
    }
    let even = |a: f64, b: f64, n: usize| -> Vec<f64> {
        let last = n - 1;
        (0..n)
            .map(|i| {
                if i == last {
                    b
                } else {
                    a + (b - a) * (i as f64 / last as f64)
                }
            })
            .collect()
    };
    let (pu, pv) = (even(u0, u1, su), even(v0, v1, sv));
    let side = |t: f64, lo: f64| {
        if t == lo {
            Approach::Above
        } else {
            Approach::Below
        }
    };
    let mut grid = Vec::with_capacity(su * sv);
    for &u in &pu {
        for &v in &pv {
            grid.push(
                s.point([u, v], [side(u, u0), side(v, v0)])
                    .map_err(surface)?,
            );
        }
    }
    let grid = Net::new(su, sv, grid).map_err(surface)?;
    // `s` again, near it: a side that was a point only by estimate is one still, whatever the fit rounds to
    let fit = least_squares_on(&grid, ku, kv, &pu, &pv)?
        .with_side_origins(s.side_origins().map(SideOrigin::older));
    // a side the surface closes to one point stays one point: the fit of its constant
    // samples is that point only to rounding
    let mut points = fit.points().clone();
    let (rows, cols) = (points.nrows(), points.ncols());
    let mut poled = false;
    for side in Boundary::ALL {
        let Some(p) = exact_pole(s, side) else {
            continue;
        };
        for k in 0..row_length(side, rows, cols) {
            let (i, j) = at(side, k, rows, cols);
            if let Some(q) = points.row_mut(i).and_then(|r| r.get_mut(j)) {
                *q = p;
                poled = true;
            }
        }
    }
    Ok(Some(if poled {
        fit.with_points(points).map_err(surface)?
    } else {
        fit
    }))
}

/// The point side `side` of `s` closes to: where every control point of its boundary row is
/// the very same numbers, not within a tolerance (the pin's `exact_poles`). A rational
/// surface's points are held without their weights, so its row closed to one point is one point
/// whatever the weights along it.
fn exact_pole<const D: usize>(s: &NurbsSurface<D>, side: Boundary) -> Option<[f64; D]> {
    let row = row_of(s.points(), side);
    let first = *row.first()?;
    row.iter().all(|&p| p == first).then_some(first)
}

/// Whether the boundary row of `s` along `side` is the polynomial curve on its points: no
/// weights, or each of them along the row exactly 1 (the pin's `weights_one`).
fn row_is_polynomial<const D: usize>(s: &NurbsSurface<D>, side: Boundary) -> bool {
    s.weights()
        .is_none_or(|w| row_of(w, side).iter().all(|&x| x == 1.0))
}

/// The points along side `side` of a `rows` by `cols` net.
const fn row_length(side: Boundary, rows: usize, cols: usize) -> usize {
    match side {
        Boundary::UMin | Boundary::UMax => cols,
        Boundary::VMin | Boundary::VMax => rows,
    }
}

/// The net index of the `k`-th point of side `side`'s row of a `rows` by `cols` net, in the
/// order of the other parameter.
#[must_use]
pub const fn at(side: Boundary, k: usize, rows: usize, cols: usize) -> (usize, usize) {
    match side {
        Boundary::UMin => (0, k),
        Boundary::UMax => (rows.saturating_sub(1), k),
        Boundary::VMin => (k, 0),
        Boundary::VMax => (k, cols.saturating_sub(1)),
    }
}

/// The boundary row of `net` along `side`, in the order of the other parameter (the pin's
/// `row_of`).
#[must_use]
pub fn row_of<P: Copy>(net: &Net<P>, side: Boundary) -> Vec<P> {
    let (rows, cols) = (net.nrows(), net.ncols());
    (0..row_length(side, rows, cols))
        .filter_map(|k| {
            let (i, j) = at(side, k, rows, cols);
            net.get(i, j).copied()
        })
        .collect()
}

/// Each distinct value of `knots` strictly inside its ends, with how often it is there.
fn inner(knots: &[f64]) -> Vec<(f64, usize)> {
    let Some([a, b]) = ends(knots) else {
        return Vec::new();
    };
    let mut out: Vec<(f64, usize)> = Vec::new();
    for &k in knots.iter().filter(|&&k| k > a && k < b) {
        match out.last_mut() {
            Some((x, m)) if *x == k => *m = m.saturating_add(1),
            _ => out.push((k, 1)),
        }
    }
    out
}

/// The rounding allowed in placing a knot on the domain from `a` to `b`: eight units in the
/// last place of its largest end, or of its length where that is larger (the pin's
/// `placement_slack`). A knot within it of another is the same knot placed twice.
fn placement_slack(a: f64, b: f64) -> f64 {
    8.0 * f64::EPSILON * a.abs().max(b.abs()).max(b - a)
}

/// A boundary row of a surface in a refit's space ([`held_row`]): its control points and the
/// knots they are on.
#[derive(Clone, Debug, PartialEq)]
pub struct HeldRow<const D: usize> {
    /// The control points, in the order of the other parameter ([`row_of`]).
    pub points: Vec<[f64; D]>,
    /// The knots along the row: the space's, with each of the surface's own knots at its own
    /// value where it matched one of the space's within the placement's rounding.
    pub knots: Vec<f64>,
}

/// The boundary row of `s` along `side` in the space of `degree` on `knots` (a clamped knot
/// vector along that side, on the same domain), when that space holds it: the row raised to
/// `degree` and refined to `knots` exactly (the pin's `held_row`). Whether the space holds it
/// is decided from the knots alone (raising a degree by `t` adds `t` to each interior knot's
/// multiplicity) before anything is raised. A knot of `s` counts as one of `knots` within the
/// rounding of placing it (eight units in the last place of the domain's largest end); its
/// own value is kept, so the row is `s`'s boundary exactly on the knots returned with it. A
/// caller installs the row on those knots, never on `knots`. `None` when the space does not
/// hold the row: a weight along it other than exactly 1, a degree of `s` above `degree`, other ends, a knot of
/// `s` that `knots` lacks, or one more often in `s` once raised than in `knots`.
///
/// # Errors
///
/// [`NurbsSurfaceError::Edit`] for an elevation or insertion the row's curve refuses.
pub fn held_row<const D: usize>(
    s: &NurbsSurface<D>,
    side: Boundary,
    degree: usize,
    knots: &[f64],
) -> Result<Option<HeldRow<D>>> {
    if !row_is_polynomial(s, side) {
        return Ok(None);
    }
    let axis = side.along();
    let own_degree = s.degree(axis);
    if own_degree > degree {
        return Ok(None);
    }
    let raise = degree - own_degree;
    let own_knots = s.knots(axis);
    let Some([a, b]) = ends(knots) else {
        return Ok(None);
    };
    if ends(own_knots) != Some([a, b]) {
        return Ok(None);
    }
    let slack = placement_slack(a, b);
    let own: Vec<(f64, usize)> = inner(own_knots)
        .into_iter()
        .map(|(x, m)| (x, m.saturating_add(raise)))
        .collect();
    let target = inner(knots);
    // each own knot must be a target knot at least as often: an exact match first, then one
    // within the slack in knot order, each target knot taken by one own knot only
    let mut matched: Vec<Option<(f64, usize)>> = vec![None; target.len()];
    let mut rounded: Vec<(f64, usize)> = Vec::new();
    for &(x, m) in &own {
        match target.iter().position(|&(y, _)| y == x) {
            Some(at) => {
                let (Some(&(_, wanted)), Some(slot)) = (target.get(at), matched.get_mut(at)) else {
                    return Ok(None);
                };
                if m > wanted {
                    return Ok(None);
                }
                *slot = Some((x, m));
            }
            None => rounded.push((x, m)),
        }
    }
    let Some(taken) = rounded_slots(&target, &matched, &rounded, slack, a) else {
        return Ok(None);
    };
    for (at, x) in taken.into_iter().zip(rounded) {
        let Some(slot) = matched.get_mut(at) else {
            return Ok(None);
        };
        *slot = Some(x);
    }
    // the own values kept in place must still rise with the target's
    let placed: Vec<f64> = target
        .iter()
        .zip(&matched)
        .map(|(&(y, _), found)| found.map_or(y, |(x, _)| x))
        .collect();
    if placed.windows(2).any(|w| matches!(w, [p, q] if p >= q)) {
        return Ok(None);
    }
    // the knots to insert: what each target knot lacks, at the own value where there is one
    let mut insert: Vec<(f64, usize)> = Vec::new();
    for (&(y, wanted), found) in target.iter().zip(&matched) {
        let (value, have) = found.unwrap_or((y, 0));
        if wanted > have {
            insert.push((value, wanted - have));
        }
    }
    // the space holds the row: raise and refine the row alone
    let edit = |cause| NurbsSurfaceError::Edit { axis, cause };
    let own_vector = s.knot_vector(axis).clone();
    let mut row = NurbsCurve::new(own_vector, row_of(s.points(), side), None).map_err(edit)?;
    if raise > 0 {
        row = row.elevate(raise).map_err(edit)?;
    }
    for (value, times) in insert {
        row = row.insert_knot(value, times).map_err(edit)?;
    }
    let count = knots.len().saturating_sub(degree.saturating_add(1));
    if row.points().len() != count || row.knots().len() != knots.len() {
        return Err(NurbsSurfaceError::Defect {
            why: "a refined row of another length than its knots",
        });
    }
    Ok(Some(HeldRow {
        points: row.points().to_vec(),
        knots: row.knots().to_vec(),
    }))
}

/// The target slots the rounded own knots `own` take ([`held_row`]), one each, in order, so
/// that own knot `j` is within `slack` of its slot's value, the slot wants it at least as
/// often as it is there, the slot is not one an exact match holds already (`fixed`), and the
/// knots placed rise from `start` (the pin's `rounded_slots`). `None` where no such slots
/// exist.
///
/// A walk of the slots in order, each state the own knots placed so far and whether the slot
/// before took one; each state remembers the one it came from, so the slots are read back from
/// the end. A state whose next own knot no later slot comes within the slack of is dropped.
fn rounded_slots(
    target: &[(f64, usize)],
    fixed: &[Option<(f64, usize)>],
    own: &[(f64, usize)],
    slack: f64,
    start: f64,
) -> Option<Vec<usize>> {
    type State = (usize, bool);
    let mut steps: Vec<BTreeMap<State, State>> = Vec::new();
    let mut alive: Vec<State> = vec![(0, false)];
    for (i, &(y, wanted)) in target.iter().enumerate() {
        let free = fixed.get(i).is_some_and(Option::is_none);
        let mut next: BTreeMap<State, State> = BTreeMap::new();
        for &(j, took) in &alive {
            let before = if took {
                own.get(j.checked_sub(1)?)?.0
            } else {
                match i.checked_sub(1) {
                    Some(k) => target.get(k)?.0,
                    None => start,
                }
            };
            if y > before {
                next.entry((j, false)).or_insert((j, took));
            }
            let fits = |&(x, m): &(f64, usize)| {
                free && (x - y).abs() <= slack && m <= wanted && x > before
            };
            if own.get(j).is_some_and(fits) {
                next.entry((j.saturating_add(1), true)).or_insert((j, took));
            }
        }
        // an own knot below every later slot's reach is lost
        if let Some(&(later, _)) = target.get(i.saturating_add(1)) {
            next.retain(|&(j, _), _| own.get(j).is_none_or(|&(x, _)| later - x <= slack));
        }
        if next.is_empty() {
            return None;
        }
        alive = next.keys().copied().collect();
        steps.push(next);
    }
    let mut at = alive.into_iter().find(|&(j, _)| j == own.len())?;
    let mut slots = vec![0_usize; own.len()];
    for (i, step) in steps.iter().enumerate().rev() {
        let &before = step.get(&at)?;
        if at.1 {
            *slots.get_mut(at.0.checked_sub(1)?)? = i;
        }
        at = before;
    }
    Some(slots)
}

/// `knots` carried affinely onto the domain of `onto` (its first knot to its last), the other
/// way round for `reversed`: each knot at the same place along the domain, measured from its
/// end for `reversed`, the result rising (the pin's `knots_onto`). A row on `knots` and the
/// same row on the result (reversed for `reversed`) are one curve. Each end knot is `onto`'s
/// end exactly; where the domains are the same and `reversed` is not set, it is `knots`
/// itself. `None` for vectors of other lengths, a domain with no length, or where the new
/// domain cannot hold them: a knot not finite there, or rounding that merges two distinct
/// knots or splits a repeated one.
#[must_use]
pub fn knots_onto(knots: &[f64], onto: &[f64], reversed: bool) -> Option<Vec<f64>> {
    if knots.len() != onto.len() {
        return None;
    }
    let [first, last] = ends(knots)?;
    let [a, b] = ends(onto)?;
    if !(last > first && b > a) {
        return None;
    }
    if !reversed && first == a && last == b {
        return Some(knots.to_vec());
    }
    let (span, to) = (last - first, b - a);
    let place = |k: f64| {
        if k == first {
            if reversed { b } else { a }
        } else if k == last {
            if reversed { a } else { b }
        } else if reversed {
            a + to * ((last - k) / span)
        } else {
            a + to * ((k - first) / span)
        }
    };
    let source: Vec<f64> = if reversed {
        knots.iter().rev().map(|&k| -k).collect()
    } else {
        knots.to_vec()
    };
    let out: Vec<f64> = if reversed {
        knots.iter().rev().map(|&k| place(k)).collect()
    } else {
        knots.iter().map(|&k| place(k)).collect()
    };
    // every step kept: a rise stays a rise, a repeat stays a repeat
    let kept = out.iter().all(|k| k.is_finite())
        && source.windows(2).zip(out.windows(2)).all(|(s, o)| {
            matches!((s, o), ([s0, s1], [o0, o1]) if (s0 < s1) == (o0 < o1) && (s0 == s1) == (o0 == o1))
        });
    kept.then_some(out)
}

/// Whether knot vectors `a` and `b` are one up to an affine map (`b` reversed for
/// `reversed`): each knot's place along its domain the same on both to [`EFF_ZERO_PARAM`]
/// (the pin's `knots_match`). `false` where `b` cannot be carried onto `a`'s domain.
#[must_use]
pub fn knots_match(a: &[f64], b: &[f64], reversed: bool) -> bool {
    let Some([first, last]) = ends(a) else {
        return false;
    };
    let span = last - first;
    let Some(mapped) = knots_onto(b, a, reversed) else {
        return false;
    };
    a.iter()
        .zip(&mapped)
        .all(|(&x, &y)| (x - y).abs() <= EFF_ZERO_PARAM * span)
}

#[cfg(test)]
#[path = "rebuild_tests.rs"]
mod tests;
