// Written for solidcorex. Apache-2.0.
//! The fold check of a held surface whose tangent strength is above 1 (the pin's
//! `nurbs::network::check_folds`, #24168 review).
//!
//! A strength above 1 can fold the surface: across two curves the section is
//! `p + sigma T v + (D - sigma T) v^2`, which stops at the neighbour at `sigma = 2` where the
//! step runs along the face, and turns back inside past it. A surface folds where its normal
//! `N = S_s x S_t` (`s` along the held curve, `t` across) vanishes; it is continuous, so it
//! cannot turn over without passing through 0.
//!
//! **The predicate.** On each Bezier patch, in its own unit parameters,
//! `q = |N|^2 - (tol h_t)^2 |S_s|^2` is a polynomial: at most 0 where the part of `S_t`
//! square to the curve is within the field's fitting tolerance `tol` of 0, where the
//! construction does not tell the surface from a singular one. Its Bernstein coefficients
//! bound it (Farouki and Rajan), each carried with a bound of its rounding
//! (`scx_algo::bernstein::Bounded`): all above their bound, `q > 0` on the patch; a corner
//! coefficient at or below minus its bound, `q <= 0` at that corner. A cell where `N` turns
//! over while its part square to the normal at a corner stays within the tolerance also shows
//! `q <= 0` (`folds_across`); a cheaper sufficient test for `q > 0` runs first
//! (`regular_along`). An undecided cell is quartered, at most [`FOLD_LEVELS`] times. A rational
//! surface is read by its homogeneous forms: with `X = w P`, `S_u = (w X_u - w_u X) / w^2`, so
//! the predicate times `w^8 > 0` is the same with `N_h = X'_u x X'_v` (`X'_u = w X_u - w_u X`)
//! and `w^2 X'_s` for `S_s`.
//!
//! **Against strength 1.** A defect strength 1 has too is not the strength's (a three-sided
//! patch's apex, a field singular on its curve). Where the requested surface is not shown
//! regular everywhere, the surface with every strength at 1 is built too and both are read in
//! one space. A cell counts against the strengths only where strength 1 is shown regular on
//! it: there a corner where the requested surface folds refuses the strength
//! ([`PatchRefusal::StrengthFolds`]), and a last cell neither shown regular nor folded leaves
//! it not proved ([`PatchUnsupported::StrengthNotProved`]). The largest strength that fits is
//! estimated by bisection on the surface `1 + tau (sigma - 1)`, taken as strength 1's plus
//! `tau` times the change. The check's work is fixed: one cell per patch of each surface it
//! reads and [`FOLD_EXTRA_CELLS`] more, the stop polled at each.
//!
//! **On its own.** A loft's natural tangents can fold it too (#2693), and there is no weaker
//! surface to hold it against that is sure not to fold. [`regular`] reads such a surface alone.
//! Where it isn't shown regular, [`doubled`] asks the full check's own tests whether it folds: the
//! predicate above can't, as there it is the tangent along the curve that vanishes. [`turns`]
//! tells where.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, MAX_DEGREE, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{above, gamma};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{
    CompatibleSurfaces, CurvedFold, NurbsSurface, NurbsSurfaceError, ParamAxis, PlanarFold,
    TrimSide,
};
use scx_surface::{Flaw, nurbs_health};

use super::{PatchError, PatchRefusal, PatchUnsupported};

/// How many times a cell that is not decided is quartered: the last cells are 1/64 of a patch
/// each way (the pin's `FOLD_LEVELS`).
pub(super) const FOLD_LEVELS: usize = 6;
/// The cells the check may enclose beyond one per patch of each surface it reads (the pin's
/// `FOLD_EXTRA_CELLS`): room for the quarters near a fold and for the bisection.
pub(super) const FOLD_EXTRA_CELLS: usize = 1 << 16;
/// The bisection steps of the largest strength that fits (the pin's `FOLD_BISECTIONS`).
const FOLD_BISECTIONS: usize = 24;

/// The level of the cells a fold's place is looked for on first ([`turns`]).
const PLACE_LEVEL: usize = 4;

/// A held curve whose tangent strength is above 1.
#[derive(Debug, Clone, Copy)]
pub(super) struct FoldCheck {
    /// The held curve, numbered for the refusals.
    pub curve: usize,
    /// Its strength.
    pub strength: f64,
    /// It runs along u (on a line of constant v); else along v.
    pub along_u: bool,
    /// The parameter line across it is on: 0 or 1.
    pub end: usize,
    /// The field's fitting tolerance: a derivative across whose part square to the curve is
    /// within it of 0 is singular to the construction.
    pub tol: f64,
}

/// One cell: its rectangle of surface parameters, its patch's widths, its level, and on it the
/// derivatives at the requested strengths and, where read, at strength 1.
#[derive(Clone)]
struct Cell {
    rect: [f64; 4],
    h: [f64; 2],
    level: usize,
    d: Derivs,
    one: Option<Derivs>,
}

/// A patch's first derivatives by its unit parameters (homogeneous for a rational patch) and,
/// for a rational one, `w^2`.
#[derive(Clone)]
struct Derivs {
    d: [Bounded3; 2],
    w2: Option<Bounded>,
}

impl Derivs {
    fn quarter(&self, u: Half, v: Half) -> Self {
        Self {
            d: self.d.clone().map(|c| c.map(|x| x.quarter(u, v))),
            w2: self.w2.as_ref().map(|w| w.quarter(u, v)),
        }
    }
}

impl Cell {
    fn quarters(&self) -> Vec<Cell> {
        let [u0, u1, v0, v1] = self.rect;
        let (um, vm) = (f64::midpoint(u0, u1), f64::midpoint(v0, v1));
        [
            (Half::Lower, Half::Lower),
            (Half::Upper, Half::Lower),
            (Half::Lower, Half::Upper),
            (Half::Upper, Half::Upper),
        ]
        .into_iter()
        .map(|(hu, hv)| {
            let upper_u = hu == Half::Upper;
            let upper_v = hv == Half::Upper;
            Cell {
                rect: [
                    if upper_u { um } else { u0 },
                    if upper_u { u1 } else { um },
                    if upper_v { vm } else { v0 },
                    if upper_v { v1 } else { vm },
                ],
                h: self.h,
                level: self.level + 1,
                d: self.d.quarter(hu, hv),
                one: self.one.as_ref().map(|o| o.quarter(hu, hv)),
            }
        })
        .collect()
    }
}

/// How a cell's computed `q` decides its sign.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Sign {
    /// Every coefficient above its bound: `q > 0` on the cell.
    Regular,
    /// A corner coefficient at or below minus its bound: `q <= 0` there.
    Folds,
    /// Neither, or not finite.
    Open,
}

/// The check's work: the cells left, the stop polled at each.
struct Work<'s> {
    left: usize,
    stop: &'s Stop,
}

impl Work<'_> {
    /// One cell's work: `Ok(false)` when it has run out.
    fn spend(&mut self) -> Result<bool, PatchError> {
        self.stop.check().map_err(|_| PatchError::Stopped)?;
        if self.left == 0 {
            return Ok(false);
        }
        self.left -= 1;
        Ok(true)
    }
}

/// A product past `scx_algo::bernstein::MAX_DEGREE`: the degrees of a network's patches keep
/// the check's products far below it.
fn algebra(_: scx_num::NumError) -> PatchError {
    super::defect("a fold check's product degrees")
}

/// The patches of `s` in its own spans, column by column along u: their derivatives by their
/// unit parameters with their bounds. Each coefficient is within `e0` of the exact patch's:
/// the extraction's knot insertions, at most `gamma(16 (p + q))` of the net's largest
/// coordinate (the pin's count), plus `extra` (an earlier embedding's).
fn patches(s: &NurbsSurface<3>, extra: f64) -> Result<Vec<Cell>, PatchError> {
    let (p, q) = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
    let size = match s.weighted_points() {
        Some(wp) => wp
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, c| m.max(c.abs())),
        None => s
            .points()
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, c| m.max(c.abs())),
    };
    let size = s.weights().map_or(size, |w| {
        w.points().iter().fold(size, |m, c| m.max(c.abs()))
    });
    let e0 = (gamma(16 * (p + q)) * size + extra) * (1.0 + gamma(2));
    if !e0.is_finite() {
        return Err(super::defect("a net that is not finite"));
    }
    let cuts = |axis: ParamAxis| {
        let mut k: Vec<f64> = s.knots(axis).to_vec();
        k.dedup();
        k
    };
    let (us, vs) = (cuts(ParamAxis::U), cuts(ParamAxis::V));
    let mut out = Vec::new();
    for wu in us.windows(2) {
        let [u0, u1] = *wu else { continue };
        for wv in vs.windows(2) {
            let [v0, v1] = *wv else { continue };
            let boxed =
                Extent2d::from_bounds(u0, v0, u1, v1).ok_or(super::defect("a patch's box"))?;
            let form = s.bernstein_over(&boxed).map_err(PatchError::Surface)?;
            let bounded = |f: &Bernstein2| Bounded {
                f: f.clone(),
                err: e0,
            };
            let [x, y, z] = form.coordinates() else {
                return Err(super::defect("a patch's coordinates"));
            };
            let x = Poly3::new(bounded(x), bounded(y), bounded(z));
            let d = match form.weight() {
                None => Derivs {
                    d: [x.deriv_u(), x.deriv_v()],
                    w2: None,
                },
                Some(w) => {
                    let w = bounded(w);
                    let (wu, wv) = (w.deriv_u(), w.deriv_v());
                    let du = x
                        .deriv_u()
                        .mul_each(&w)
                        .and_then(|a| a.sub(&x.mul_each(&wu)?))
                        .map_err(algebra)?;
                    let dv = x
                        .deriv_v()
                        .mul_each(&w)
                        .and_then(|a| a.sub(&x.mul_each(&wv)?))
                        .map_err(algebra)?;
                    Derivs {
                        d: [du, dv],
                        w2: Some(w.mul(&w).map_err(algebra)?),
                    }
                }
            };
            out.push(Cell {
                rect: [u0, u1, v0, v1],
                h: [u1 - u0, v1 - v0],
                level: 0,
                d,
                one: None,
            });
        }
    }
    Ok(out)
}

/// `S_s` on a cell: the derivative along the held curve, times `w^2` for a rational patch.
fn along(d: &Derivs, along_u: bool) -> Result<Bounded3, PatchError> {
    let [du, dv] = &d.d;
    let s = if along_u { du } else { dv };
    match &d.w2 {
        Some(w2) => s.mul_each(w2).map_err(algebra),
        None => Ok(s.clone()),
    }
}

/// `q = |N|^2 - (tol h_t)^2 |S_s|^2` on a cell, with its bound.
fn fold_q(n: &Bounded3, s: &Bounded3, tol: f64, across: f64) -> Result<Bounded, PatchError> {
    let x = tol * across;
    n.dot(n)
        .and_then(|nn| nn.add_scaled(&s.dot(s)?, -(x * x)))
        .map_err(algebra)
}

/// The components of a [`Bounded3`] in order.
fn parts(p: &Bounded3) -> [&Bounded; 3] {
    [&p.x, &p.y, &p.z]
}

/// The unit vector of `v`, `None` for one of no length.
fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(scx_num::math::UnitVec3::as_vec)
}

/// `N . e` with its bound.
fn along_e(n: &Bounded3, e: Vec3) -> Result<Bounded, PatchError> {
    n.x.scale(e.x)
        .add(&n.y.scale(e.y))
        .and_then(|a| a.add(&n.z.scale(e.z)))
        .map_err(algebra)
}

/// The cheaper test that `q > 0` on a cell: with `e` the unit normal at the centre, every
/// coefficient of `N . e` above its bound plus `tol h_t` times a bound of `|S_s|` (its
/// coefficients' largest length plus their bounds).
fn regular_along(n: &Bounded3, s: &Bounded3, tol: f64, across: f64) -> Result<bool, PatchError> {
    let Some(e) = unit(Vec3::new(
        n.x.f.eval(0.5, 0.5),
        n.y.f.eval(0.5, 0.5),
        n.z.f.eval(0.5, 0.5),
    )) else {
        return Ok(false);
    };
    let ne = along_e(n, e)?;
    let [sx, sy, sz] = parts(s);
    let largest =
        sx.f.coefficients()
            .iter()
            .zip(sy.f.coefficients())
            .zip(sz.f.coefficients())
            .map(|((x, y), z)| Vec3::new(*x, *y, *z).length())
            .fold(0.0_f64, f64::max);
    let floor = (ne.err + tol * across * (largest + sx.err + sy.err + sz.err)) * (1.0 + gamma(8));
    Ok(ne.is_finite() && floor.is_finite() && ne.f.coefficients().iter().all(|c| above(*c, floor)))
}

/// The corner coefficients' indices of a polynomial of degrees `(du, dv)`.
const fn corners(du: usize, dv: usize) -> [usize; 4] {
    [0, dv, du * (dv + 1), du * (dv + 1) + dv]
}

/// [`Sign`] of a computed `q`.
fn fold_sign(q: &Bounded) -> Sign {
    if !q.is_finite() {
        return Sign::Open;
    }
    let (c, e) = (q.f.coefficients(), q.err);
    if c.iter().all(|x| above(*x, e)) {
        return Sign::Regular;
    }
    let (du, dv) = q.f.degrees();
    // `x + e`, rounded, is at or below 0 only if the exact sum is: rounding is monotone
    if corners(du, dv)
        .iter()
        .any(|&i| c.get(i).is_some_and(|x| x + e <= 0.0))
    {
        return Sign::Folds;
    }
    Sign::Open
}

/// Whether the normal turns over inside the cell, which shows `q <= 0` at a point no corner
/// need fall on: with `e` the unit normal at the corner where `|N|` is largest, `N . e` above
/// its bound there and at or below minus its bound at another corner, and
/// `|N x e|^2 <= (tol h_t)^2 |S_s|^2` on the whole cell.
fn folds_across(n: &Bounded3, s: &Bounded3, tol: f64, across: f64) -> Result<bool, PatchError> {
    let (du, dv) = n.x.f.degrees();
    let at = |i: usize| {
        let c = |p: &Bounded| p.f.coefficients().get(i).copied().unwrap_or(0.0);
        Vec3::new(c(&n.x), c(&n.y), c(&n.z))
    };
    let cs = corners(du, dv);
    let Some(top) = cs
        .iter()
        .copied()
        .max_by(|a, b| at(*a).length().total_cmp(&at(*b).length()))
    else {
        return Ok(false);
    };
    let Some(e) = unit(at(top)) else {
        return Ok(false);
    };
    let ne = along_e(n, e)?;
    let value = |i: usize| ne.f.coefficients().get(i).copied().unwrap_or(f64::NAN);
    let turns = above(value(top), ne.err) && cs.iter().any(|&i| value(i) + ne.err <= 0.0);
    if !turns || !ne.is_finite() {
        return Ok(false);
    }
    // `N x e`, its components linear in `N`
    let side = Poly3::new(
        n.y.scale(e.z).sub(&n.z.scale(e.y)).map_err(algebra)?,
        n.z.scale(e.x).sub(&n.x.scale(e.z)).map_err(algebra)?,
        n.x.scale(e.y).sub(&n.y.scale(e.x)).map_err(algebra)?,
    );
    let off = side.dot(&side).map_err(algebra)?;
    let speed = s.dot(s).map_err(algebra)?;
    let x = tol * across;
    let most = (off.f.max_coefficient() + off.err) * (1.0 + gamma(4));
    let least = speed.f.min_coefficient() - speed.err;
    Ok(off.is_finite() && speed.is_finite() && above(least, 0.0) && most <= x * x * least)
}

/// The sign of a cell for every orientation the checks need: regular when it is regular for
/// all, folded when it folds for one.
fn cell_sign(d: &Derivs, orients: &[(bool, f64)], h: [f64; 2]) -> Result<Sign, PatchError> {
    let [du, dv] = &d.d;
    let n = du.cross(dv).map_err(algebra)?;
    let mut out = Sign::Regular;
    for &(along_u, tol) in orients {
        let s = along(d, along_u)?;
        let across = if along_u { h[1] } else { h[0] };
        if regular_along(&n, &s, tol, across)? {
            continue;
        }
        match fold_sign(&fold_q(&n, &s, tol, across)?) {
            Sign::Regular => {}
            Sign::Folds => return Ok(Sign::Folds),
            Sign::Open if folds_across(&n, &s, tol, across)? => return Ok(Sign::Folds),
            Sign::Open => out = Sign::Open,
        }
    }
    Ok(out)
}

/// The checks' orientations, each with the least tolerance of its checks (the predicate that
/// refuses least).
fn orientations(checks: &[FoldCheck]) -> Vec<(bool, f64)> {
    let mut out: Vec<(bool, f64)> = Vec::new();
    for c in checks {
        match out.iter_mut().find(|o| o.0 == c.along_u) {
            Some(o) => o.1 = o.1.min(c.tol),
            None => out.push((c.along_u, c.tol)),
        }
    }
    out
}

/// What the cells against strength 1 showed.
enum Outcome {
    /// Every cell regular, or strength 1 not shown regular there either.
    Regular,
    /// Cells where strength 1 is regular and the requested strengths are not shown to be,
    /// each with whether it folds there.
    Strength(Vec<(Cell, bool)>),
    /// The work ran out first.
    Spent,
}

/// The surface `s` refused where its strengths above 1 fold it (module docs), `at_one` the
/// surface with every strength at 1, built only when `s` is not shown regular everywhere;
/// `checks` the held curves with a strength above 1 (none: nothing to check); `extra` the
/// cells beyond one per patch ([`FOLD_EXTRA_CELLS`]).
///
/// # Errors
///
/// [`PatchRefusal::StrengthFolds`], [`PatchUnsupported::StrengthNotProved`]; `at_one`'s other
/// than a refusal; [`PatchError::Stopped`].
pub(super) fn check_folds(
    s: &NurbsSurface<3>,
    checks: &[FoldCheck],
    at_one: &mut dyn FnMut() -> Result<NurbsSurface<3>, PatchError>,
    extra: usize,
    stop: &Stop,
) -> Result<(), PatchError> {
    let Some(first) = checks.first() else {
        return Ok(());
    };
    let orients = orientations(checks);
    let not_proved = |c: &FoldCheck, largest: f64| {
        Err(PatchError::Unsupported(
            PatchUnsupported::StrengthNotProved {
                curve: c.curve,
                strength: c.strength,
                largest,
            },
        ))
    };
    let mut work = Work { left: extra, stop };
    // At the requested strengths alone: a surface shown regular on every cell builds.
    let mut stack = patches(s, 0.0)?;
    work.left = work.left.saturating_add(stack.len());
    let mut shown = true;
    while let Some(cell) = stack.pop() {
        if !work.spend()? {
            return not_proved(first, 1.0);
        }
        match cell_sign(&cell.d, &orients, cell.h)? {
            Sign::Regular => {}
            _ if cell.level < FOLD_LEVELS => stack.extend(cell.quarters()),
            _ => {
                shown = false;
                break;
            }
        }
    }
    if shown {
        return Ok(());
    }
    // Against strength 1, both surfaces in one space so that their patches are the same.
    let one = match at_one() {
        Ok(one) => one,
        Err(PatchError::Refused(_) | PatchError::Unsupported(_)) => {
            return not_proved(first, 1.0);
        }
        Err(e) => return Err(e),
    };
    let Ok(both) = CompatibleSurfaces::from_surfaces(ParamAxis::U, &[s.clone(), one.clone()])
        .and_then(|c| CompatibleSurfaces::from_surfaces(ParamAxis::V, &c.into_surfaces()))
        .map(CompatibleSurfaces::into_surfaces)
    else {
        return not_proved(first, 1.0);
    };
    let [at_sigma, at_one] = both.as_slice() else {
        return not_proved(first, 1.0);
    };
    // Boehm insertion: each insertion moves a coefficient by at most `8 u M` and carries its
    // error in a convex combination: at most `gamma(9 n)` of `M` after `n` insertions each way
    // (the pin's bound).
    let inserted = |m: &NurbsSurface<3>| {
        let size = m
            .points()
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |a, c| a.max(c.abs()));
        let n = [ParamAxis::U, ParamAxis::V]
            .iter()
            .map(|&a| at_sigma.knots(a).len().saturating_sub(m.knots(a).len()))
            .sum::<usize>();
        gamma(9 * n) * size
    };
    let (Ok(mut cells), Ok(ones)) = (
        patches(at_sigma, inserted(s)),
        patches(at_one, inserted(&one)),
    ) else {
        return not_proved(first, 1.0);
    };
    if cells.len() != ones.len() {
        return not_proved(first, 1.0);
    }
    for (c, o) in cells.iter_mut().zip(ones) {
        c.one = Some(o.d);
    }
    work.left = work.left.saturating_add(cells.len());
    let mut stack = cells;
    let mut found: Vec<(Cell, bool)> = Vec::new();
    let outcome = loop {
        let Some(cell) = stack.pop() else {
            break if found.is_empty() {
                Outcome::Regular
            } else {
                Outcome::Strength(core::mem::take(&mut found))
            };
        };
        if !work.spend()? {
            break Outcome::Spent;
        }
        let sigma = cell_sign(&cell.d, &orients, cell.h)?;
        if sigma == Sign::Regular {
            continue;
        }
        let one = match &cell.one {
            Some(o) => cell_sign(o, &orients, cell.h)?,
            None => Sign::Open,
        };
        if one == Sign::Regular && (sigma == Sign::Folds || cell.level == FOLD_LEVELS) {
            found.push((cell, sigma == Sign::Folds));
        } else if cell.level < FOLD_LEVELS {
            stack.extend(cell.quarters());
        }
        // else strength 1 is not shown regular on this last cell either: not the strength's
    };
    let cells = match outcome {
        Outcome::Regular => return Ok(()),
        Outcome::Spent => return not_proved(first, 1.0),
        Outcome::Strength(cells) => cells,
    };
    let folds = cells.iter().any(|c| c.1);
    let good = largest_fit(&cells, &orients, &mut work)?;
    // Named: the check nearest the cells that fold (all found, if none folds), across its
    // curve; the first of those as near.
    let gap = |c: &FoldCheck| {
        cells
            .iter()
            .filter(|(_, f)| *f == folds)
            .map(|(cell, _)| {
                let [u0, u1, v0, v1] = cell.rect;
                let (lo, hi, axis) = if c.along_u {
                    (v0, v1, ParamAxis::V)
                } else {
                    (u0, u1, ParamAxis::U)
                };
                let knots = s.knots(axis);
                let line = if c.end == 0 {
                    knots.first()
                } else {
                    knots.last()
                };
                let line = line.copied().unwrap_or(0.0);
                (lo - line).abs().min((hi - line).abs())
            })
            .fold(f64::INFINITY, f64::min)
    };
    let named = checks
        .iter()
        .fold(first, |n, c| if gap(c) < gap(n) { c } else { n });
    let largest = 1.0 + good * (named.strength - 1.0);
    if folds {
        Err(PatchError::Refused(PatchRefusal::StrengthFolds {
            curve: named.curve,
            strength: named.strength,
            largest,
        }))
    } else {
        not_proved(named, largest)
    }
}

/// Whether the normals at two corners of the cell `d` look opposite ways: a fold in it is
/// worth looking for closer up.
fn corners_turn(d: &Derivs) -> Result<bool, PatchError> {
    let [du, dv] = &d.d;
    let n = du.cross(dv).map_err(algebra)?;
    let (pu, pv) = n.x.f.degrees();
    let at = corners(pu, pv).map(|i| {
        let c = |p: &Bounded| p.f.coefficients().get(i).copied().unwrap_or(0.0);
        Vec3::new(c(&n.x), c(&n.y), c(&n.z))
    });
    Ok(at.iter().any(|a| at.iter().any(|b| a.dot(*b) < 0.0)))
}

/// Whether the predicate can be read on `s`: its products take 4 times the surface's degree, 8
/// times a rational one's, and [`MAX_DEGREE`] is the most they may have.
fn readable(s: &NurbsSurface<3>) -> bool {
    let most = s.degree(ParamAxis::U).max(s.degree(ParamAxis::V));
    let times = if s.weights().is_some() { 8 } else { 4 };
    most <= MAX_DEGREE / times
}

/// Whether the loft `s` is shown regular everywhere, read on its own, whatever its strengths. Its
/// cells are quartered as [`check_folds`]' are, up to the first of the last ones that isn't shown
/// regular. `tol` is the fields' fitting tolerance. A surface of too high a degree to be read
/// ([`readable`]) isn't shown regular.
///
/// # Errors
///
/// [`PatchError::Stopped`]; [`PatchError::Exhausted`], the cells being charged to `budget`.
pub(super) fn regular(
    s: &NurbsSurface<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    if !readable(s) {
        return Ok(false);
    }
    let mut stack = patches(s, 0.0)?;
    let mut work = Work {
        left: FOLD_EXTRA_CELLS.saturating_add(stack.len()),
        stop,
    };
    while let Some(cell) = stack.pop() {
        if !work.spend()? {
            return Ok(false);
        }
        budget.charge(1).map_err(PatchError::Exhausted)?;
        if cell_sign(&cell.d, &[(true, tol)], cell.h)? == Sign::Regular {
            continue;
        }
        if cell.level == FOLD_LEVELS {
            return Ok(false);
        }
        stack.extend(cell.quarters());
    }
    Ok(true)
}

/// The thirds of the loft `s`, from its first curve to its last, in which its normal turns over:
/// the corners of a cell there that isn't shown regular look opposite ways ([`corners_turn`]).
/// Read on cells of 1/16 of a patch each way ([`PLACE_LEVEL`]); where none does, on the last ones
/// ([`FOLD_LEVELS`]). A bend that is tight but smooth can do that too, so this tells where a fold
/// is, not that it is one ([`doubled`]). None is found on a surface of too high a degree to be read
/// ([`readable`]).
///
/// # Errors
///
/// As [`regular`].
pub(super) fn turns(
    s: &NurbsSurface<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[bool; 3], PatchError> {
    let knots = s.knots(ParamAxis::V);
    let (Some(first), Some(last)) = (knots.first(), knots.last()) else {
        return Err(super::defect("a loft's knots"));
    };
    let mut found = [false; 3];
    if !readable(s) {
        return Ok(found);
    }
    for level in [PLACE_LEVEL, FOLD_LEVELS] {
        let mut stack = patches(s, 0.0)?;
        let mut work = Work {
            left: FOLD_EXTRA_CELLS.saturating_add(stack.len()),
            stop,
        };
        while let Some(cell) = stack.pop() {
            let [_, _, lo, hi] = cell.rect;
            let at = (f64::midpoint(lo, hi) - first) / (last - first);
            let place = usize::from(at >= 1.0 / 3.0) + usize::from(at > 2.0 / 3.0);
            // no more is asked of a third it turns over in
            if cell.level == level && found.get(place) == Some(&true) {
                continue;
            }
            if !work.spend()? {
                break;
            }
            budget.charge(1).map_err(PatchError::Exhausted)?;
            if cell_sign(&cell.d, &[(true, tol)], cell.h)? == Sign::Regular {
                continue;
            }
            if cell.level < level {
                stack.extend(cell.quarters());
            } else if corners_turn(&cell.d)?
                && let Some(x) = found.get_mut(place)
            {
                *x = true;
            }
        }
        if found.contains(&true) {
            break;
        }
    }
    Ok(found)
}

/// What the full check's tests say of a surface ([`doubled`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Doubled {
    /// None names it as folded.
    No,
    /// Its control net doubles back and nothing shows that the surface doesn't
    /// ([`Flaw::Folds`]). That is no proof of a fold.
    Net,
    /// A disc wider than the resolution is proved covered by two sheets that look opposite ways
    /// ([`NurbsSurface::planar_fold`], [`NurbsSurface::curved_fold`]).
    Proved,
}

/// Whether the full check names `s` as folded, `zone` its resolution. The proof is asked first.
/// The net's test, asked only where that finds no fold, takes no stop and no budget: it runs to
/// its own cap.
///
/// # Errors
///
/// [`PatchError::Stopped`]; [`PatchError::Exhausted`].
pub(super) fn doubled(
    s: &NurbsSurface<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Doubled, PatchError> {
    let mut whole = |_| TrimSide::Inside;
    let found = match s.planar_fold(zone, &mut whole, stop, budget) {
        Ok(PlanarFold::NotPlanar) => s
            .curved_fold(zone, &mut whole, stop, budget)
            .map(|f| matches!(f, CurvedFold::Folds(_))),
        found => found.map(|f| matches!(f, PlanarFold::Folds(_))),
    };
    match found {
        Ok(true) => return Ok(Doubled::Proved),
        Err(NurbsSurfaceError::Exhausted(e)) => return Err(PatchError::Exhausted(e)),
        Err(NurbsSurfaceError::Stopped(_)) => return Err(PatchError::Stopped),
        // not settled: the full check leaves such a surface undecided
        Ok(false) | Err(_) => {}
    }
    stop.check().map_err(|_| PatchError::Stopped)?;
    Ok(if nurbs_health(s).flaws.contains(&Flaw::Folds) {
        Doubled::Net
    } else {
        Doubled::No
    })
}

/// The largest `tau` in `[0, 1]` shown regular on every cell of `cells`, the surface at
/// `1 + tau (sigma - 1)` taken as strength 1's plus `tau` times the change (exact at both
/// ends); bisection, stopping where the work runs out.
fn largest_fit(
    cells: &[(Cell, bool)],
    orients: &[(bool, f64)],
    work: &mut Work<'_>,
) -> Result<f64, PatchError> {
    let (mut good, mut bad) = (0.0, 1.0);
    'bisect: for _ in 0..FOLD_BISECTIONS {
        let mid = f64::midpoint(good, bad);
        let mut fits = true;
        'cells: for (cell, _) in cells {
            let Some(one) = &cell.one else {
                fits = false;
                break;
            };
            let blend = |o: &Bounded, s: &Bounded| -> Result<Bounded, PatchError> {
                s.sub(o)
                    .and_then(|ds| o.add_scaled(&ds, mid))
                    .map_err(algebra)
            };
            let mix = |o: &Bounded3, s: &Bounded3| -> Result<Bounded3, PatchError> {
                Ok(Poly3::new(
                    blend(&o.x, &s.x)?,
                    blend(&o.y, &s.y)?,
                    blend(&o.z, &s.z)?,
                ))
            };
            let w2 = match (&one.w2, &cell.d.w2) {
                (Some(o), Some(s)) => Some(blend(o, s)?),
                _ => None,
            };
            let d = Derivs {
                d: [mix(&one.d[0], &cell.d.d[0])?, mix(&one.d[1], &cell.d.d[1])?],
                w2,
            };
            let mut stack = vec![Cell {
                rect: cell.rect,
                h: cell.h,
                level: cell.level,
                d,
                one: None,
            }];
            while let Some(c) = stack.pop() {
                if !work.spend()? {
                    break 'bisect;
                }
                match cell_sign(&c.d, orients, c.h)? {
                    Sign::Regular => {}
                    _ if c.level < FOLD_LEVELS => stack.extend(c.quarters()),
                    _ => {
                        fits = false;
                        break 'cells;
                    }
                }
            }
        }
        if fits {
            good = mid;
        } else {
            bad = mid;
        }
    }
    Ok(good)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_num::budget::Stop;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::{FOLD_EXTRA_CELLS, FoldCheck, check_folds};
    use crate::patch::{PatchError, PatchRefusal, PatchUnsupported};

    /// The loft of the pin's `a_strength_that_would_fold_a_loft_is_refused` as its closed
    /// form: the edge along x on the plane z = 0, the far line at y = 10 in that plane, the
    /// section `y(v) = 10 (sigma v + (1 - sigma) v^2)` (the quadratic with the edge's value,
    /// tangent `sigma` steps and the far line's value).
    fn loft(sigma: f64) -> NurbsSurface<3> {
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut points = Vec::new();
        for x in [0.0, 10.0] {
            for y in [0.0, 5.0 * sigma, 10.0] {
                points.push([x, y, 0.0]);
            }
        }
        NurbsSurface::new(ku, kv, Net::new(2, 3, points).unwrap(), None).unwrap()
    }

    /// The check of the edge at `sigma`, the field's tolerance 1e-4 of `sigma |D|` (the pin's).
    fn check(sigma: f64) -> [FoldCheck; 1] {
        [FoldCheck {
            curve: 0,
            strength: sigma,
            along_u: true,
            end: 0,
            tol: 1e-4 * sigma * 10.0,
        }]
    }

    /// The pin's `a_strength_that_would_fold_a_loft_is_refused`, on the check alone: at 1.9
    /// the slope `10 (2 - sigma)` at the far line is 1 and the surface is shown regular
    /// without strength 1's; at 2 it is 0 at the far line, at 3 at `v = 3/4`, and at 2.5 at
    /// `v = 5/6`, on no corner of a cell, where the normal turns over (`folds_across`): each
    /// refused as a fold, the largest strength that fits within the tolerance below 2.
    #[test]
    fn a_strength_that_would_fold_a_loft_is_refused() {
        let stop = Stop::new();
        let mut never = || -> Result<NurbsSurface<3>, PatchError> {
            panic!("strength 1 built for a regular surface")
        };
        check_folds(&loft(1.9), &check(1.9), &mut never, FOLD_EXTRA_CELLS, &stop).unwrap();
        for sigma in [2.0, 2.5, 3.0] {
            let mut one = || Ok(loft(1.0));
            let r = check_folds(
                &loft(sigma),
                &check(sigma),
                &mut one,
                FOLD_EXTRA_CELLS,
                &stop,
            );
            let Err(PatchError::Refused(PatchRefusal::StrengthFolds {
                curve: 0,
                strength,
                largest,
            })) = r
            else {
                panic!("{sigma}: {r:?}");
            };
            assert!(
                strength == sigma && largest < 2.0 && largest > 2.0 - 2e-3,
                "{sigma}: {largest}"
            );
        }
    }

    /// The pin's `the_fold_check_is_bounded_and_cancellable`, on the check alone: with no cells
    /// beyond one per patch the fold at 3 cannot be quartered down to and is not proved,
    /// naming nothing it did not show (largest 1); a stop set stops it as a stop.
    #[test]
    fn the_fold_check_is_bounded_and_cancellable() {
        let mut one = || Ok(loft(1.0));
        let r = check_folds(&loft(3.0), &check(3.0), &mut one, 0, &Stop::new());
        assert!(
            matches!(
                r,
                Err(PatchError::Unsupported(
                    PatchUnsupported::StrengthNotProved {
                        curve: 0,
                        strength: 3.0,
                        largest: 1.0,
                    }
                ))
            ),
            "{r:?}"
        );
        let stop = Stop::new();
        stop.set();
        let r = check_folds(&loft(3.0), &check(3.0), &mut one, FOLD_EXTRA_CELLS, &stop);
        assert!(matches!(r, Err(PatchError::Stopped)), "{r:?}");
    }
}
