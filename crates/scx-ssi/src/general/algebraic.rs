// Written for solidcorex. Apache-2.0.
//! Implicit forms fitted to B-spline patches (row PT600; the pin's `patches::algebraic`): a
//! polynomial `F(x, y, z)` whose zero set holds the patch, so that a NURBS cylinder, sphere
//! or torus, or a constructed free-form sheet of low implicit degree, gets a field as an
//! analytic kind's form does ([`Implicit`](super::implicit::Implicit)).
//!
//! `F` is the null vector of the patch's composition matrix: column `m` holds the Bernstein
//! coefficients of monomial `m` composed with the patch's Bézier cells, built from their
//! control points (no sampling), so `F` composed with the patch is zero exactly when the
//! matrix times `F`'s coefficients is. Degrees are tried lowest first, and one is taken only
//! where the matrix's least singular value is at the rounding (`1e-13` of its largest): an
//! exact form, not a close one. Then the pin's proof: composed with every cell, each
//! coefficient within `1e-11` of the terms' scale ([`PROOF`]). The fit proposes `F`; the
//! composition decides.
//!
//! The proof is in floating point, as the pin's: a form passing it is used on the Sampled
//! tier only (`Owed::FittedForm`), which owes an enclosure of the zero set's distance from
//! the patch and a proof that no other sheet of the zero set lies within reach of the other
//! patch.

use std::collections::BTreeMap;

use scx_algo::bernstein::Bernstein2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::field::{Unplaced, field_side, traced};
use super::form_runs::Refuted;
use super::implicit::Implicit;
use super::key;
use super::loops::Survey;
use super::net::Net;
use super::pieces::breaks;
use super::traced::{CurveBound, OnSurface, Traced};
use crate::error::SsiError;

/// Columns of rows, one per monomial (the test helper reads them both ways).
#[cfg(test)]
type Columns = Vec<Vec<f64>>;

/// The highest degree tried (the pin's).
pub(crate) const MAX_DEGREE: usize = 10;

/// The highest degree tried where the certified path did not refuse at a tangency (the
/// pin's up-front quadric fit).
const QUADRIC: usize = 2;

/// The least singular value of the composition matrix, over its largest, at which a degree
/// has an exact form: rounding, with the matrix's conditioning (the pin's).
const EXACT: f64 = 1e-13;

/// The largest coefficient of `F` composed with the patch, over the terms' scale, that
/// takes the patch as on `F = 0` (the pin's; from a strided subset of the rows, about four a
/// column, else from them all).
pub(super) const PROOF: f64 = 1e-11;

/// An implicit polynomial of total degree `degree` in coordinates centred on `center` and
/// scaled by `length`: the sum of `coef[k] x^a y^b z^c` over `monomials`.
#[derive(Clone, Debug, PartialEq)]
pub struct Fitted {
    /// The total degree of `F`.
    pub(crate) degree: usize,
    /// The largest `|F|` the fit's check met on the patch's cells, over the scale of the
    /// terms there: how exact `F` is, at most [`PROOF`].
    pub(crate) residual: f64,
    pub(crate) center: [f64; 3],
    pub(crate) length: f64,
    pub(crate) monomials: Vec<[usize; 3]>,
    pub(crate) coef: Vec<f64>,
}

impl Fitted {
    /// The implicit form of lowest degree of `s` over `e`, where one up to [`MAX_DEGREE`]
    /// passes the check (the pin's `Algebraic::of`).
    #[cfg(test)]
    pub(crate) fn of(s: &Surface, e: &Extent2d) -> Option<Self> {
        let mut fitter = Fitter::new(s, e)?;
        while fitter.open() {
            if let Some(form) = fitter.next() {
                return Some(form);
            }
        }
        None
    }

    /// `F` at the point `p`, the length of its gradient in space there, and the size of its
    /// terms, `sum |c x^a y^b z^c|` (the pin's `value`).
    pub(crate) fn value(&self, p: [f64; 3]) -> (f64, f64, f64) {
        let x = [0, 1, 2].map(|k| {
            (p.get(k).copied().unwrap_or(0.0) - self.center.get(k).copied().unwrap_or(0.0))
                / self.length
        });
        let mut f = 0.0;
        let mut size = 0.0;
        let mut g = [0.0; 3];
        for (m, c) in self.monomials.iter().zip(&self.coef) {
            let t: [f64; 3] = [0, 1, 2].map(|k| {
                pow(
                    x.get(k).copied().unwrap_or(0.0),
                    m.get(k).copied().unwrap_or(0),
                )
            });
            let term = c * t.iter().product::<f64>();
            f += term;
            size += term.abs();
            for (k, gk) in g.iter_mut().enumerate() {
                let mk = m.get(k).copied().unwrap_or(0);
                if mk > 0 {
                    let d = mk as f64 * pow(x.get(k).copied().unwrap_or(0.0), mk - 1);
                    let others: f64 = t
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != k)
                        .map(|(_, &tj)| tj)
                        .product();
                    *gk += c * d * others / self.length;
                }
            }
        }
        (f, g.iter().map(|v| v * v).sum::<f64>().sqrt(), size)
    }

    /// `F` over the box `y` of offsets from the centre, enclosed.
    pub(crate) fn interval(&self, y: [Ivl; 3]) -> Ivl {
        let x = y.map(|c| c / Ivl::from(self.length));
        self.monomials
            .iter()
            .zip(&self.coef)
            .fold(Ivl::from(0.0), |s, (m, c)| {
                s + Ivl::from(*c) * ipow(x[0], m[0]) * ipow(x[1], m[1]) * ipow(x[2], m[2])
            })
    }

    /// The gradient of `F` in space over the box `y` of offsets from the centre, enclosed.
    pub(crate) fn interval_gradient(&self, y: [Ivl; 3]) -> Vec3<Ivl> {
        let l = Ivl::from(self.length);
        let x = y.map(|c| c / l);
        let mut g = [Ivl::from(0.0); 3];
        for (m, c) in self.monomials.iter().zip(&self.coef) {
            for (k, gk) in g.iter_mut().enumerate() {
                let mut e = *m;
                let Some(ek) = e.get_mut(k) else { continue };
                if *ek == 0 {
                    continue;
                }
                let n = *ek as f64;
                *ek -= 1;
                *gk = *gk
                    + Ivl::from(*c)
                        * Ivl::from(n)
                        * ipow(x[0], e[0])
                        * ipow(x[1], e[1])
                        * ipow(x[2], e[2])
                        / l;
            }
        }
        Vec3::new(g[0], g[1], g[2])
    }
}

fn pow(v: f64, e: usize) -> f64 {
    (0..e).fold(1.0, |a, _| a * v)
}

/// `v^e` over an interval, an even power never below zero.
fn ipow(v: Ivl, e: usize) -> Ivl {
    let p = (0..e).fold(Ivl::from(1.0), |a, _| a * v);
    if e.is_multiple_of(2) && e > 0 {
        let m = v.mig();
        Ivl::new(
            p.lo.max(fmath::powi(m, i32::try_from(e).unwrap_or(i32::MAX)) * (1.0 - 1e-15))
                .max(0.0),
            p.hi,
        )
    } else {
        p
    }
}

/// Where two NURBS patches meet, traced by the field path against a form fitted to one of
/// them (the pin's `intersect_bodies` with its forms): `None` where a side has an analytic
/// kind's form (the field path took the pair already), neither patch has a fitted form, or
/// the trace refuses. Fitted a degree at a time on both, the lower key first (either order
/// of the operands fits alike), until one has a form; that side is the field side. Sampled
/// (`Owed::FittedForm`), for [`intersect_sampled`](super::intersect_sampled) alone. A side
/// whose plane is proved ([`Implicit::planar`], row PF2068) is the field side up front
/// ([`field_side`], row PF2114), so such a pair never comes here.
///
/// Degrees 1 and 2 (planes and quadrics) are tried for every such pair; the higher ones
/// only where `tangent` (the certified path refused at a tangency: a valley, a stall, a
/// singular or undecided point), as the pin fits quadrics up front and the rest after its
/// tangent refusal. A bicubic pair with no form tried every degree to 10 (+24% on a boolean
/// of lofted bands).
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`]: the survey's and the trace's.
/// [`SsiError::Refuted`]: a crossing found that the patch refutes, in a trace that then ended
/// before it had every run.
pub(super) fn trace(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    tangent: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Formed>, SsiError> {
    if field_side([a, b], [ae, be], 0.0).is_some() {
        return Ok(None);
    }
    let order = if key(b, be) < key(a, ae) {
        [1, 0]
    } else {
        [0, 1]
    };
    let surfaces = [(a, ae), (b, be)];
    let mut fitters: Vec<(usize, Fitter)> = order
        .iter()
        .filter_map(|&k| {
            let (s, e) = surfaces.get(k)?;
            if wraps(s, e, res.approx().mm()) {
                return None;
            }
            Some((k, Fitter::new(s, e)?))
        })
        .collect();
    let mut found: Option<(usize, Fitted)> = None;
    let rounds = if tangent { MAX_DEGREE } else { QUADRIC };
    'rounds: for _ in 0..rounds {
        for (k, fitter) in &mut fitters {
            stop.check()?;
            if fitter.open()
                && let Some(form) = fitter.next()
            {
                found = Some((*k, form));
                break 'rounds;
            }
        }
    }
    let Some((f, form)) = found else {
        return Ok(None);
    };
    let Some(&(s, e)) = surfaces.get(f) else {
        return Ok(None);
    };
    let Some(implicit) = Implicit::fitted(form, s, e) else {
        return Ok(None);
    };
    form_traced(a, ae, b, be, acc, res, within, (f, implicit), budget, stop)
}

/// What a form's trace gives ([`trace`]).
pub(super) enum Formed {
    /// The answer.
    Whole(Traced),
    /// Crossings its patch refutes (row PF7015), with the rest of the trace: no answer, and
    /// what another must hold.
    Refuted(Box<Refuted>),
}

/// The pair traced by the field path against side `f`'s form `implicit`. A survey or trace
/// that refuses leaves the pair to the next step: the form gives a field, and the pair may
/// still have no answer from it. A crossing it could not place ([`Formed::Refuted`]) is no
/// such case: a later step might answer the pair without it.
#[expect(
    clippy::too_many_arguments,
    reason = "the pair and the tracing's settings"
)]
fn form_traced(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    (f, implicit): (usize, Implicit),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Formed>, SsiError> {
    let mut refuted: Vec<Unplaced> = Vec::new();
    let answer = Survey::new(a, ae, b, be, acc, res, budget, stop).and_then(|survey| {
        let candidates = survey.candidates();
        traced(
            candidates,
            [a, b],
            [ae, be],
            candidates.floor(),
            within.mm(),
            (f, implicit),
            &[],
            super::march::Rule::CERTIFIED,
            Some(&mut refuted),
            budget,
            stop,
        )
    });
    let worst = refuted
        .iter()
        .filter_map(|(at, _)| *at)
        .max_by(|a, b| a.1.mm().total_cmp(&b.1.mm()));
    match answer {
        Ok(mut t) => {
            // The field path bounds a curve against the form's zero set, which holds the
            // patch but runs on past its extent: a contact's curve may wander past the
            // patch's side, as far as the square root of the tolerance. The curve's distance
            // from the patch is its pcurve's claim there where that is the larger. A crossing
            // keeps its own claim: a wider pcurve refutes no distance to the intersection,
            // and a vertex off the patch by more than it was refused (`refuted`).
            for br in &mut t.branches {
                if let Some(OnSurface::Within(l)) = br.certificate.on_surface.get(f)
                    && let CurveBound::ToSurfaces(d) = &mut br.certificate.curve
                    && *l > *d
                {
                    *d = *l;
                }
            }
            Ok(Some(match worst {
                None => Formed::Whole(t),
                Some((at, gap)) => Formed::Refuted(Box::new(Refuted {
                    at,
                    gap,
                    runs: refuted.into_iter().map(|(_, run)| run).collect(),
                    rest: t,
                })),
            }))
        }
        Err(e @ (SsiError::Budget(_) | SsiError::Stopped)) => Err(e),
        // The runs after it are not known.
        Err(_) => worst.map_or(Ok(None), |(at, gap)| Err(SsiError::Refuted { at, gap })),
    }
}

/// Whether the patch has a side collapsed to a point (a pole). The field path finds a pole
/// on its field side from the jump of the side's uv over a chord, and a NURBS patch's pole
/// has no period to read that jump against. Such a patch is not taken as the field side;
/// the pair goes on to the next step. A patch that closes on itself across a parameter (a
/// NURBS image of a whole cylinder) is taken: the field path cuts it at the extent's sides
/// as at a period (`field::periods`).
pub(super) fn wraps(s: &Surface, e: &Extent2d, tol: f64) -> bool {
    let (u0, u1, v0, v1) = (e.x_min(), e.x_max(), e.y_min(), e.y_max());
    let at = |u: f64, v: f64| s.point(Point2::new(u, v));
    let ts = (0..=6).map(|i| f64::from(i) / 6.0);
    let meet = |a: &dyn Fn(f64) -> Point3, b: &dyn Fn(f64) -> Point3| {
        ts.clone().all(|t| a(t).distance(b(t)) <= tol)
    };
    let lerp = |a: f64, b: f64, t: f64| a + (b - a) * t;
    let u_lo = |t: f64| at(u0, lerp(v0, v1, t));
    let u_hi = |t: f64| at(u1, lerp(v0, v1, t));
    let v_lo = |t: f64| at(lerp(u0, u1, t), v0);
    let v_hi = |t: f64| at(lerp(u0, u1, t), v1);
    let point = |f: &dyn Fn(f64) -> Point3| {
        let p = f(0.0);
        meet(f, &|_| p)
    };
    point(&u_lo) || point(&u_hi) || point(&v_lo) || point(&v_hi)
}

/// The search for a patch's implicit form a degree at a time, lowest first (the pin's
/// `Fitter`).
pub(crate) struct Fitter {
    center: [f64; 3],
    length: f64,
    /// A tensor patch of degrees `(m, n)` has an implicit form of degree `2 m n` at most.
    cap: usize,
    powers: Vec<Powers>,
    degree: usize,
}

impl Fitter {
    /// The fitter of `s` over `e`, from the Bézier cells of its NURBS form there. `None`
    /// where a cell has no single Bézier net or the patch is a point.
    pub(crate) fn new(s: &Surface, e: &Extent2d) -> Option<Self> {
        let n = s.to_nurbs(e).ok()?;
        let us = breaks(&n, ParamAxis::U, e.x_min(), e.x_max())?;
        let vs = breaks(&n, ParamAxis::V, e.y_min(), e.y_max())?;
        let mut nets = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    return None;
                };
                nets.push(Net::of(s, &Extent2d::from_bounds(u0, v0, u1, v1)?)?);
            }
        }
        let points: Vec<[f64; 3]> = nets.iter().flat_map(cartesian).collect();
        let count = points.len() as f64;
        let mut center = [0.0; 3];
        for p in &points {
            for (ck, pk) in center.iter_mut().zip(p) {
                *ck += pk / count;
            }
        }
        let length = points.iter().fold(0.0_f64, |m, p| {
            let d: f64 = p.iter().zip(&center).map(|(a, b)| (a - b) * (a - b)).sum();
            m.max(d.sqrt())
        });
        if length.is_nan() || length <= 0.0 {
            return None;
        }
        let (du, dv) = nets.first()?.w.degrees();
        let cap = MAX_DEGREE.min(2 * du * dv).max(1);
        let powers = nets
            .iter()
            .map(|net| Powers::new(net, center, length))
            .collect();
        Some(Self {
            center,
            length,
            cap,
            powers,
            degree: 0,
        })
    }

    /// Whether degrees remain to try.
    pub(crate) const fn open(&self) -> bool {
        self.degree < self.cap
    }

    /// The next degree's form, where it passes the check.
    ///
    /// The cells are raised to the degree only as the rows read need them: the strided rows
    /// (about four a column) first, from the cells that hold them ([`Fitter::strided`]);
    /// every cell only where those give a null vector. A patch with no form of the degree is
    /// then turned down from the cells holding those rows: the same rows, so the same answer,
    /// as from every cell raised (SD48: the twisted strip's offset walls, 832 cells, were
    /// raised whole at every degree to be turned down from the rows of one cell in six).
    pub(crate) fn next(&mut self) -> Option<Fitted> {
        self.degree += 1;
        let monomials = monomials(self.degree);
        // The null vector from every stride-th row, about four a column; where that one
        // fails the check, from them all (the pin's: a sphere's pole cells repeat their
        // coefficients, and a strided subset of them lost rank).
        let (picked, stride) = self.picked(&monomials);
        if stride > 1 {
            let some = self.strided(&monomials, &picked)?;
            let coef = null_form(&some)?;
            let columns = self.columns(&monomials)?;
            match self.checked(&monomials, &columns, coef) {
                Ok(form) => return Some(form),
                Err(false) => return None,
                Err(true) => {}
            }
            let coef = null_form(&columns)?;
            return self.checked(&monomials, &columns, coef).ok();
        }
        let columns = self.columns(&monomials)?;
        let coef = null_form(&columns)?;
        self.checked(&monomials, &columns, coef).ok()
    }

    /// The strided rows of the columns at the current degree, each a cell and a coefficient
    /// in it, and the stride: every `stride`-th row of all the cells' rows (each cell's
    /// products are of degrees `(degree du, degree dv)`), about four a column.
    fn picked(&self, monomials: &[[usize; 3]]) -> (Vec<(usize, usize)>, usize) {
        let degree = self.degree;
        let counts: Vec<usize> = self
            .powers
            .iter()
            .map(|p| {
                let (du, dv) = p.degrees();
                (degree * du + 1) * (degree * dv + 1)
            })
            .collect();
        let rows: usize = counts.iter().sum();
        let stride = (rows / (4 * monomials.len())).max(1);
        let mut picked = Vec::new();
        let mut first = 0_usize;
        for (cell, &n) in counts.iter().enumerate() {
            let mut r = first.div_ceil(stride) * stride;
            while r < first + n {
                picked.push((cell, r - first));
                r += stride;
            }
            first += n;
        }
        (picked, stride)
    }

    /// The `picked` rows of the columns at the current degree, each read from its cell's
    /// compositions one degree below: the row's coefficient of each product alone
    /// (`Bernstein2::mul_coefficient`, with the bits of the whole product's), so the cells'
    /// compositions of this degree are built only for the check ([`Fitter::columns`]).
    fn strided(
        &mut self,
        monomials: &[[usize; 3]],
        picked: &[(usize, usize)],
    ) -> Option<Vec<Vec<f64>>> {
        let below = self.degree.checked_sub(1)?;
        let mut some = vec![Vec::with_capacity(picked.len()); monomials.len()];
        for &(cell, at) in picked {
            let p = self.powers.get_mut(cell)?;
            p.raise_to(below)?;
            for (column, x) in some.iter_mut().zip(p.raised_at(monomials, at)?) {
                column.push(x);
            }
        }
        Some(some)
    }

    /// The strided rows of `s` over `e` at `degree` read both ways: by [`Fitter::strided`],
    /// and from every cell's columns ([`Fitter::columns`]) taken a stride at a time; and the
    /// stride.
    #[cfg(test)]
    pub(crate) fn strided_both_ways(
        s: &Surface,
        e: &Extent2d,
        degree: usize,
    ) -> Option<(Columns, Columns, usize)> {
        let (mut lazy, mut whole) = (Self::new(s, e)?, Self::new(s, e)?);
        (lazy.degree, whole.degree) = (degree, degree);
        let monomials = monomials(degree);
        let (picked, stride) = lazy.picked(&monomials);
        let some = lazy.strided(&monomials, &picked)?;
        let every = whole
            .columns(&monomials)?
            .iter()
            .map(|c| c.iter().step_by(stride).copied().collect())
            .collect();
        Some((some, every, stride))
    }

    /// A column per monomial: its composition's coefficients over every cell, each cell
    /// raised to the current degree.
    fn columns(&mut self, monomials: &[[usize; 3]]) -> Option<Vec<Vec<f64>>> {
        let degree = self.degree;
        let mut columns = vec![Vec::new(); monomials.len()];
        for p in &mut self.powers {
            p.raise_to(degree)?;
            for (column, term) in columns.iter_mut().zip(p.terms(monomials)?) {
                column.extend_from_slice(term.coefficients());
            }
        }
        Some(columns)
    }

    /// The check: `F` (coefficients `coef`) composed with every cell, from the compositions
    /// of the monomials already made (each cell's coefficients a run of the columns).
    /// `Err(true)` where a cell's composition is past [`PROOF`] of its terms' scale (the
    /// rows of every cell may still give a form), `Err(false)` where a row is missing.
    fn checked(
        &self,
        monomials: &[[usize; 3]],
        columns: &[Vec<f64>],
        coef: Vec<f64>,
    ) -> Result<Fitted, bool> {
        let degree = self.degree;
        let power = i32::try_from(degree).map_err(|_| false)?;
        let mut start = 0;
        let mut residual = 0.0_f64;
        for p in &self.powers {
            let (du, dv) = p.degrees();
            let n = (degree * du + 1) * (degree * dv + 1);
            let base = p
                .base
                .iter()
                .fold(0.0_f64, |m, b| m.max(b.max_abs_coefficient()));
            let scale = fmath::powi(base, power);
            let mut largest = 0.0_f64;
            for r in start..start + n {
                let row: Option<f64> = columns
                    .iter()
                    .zip(&coef)
                    .map(|(column, c)| column.get(r).map(|x| c * x))
                    .sum();
                largest = largest.max(row.ok_or(false)?.abs());
            }
            if largest.is_nan() || largest > PROOF * scale {
                return Err(true);
            }
            residual = residual.max(largest / scale);
            start += n;
        }
        Ok(Fitted {
            degree,
            residual,
            center: self.center,
            length: self.length,
            monomials: monomials.to_vec(),
            coef,
        })
    }
}

/// The null vector of the columns where their least singular value is at the rounding
/// ([`EXACT`] of the largest): the form a degree proposes.
fn null_form(columns: &[Vec<f64>]) -> Option<Vec<f64>> {
    let (coef, ratio) = null_vector(columns)?;
    if ratio > EXACT { None } else { Some(coef) }
}

/// The net's control points, `H / W` at each.
fn cartesian(net: &Net) -> Vec<[f64; 3]> {
    let [hx, hy, hz] = &net.h;
    hx.coefficients()
        .iter()
        .zip(hy.coefficients())
        .zip(hz.coefficients())
        .zip(net.w.coefficients())
        .map(|(((x, y), z), w)| [x / w, y / w, z / w])
        .collect()
}

/// The homogeneous monomials of one degree composed with a cell, raised a degree at a time
/// (the pin's `Powers`).
struct Powers {
    /// The cell's homogeneous coordinates: `x`, `y`, `z` scaled about the centre, then `W`.
    base: [Bernstein2; 4],
    degree: usize,
    /// By exponents `[a, b, c, w]`, each raised in coordinate order so each is built once.
    level: BTreeMap<[usize; 4], Bernstein2>,
}

impl Powers {
    fn new(net: &Net, center: [f64; 3], length: f64) -> Self {
        let [hx, hy, hz] = &net.h;
        let w = &net.w;
        let scaled = |h: &Bernstein2, c: f64| {
            h.add_scaled(w, -c)
                .map_or_else(|_| h.clone(), |d| d.scale(1.0 / length))
        };
        let base = [
            scaled(hx, center[0]),
            scaled(hy, center[1]),
            scaled(hz, center[2]),
            w.clone(),
        ];
        Self {
            base,
            degree: 0,
            level: BTreeMap::from([([0; 4], Bernstein2::constant(1.0))]),
        }
    }

    /// The cell's degrees.
    fn degrees(&self) -> (usize, usize) {
        self.base[3].degrees()
    }

    /// Coefficient `at` of each of `monomials` (of one degree above the cell's) composed with
    /// the cell, homogenized: the coefficient of the product [`Powers::raise`] would build,
    /// with its bits, from the composition it would build it from (the exponents less one of
    /// the last coordinate they hold) times that coordinate.
    fn raised_at(&self, monomials: &[[usize; 3]], at: usize) -> Option<Vec<f64>> {
        let k = self.degree + 1;
        monomials
            .iter()
            .map(|&[a, b, c]| {
                let mut e = [a, b, c, k.checked_sub(a + b + c)?];
                let last = e.iter().rposition(|&x| x > 0)?;
                *e.get_mut(last)? -= 1;
                let (from, by) = (self.level.get(&e)?, self.base.get(last)?);
                let dv = from.degrees().1 + by.degrees().1;
                from.mul_coefficient(by, at / (dv + 1), at % (dv + 1)).ok()
            })
            .collect()
    }

    /// Raised a degree at a time up to `degree`.
    fn raise_to(&mut self, degree: usize) -> Option<()> {
        while self.degree < degree {
            self.raise()?;
        }
        Some(())
    }

    fn raise(&mut self) -> Option<()> {
        let mut next = BTreeMap::new();
        for (e, b) in &self.level {
            let last = e.iter().rposition(|&x| x > 0).unwrap_or(0);
            for (i, coordinate) in self.base.iter().enumerate().skip(last) {
                let mut raised = *e;
                *raised.get_mut(i)? += 1;
                next.insert(raised, b.mul(coordinate).ok()?);
            }
        }
        self.level = next;
        self.degree += 1;
        Some(())
    }

    /// Each of `monomials` (of this degree), `x^a y^b z^c`, homogenized; `None` where one is
    /// above the degree.
    fn terms(&self, monomials: &[[usize; 3]]) -> Option<Vec<&Bernstein2>> {
        let k = self.degree;
        monomials
            .iter()
            .map(|&[a, b, c]| self.level.get(&[a, b, c, k.checked_sub(a + b + c)?]))
            .collect()
    }
}

/// The exponents `[a, b, c]` with `a + b + c` at most `degree`, in the pin's order.
pub(crate) fn monomials(degree: usize) -> Vec<[usize; 3]> {
    let mut out = Vec::new();
    for total in 0..=degree {
        for a in (0..=total).rev() {
            for b in (0..=total - a).rev() {
                out.push([a, b, total - a - b]);
            }
        }
    }
    out
}

/// The unit null vector of the matrix with these columns, and its least singular value over
/// its largest; `None` with fewer rows than columns (the pin's `null_vector`). Householder
/// QR, whose `R` has the matrix's singular values, then inverse iteration with `R` for the
/// least (two triangular solves a step, a zero pivot raised to the rounding) and power
/// iteration for the largest.
pub(super) fn null_vector(columns: &[Vec<f64>]) -> Option<(Vec<f64>, f64)> {
    let n = columns.len();
    let m = columns.first()?.len();
    if m < n || columns.iter().any(|c| c.len() != m) {
        return None;
    }
    let mut a = columns.to_vec();
    for j in 0..n {
        let head = a.get(j)?.get(j..)?;
        let norm = head.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm == 0.0 {
            continue;
        }
        let alpha = if *head.first()? > 0.0 { -norm } else { norm };
        let mut v = head.to_vec();
        *v.first_mut()? -= alpha;
        let v2: f64 = v.iter().map(|x| x * x).sum();
        if v2 == 0.0 {
            continue;
        }
        for column in a.iter_mut().skip(j) {
            let tail = column.get_mut(j..)?;
            let f = 2.0 * v.iter().zip(tail.iter()).map(|(x, y)| x * y).sum::<f64>() / v2;
            for (x, y) in tail.iter_mut().zip(&v) {
                *x -= f * y;
            }
        }
    }
    // R, upper triangular: r(i, j) = a[j][i] for i <= j.
    let r = |i: usize, j: usize| {
        a.get(j)
            .and_then(|column| column.get(i))
            .copied()
            .unwrap_or(f64::NAN)
    };
    let largest_pivot = (0..n).fold(0.0_f64, |p, i| p.max(r(i, i).abs()));
    if largest_pivot.is_nan() || largest_pivot <= 0.0 {
        return None;
    }
    let floor = 1e-300_f64.max(f64::EPSILON * 1e-3 * largest_pivot);
    let pivot = |i: usize| {
        let d = r(i, i);
        if d.abs() < floor {
            floor.copysign(if d == 0.0 { 1.0 } else { d })
        } else {
            d
        }
    };
    let times = |x: &[f64]| -> Vec<f64> {
        (0..n)
            .map(|i| {
                x.iter()
                    .enumerate()
                    .skip(i)
                    .map(|(j, xj)| r(i, j) * xj)
                    .sum()
            })
            .collect()
    };
    let unit = |mut x: Vec<f64>| {
        let l = x.iter().map(|v| v * v).sum::<f64>().sqrt();
        for v in &mut x {
            *v /= l;
        }
        x
    };
    let mut x = unit((0..n).map(|i| 1.0 + 0.1 * fmath::sin(i as f64)).collect());
    for _ in 0..6 {
        // R^T y = x, then R z = y.
        let mut y: Vec<f64> = Vec::with_capacity(n);
        for (i, xi) in x.iter().enumerate() {
            let s: f64 = y.iter().enumerate().map(|(k, yk)| r(k, i) * yk).sum();
            y.push((xi - s) / pivot(i));
        }
        let mut z = vec![0.0; n];
        for (i, yi) in y.iter().enumerate().rev() {
            let s: f64 = z
                .iter()
                .enumerate()
                .skip(i + 1)
                .map(|(k, zk)| r(i, k) * zk)
                .sum();
            if let Some(zi) = z.get_mut(i) {
                *zi = (yi - s) / pivot(i);
            }
        }
        if !z.iter().all(|v| v.is_finite()) {
            return None;
        }
        x = unit(z);
    }
    let least = times(&x).iter().map(|v| v * v).sum::<f64>().sqrt();
    let mut big = unit(vec![1.0; n]);
    let mut most = 0.0;
    for _ in 0..30 {
        let y = times(&big);
        let back: Vec<f64> = (0..n)
            .map(|j| {
                y.iter()
                    .enumerate()
                    .take(j + 1)
                    .map(|(i, yi)| r(i, j) * yi)
                    .sum()
            })
            .collect();
        most = back.iter().map(|v| v * v).sum::<f64>().sqrt().sqrt();
        big = unit(back);
    }
    (most > 0.0).then(|| (x, least / most))
}
